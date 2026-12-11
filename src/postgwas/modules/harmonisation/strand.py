"""Reference-based allele orientation for one chromosome.

The supplied reference remains a normal CHROM/POS/REF/ALT/population-AF table.
One coordinate join is followed by vectorised tests of direct/swapped allele
order and, for SNVs, the two reverse-complement forms; no fourfold reference
table is materialised. Study-wide strand consensus and, when necessary, a true
internal study effect-allele frequency arbitrate palindromic SNPs, whose allele
letters cannot identify the strand on their own.

This is an internal PostGWAS step. Effect estimates must already be on the beta
scale: the preceding effect-normalization step converts OR to log(OR), rejects
non-positive OR under the resolved policy, and records that provenance. A swap
therefore negates beta; raw odds ratios are never reciprocated here.

Scientific methods: NHGRI-EBI GWAS Catalog palindrome orientation and the
frequency-informed TwoSampleMR harmonisation method:
https://ebispot.github.io/gwas-sumstats-harmoniser-documentation/Introduction/Orientation-of-palindromic-variants/
https://mrcieu.github.io/TwoSampleMR/articles/harmonise.html

Dataset workers reuse the conditional whole-study AF acceptance decision.
For direct library calls without that decision, the study-frequency guard follows
the GWAS-SSF and GWAS-VCF requirement that
association frequency belongs to the listed effect/ALT allele. It compares the
declared EAF interpretation with its one-minus alternative on uniquely oriented
non-palindromic variants and fails only when all configured evidence thresholds
support the non-effect-allele interpretation:
https://www.ebi.ac.uk/gwas/docs/summary-statistics-format
https://github.com/MRCIEU/gwas-vcf-specification
"""

import math
from dataclasses import asdict
from typing import Any, Dict, Optional, Tuple
from pathlib import Path

import polars as pl

from postgwas.core.values import optional_text
from postgwas.core.dataframes import LEFT_JOIN_ORDER, collect_streaming
from postgwas.core.input_validation import capture_preflight_file_identities

from .chromosome_partition import _validate_source_row_ids
from .orientation_reference import read_study_orientation_reference
from .rejects import SOURCE_INPUT_ROW_COLUMN
from .shared.allele_join import (
    STUDY_SNP_ALLELE_COUNT_COLUMN, STUDY_SNP_METADATA_COLUMNS,
    STUDY_SNP_STRAND_EQUIVALENT_COLUMN, annotate_study_snp_alleles,
    biallelic_reference_site_expression, deduplicate_reference_values, unused_column_name,
)
from .shared.runtime import reject_rows, resolve_policies
from .shared.statistics import frequency_maf_screen, valid_frequency_mask
from .shared.variant_columns import (
    canonicalize_variant_frame,
    has_canonical_variant_columns,
    mark_canonical_variant_columns,
    palindromic_snp_expression,
    read_reference_variant_table,
    reverse_complement_expression,
)

__all__ = [
    "STRAND_ACTION_COLUMN",
    "REFERENCE_AF_COLUMN",
    "RESOLVED_STRAND_ACTIONS",
    "REFERENCE_UNMATCHED_RETAINED_ACTIONS",
    "EXPORTABLE_STRAND_ACTIONS",
    "StrandOrientationError",
    "resolve_strand_consensus",
    "prepare_study_reference_matches",
    "assess_study_frequency_allele_alignment",
    "resolve_palindromic_frequency_evidence",
]


STRAND_ACTION_COLUMN = "strand_action"
REFERENCE_AF_COLUMN = "strand_reference_af"
# Internal work-file protocol: keep every candidate, including palindromes.
# These columns are removed before scientific outputs are produced.
PREPARED_MATCHES_COLUMN = "__postgwas_reference_matches"
PREPARED_INPUT_COLUMN = "__postgwas_reference_input"
_MATCH_COLUMNS = (
    STRAND_ACTION_COLUMN, "__strand_swapped", "__strand_ref", "__strand_alt",
    "__strand_af", "__strand_ref_af", "__strand_palindromic", "__strand_candidates", "__strand_biallelic",
    "__strand_study_multiallelic",
)
STEP_LABEL = "04 strand_orientation"
RESOLVED_STRAND_ACTIONS = (
    "forward",
    "forward_swapped",
    "reverse_complement",
    "reverse_complement_swapped",
)
REFERENCE_UNMATCHED_RETAINED_ACTIONS = (
    "reference_unmatched_retained",
    "reference_unmatched_retained_reverse_complement",
)
REFERENCE_AMBIGUOUS_RETAINED_ACTION = "reference_ambiguous_retained"
PALINDROMIC_CONFLICT_FORWARDED_ACTION = "palindromic_conflict_forwarded"
PALINDROMIC_CONFLICT_CONSENSUS_BASIS = "palindromic_conflict_consensus"
FASTA_UNMATCHED_ACTIONS = (
    "reference_unmatched_fasta_direct",
    "reference_unmatched_fasta_swapped",
    "reference_unmatched_fasta_reverse_complement",
    "reference_unmatched_fasta_reverse_complement_swapped",
)
REFERENCE_UNMATCHED_RETAINED_ACTIONS += FASTA_UNMATCHED_ACTIONS
EXPORTABLE_STRAND_ACTIONS = (
    RESOLVED_STRAND_ACTIONS + REFERENCE_UNMATCHED_RETAINED_ACTIONS
    + (REFERENCE_AMBIGUOUS_RETAINED_ACTION, PALINDROMIC_CONFLICT_FORWARDED_ACTION)
)
POLICY_KEYS = (
    "strand.mode",
    "strand.native_frequency_swap",
    "strand.reference_batch_bytes",
    "strand.consensus_threshold",
    "strand.min_informative_variants",
    "strand.palindromic_af_ambiguity_lower",
    "strand.palindromic_af_ambiguity_upper",
    "strand.palindromic_af_max_difference",
    "strand.palindromic_af_min_error_margin",
    "strand.unmatched_action",
    "strand.ambiguous_action",
    "strand.multiallelic_action",
    "strand.palindromic_conflict_action",
    "strand.af_tolerance",
    "strand.af_discordance_action",
    "strand.palindromic_af_discordance_action",
    "eaf.maf_decision_cutoff",
    "eaf.maf_reference_min_overlap",
    "eaf.maf_reference_min_overlap_fraction",
    "eaf.maf_reference_correlation_method",
    "eaf.study_reference_min_correlation",
    "eaf.maf_reference_max_mean_absolute_difference",
    "eaf.study_reference_min_minor_fraction",
    "eaf.study_reference_min_major_fraction",
    "eaf.non_effect_frequency_min_overlap",
    "eaf.non_effect_frequency_min_correlation",
    "eaf.non_effect_frequency_max_error",
    "eaf.non_effect_frequency_error_margin",
    "external_reference.exact_duplicate_action",
    "external_reference.non_identical_duplicate_action",
    "chromosome.strip_chr_prefix",
    "chromosome.strip_leading_zero",
    "chromosome.rename_map",
)


class StrandOrientationError(RuntimeError):
    """A chromosome cannot be oriented safely against its reference."""


def resolve_strand_consensus(genome_build_info, build, policies=None):
    """Resolve one study-wide forward/reverse decision from build evidence."""
    pol = resolve_policies(policies)
    mode = str(pol.get("strand.mode"))
    if mode == "reference_aligned":
        return {
            "strand": "reference_aligned",
            "strand_mode": mode,
            "forward": 0,
            "reverse": 0,
            "ambiguous": 0,
            "informative": 0,
            "dominant_fraction": None,
            "minimum_informative_variants": int(
                pol.get("strand.min_informative_variants")
            ),
            "consensus_threshold": float(pol.get("strand.consensus_threshold")),
            "reason": (
                "the configured strand.mode explicitly declares reference-aligned "
                "study alleles; chromosome rows will still be validated against REF/ALT"
            ),
        }
    evidence = dict((genome_build_info.get("strand_evidence") or {}).get(build) or {})
    forward = int(evidence.get("forward", 0) or 0)
    reverse = int(evidence.get("reverse", 0) or 0)
    ambiguous = int(evidence.get("ambiguous", 0) or 0)
    informative = forward + reverse
    minimum = int(pol.get("strand.min_informative_variants"))
    threshold = float(pol.get("strand.consensus_threshold"))
    if informative == 0:
        decision = "unresolved"
        dominant_fraction = None
        reason = "no non-palindromic reference matches"
    else:
        dominant_fraction = max(forward, reverse) / informative
        if informative < minimum:
            decision = "unresolved"
            reason = "%s informative variants are below the configured minimum %s" % (
                "{:,}".format(informative), "{:,}".format(minimum),
            )
        elif dominant_fraction < threshold:
            decision = "mixed"
            reason = "dominant strand fraction %.4f is below %.4f" % (
                dominant_fraction, threshold,
            )
        else:
            decision = "forward" if forward >= reverse else "reverse"
            reason = "dominant strand fraction %.4f" % dominant_fraction
    return {
        "strand": decision,
        "strand_mode": mode,
        "forward": forward,
        "reverse": reverse,
        "ambiguous": ambiguous,
        "informative": informative,
        "dominant_fraction": dominant_fraction,
        "minimum_informative_variants": minimum,
        "consensus_threshold": threshold,
        "reason": reason,
    }


def _load_reference(
    path, population_col, colmap, policies, chromosome, *, warn=None, screen_chromosomes=None,
    screen_frequency=True, reference_rows=None,
):
    raw = reference_rows
    if raw is None:
        raw, _detected = read_reference_variant_table(
            path,
            colmap,
            policies,
            value_columns=[population_col],
            error_type=StrandOrientationError,
            description="chromosome %s strand reference" % chromosome,
        )
    selected = raw.rename({
        colmap["chr"]: "__strand_chr",
        colmap["pos"]: "__strand_pos",
        colmap["a1"]: "__strand_alt",
        colmap["a2"]: "__strand_ref",
        population_col: "__strand_af",
    })
    reference, _normalization = canonicalize_variant_frame(
        selected,
        {
            "chr": "__strand_chr",
            "pos": "__strand_pos",
            "ea": "__strand_alt",
            "oa": "__strand_ref",
        },
        policies,
        error_type=StrandOrientationError,
        warn=warn,
        label="strand reference",
    )
    # Strand safeguards require structural membership before incompatible ALT
    # records disappear in orientation filtering. Scoped AF diagnostics can
    # instead use the complete-site REF frequency retained below. A
    # custom reference must declare complete site membership; absent records
    # cannot establish biological absence. Valid sequence indels remain eligible.
    reference = reference.with_columns([
        pl.col("__strand_af").cast(pl.Float64, strict=False),
        biallelic_reference_site_expression({
            "chr": "__strand_chr", "pos": "__strand_pos",
            "ea": "__strand_alt", "oa": "__strand_ref",
        }).alias("__strand_biallelic"),
    ])
    invalid = reference.filter(
        pl.col("__strand_af").is_not_null()
        & ((pl.col("__strand_af") < 0.0) | (pl.col("__strand_af") > 1.0))
    ).height
    if invalid:
        raise StrandOrientationError(
            "The strand reference '%s' contains %s values outside 0 to 1 in column '%s'."
            % (path, "{:,}".format(invalid), population_col)
        )
    site_eligibility = reference.select(
        "__strand_chr", "__strand_pos", "__strand_biallelic",
    ).unique()
    reference, duplicate_stats = deduplicate_reference_values(
        reference,
        ["__strand_chr", "__strand_pos", "__strand_ref", "__strand_alt"],
        "__strand_af",
        exact_action=str(
            policies.get("external_reference.exact_duplicate_action")
        ),
        non_identical_action=str(
            policies.get("external_reference.non_identical_duplicate_action")
        ),
        reference_label="strand reference '%s'" % path,
        error_type=StrandOrientationError,
        frequency_site_columns={
            "chr": "__strand_chr", "pos": "__strand_pos",
            "ea": "__strand_alt", "oa": "__strand_ref",
        },
        frequency_output_columns=("__strand_ref_af", "__strand_ref_frequency_reason", "__strand_ref_multiallelic"),
    )
    # The derived field is private diagnostic evidence. Keep ordinary strand
    # duplicate/QC statistics and canonical ALT frequencies unchanged.
    reference = reference.drop("__strand_ref_frequency_reason", "__strand_ref_multiallelic")
    duplicate_stats.pop("reference_multiallelic_sites")
    duplicate_stats.pop("reference_frequency_unresolved_sites")
    reference = reference.join(site_eligibility, on=["__strand_chr", "__strand_pos"], how="left", coalesce=True)
    if screen_frequency:
        duplicate_stats["raw_frequency_screen"] = frequency_maf_screen(
            (reference.filter(pl.col("__strand_chr").is_in(screen_chromosomes))
             if screen_chromosomes is not None else reference),
            "__strand_af",
            float(policies.get("eaf.maf_decision_cutoff")),
        )
    return reference, duplicate_stats


def _study_value(decision, key, default=None):
    if key == "eaf_is_maf" and isinstance(decision, bool):
        return decision
    if isinstance(decision, dict):
        return decision.get(key, default)
    return default


def _finite_float(value):
    """Return one finite diagnostic scalar, otherwise ``None``."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _reference_orientation_candidates(study, reference, columns, row_col, mode, policies):
    """Share the same allele matching for read-only preflight and orientation."""
    chr_col, pos_col, ea_col, oa_col = (
        columns[key] for key in ("chr_col", "pos_col", "ea_col", "oa_col")
    )
    study = annotate_study_snp_alleles(study, columns, policies)
    joined = study.join(
        reference,
        left_on=[chr_col, pos_col],
        right_on=["__strand_chr", "__strand_pos"],
        how="inner",
    ).with_columns([
        reverse_complement_expression(
            pl.col(ea_col)
        ).alias("__strand_ea_rc"),
        reverse_complement_expression(
            pl.col(oa_col)
        ).alias("__strand_oa_rc"),
    ])

    ea = pl.col(ea_col)
    oa = pl.col(oa_col)
    ref = pl.col("__strand_ref")
    alt = pl.col("__strand_alt")
    snv = (
        (ea.str.len_chars() == 1)
        & (oa.str.len_chars() == 1)
        & (ref.str.len_chars() == 1)
        & (alt.str.len_chars() == 1)
    )
    orientations = [
        ("forward", (ea == alt) & (oa == ref), False),
        ("forward_swapped", (ea == ref) & (oa == alt), True),
        (
            "reverse_complement",
            snv
            & (pl.col("__strand_ea_rc") == alt)
            & (pl.col("__strand_oa_rc") == ref),
            False,
        ),
        (
            "reverse_complement_swapped",
            snv
            & (pl.col("__strand_ea_rc") == ref)
            & (pl.col("__strand_oa_rc") == alt),
            True,
        ),
    ]
    if mode == "reference_aligned":
        orientations = orientations[:2]
    candidate_frames = [
        joined.filter(condition).with_columns([
            pl.lit(action).alias(STRAND_ACTION_COLUMN),
            pl.lit(swapped).alias("__strand_swapped"),
        ])
        for action, condition, swapped in orientations
    ]
    candidates = pl.concat(candidate_frames, how="vertical_relaxed").unique(
        subset=[
            row_col, STRAND_ACTION_COLUMN, "__strand_ref", "__strand_alt", "__strand_af"
        ],
        maintain_order=True,
    )

    candidates = candidates.with_columns([
        palindromic_snp_expression(
            pl.col(ea_col), pl.col(oa_col)
        ).alias("__strand_palindromic"),
        pl.len().over(row_col).alias("__strand_candidates"),
    ]).with_columns(
        ((pl.col(STUDY_SNP_ALLELE_COUNT_COLUMN) > 2)
         & ~(pl.lit(mode == "auto") & pl.col(STUDY_SNP_STRAND_EQUIVALENT_COLUMN)
             & (pl.col("__strand_candidates") == 1)))
        .alias("__strand_study_multiallelic")
    )
    return candidates


def frequency_diagnostic_candidates(candidates, row_column, *, require_biallelic=True):
    """Select unique non-palindromic evidence with scoped site multiplicity.

    Strand and output callers retain the biallelic requirement. AF diagnostics
    may explicitly drop that requirement under their effect-versus-rest
    convention, while preserving complete-site metadata and valid DNA pairs.
    """
    if "__strand_biallelic" not in candidates.columns:
        raise StrandOrientationError(
            "Frequency comparison requires biallelic reference-site eligibility "
            "established before allele filtering."
        )
    counted_candidates = (
        candidates
        if "__strand_candidates" in candidates.columns
        else candidates.with_columns(
            pl.len().over(row_column).alias("__strand_candidates")
        )
    )
    eligible = (
        ~pl.col("__strand_palindromic")
        & (pl.col("__strand_candidates") == 1)
    )
    if require_biallelic:
        eligible &= pl.col("__strand_biallelic")
    else:
        # Structural membership also rejects symbolic/identical allele pairs;
        # relaxing site multiplicity must not relax those DNA-sequence guards.
        ref, alt = pl.col("__strand_ref"), pl.col("__strand_alt")
        eligible &= (ref.str.contains(r"^[ACGT]+$") & alt.str.contains(r"^[ACGT]+$")
                     & (ref != alt)).fill_null(False)
    return counted_candidates.filter(eligible)


def _frequency_diagnostic_statistics(candidates, row_column, study_variant_count, *, require_biallelic):
    """Count disjoint orientation exclusions from existing prepared candidates.

    Reason precedence is unmatched, palindrome, ambiguous orientation,
    unsupported DNA pair, then the optional biallelic-site requirement.
    The legacy non-biallelic field retains its earlier structural count;
    ``excluded_orientation_rows`` records the actual total excluded here.
    Numeric frequency exclusions belong to the later paired-value validation.
    """
    palindromic = pl.col("__strand_palindromic")
    unique = pl.col("__strand_candidates") == 1
    observed = candidates.select(
        pl.col(row_column).n_unique().alias("matched_rows"),
        pl.col(row_column).filter(palindromic).n_unique().alias("palindromic_rows"),
        pl.col(row_column).filter(~palindromic & ~unique).n_unique().alias("ambiguous_rows"),
        pl.col(row_column).filter(~palindromic & unique).n_unique().alias("unique_non_palindromic_rows"),
        pl.col(row_column).filter(~pl.col("__strand_biallelic")).n_unique().alias("non_biallelic_rows"),
    ).row(0, named=True)
    dna_candidates = frequency_diagnostic_candidates(candidates, row_column, require_biallelic=False)
    non_biallelic = (dna_candidates.filter(~pl.col("__strand_biallelic").fill_null(False)).height
                    if require_biallelic else 0)
    excluded = {
        "unmatched_rows": study_variant_count - observed["matched_rows"],
        "palindromic_rows": observed["palindromic_rows"],
        "ambiguous_rows": observed["ambiguous_rows"],
        "unsupported_allele_rows": observed["unique_non_palindromic_rows"] - dna_candidates.height,
        "non_biallelic_rows": non_biallelic,
    }
    return {
        "excluded_non_biallelic_rows": observed["non_biallelic_rows"] if require_biallelic else 0,
        "excluded_orientation_rows": study_variant_count - dna_candidates.height + non_biallelic,
        "excluded_counts": excluded,
    }


def _study_reference_frequency_pairs(
    candidates, row_column, frequency_column, *, require_biallelic=True,
):
    """Return valid, uniquely matched non-palindromic diagnostic pairs only."""
    unique_non_palindromic = frequency_diagnostic_candidates(
        candidates, row_column, require_biallelic=require_biallelic,
    )
    study_frequency = pl.col(frequency_column).cast(pl.Float64, strict=False)
    reference_alt_frequency = pl.col("__strand_af").cast(
        pl.Float64, strict=False
    )
    reference_other_frequency = (
        1.0 - reference_alt_frequency if require_biallelic
        else pl.col("__strand_ref_af").cast(pl.Float64, strict=False)
    )
    expected_effect_frequency = (
        pl.when(pl.col("__strand_swapped"))
        .then(reference_other_frequency)
        .otherwise(reference_alt_frequency)
    )
    comparable = (
        unique_non_palindromic.select([
            study_frequency.alias("__study_frequency"),
            expected_effect_frequency.alias("__expected_effect_frequency"),
        ])
        .filter(
            valid_frequency_mask(pl.col("__study_frequency"))
            & valid_frequency_mask(pl.col("__expected_effect_frequency"))
        )
    )
    return comparable


def _reference_match_contract(path, population, mapping, columns, policies):
    """Bind invocation-local matches to their exact reference and settings."""
    identity, = capture_preflight_file_identities(
        [path], error_type=StrandOrientationError, label="Strand reference",
    )
    identity = asdict(identity)
    identity["path"] = str(identity["path"])
    index = Path(f"{Path(path).resolve()}.tbi")
    index_identity = None
    if index.is_file():
        indexed, = capture_preflight_file_identities(
            [index], error_type=StrandOrientationError, label="Strand reference index",
        )
        index_identity = {**asdict(indexed), "path": str(indexed.path)}
    return {
        # Protocol identity: older prepared matches did not bind reported
        # study alleles for every AF source. Never replay that proof here.
        "effect_orientation_contract": "pairwise_effect_and_supplied_frequency_v4",
        "reference": identity, "population": population, "mapping": dict(mapping),
        "reference_index": index_identity,
        "study_columns": {key: columns.get(key) for key in
                          ("chr_col", "pos_col", "ea_col", "oa_col", "eaf_col")},
        "policies": {key: policies.get(key) for key in POLICY_KEYS},
    }


def _reference_input(columns, frame):
    return pl.struct([SOURCE_INPUT_ROW_COLUMN] + [
        columns[key] for key in ("chr_col", "pos_col", "ea_col", "oa_col", "eaf_col")
        if columns.get(key) is not None
    ] + [name for name in STUDY_SNP_METADATA_COLUMNS if name in frame.columns])


def validate_prepared_reference_matches(df, columns, prepared, reference_file,
                                       population, mapping, policies):
    """Validate the original row-bound candidate protocol without reorientation."""
    if not all(name in df.columns for name in (PREPARED_INPUT_COLUMN, PREPARED_MATCHES_COLUMN)):
        raise StrandOrientationError("Prepared reference matches are incomplete.")
    if prepared["contract"] != _reference_match_contract(
        reference_file, population, mapping, columns, policies,
    ):
        raise StrandOrientationError("Prepared reference or matching settings changed; restart the run.")
    _validate_source_row_ids(df, "Prepared chromosome reference matches")
    if df.select((
        ~_reference_input(columns, df).eq_missing(pl.col(PREPARED_INPUT_COLUMN))
        | pl.col(PREPARED_MATCHES_COLUMN).is_null()
    ).any()).item():
        raise StrandOrientationError("Study rows changed or prepared reference matches are incomplete; restart the run.")


def unpack_prepared_reference_matches(df, row_column):
    """Unpack the existing immutable candidate structs using the caller's row ID."""
    return df.select(row_column, PREPARED_MATCHES_COLUMN).explode(
        PREPARED_MATCHES_COLUMN
    ).unnest(PREPARED_MATCHES_COLUMN).filter(pl.col(STRAND_ACTION_COLUMN).is_not_null())


def prepare_study_reference_matches(
    df, columns, frequency_column, reference_file, population_column,
    reference_mapping, policies, *, warn=None, diagnostic_require_biallelic=True,
    target_study_positions=False, diagnostic_exclusions=None,
):
    """Align reference AF to original study EA without transforming study data.

    Return diagnostic pairs, compact row-bound candidates and their contract.
    All candidates survive preparation, including ambiguous and palindromic
    matches that cannot contribute to the study-level frequency decision.
    ``diagnostic_require_biallelic=False`` changes only the diagnostic subset;
    packed orientation candidates and their source-bound contract stay intact.
    """
    _validate_source_row_ids(df, "Study reference preparation")
    study = df.select([SOURCE_INPUT_ROW_COLUMN] + [
        columns[key] for key in ("chr_col", "pos_col", "ea_col", "oa_col")
    ] + ([frequency_column] if frequency_column is not None else [])
        + [name for name in STUDY_SNP_METADATA_COLUMNS if name in df.columns])
    row_col = SOURCE_INPUT_ROW_COLUMN
    inputs = study.select(row_col, _reference_input(columns, study).alias(PREPARED_INPUT_COLUMN))
    study, _ = canonicalize_variant_frame(
        study,
        {key: columns[key + "_col"] for key in ("chr", "pos", "ea", "oa")},
        policies, error_type=StrandOrientationError, warn=warn,
        label="study frequency preflight",
    )
    contract = _reference_match_contract(
        reference_file, population_column, reference_mapping, columns, policies,
    )
    reference_rows = None
    reference_read = {"method": "full_table", "path": str(reference_file), "population": population_column}
    if (target_study_positions and reference_mapping["delimiter"] in ("tab", "\t")
            and Path(reference_file).suffix.lower() != ".parquet"
            and policies.get("external_reference.exact_duplicate_action") != "fail"
            and policies.get("external_reference.non_identical_duplicate_action") != "fail"):
        coordinates = study.select(
            pl.col(columns["chr_col"]).alias(reference_mapping["chr"]),
            pl.col(columns["pos_col"]).alias(reference_mapping["pos"]),
        ).drop_nulls()
        try:
            reference_rows, reference_read = read_study_orientation_reference(
                reference_file, reference_mapping, population_column, coordinates, policies, warn=warn,
            )
        except (OSError, ValueError, pl.exceptions.PolarsError) as exc:
            raise StrandOrientationError(f"Could not prepare strand reference {reference_file}: {exc}") from exc
    reference, duplicates = _load_reference(
        reference_file, population_column, reference_mapping, policies,
        ",".join(study[columns["chr_col"]].unique().sort().to_list()),
        warn=warn,
        screen_chromosomes=study[columns["chr_col"]].unique().to_list() if frequency_column is None else None,
        screen_frequency=reference_rows is None,
        reference_rows=reference_rows,
    )
    candidate_columns, candidate_frequency_column = columns, frequency_column
    if "__strand_ref_af" in study.columns:
        # A user-mapped input can have the same spelling as private derived
        # evidence. Remap only this narrow working projection; retain original
        # source names in the input snapshot and preparation contract.
        input_alias = unused_column_name("__postgwas_diagnostic_input", study, reference)
        study = study.rename({"__strand_ref_af": input_alias})
        candidate_columns = {role: input_alias if name == "__strand_ref_af" else name
                             for role, name in columns.items()}
        if frequency_column == "__strand_ref_af":
            candidate_frequency_column = input_alias
    candidates = _reference_orientation_candidates(
        study, reference, candidate_columns, row_col, str(policies.get("strand.mode")), policies,
    )
    if contract != _reference_match_contract(
        reference_file, population_column, reference_mapping, columns, policies,
    ):
        raise StrandOrientationError("Strand reference changed during preparation; restart the run.")
    diagnostic_candidates = candidates
    diagnostic_rows = df.height
    if diagnostic_exclusions is not None:
        diagnostic_candidates = candidates.join(diagnostic_exclusions, on=row_col, how="anti")
        diagnostic_rows -= diagnostic_exclusions.height
    diagnostic_statistics = _frequency_diagnostic_statistics(
        diagnostic_candidates, row_col, diagnostic_rows,
        require_biallelic=diagnostic_require_biallelic,
    )
    packed = candidates.group_by(row_col).agg(
        pl.struct(list(_MATCH_COLUMNS)).alias(PREPARED_MATCHES_COLUMN)
    )
    # Empty lists explicitly represent unmatched rows; null means incomplete data.
    packed = inputs.join(packed, on=row_col, how="left", coalesce=True).with_columns(
        pl.col(PREPARED_MATCHES_COLUMN).fill_null([])
    )
    return (
        (_study_reference_frequency_pairs(diagnostic_candidates, row_col, candidate_frequency_column,
             require_biallelic=diagnostic_require_biallelic)
         if frequency_column is not None else pl.DataFrame()),
        packed, {"contract": contract, "duplicate_statistics": duplicates, "reference_read": reference_read,
                 "diagnostic_statistics": diagnostic_statistics},
    )


def assess_study_frequency_allele_alignment(
    candidates: pl.DataFrame,
    *,
    row_column: str,
    frequency_column: str,
    policies=None,
) -> Dict[str, Any]:
    """Test whether a declared study EAF instead follows the non-effect allele.

    ``candidates`` is the already materialised result of the chromosome's
    coordinate/reference join. Only non-palindromic study rows with exactly one
    valid allele orientation contribute. For an unswapped row, the expected
    frequency of the study's listed effect allele is reference ALT AF; for a
    swapped row it is ``1 - ALT_AF``. Reverse complementation does not change
    frequency. No row is transformed here.

    A non-effect diagnosis requires sufficient overlap, strong positive
    correlation after one-minus inversion, a small inverted mean absolute
    error, and the configured improvement over the declared-EAF error. An
    ancestry-mismatched or uninformative comparison therefore remains
    inconclusive instead of being corrected or rejected.
    """
    comparable = (
        candidates.head(0) if candidates.is_empty() or frequency_column not in candidates.columns
        else _study_reference_frequency_pairs(candidates, row_column, frequency_column)
    )
    return assess_eaf_frequency_pairs(comparable, policies=policies)


def assess_eaf_frequency_pairs(comparable: pl.DataFrame | pl.LazyFrame, *, policies=None) -> Dict[str, Any]:
    """Assess original effect-allele frequencies against aligned reference pairs."""
    pol = resolve_policies(policies)
    minimum_overlap = int(pol.get("eaf.non_effect_frequency_min_overlap"))
    minimum_correlation = float(
        pol.get("eaf.non_effect_frequency_min_correlation")
    )
    maximum_inverted_error = float(
        pol.get("eaf.non_effect_frequency_max_error")
    )
    minimum_error_margin = float(
        pol.get("eaf.non_effect_frequency_error_margin")
    )
    evidence: Dict[str, Any] = {
        "status": "inconclusive",
        "decision": "inconclusive",
        "comparable_variants": 0,
        "minimum_overlap": minimum_overlap,
        "declared_eaf_correlation": None,
        "inverted_eaf_correlation": None,
        "declared_eaf_mean_absolute_error": None,
        "inverted_eaf_mean_absolute_error": None,
        "minimum_inverted_correlation": minimum_correlation,
        "maximum_inverted_mean_absolute_error": maximum_inverted_error,
        "minimum_error_margin": minimum_error_margin,
        "decision_reason": "no uniquely oriented non-palindromic evidence",
    }
    if isinstance(comparable, pl.DataFrame) and comparable.is_empty():
        return evidence

    study = pl.col("__study_frequency")
    expected = pl.col("__expected_effect_frequency")
    inverted = 1.0 - study
    summary = comparable.select([
        pl.len().alias("comparable_variants"),
        pl.corr(study, expected, method="pearson").alias(
            "declared_correlation"
        ),
        pl.corr(inverted, expected, method="pearson").alias(
            "inverted_correlation"
        ),
        (study - expected).abs().mean().alias("declared_error"),
        (inverted - expected).abs().mean().alias("inverted_error"),
    ])
    statistics = (collect_streaming(summary) if isinstance(summary, pl.LazyFrame) else summary).to_dicts()[0]
    count = int(statistics["comparable_variants"] or 0)
    declared_correlation = _finite_float(statistics["declared_correlation"])
    inverted_correlation = _finite_float(statistics["inverted_correlation"])
    declared_error = _finite_float(statistics["declared_error"])
    inverted_error = _finite_float(statistics["inverted_error"])
    evidence.update({
        "comparable_variants": count,
        "declared_eaf_correlation": declared_correlation,
        "inverted_eaf_correlation": inverted_correlation,
        "declared_eaf_mean_absolute_error": declared_error,
        "inverted_eaf_mean_absolute_error": inverted_error,
    })

    if count < minimum_overlap:
        evidence["decision_reason"] = "insufficient_overlap"
        return evidence
    if None in (
        declared_correlation,
        inverted_correlation,
        declared_error,
        inverted_error,
    ):
        evidence["decision_reason"] = "non_finite_or_constant_frequency_evidence"
        return evidence

    inverted_supported = (
        inverted_correlation >= minimum_correlation
        and declared_correlation <= -minimum_correlation
        and inverted_error <= maximum_inverted_error
        and inverted_error + minimum_error_margin <= declared_error
    )
    declared_supported = (
        declared_correlation >= minimum_correlation
        and declared_error <= maximum_inverted_error
        and declared_error + minimum_error_margin <= inverted_error
    )
    if inverted_supported:
        evidence.update({
            "status": "failed",
            "decision": "non_effect_allele_frequency",
            "decision_reason": "inverted_interpretation_passed_all_thresholds",
        })
    elif declared_supported:
        evidence.update({
            "status": "passed",
            "decision": "effect_allele_frequency",
            "decision_reason": "declared_interpretation_passed_all_thresholds",
        })
    else:
        evidence["decision_reason"] = "evidence_did_not_support_one_interpretation"
    return evidence


def resolve_palindromic_frequency_evidence(
    candidates: pl.DataFrame,
    *,
    row_column: str,
    candidate_column: str,
    frequency_column: str,
    reference_frequency_column: str,
    policies=None,
) -> pl.DataFrame:
    """Select one palindromic orientation only when AF evidence is decisive.

    ``candidates`` must contain every competing orientation for each row.  The
    returned frame has one row per input row, a ``palindromic_frequency_state``
    value, and the winning candidate/frequency only for a scientifically unique
    result.  The ambiguity interval, maximum reference difference, and required
    separation from the competing orientation all come from canonical YAML.
    """
    pol = resolve_policies(policies)
    lower = float(pol.get("strand.palindromic_af_ambiguity_lower"))
    upper = float(pol.get("strand.palindromic_af_ambiguity_upper"))
    maximum_difference = float(
        pol.get("strand.palindromic_af_max_difference")
    )
    minimum_margin = float(
        pol.get("strand.palindromic_af_min_error_margin")
    )
    output_columns = [
        row_column,
        "palindromic_frequency_state",
        "palindromic_frequency_candidate",
        "palindromic_frequency_value",
        "palindromic_frequency_error",
    ]
    if candidates.is_empty():
        return pl.DataFrame(schema={
            row_column: candidates.schema[row_column],
            "palindromic_frequency_state": pl.Utf8,
            "palindromic_frequency_candidate": pl.Utf8,
            "palindromic_frequency_value": pl.Float64,
            "palindromic_frequency_error": pl.Float64,
        }).select(output_columns)

    frequency = pl.col(frequency_column).cast(pl.Float64, strict=False)
    reference = pl.col(reference_frequency_column).cast(
        pl.Float64, strict=False
    )
    frequency_valid = (
        frequency.is_not_null()
        & frequency.is_finite()
        & (frequency >= 0.0)
        & (frequency <= 1.0)
    ).fill_null(False)
    reference_valid = (
        reference.is_not_null()
        & reference.is_finite()
        & (reference >= 0.0)
        & (reference <= 1.0)
    ).fill_null(False)
    frequency_outside = ((frequency < lower) | (frequency > upper)).fill_null(
        False
    )
    reference_outside = ((reference < lower) | (reference > upper)).fill_null(
        False
    )
    informative = frequency_valid & reference_valid & frequency_outside & reference_outside

    scored = candidates.with_columns([
        frequency.alias("__pal_frequency"),
        reference.alias("__pal_reference_frequency"),
        frequency_valid.alias("__pal_frequency_valid"),
        reference_valid.alias("__pal_reference_valid"),
        informative.alias("__pal_frequency_informative"),
        pl.when(informative)
        .then((frequency - reference).abs())
        .otherwise(None)
        .alias("__pal_frequency_error"),
    ]).with_columns([
        pl.len().over(row_column).alias("__pal_candidate_count"),
        pl.col("__pal_frequency_informative")
        .sum()
        .over(row_column)
        .alias("__pal_informative_count"),
        pl.col("__pal_frequency_error")
        .min()
        .over(row_column)
        .alias("__pal_min_error"),
    ]).with_columns(
        (
            (
                pl.col("__pal_frequency_error")
                < pl.col("__pal_min_error") + minimum_margin
            )
            .fill_null(False)
            .sum()
            .over(row_column)
        ).alias("__pal_competing_best_count")
    )

    all_informative = (
        pl.col("__pal_informative_count") == pl.col("__pal_candidate_count")
    )
    winner = (
        all_informative
        & (pl.col("__pal_frequency_error") == pl.col("__pal_min_error"))
        & (pl.col("__pal_min_error") <= maximum_difference)
        & (pl.col("__pal_competing_best_count") == 1)
    ).fill_null(False)
    winners = scored.filter(winner).select([
        row_column,
        pl.col(candidate_column)
        .cast(pl.Utf8)
        .alias("palindromic_frequency_candidate"),
        pl.col("__pal_frequency").alias("palindromic_frequency_value"),
        pl.col("__pal_frequency_error").alias("palindromic_frequency_error"),
    ])

    states = scored.group_by(row_column, maintain_order=True).agg([
        pl.col("__pal_candidate_count").first().alias("__pal_candidate_count"),
        pl.col("__pal_informative_count").first().alias("__pal_informative_count"),
        pl.col("__pal_min_error").first().alias("__pal_min_error"),
        pl.col("__pal_competing_best_count")
        .first()
        .alias("__pal_competing_best_count"),
        (~pl.col("__pal_frequency_valid") | ~pl.col("__pal_reference_valid"))
        .any()
        .alias("__pal_has_unusable"),
        (
            pl.col("__pal_frequency_valid")
            & pl.col("__pal_reference_valid")
            & ~pl.col("__pal_frequency_informative")
        )
        .any()
        .alias("__pal_near_half"),
    ]).with_columns(
        pl.when(
            (pl.col("__pal_informative_count") == pl.col("__pal_candidate_count"))
            & (pl.col("__pal_min_error") <= maximum_difference)
            & (pl.col("__pal_competing_best_count") == 1)
        )
        .then(pl.lit("resolved"))
        .when(pl.col("__pal_has_unusable"))
        .then(pl.lit("unusable_frequency"))
        .when(pl.col("__pal_near_half"))
        .then(pl.lit("ambiguous_frequency_band"))
        .when(pl.col("__pal_min_error") > maximum_difference)
        .then(pl.lit("maximum_difference_exceeded"))
        .otherwise(pl.lit("insufficient_error_margin"))
        .alias("palindromic_frequency_state")
    )
    return states.join(
        winners, on=row_column, how="left", coalesce=True
    ).select(output_columns)


# Former Step 04 unique-REF checks (used pysam), kept for reference.
# Step 15 uses the bundled converter's existing first-match REF check.
# def _matches_fasta(reference, chromosome, start, allele):
#     end = start + len(allele)
#     return end <= reference.get_reference_length(chromosome) and (
#         reference.fetch(chromosome, start, end).upper() == allele
#     )
#
#
# def _fasta_unmatched_assignments(rows, source, row, chromosome, position, ea, oa, reverse):
#     """Select a unique REF from the same build sequence used by GWAS2VCF."""
#     assignments = []
#     with pysam.FastaFile(str(source)) as reference:
#         for row_id, chrom, pos, effect, other, complement in rows.select(
#             row, chromosome, position, ea, oa, reverse,
#         ).iter_rows():
#             start = pos - 1
#             match_effect = _matches_fasta(reference, chrom, start, effect)
#             match_other = _matches_fasta(reference, chrom, start, other)
#             action = (
#                 FASTA_UNMATCHED_ACTIONS[2 * int(complement) + int(match_effect)]
#                 if match_effect != match_other else None
#             )
#             assignments.append((row_id, action, match_effect if action else None))
#     return pl.DataFrame(
#         assignments, schema={
#             row: rows.schema[row],
#             "__strand_fasta_action": pl.String,
#             "__strand_fasta_swap": pl.Boolean,
#         }, orient="row",
#     )
#
#
# def _resolve_ambiguous_fasta_candidates(candidates, source, row, chromosome, position):
#     """Keep exactly one panel-supported orientation with a FASTA-matching REF."""
#     with pysam.FastaFile(str(source)) as reference:
#         matches = pl.Series("matches_fasta", [
#             _matches_fasta(reference, chrom, pos - 1, ref)
#             for chrom, pos, ref in candidates.select(chromosome, position, "__strand_ref").iter_rows()
#         ], dtype=pl.Boolean)
#     supported = candidates.filter(matches)
#     return supported.filter(~pl.col(row).is_duplicated()).with_columns(
#         pl.lit("genome_fasta").alias("__strand_resolution_basis"),
#     )

def harmonise_strand_orientation(
    chromosome: str,
    df: pl.DataFrame,
    sample_column_dict: dict,
    reference_file: str,
    population_col: str,
    reference_colmap: Dict[str, str],
    study_decision: Optional[Any] = None,
    policies=None,
    logger=None,
    ctx=None,
    rejects=None,
    defer_reference_to_converter: bool = False,
) -> Tuple[pl.DataFrame, Dict[str, Any], dict]:
    """Orient one chromosome after effect estimates have reached beta scale."""
    pol = resolve_policies(policies)
    mode = str(pol.get("strand.mode"))
    if not reference_file or not population_col or not reference_colmap:
        raise StrandOrientationError(
            "Strand orientation requires a raw chromosome reference file, its population AF "
            "column, and the configured CHROM/POS/REF/ALT mapping."
        )

    chr_col = sample_column_dict["chr_col"]
    pos_col = sample_column_dict["pos_col"]
    ea_col = sample_column_dict["ea_col"]
    oa_col = sample_column_dict["oa_col"]
    eaf_col = optional_text(sample_column_dict.get("eaf_col"))
    eaf_decision = _study_value(study_decision, "eaf_is_maf")
    if eaf_col is not None and eaf_col in df.columns and eaf_decision is None:
        raise StrandOrientationError(
            "The study-level EAF/MAF decision is missing; strand orientation cannot "
            "safely decide whether swapped frequencies should be inverted."
        )
    eaf_is_maf = eaf_decision is True
    effect_col = optional_text(sample_column_dict.get("beta_or_col"))
    effect_type = _study_value(study_decision, "effect_type")
    if effect_col and effect_col in df.columns and effect_type not in (
        "beta", "odds_ratio"
    ):
        raise StrandOrientationError(
            "The study-level effect decision is missing; strand orientation cannot "
            "verify that the effect column has already been normalized to beta."
        )
    if effect_col and effect_col in df.columns and effect_type == "odds_ratio":
        raise StrandOrientationError(
            "Internal PostGWAS execution-order error: strand orientation received "
            "raw odds ratios on chromosome %s. Call harmonise_effect_estimates() "
            "first so non-positive OR values follow effect.or_non_positive with "
            "effect_non_positive_or provenance and retained effects are converted "
            "to beta=log(OR) before allele orientation."
            % chromosome
        )
    row_col = "__postgwas_strand_row"
    while row_col in df.columns:
        row_col += "_"

    if ctx is not None:
        ctx.input(
            "Chromosome strand reference",
            chromosome=chromosome,
            file=str(reference_file),
            population_frequency_column=population_col,
            delimiter=reference_colmap["delimiter"],
            chromosome_column=reference_colmap["chr"],
            position_column=reference_colmap["pos"],
            reference_allele_column=reference_colmap["a2"],
            alternate_allele_column=reference_colmap["a1"],
        )
        ctx.observed(
            "Applied study strand consensus",
            value=str(_study_value(study_decision, "strand", "unresolved") or "unresolved"),
        )

    dataset_frequency_validation = _study_value(study_decision, "eaf_reference_validation", {})
    dataset_frequency_accepted = dataset_frequency_validation.get("status") in ("passed", "not_required")
    native_frequency_accepted = (
        dataset_frequency_accepted and not eaf_is_maf
        and eaf_col is not None and eaf_col in df.columns
        and _study_value(study_decision, "eaf_selected_source") == "study_supplied"
    )
    source_frequency_approved = any(
        evidence.get("status") == "passed" and bool(evidence.get("contract"))
        for evidence in (_study_value(study_decision, key, {})
                         for key in ("eaf_external_validation", "eaf_replacement_validation"))
    )
    prepared = _study_value(study_decision, "eaf_prepared_references", {}).get(str(chromosome))
    prepared_columns = (PREPARED_MATCHES_COLUMN, PREPARED_INPUT_COLUMN)
    if prepared is not None:
        status = _study_value(study_decision, "eaf_reference_validation", {}).get("status")
        accepted = (
            _study_value(study_decision, "eaf_external_validation", {}).get("status") == "passed"
            and bool(_study_value(study_decision, "eaf_external_validation", {}).get("contract"))
        ) or status == "passed" or (
            status == "not_required"
            and _study_value(study_decision, "eaf_alignment", {}).get("decision")
            in ("effect_allele_frequency", "inconclusive")
        ) or (
            status == "replacement_selected"
            and _study_value(study_decision, "eaf_selected_source") == "replacement_reference"
            and _study_value(study_decision, "eaf_input_interpretation") == "maf"
            and eaf_is_maf
        )
        if not accepted or not all(column in df.columns for column in prepared_columns):
            raise StrandOrientationError("Prepared reference matches are incomplete or lack study AF acceptance.")
        validate_prepared_reference_matches(
            df, sample_column_dict, prepared, reference_file, population_col,
            reference_colmap, pol,
        )
        reference_duplicate_stats = prepared["duplicate_statistics"]
        if ctx is not None:
            ctx.info("Reusing prepared reference matches and whole-study AF decision; no reference reread or rematching.")
    else:
        if any(column in df.columns for column in prepared_columns):
            raise StrandOrientationError("Prepared reference columns have no matching preparation contract.")
        reference, reference_duplicate_stats = _load_reference(
            reference_file, population_col, reference_colmap, pol, chromosome,
            warn=ctx.warn if ctx is not None else None,
            screen_frequency=not (dataset_frequency_accepted or source_frequency_approved),
        )
    if ctx is not None and reference_duplicate_stats["reference_duplicate_groups"]:
        read = (prepared or {}).get("reference_read") or {}
        scope = ("at study positions" if read.get("method") == "sequential" else "in the loaded reference")
        ctx.info(
            "Strand reference duplicate groups %s: %s exact and %s non-identical; "
            "%s groups discarded by the configured shared reference policy."
            % (
                scope,
                reference_duplicate_stats["reference_exact_duplicate_groups"],
                reference_duplicate_stats[
                    "reference_non_identical_duplicate_groups"
                ],
                reference_duplicate_stats[
                    "reference_duplicate_groups_discarded"
                ],
            )
        )
    study = df.drop(list(prepared_columns)) if prepared is not None else df
    study = study.with_row_index(row_col)
    reported_snp_policy = pol.get("strand.native_frequency_swap") == "reported_snp_alleles"
    study = annotate_study_snp_alleles(study, sample_column_dict, pol)
    if not has_canonical_variant_columns(df, sample_column_dict):
        study, _normalization = canonicalize_variant_frame(
            study,
            {"chr": chr_col, "pos": pos_col, "ea": ea_col, "oa": oa_col},
            pol,
            error_type=StrandOrientationError,
            warn=ctx.warn if ctx is not None else None,
            label="study before strand-reference matching",
        )
    if prepared is not None:
        matched = unpack_prepared_reference_matches(df.with_row_index(row_col), row_col)
        candidates = study.join(matched, on=row_col, how="inner")
    else:
        candidates = _reference_orientation_candidates(
            study, reference, sample_column_dict, row_col, mode, pol,
        )
    candidate_counts = candidates.select([
        row_col, "__strand_candidates",
    ]).unique(subset=[row_col], maintain_order=True)
    frequency_alignment: Dict[str, Any] = {
        "status": "not_applicable",
        "decision": "not_evaluated",
        "decision_reason": (
            "no study frequency column"
            if eaf_col is None or eaf_col not in candidates.columns
            else "study frequency was screened as MAF-like"
            if eaf_is_maf
            else "frequency alignment check was not applicable"
        ),
    }
    study_alignment = _study_value(study_decision, "eaf_alignment", {})
    if study_alignment:
        frequency_alignment = dict(study_alignment)
    elif dataset_frequency_accepted:
        frequency_alignment = dict(dataset_frequency_validation)
    if (
        eaf_col is not None
        and eaf_col in candidates.columns
        and not eaf_is_maf
        and not dataset_frequency_accepted
        and not study_alignment
    ):
        frequency_alignment = assess_study_frequency_allele_alignment(
            candidates,
            row_column=row_col,
            frequency_column=eaf_col,
            policies=pol,
        )
        if ctx is not None:
            ctx.decide(
                "Study frequency allele alignment",
                {
                    "column": eaf_col,
                    "uniquely oriented non-palindromic variants": (
                        frequency_alignment["comparable_variants"]
                    ),
                    "minimum required": frequency_alignment["minimum_overlap"],
                    "correlation as declared EAF": frequency_alignment[
                        "declared_eaf_correlation"
                    ],
                    "correlation after one-minus inversion": frequency_alignment[
                        "inverted_eaf_correlation"
                    ],
                    "mean error as declared EAF": frequency_alignment[
                        "declared_eaf_mean_absolute_error"
                    ],
                    "mean error after one-minus inversion": frequency_alignment[
                        "inverted_eaf_mean_absolute_error"
                    ],
                    "decision reason": frequency_alignment["decision_reason"],
                },
                frequency_alignment["decision"],
            )
        if frequency_alignment["decision"] == "non_effect_allele_frequency":
            raise StrandOrientationError(
                "The supplied frequency column '%s' appears to contain the frequency "
                "of the non-effect allele rather than the listed effect allele on "
                "chromosome %s. Across %s uniquely oriented non-palindromic variants, "
                "mean absolute error was %.6g as declared and %.6g after one-minus "
                "inversion; the corresponding correlations were %.6g and %.6g. "
                "PostGWAS did not modify the data. Supply the correct effect-allele-"
                "frequency column or a dataset-supplied external EAF file."
                % (
                    eaf_col,
                    chromosome,
                    frequency_alignment["comparable_variants"],
                    frequency_alignment["declared_eaf_mean_absolute_error"],
                    frequency_alignment["inverted_eaf_mean_absolute_error"],
                    frequency_alignment["declared_eaf_correlation"],
                    frequency_alignment["inverted_eaf_correlation"],
                )
            )
    consensus = str(_study_value(study_decision, "strand", "unresolved") or "unresolved")

    candidate_strand = (
        pl.when(pl.col(STRAND_ACTION_COLUMN).str.starts_with("forward"))
        .then(pl.lit("forward"))
        .otherwise(pl.lit("reverse"))
    )
    candidates = candidates.with_columns(candidate_strand.alias("__strand_basis"))

    reported_two_alleles = (
        ((pl.col(STUDY_SNP_ALLELE_COUNT_COLUMN) == 2)
         | ((pl.col(STUDY_SNP_ALLELE_COUNT_COLUMN) > 2) & ~pl.col("__strand_study_multiallelic")))
        if native_frequency_accepted and reported_snp_policy else pl.lit(False)
    )
    reported_multiple_alleles = pl.col("__strand_study_multiallelic")
    pal_candidates = candidates.filter(pl.col("__strand_palindromic"))
    if (
        mode == "auto"
        and frequency_alignment.get("decision") == "effect_allele_frequency"
        and eaf_col is not None
        and eaf_col in candidates.columns
        and not eaf_is_maf
    ):
        candidate_eaf_col = "__strand_candidate_eaf"
        candidate_eaf = pl.col(eaf_col).cast(pl.Float64, strict=False)
        pal_candidates = pal_candidates.with_columns(
            # At a true study-multiallelic site, 1-EAF is all other
            # alleles, not this competing ALT. Missing evidence prevents a
            # false frequency-only palindrome decision; consensus is separate.
            pl.when(pl.col("__strand_swapped") & reported_multiple_alleles)
            .then(None)
            .when(pl.col("__strand_swapped"))
            .then(1.0 - candidate_eaf)
            .otherwise(candidate_eaf)
            .alias(candidate_eaf_col)
        )
        pal_frequency = resolve_palindromic_frequency_evidence(
            pal_candidates,
            row_column=row_col,
            candidate_column=STRAND_ACTION_COLUMN,
            frequency_column=candidate_eaf_col,
            reference_frequency_column="__strand_af",
            policies=pol,
        )
    else:
        pal_frequency = pal_candidates.select(row_col).unique().with_columns([
            pl.lit("not_available").alias("palindromic_frequency_state"),
            pl.lit(None, dtype=pl.Utf8).alias(
                "palindromic_frequency_candidate"
            ),
            pl.lit(None, dtype=pl.Float64).alias(
                "palindromic_frequency_value"
            ),
            pl.lit(None, dtype=pl.Float64).alias(
                "palindromic_frequency_error"
            ),
        ])

    consensus_known = consensus in ("forward", "reverse")
    ambiguous_action = str(pol.get("strand.ambiguous_action"))
    conflict_action = str(pol.get("strand.palindromic_conflict_action"))
    if conflict_action == "retain" and not defer_reference_to_converter:
        conflict_action = "reject"
    if mode == "reference_aligned":
        declared_counts = pal_candidates.group_by(row_col).len().rename({
            "len": "__strand_declared_candidates"
        })
        selected_pal = (
            pal_candidates.join(
                declared_counts, on=row_col, how="left", coalesce=True,
            )
            .filter(pl.col("__strand_declared_candidates") == 1)
            .with_columns(
                pl.lit("reference_aligned_declaration")
                .alias("__strand_resolution_basis")
            )
        )
        frequency_conflicts = candidates.head(0).select(row_col).with_columns(
            pl.lit(False).alias("__strand_frequency_conflict")
        )
    else:
        consensus_pool = (
            pal_candidates.filter(pl.col("__strand_basis") == pl.lit(consensus))
            if consensus_known
            else pal_candidates.head(0)
        )
        consensus_counts = consensus_pool.group_by(row_col).len().rename({
            "len": "__strand_consensus_candidates"
        })
        consensus_selected = consensus_pool.join(
            consensus_counts, on=row_col, how="left", coalesce=True
        ).filter(pl.col("__strand_consensus_candidates") == 1).join(
            pal_frequency, on=row_col, how="left", coalesce=True
        )
        conflicts = consensus_selected.filter(
            (pl.col("palindromic_frequency_state") == "resolved")
            & (
                pl.col("palindromic_frequency_candidate")
                != pl.col(STRAND_ACTION_COLUMN)
            )
        )
        frequency_conflicts = conflicts.select(row_col).unique().with_columns(
            pl.lit(True).alias("__strand_frequency_conflict")
        )
        if logger is not None and conflicts.height:
            observed = conflicts.select(
                *([SOURCE_INPUT_ROW_COLUMN] if SOURCE_INPUT_ROW_COLUMN in conflicts.columns else []),
                pos_col, ea_col, oa_col, STRAND_ACTION_COLUMN,
                eaf_col,
                pl.col("__strand_candidate_eaf").alias("consensus_candidate_eaf"),
                pl.col("__strand_af").alias("consensus_candidate_panel_af"),
                "palindromic_frequency_candidate", "palindromic_frequency_value",
                "palindromic_frequency_error",
            )
            disposition = "fail" if ambiguous_action == "fail" else conflict_action
            for row in observed.iter_rows(named=True):
                logger.log("", f"Palindromic orientation conflict: policy={disposition}, {row}",
                           level="INFO", screen=False)
        consensus_selected = consensus_selected.join(
            frequency_conflicts, on=row_col, how="left", coalesce=True
        ).filter(
            pl.lit(conflict_action == "retain-consensus")
            | ~pl.col("__strand_frequency_conflict").fill_null(False)
        ).with_columns(
            pl.when(pl.col("__strand_frequency_conflict").fill_null(False))
            .then(pl.lit(PALINDROMIC_CONFLICT_CONSENSUS_BASIS))
            .when(pl.col("palindromic_frequency_state") == "resolved")
            .then(pl.lit("consensus_and_internal_eaf"))
            .otherwise(pl.lit("study_wide_consensus"))
            .alias("__strand_resolution_basis")
        )

        frequency_selected = pal_candidates.join(
            pal_frequency.filter(
                pl.col("palindromic_frequency_state") == "resolved"
            ),
            left_on=[row_col, STRAND_ACTION_COLUMN],
            right_on=[row_col, "palindromic_frequency_candidate"],
            how="inner",
        ).with_columns(
            pl.lit("internal_eaf").alias("__strand_resolution_basis")
        )
        selected_pal = (
            consensus_selected if consensus_known else frequency_selected
        )
    selected_columns = list(candidates.columns) + ["__strand_resolution_basis"]
    eligible = pl.concat([
        candidates.filter(~pl.col("__strand_palindromic")).with_columns(
            pl.lit("allele_match").alias("__strand_resolution_basis")
        ).select(selected_columns),
        selected_pal.select(selected_columns),
    ], how="vertical_relaxed").unique(
        subset=[row_col, STRAND_ACTION_COLUMN, "__strand_ref", "__strand_alt"],
        maintain_order=True,
    )
    multiple_candidates = pl.col(row_col).is_duplicated()
    selected = eligible.filter(~multiple_candidates)
    # Former ambiguous FASTA check. Retained rows use GWAS-to-VCF at Step 15.
    # if ambiguous_action == "retain" and genome_fasta_file is not None:
    #     ambiguous_candidates = eligible.filter(multiple_candidates & ~pl.col("__strand_palindromic"))
    #     if ambiguous_candidates.height:
    #         selected = pl.concat([
    #             selected,
    #             _resolve_ambiguous_fasta_candidates(
    #                 ambiguous_candidates, genome_fasta_file, row_col, chr_col, pos_col,
    #             ),
    #         ])

    unsupported_effect_column = unused_column_name("__postgwas_multiallelic_effect_orientation", study, candidates)
    rescued_swap_column = unused_column_name("__postgwas_reported_biallelic_swap", study, candidates)
    native_multiallelic_swap_column = unused_column_name("__postgwas_native_multiallelic_eaf_swap", study, candidates)
    resolved = selected.select([
        row_col,
        STRAND_ACTION_COLUMN,
        "__strand_swapped",
        pl.col("__strand_ref").alias("__strand_output_oa"),
        pl.col("__strand_alt").alias("__strand_output_ea"),
        pl.col("__strand_af").alias(REFERENCE_AF_COLUMN),
        "__strand_resolution_basis",
        (pl.lit(native_frequency_accepted) & pl.col("__strand_swapped")
         & ~pl.col("__strand_biallelic").fill_null(False) & ~reported_two_alleles
         & ~reported_multiple_alleles).fill_null(False).alias(native_multiallelic_swap_column),
        (pl.col("__strand_swapped") & reported_multiple_alleles)
        .fill_null(False).alias(unsupported_effect_column),
        (pl.lit(native_frequency_accepted) & pl.col("__strand_swapped")
         & ~pl.col("__strand_biallelic").fill_null(False) & reported_two_alleles)
        .fill_null(False).alias(rescued_swap_column),
    ])
    pal_rows = (
        study.filter(palindromic_snp_expression(
            pl.col(ea_col), pl.col(oa_col)
        ))
        .select(row_col)
        .unique()
        .with_columns(pl.lit(True).alias("__strand_is_palindromic"))
    )
    tagged = (
        study.join(candidate_counts, on=row_col, how="left", coalesce=True)
        .join(pal_rows, on=row_col, how="left", coalesce=True)
        .join(frequency_conflicts, on=row_col, how="left", coalesce=True)
        .join(pal_frequency, on=row_col, how="left", coalesce=True)
        .join(resolved, on=row_col, how="left", coalesce=True)
        .with_columns([
            pl.col("__strand_candidates").fill_null(0),
            pl.col("__strand_is_palindromic").fill_null(False),
            pl.col("__strand_frequency_conflict").fill_null(False),
        ])
    )

    unmatched = pl.col("__strand_candidates") == 0
    multiallelic_action = str(pol.get("strand.multiallelic_action"))
    allow_pairwise_swap = multiallelic_action == "assume-pairwise"
    unmatched_action = str(pol.get("strand.unmatched_action"))
    # Only defer reference assignment when a converter will check the result.
    if unmatched_action == "retain" and not defer_reference_to_converter:
        unmatched_action = "reject"
    unmatched_palindromic_orientation_unavailable = (
        unmatched
        & pl.col("__strand_is_palindromic")
        & pl.lit(
            unmatched_action == "retain"
            and mode == "auto"
            and not consensus_known
        )
    ).fill_null(False)
    ambiguous_pal = (
        pl.col("__strand_is_palindromic")
        & pl.col(STRAND_ACTION_COLUMN).is_null()
        & ~unmatched
        & ~pl.col("__strand_frequency_conflict")
    )
    palindromic_orientation_unavailable = (
        (
            ambiguous_pal
            & pl.col("palindromic_frequency_state")
            .is_in(["not_available", "unusable_frequency"])
            .fill_null(True)
        )
        | unmatched_palindromic_orientation_unavailable
    )
    palindromic_frequency_discordant = ambiguous_pal & (
        pl.col("palindromic_frequency_state")
        == "maximum_difference_exceeded"
    ).fill_null(False)
    palindromic_ambiguous = (
        ambiguous_pal
        & ~palindromic_orientation_unavailable
        & ~palindromic_frequency_discordant
    )
    ambiguous_reference = (
        ~pl.col("__strand_is_palindromic")
        & pl.col(STRAND_ACTION_COLUMN).is_null()
        & ~unmatched
    )
    initial = tagged.height
    n_unmatched_detected = tagged.filter(unmatched).height
    if unmatched_action == "fail" and n_unmatched_detected:
        raise StrandOrientationError(
            "Chromosome %s contains reference-unmatched variants and strand.unmatched_action is 'fail'."
            % chromosome
        )
    if unmatched_action == "reject":
        tagged, n_unmatched = reject_rows(
            tagged, unmatched, step_label=STEP_LABEL,
            reason="reference_unmatched", context=ctx, collector=rejects,
            detail=(
                "no REF/ALT orientation matched the supplied chromosome "
                "reference"
            ),
        )
        n_unmatched_retained = 0
    elif unmatched_action == "retain":
        # A study-wide reverse consensus can justify complementing SNP letters.
        # The converter chooses REF at Step 15.
        retained_unmatched = (
            unmatched & ~unmatched_palindromic_orientation_unavailable
            & (pl.lit(allow_pairwise_swap) | (pl.col(STUDY_SNP_ALLELE_COUNT_COLUMN) <= 2))
        ).fill_null(False)
        study_snv = (
            (pl.col(ea_col).str.len_chars() == 1)
            & (pl.col(oa_col).str.len_chars() == 1)
        ).fill_null(False)
        reverse_unmatched = (
            retained_unmatched
            & study_snv
            & pl.lit(consensus == "reverse")
        ).fill_null(False)
        tagged = tagged.with_columns([
            pl.when(retained_unmatched)
            .then(
                pl.when(reverse_unmatched)
                .then(reverse_complement_expression(pl.col(ea_col)))
                .otherwise(pl.col(ea_col))
            )
            .otherwise(pl.col("__strand_output_ea"))
            .alias("__strand_output_ea"),
            pl.when(retained_unmatched)
            .then(
                pl.when(reverse_unmatched)
                .then(reverse_complement_expression(pl.col(oa_col)))
                .otherwise(pl.col(oa_col))
            )
            .otherwise(pl.col("__strand_output_oa"))
            .alias("__strand_output_oa"),
            pl.when(retained_unmatched)
            .then(False)
            .otherwise(pl.col("__strand_swapped"))
            .alias("__strand_swapped"),
            pl.when(retained_unmatched)
            .then(
                pl.when(reverse_unmatched)
                .then(pl.lit(
                    "reference_unmatched_retained_reverse_complement"
                ))
                .otherwise(pl.lit("reference_unmatched_retained"))
            )
            .otherwise(pl.col(STRAND_ACTION_COLUMN))
            .alias(STRAND_ACTION_COLUMN),
            pl.when(retained_unmatched)
            .then(pl.lit("user_requested_reference_unmatched_retention"))
            .otherwise(pl.col("__strand_resolution_basis"))
            .alias("__strand_resolution_basis"),
        ])
        # Former unmatched FASTA check. Retained rows use GWAS-to-VCF at Step 15.
        # reverse_col = "__strand_fasta_reverse"
        # pending_col = "__strand_fasta_pending"
        # tagged = tagged.with_columns(
        #     retained_unmatched.alias(pending_col), reverse_unmatched.alias(reverse_col),
        # )
        # assignments = _fasta_unmatched_assignments(
        #     tagged.filter(pl.col(pending_col)), genome_fasta_file, row_col, chr_col, pos_col,
        #     "__strand_output_ea", "__strand_output_oa", reverse_col,
        # )
        # tagged = tagged.join(assignments, on=row_col, how="left", coalesce=True, **LEFT_JOIN_ORDER)
        # tagged, n_unmatched = reject_rows(
        #     tagged, pl.col(pending_col) & pl.col("__strand_fasta_action").is_null(),
        #     step_label=STEP_LABEL, reason="reference_unmatched", context=ctx, collector=rejects,
        #     detail="no unique REF assignment after genome FASTA matching",
        #     check_name="reference-unmatched FASTA fallback", warn_on_remove=True,
        # )
        # swap_fasta = pl.col("__strand_fasta_swap").fill_null(False)
        # tagged = tagged.with_columns(
        #     pl.when(swap_fasta).then(pl.col("__strand_output_oa"))
        #     .otherwise(pl.col("__strand_output_ea")).alias("__strand_output_ea"),
        #     pl.when(swap_fasta).then(pl.col("__strand_output_ea"))
        #     .otherwise(pl.col("__strand_output_oa")).alias("__strand_output_oa"),
        #     pl.when(pl.col(pending_col)).then(swap_fasta)
        #     .otherwise(pl.col("__strand_swapped")).alias("__strand_swapped"),
        #     pl.coalesce("__strand_fasta_action", STRAND_ACTION_COLUMN).alias(STRAND_ACTION_COLUMN),
        # )
        # n_unmatched_retained = tagged.filter(pl.col(pending_col)).height
        # tagged = tagged.drop(pending_col, reverse_col, "__strand_fasta_action", "__strand_fasta_swap")

        n_unmatched = 0
        n_unmatched_retained = tagged.filter(retained_unmatched).height
        if ctx is not None:
            ctx.qc(
                "reference-unmatched variants",
                "%s variants had no compatible allele row in the configured "
                "population-frequency reference. strand.unmatched_action is "
                "'retain', so these rows are forwarded to GWAS-to-VCF without an aligned panel AF."
                % n_unmatched_retained,
                tagged.height,
                tagged.height,
                changed=n_unmatched_retained,
                warn=n_unmatched_retained > 0,
                step=STEP_LABEL,
            )
    elif unmatched_action == "fail":
        # The non-zero case stopped above. Keeping the zero-count path explicit
        # avoids treating the valid configured policy itself as unsupported.
        n_unmatched = 0
        n_unmatched_retained = 0
    else:
        raise StrandOrientationError(
            "Unsupported strand.unmatched_action value %r." % unmatched_action
        )
    effect_swap = pl.col(unsupported_effect_column).fill_null(False)
    pairwise_swaps = tagged.filter(effect_swap).height if allow_pairwise_swap else 0
    if pairwise_swaps and ctx is not None:
        ctx.info(f"Reoriented {pairwise_swaps:,} uniquely matched multiallelic pairwise effects.")
    retain_ambiguous = ambiguous_action == "retain" and defer_reference_to_converter
    unsupported_effect = pl.lit(not allow_pairwise_swap) & (
        effect_swap | ((pl.col(STUDY_SNP_ALLELE_COUNT_COLUMN) > 2)
                       & ((unmatched & pl.lit(unmatched_action == "retain"))
                          | (ambiguous_reference & pl.lit(retain_ambiguous))))
    )
    tagged, n_unsupported_effect = reject_rows(
        tagged, unsupported_effect, step_label=STEP_LABEL,
        reason="multiallelic_effect_orientation_unsupported", context=ctx, collector=rejects,
        detail="configured multiallelic action excludes effect swaps or unverified orientation",
        warn_on_remove=True, warn_without_collector=True,
    )
    if n_unsupported_effect and "fail" in (ambiguous_action, multiallelic_action):
        raise StrandOrientationError(
            "Chromosome %s contains %s unsupported multiallelic effect orientation(s). "
            "No frequency source establishes a safe BETA/Z transformation for these rows. "
            "Original values were preserved; a strand action is 'fail'."
            % (chromosome, n_unsupported_effect)
        )
    other_eaf_col = optional_text(sample_column_dict.get("sample_eaf_other_allele_col"))
    other_eaf = (
        pl.col(other_eaf_col).cast(pl.Float64, strict=False)
        if other_eaf_col in tagged.columns else pl.lit(None, dtype=pl.Float64)
    )
    has_other_eaf = valid_frequency_mask(other_eaf).fill_null(False)
    uncertain_frequency_swap = (
        pl.col(native_multiallelic_swap_column).fill_null(False)
        | (effect_swap & pl.lit(native_frequency_accepted))
    ) & ~has_other_eaf
    n_native_multiallelic_swaps = 0
    if native_frequency_accepted and (ambiguous_action != "retain" or not reported_snp_policy):
        tagged, n_native_multiallelic_swaps = reject_rows(
            tagged, uncertain_frequency_swap, step_label=STEP_LABEL,
            reason="native_multiallelic_eaf_swap_unsupported",
            context=ctx, collector=rejects,
            detail="the output allele has no directly supplied or safely invertible EAF",
            warn_on_remove=True, warn_without_collector=True,
        )
        if n_native_multiallelic_swaps and ambiguous_action == "fail":
            raise StrandOrientationError(
                f"Chromosome {chromosome} contains {n_native_multiallelic_swaps:,} "
                "native multiallelic swaps with no supported frequency for the output allele."
            )
    if ambiguous_action == "fail" and tagged.filter(
        ambiguous_pal
        | ambiguous_reference
        | unmatched_palindromic_orientation_unavailable
        | pl.col("__strand_frequency_conflict")
    ).height:
        raise StrandOrientationError(
            "Chromosome %s contains ambiguously oriented variants and strand.ambiguous_action is 'fail'."
            % chromosome
        )
    tagged, n_frequency_conflicts = reject_rows(
        tagged,
        pl.col("__strand_frequency_conflict") & pl.lit(conflict_action == "reject"),
        step_label=STEP_LABEL,
        reason="palindromic_frequency_conflict",
        context=ctx,
        collector=rejects,
        detail=(
            "study-wide strand consensus and decisive internal effect-allele "
            "frequency evidence select different palindromic orientations"
        ),
    )
    tagged, n_orientation_unavailable = reject_rows(
        tagged,
        palindromic_orientation_unavailable,
        step_label=STEP_LABEL,
        reason="palindromic_orientation_unavailable",
        context=ctx,
        collector=rejects,
        detail=(
            "automatic mode had neither a strong study-wide strand consensus "
            "nor usable internal study EAF evidence for this palindrome"
        ),
    )
    tagged, n_frequency_discordant = reject_rows(
        tagged,
        palindromic_frequency_discordant,
        step_label=STEP_LABEL,
        reason="palindromic_frequency_discordant",
        context=ctx,
        collector=rejects,
        detail=(
            "both candidate orientations exceeded the configured maximum "
            "difference from the ancestry-matched reference AF"
        ),
    )
    tagged, n_palindromic = reject_rows(
        tagged,
        palindromic_ambiguous,
        step_label=STEP_LABEL,
        reason="palindromic_ambiguous",
        context=ctx, collector=rejects,
        detail=(
            "internal study EAF was near 0.5 or did not uniquely distinguish "
            "the competing reference orientations under the configured rules"
        ),
    )
    if retain_ambiguous:
        tagged = tagged.with_columns([
            pl.when(ambiguous_reference).then(pl.col(ea_col))
            .otherwise(pl.col("__strand_output_ea")).alias("__strand_output_ea"),
            pl.when(ambiguous_reference).then(pl.col(oa_col))
            .otherwise(pl.col("__strand_output_oa")).alias("__strand_output_oa"),
            pl.when(ambiguous_reference).then(pl.lit(REFERENCE_AMBIGUOUS_RETAINED_ACTION))
            .otherwise(pl.col(STRAND_ACTION_COLUMN)).alias(STRAND_ACTION_COLUMN),
        ])
        n_ambiguous = 0
    else:
        tagged, n_ambiguous = reject_rows(
            tagged, ambiguous_reference, step_label=STEP_LABEL, reason="reference_ambiguous",
            context=ctx, collector=rejects, detail="more than one reference orientation remained valid",
        )

    if conflict_action == "retain":
        # Preserve the as-listed effect and EAF for the converter. The panel
        # cannot supply an aligned frequency while the effect strand is unresolved.
        forwarded = pl.col("__strand_frequency_conflict")
        tagged = tagged.with_columns(
            pl.when(forwarded).then(pl.col(ea_col))
            .otherwise(pl.col("__strand_output_ea")).alias("__strand_output_ea"),
            pl.when(forwarded).then(pl.col(oa_col))
            .otherwise(pl.col("__strand_output_oa")).alias("__strand_output_oa"),
            pl.when(forwarded).then(pl.lit(PALINDROMIC_CONFLICT_FORWARDED_ACTION))
            .otherwise(pl.col(STRAND_ACTION_COLUMN)).alias(STRAND_ACTION_COLUMN),
            pl.when(forwarded).then(pl.lit(PALINDROMIC_CONFLICT_FORWARDED_ACTION))
            .otherwise(pl.col("__strand_resolution_basis")).alias("__strand_resolution_basis"),
        )

    n_reported_biallelic_swaps = int(tagged.select(pl.col(rescued_swap_column).sum()).item() or 0)
    swap = pl.col("__strand_swapped").fill_null(False)
    direct_frequency_swap = swap & has_other_eaf & pl.lit(native_frequency_accepted)
    missing_frequency_swap = swap & uncertain_frequency_swap
    unresolved_multiallelic_eaf = (
        pl.lit(native_frequency_accepted)
        & (pl.col(STUDY_SNP_ALLELE_COUNT_COLUMN) > 2)
        & pl.col(STRAND_ACTION_COLUMN).is_in((*REFERENCE_UNMATCHED_RETAINED_ACTIONS, REFERENCE_AMBIGUOUS_RETAINED_ACTION))
    ).fill_null(False)
    frequency_swaps = tagged.select(
        direct_frequency_swap.sum().alias("direct"),
        missing_frequency_swap.sum().alias("missing"),
        unresolved_multiallelic_eaf.sum().alias("unresolved"),
    ).row(0, named=True)
    updates = [
        pl.col("__strand_output_ea").alias(ea_col),
        pl.col("__strand_output_oa").alias(oa_col),
    ]
    if effect_col and effect_col in tagged.columns:
        effect = pl.col(effect_col).cast(pl.Float64, strict=False)
        transformed = pl.when(swap).then(-effect).otherwise(effect)
        updates.append(transformed.alias(effect_col))
    z_col = optional_text(sample_column_dict.get("imp_z_col"))
    if z_col and z_col in tagged.columns:
        z = pl.col(z_col).cast(pl.Float64, strict=False)
        updates.append(pl.when(swap).then(-z).otherwise(z).alias(z_col))
    if eaf_col and eaf_col in tagged.columns and not eaf_is_maf:
        eaf = pl.col(eaf_col).cast(pl.Float64, strict=False)
        updates.append(
            pl.when(direct_frequency_swap).then(other_eaf)
            .when(missing_frequency_swap | unresolved_multiallelic_eaf).then(None)
            .when(swap).then(1.0 - eaf).otherwise(eaf).alias(eaf_col)
        )

    output = tagged.with_columns(updates).sort(row_col)
    if other_eaf_col in output.columns:
        output = output.drop(other_eaf_col)
    n_ambiguous_forwarded = output.filter(
        pl.col(STRAND_ACTION_COLUMN) == REFERENCE_AMBIGUOUS_RETAINED_ACTION,
    ).height
    resolution_counts = {
        str(row["__strand_resolution_basis"]): int(row["len"])
        for row in output.filter(pl.col("__strand_is_palindromic"))
        .group_by("__strand_resolution_basis")
        .len()
        .to_dicts()
    }
    frequency_state_counts = {
        str(row["palindromic_frequency_state"]): int(row["len"])
        for row in pal_frequency.group_by("palindromic_frequency_state")
        .len()
        .to_dicts()
    }
    internal = [
        row_col, "__strand_candidates", "__strand_is_palindromic",
        "__strand_swapped", "__strand_output_oa", "__strand_output_ea",
        "__strand_frequency_conflict", "__strand_resolution_basis",
        "palindromic_frequency_state", "palindromic_frequency_candidate",
        "palindromic_frequency_value", "palindromic_frequency_error",
        native_multiallelic_swap_column, rescued_swap_column, unsupported_effect_column,
        *STUDY_SNP_METADATA_COLUMNS,
    ]
    output = output.drop([column for column in internal if column in output.columns])
    action_counts = {
        str(row[STRAND_ACTION_COLUMN]): int(row["len"])
        for row in output.group_by(STRAND_ACTION_COLUMN).len().to_dicts()
    }
    qc = {
        "status": "success",
        "initial_variants": initial,
        "final_variants": output.height,
        "reference_file": reference_file,
        "reference_population_column": population_col,
        "reference_matches_reused": prepared is not None,
        "strand_mode": mode,
        "study_strand_consensus": consensus,
        "study_frequency_allele_alignment": frequency_alignment,
        "palindromic_orientation_basis": (
            "reference_aligned_declaration"
            if mode == "reference_aligned"
            else "study_wide_non_palindromic_consensus_or_internal_eaf"
        ),
        "palindromic_resolution_counts": resolution_counts,
        "palindromic_frequency_state_counts": frequency_state_counts,
        "actions": action_counts,
        "reference_unmatched_action": unmatched_action,
        "reference_unmatched_detected": n_unmatched_detected,
        "reference_unmatched": n_unmatched,
        "reference_unmatched_retained": n_unmatched_retained,
        "palindromic_frequency_conflict": n_frequency_conflicts,
        "palindromic_conflicts_detected": frequency_conflicts.height,
        "palindromic_conflicts_forwarded": action_counts.get(PALINDROMIC_CONFLICT_FORWARDED_ACTION, 0),
        "palindromic_conflicts_retained_consensus": resolution_counts.get(PALINDROMIC_CONFLICT_CONSENSUS_BASIS, 0),
        "palindromic_orientation_unavailable": n_orientation_unavailable,
        "palindromic_frequency_discordant": n_frequency_discordant,
        "palindromic_ambiguous": n_palindromic,
        "reference_ambiguous": n_ambiguous,
        "reference_ambiguous_forwarded": n_ambiguous_forwarded,
        "multiallelic_effect_orientation_unsupported": n_unsupported_effect,
        "multiallelic_pairwise_effect_swaps": pairwise_swaps,
        "native_multiallelic_eaf_swap_unsupported": n_native_multiallelic_swaps,
        "swapped_eaf_from_supplied_allele": frequency_swaps["direct"] or 0,
        "swapped_eaf_retained_missing": frequency_swaps["missing"] or 0,
        "unresolved_multiallelic_eaf_retained_missing": frequency_swaps["unresolved"] or 0,
        "native_reported_biallelic_snp_swaps": n_reported_biallelic_swaps,
        "native_frequency_swap_policy": pol.get("strand.native_frequency_swap"),
        "reported_study_allele_scope": sample_column_dict.get("_study_snp_allele_scope", "supplied library frame before orientation"),
        "reported_biallelic_assumption": "two reported SNP alleles define the study contrast; unreported alleles cannot be ruled out",
    }
    qc.update(reference_duplicate_stats)
    if ctx is not None:
        ctx.info(
            "Reference orientation retained %s of %s variants; actions: %s."
            % ("{:,}".format(output.height), "{:,}".format(initial), action_counts)
        )
        if frequency_conflicts.height and conflict_action != "reject":
            ctx.warn(
                "Palindromic strand conflicts: %d detected, %d forwarded as listed, "
                "%d retained using study-wide consensus."
                % (frequency_conflicts.height, qc["palindromic_conflicts_forwarded"],
                   qc["palindromic_conflicts_retained_consensus"])
            )
        if n_ambiguous_forwarded:
            ctx.info("Forwarded %d ambiguous reference orientations to GWAS-to-VCF." % n_ambiguous_forwarded)
        if n_reported_biallelic_swaps:
            ctx.info("Native EAF inverted for %s reported two-allele SNP contrasts at multiallelic panel sites; "
                     "no population AF substituted. Two reported alleles do not prove biological biallelicity."
                     % n_reported_biallelic_swaps)
        ctx.extra["strand_orientation"] = dict(qc)
    mark_canonical_variant_columns(sample_column_dict)
    return output, qc, sample_column_dict
