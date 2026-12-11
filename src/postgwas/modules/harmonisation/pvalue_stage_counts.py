"""Count P-value evidence at the input, adapter and merged VCF boundaries."""

from collections import Counter
from decimal import Decimal
from math import log10
from pathlib import Path
from tempfile import TemporaryDirectory

import polars as pl

from postgwas.core.dataframes import collect_streaming
from postgwas.core.io.significance_evidence import DETAIL_BANDS, write_significance_evidence
from postgwas.core.ui.screen import screen_field, screen_line, screen_table
from postgwas.core.vcf import extract_vcf_table

from .p_values import _decimal_value
from .shared.variant_columns import canonical_allele_expression


BANDS = ("genome_wide", "suggestive", "nominal")
STAGES = (
    ("input", "Original summary statistics"),
    ("adapter_input", "Sent to GWAS-to-VCF"),
    ("adapter_vcf", "GWAS-to-VCF output, merged"),
)


def significance_thresholds(policies):
    return {name: policies.get(f"pvalue.significance_{name}") for name in BANDS}


def significance_headers(thresholds):
    return (
        f"P ≤ {thresholds['genome_wide']:g}",
        f"P < {thresholds['suggestive']:g}",
        f"P < {thresholds['nominal']:g}",
    )


def variant_type_expression(first, second):
    """Classify sequence allele pairs at their current processing stage."""
    a, b = (canonical_allele_expression(pl.col(column)) for column in (first, second))
    sequence = a.str.contains(r"^[ACGT]+$") & b.str.contains(r"^[ACGT]+$")
    return (
        pl.when(~sequence.fill_null(False)).then(pl.lit("nonstandard"))
        .when((a.str.len_chars() == 1) & (b.str.len_chars() == 1) & (a != b)).then(pl.lit("snp"))
        .when(a.str.len_chars() != b.str.len_chars()).then(pl.lit("indel"))
        .otherwise(pl.lit("other"))
    )


VARIANT_TYPES = (
    ("snp", "SNPs"), ("indel", "Sequence-resolved indels"),
    ("other", "Other sequence variants"), ("nonstandard", "Non-standard allele notation"),
)


def count_pvalues(
    frame, column, thresholds, *, scales=("raw",), vcf=False, allele_columns=None, detail_paths=None,
):
    """Use numeric projections for aggregation and inspect ambiguous raw tokens exactly.

    A rounded binary64 value can change a strict comparison only at a boundary,
    or conceal the sign/positivity of an underflow. Parse only those distinct
    raw tokens with Decimal. The original column retains its type and values.
    """
    token = pl.col(column).cast(pl.String).str.strip_chars()
    variant_type = variant_type_expression(*allele_columns) if allele_columns else pl.lit("all")
    values = frame.lazy().select(token.alias("token"), variant_type.alias("variant_type")).with_columns(
        pl.col("token").cast(pl.Float64, strict=False).alias("number"),
    )
    number = pl.col("number")
    cutoffs = tuple(thresholds[key] for key in BANDS)
    finite = number.is_finite()
    raw_edges = finite & number.is_in((0.0, 1.0, *cutoffs))
    raw_usable = finite & (number > 0) & (number <= 1) & ~raw_edges
    log_usable = finite & (number > 0)
    log_limits = tuple(-log10(cutoff) for cutoff in cutoffs)

    def total(mask, name):
        return mask.fill_null(False).sum().alias(name)

    metrics = [pl.len().alias("records")]
    if "raw" in scales:
        metrics.append(total(raw_usable, "raw_usable"))
        for name, cutoff in zip(BANDS, cutoffs):
            metrics.append(total(raw_usable & (number < cutoff), "raw_" + name))
    if "neglog10" in scales:
        metrics.append(total(log_usable, "log_usable"))
        for index, (name, limit) in enumerate(zip(BANDS, log_limits)):
            passes = number >= limit if index == 0 else number > limit
            metrics.append(total(log_usable & passes, "log_" + name))
            if vcf:
                # bcftools query renders numeric FORMAT values with six
                # significant digits. Count values at that printed boundary.
                printed = float(f"{limit:.6g}")
                metrics.append(total(log_usable & (number == printed), "ties_" + name))

    aggregates = collect_streaming(values.group_by("variant_type").agg(metrics))
    edges = collect_streaming(values.filter(
        raw_edges if "raw" in scales else finite & (number == 0)
    ).group_by("variant_type", "token").len())
    all_counts = Counter()
    all_edges = []
    edges_by_type = {}
    for variant, spelling, rows in edges.iter_rows():
        observation = (spelling, _decimal_value(spelling), rows)
        all_edges.append(observation)
        edges_by_type.setdefault(variant, []).append(observation)
    by_type = {}
    for row in aggregates.iter_rows(named=True):
        variant = row.pop("variant_type")
        all_counts.update(row)
        if allele_columns:
            by_type[variant] = _count_from_aggregates(
                row, edges_by_type.get(variant, ()), column, cutoffs, scales, vcf,
            )
    result = _count_from_aggregates(all_counts, all_edges, column, cutoffs, scales, vcf)
    if allele_columns:
        for scale, counts in result.items():
            counts["by_variant_type"] = {
                variant: {key: evidence[scale][key] for key in COUNT_FIELDS}
                for variant, evidence in by_type.items()
            }
    if detail_paths and allele_columns:
        value = token.cast(pl.Float64, strict=False)
        for scale, path in detail_paths.items():
            masks = {}
            for index, band in enumerate(DETAIL_BANDS):
                cutoff = cutoffs[index]
                if scale == "raw":
                    exact_cutoff = Decimal(str(cutoff))
                    exact_matches = [
                        spelling for spelling, exact, _ in all_edges if exact is not None
                        and 0 < exact and (exact < exact_cutoff or index == 0 and exact == exact_cutoff)
                    ]
                    # Boundary tokens are classified with Decimal, including
                    # underflow to zero and rounding onto a reporting cutoff.
                    nonedges = ~value.is_in((0.0, 1.0, *cutoffs))
                    masks[band] = (value.is_finite() & (value > 0) & (value < cutoff) & nonedges) | token.is_in(exact_matches)
                else:
                    limit = log_limits[index]
                    masks[band] = value.is_finite() & ((value >= limit) if index == 0 else (value > limit))
            result[scale]["detail_files"] = [write_significance_evidence(frame, path, variant_type, masks)]
    return result


def _count_from_aggregates(aggregate, boundary, column, cutoffs, scales, vcf):
    records = aggregate["records"]
    result = {}
    if "raw" in scales:
        positive = aggregate["raw_usable"]
        counts = {name: aggregate["raw_" + name] for name in BANDS}
        zeros = {}
        exact_cutoffs = tuple(Decimal(str(value)) for value in cutoffs)
        for spelling, exact, rows in boundary:
            if exact is None or not 0 <= exact <= 1:
                continue
            if exact.is_zero():
                zeros[spelling] = zeros.get(spelling, 0) + rows
                continue
            positive += rows
            for index, (name, cutoff) in enumerate(zip(BANDS, exact_cutoffs)):
                if exact < cutoff or (index == 0 and exact == cutoff):
                    counts[name] += rows
        zero_count = sum(zeros.values())
        result["raw"] = {
            "records": records, **counts, "zero_p": zero_count,
            "missing_or_invalid": records - positive - zero_count,
            "field": column, "scale": "raw", "zero_spellings": dict(sorted(zeros.items())),
        }
    if "neglog10" in scales:
        valid_at_zero = sum(rows for token, exact, rows in boundary
                            if exact is not None and exact >= 0 and float(token) == 0)
        result["neglog10"] = {
            "records": records, **{name: aggregate["log_" + name] for name in BANDS},
            "zero_p": 0, "missing_or_invalid": records - aggregate["log_usable"] - valid_at_zero,
            "field": column, "scale": "neglog10",
        }
        if vcf:
            result["neglog10"]["printed_cutoff_counts"] = {
                name: aggregate["ties_" + name] for name in BANDS
            }
    return result


def merge_adapter_counts(chromosome_summaries, completed):
    """Use one successful attempt per chromosome and require full merge coverage."""
    parts = [
        (chromosome_summaries.get(chromosome, {}).get("stage_qc") or {}).get("adapter_pvalue_counts")
        for chromosome in completed
    ]
    if not parts or any(part is None for part in parts):
        return None
    by_type = [part.get("by_variant_type") for part in parts]
    variants = {}
    if all(group is not None for group in by_type):
        for variant, _ in VARIANT_TYPES:
            variants[variant] = {
                key: sum(group.get(variant, {}).get(key, 0) for group in by_type)
                for key in COUNT_FIELDS
            }
    return {
        **({"by_variant_type": variants} if variants else {}),
        **{key: sum(part[key] for part in parts) for key in COUNT_FIELDS},
        "detail_files": [path for part in parts for path in part.get("detail_files", ())],
        "field": ", ".join(sorted({part["field"] for part in parts})),
        "scale": "raw",
    }


COUNT_FIELDS = ("records", *BANDS, "zero_p", "missing_or_invalid")


def count_merged_vcf(path, dataset_id, config, bcftools, thresholds, expected_records, logger, detail_path=None):
    """Query alleles and the configured log P-value from a validated VCF."""
    path = Path(path)
    fields = config["concordance_fields"]
    field = fields["LP"]
    workspace = Path(detail_path).parent if detail_path else path.parent
    workspace.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=workspace, prefix="pvalue-counts-") as temporary:
        table = Path(temporary) / ("pvalues" + config["temporary_table_suffix"])
        column = "log_p"
        extract_vcf_table(
            path, table, dataset_id,
            ({column: field, **{name: value for name, value in fields.items() if name != "LP"}}
             if detail_path else {column: field, "REF": fields["REF"], "ALT": fields["ALT"]}), bcftools,
            delimiter=config["table_delimiter"], io_buffer_bytes=config["io_buffer_bytes"],
            logger=logger, purpose="Reading merged VCF P-values for significance counts",
        )
        frame = pl.scan_csv(
            table, separator=config["table_delimiter"],
            schema_overrides={name: pl.String for name in (column, "REF", "ALT")},
            null_values=config["table_null_values"],
        )
        counts = count_pvalues(
            frame, column, thresholds, scales=("neglog10",), vcf=True,
            allele_columns=("REF", "ALT"),
            detail_paths={"neglog10": detail_path} if detail_path else None,
        )["neglog10"]
        counts["field"] = field
    if counts["records"] != expected_records:
        raise ValueError(f"P-value count does not reconcile with the merged VCF index for {path}.")
    return counts


def assemble_stage_counts(dataset, merges, builds, thresholds):
    """Combine saved evidence without scanning the scientific inputs again."""
    filtered_out = set(dataset.get("completed_without_variants") or [])
    counts = {
        "input": (dataset.get("study_decisions") or {}).get("input_pvalue_counts"),
        "adapter_input": merge_adapter_counts(
            dataset.get("chromosome_summaries") or {},
            [chromosome for chromosome in dataset.get("completed") or [] if chromosome not in filtered_out],
        ),
        **(merges.get("pvalue_stage_counts") or {}),
    }
    return {"thresholds": thresholds, "builds": sorted(builds),
            "stages": {key: value for key, value in counts.items() if value is not None}}


def stage_labels(audit):
    return (*STAGES, *((build, f"Final {build} VCF") for build in audit.get("builds", ())))


def render_stage_counts(dataset_id, audit):
    thresholds = audit["thresholds"]
    headers = ("Stage", "Records", *significance_headers(thresholds), "Zero P", "Missing/invalid")
    rows = []
    for key, label in stage_labels(audit):
        observed = audit["stages"].get(key) or {}
        rows.append((label, *(
            f"{observed[field]:,}" if field in observed else "—" for field in COUNT_FIELDS
        )))
    lines = [
        screen_line("analysis", f"P-value counts by stage · {dataset_id}", indent=4),
        screen_table(headers, rows, indent=6),
        screen_field("info", "How to read", "Threshold counts overlap and use positive P-values. "
                     "The original input is counted before filtering. A dash means unavailable.", indent=6),
    ]
    if any(any(stage.get("printed_cutoff_counts", {}).values()) for stage in audit["stages"].values()):
        lines.append(screen_field(
            "info", "VCF cutoff precision", "VCF counts use stored −log10(P) as displayed by bcftools. "
            "Rounding near a cutoff can change counts. Boundary counts are in the dataset log and HTML report.", indent=6,
        ))
    return "\n".join(lines)


def render_variant_pvalue_tables(audit):
    """Show type-specific counts where the stages recorded variant classifications."""
    stages = audit["stages"]
    labels = [(key, label) for key, label in STAGES if key != "adapter_vcf"]
    labels.extend((build, f"{build} VCF file") for build in audit.get("builds", ()))
    headers = ("Stage", "Records", *significance_headers(audit["thresholds"]), "Zero P", "Missing/invalid")
    lines = []
    for variant, title in VARIANT_TYPES:
        rows = []
        for key, label in labels:
            if key not in stages:
                continue
            classified = stages[key].get("by_variant_type")
            counts = None if classified is None else classified.get(variant, {})
            rows.append((label, *(
                "—" if counts is None else f"{counts.get(field, 0):,}" for field in COUNT_FIELDS
            )))
        if rows and (variant in {"snp", "indel"} or any(row[1] not in {"0", "—"} for row in rows)):
            lines.extend((screen_line("analysis", title, indent=6),
                          screen_table(headers, rows, indent=6, right_align=range(1, len(headers)))))
    if lines:
        lines.append(screen_field("info", "P-value counts", "Thresholds overlap. A dash means the stage did not record counts by variant type. VCF counts use stored −log10(P).", indent=6))
    return lines
