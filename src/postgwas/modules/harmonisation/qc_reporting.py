"""Hierarchical screen report for harmonisation and VCF QC assessment."""

from __future__ import annotations

import json
import math
from pathlib import Path
from collections import Counter
from typing import Any, Mapping

from postgwas.core.ui.screen import (
    screen_field,
    screen_line,
    screen_summary_card,
    screen_table,
    terminal_presentation,
    terminal_settings,
)
from postgwas.modules.qc_summary.reporting import (
    format_metric_count,
    format_metric_percent,
    metric_available,
    palindromic_report_fields,
    qc_passed_metric_fields,
    qc_report_file_fields,
    qc_summary_lines,
)
from .pvalue_stage_counts import VARIANT_TYPES, render_variant_pvalue_tables
from .strand import (
    PALINDROMIC_CONFLICT_CONSENSUS_BASIS,
    PALINDROMIC_CONFLICT_FORWARDED_ACTION,
    REFERENCE_AMBIGUOUS_RETAINED_ACTION,
    REFERENCE_UNMATCHED_RETAINED_ACTIONS,
    RESOLVED_STRAND_ACTIONS,
)
from .study_reporting import eaf_alignment_fields


def load_qc_assessment_report(
    manifest_path: Path | None,
    manifest: Mapping[str, Any],
    *,
    required: bool,
) -> dict[str, Any]:
    """Load the persisted QC metrics without rereading the merged VCF."""
    summary = manifest.get("qc_assessment") or {}
    report_value = (summary.get("reports") or {}).get("json")
    if not report_value:
        if required:
            raise ValueError(
                "Completed dataset manifest does not identify its required QC "
                "assessment JSON: %s" % manifest_path
            )
        return {}
    report_path = Path(report_value).expanduser()
    if not report_path.is_absolute():
        if manifest_path is None:
            if required:
                raise ValueError(f"Cannot resolve relative QC assessment path: {report_path}")
            return {}
        report_path = manifest_path.parent / report_path
    report_path = report_path.resolve()
    if not report_path.is_file():
        if required:
            raise ValueError(
                "Completed dataset is missing its required QC assessment JSON: %s"
                % report_path
            )
        return {}
    try:
        document = json.loads(report_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(
            "Cannot read the QC assessment JSON %s: %s" % (report_path, exc)
        ) from exc
    if not isinstance(document, dict):
        raise ValueError(
            "QC assessment JSON must contain an object: %s" % report_path
        )
    return document

def effect_scale_description(effect_type: Any) -> str:
    """Describe the final harmonised effect scale without reinterpreting data."""
    normalized = str(effect_type or "").strip().lower()
    if normalized == "odds_ratio":
        return "odds ratio harmonised to log-odds BETA"
    if normalized == "beta":
        return "BETA-scale effect"
    return "effect type unresolved"


_ORIENTED_STRAND_ACTIONS = RESOLVED_STRAND_ACTIONS
STRAND_ORIENTATION_SUMMARY_KEY = "strand_orientation_summary"
REFERENCE_ALLELE_MATCH_LABEL = "Variants matched to reference"
REFERENCE_ALLELE_MATCH_DEFINITION = (
    "Study alleles aligned to REF and ALT at the same position, directly or after a strand "
    "complement, an allele swap, or both. Variants retained without a reference match are excluded."
)


def _nonnegative_integer(value: Any) -> int | None:
    """Return one internal count without accepting booleans or negative values."""
    if value is None or isinstance(value, bool):
        return None
    try:
        numeric = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    if not math.isfinite(numeric) or numeric < 0 or not numeric.is_integer():
        return None
    return int(numeric)


def summarise_strand_orientation(
    dataset_summary: dict[str, Any],
) -> dict[str, Any]:
    """Combine completed-chromosome strand counters without rescanning variants."""
    completed = [str(value) for value in dataset_summary.get("completed") or []]
    chromosome_state = dataset_summary.get("chromosomes") or {}
    expected = len(chromosome_state) or (
        len(completed) + len(dataset_summary.get("failed") or [])
    )
    summaries = dataset_summary.get("chromosome_summaries") or {}
    actions = {name: 0 for name in _ORIENTED_STRAND_ACTIONS}
    removed = {
        "reference_unmatched": 0,
        "palindromic_frequency_conflict": 0,
        "palindromic_orientation_unavailable": 0,
        "palindromic_frequency_discordant": 0,
        "palindromic_ambiguous": 0,
        "reference_ambiguous": 0,
        "multiallelic_effect_orientation_unsupported": 0,
        "native_multiallelic_eaf_swap_unsupported": 0,
    }
    evaluated = 0
    retained = 0
    retained_unmatched = 0
    retained_ambiguous = 0
    conflict_totals = Counter()
    detected_unmatched = 0
    summarized = 0
    palindrome_counts = Counter()
    palindrome_observations = 0
    counts_complete = True
    statuses: set[str] = set()
    populations: set[str] = set()
    consensuses: set[str] = set()
    reference_files: set[str] = set()
    population_observations = 0
    consensus_observations = 0
    reference_file_observations = 0

    for chromosome in completed:
        summary = summaries.get(chromosome) or {}
        orientation = (
            ((summary.get("stage_qc") or {}).get("eaf_qc") or {}).get(
                "strand_orientation"
            )
            or {}
        )
        if not orientation:
            continue
        summarized += 1
        orientation_status = str(
            orientation.get("status") or "unknown"
        ).strip().lower()
        statuses.add(orientation_status)
        population = orientation.get("reference_population_column")
        consensus = orientation.get("study_strand_consensus")
        reference_file = orientation.get("reference_file")
        if population:
            populations.add(str(population))
            population_observations += 1
        if consensus:
            consensuses.add(str(consensus))
            consensus_observations += 1
        if reference_file:
            reference_files.add(str(reference_file))
            reference_file_observations += 1
        basis_counts = orientation.get("palindromic_resolution_counts")
        if isinstance(basis_counts, dict):
            observed = {key: _nonnegative_integer(value) for key, value in basis_counts.items()}
            if all(value is not None for value in observed.values()):
                palindrome_observations += 1
                palindrome_counts.update(observed)

        for name in actions:
            value = _nonnegative_integer(
                (orientation.get("actions") or {}).get(name, 0)
            )
            if value is None:
                counts_complete = False
            else:
                actions[name] += value
        for name in removed:
            missing_default = (
                0
                if name in (
                    "palindromic_frequency_conflict",
                    "palindromic_orientation_unavailable",
                    "palindromic_frequency_discordant",
                    "multiallelic_effect_orientation_unsupported",
                    "native_multiallelic_eaf_swap_unsupported",
                )
                else None
            )
            value = _nonnegative_integer(
                orientation.get(name, missing_default)
            )
            if value is None:
                counts_complete = False
            else:
                removed[name] += value
        action_retained_values = [
            _nonnegative_integer(
                (orientation.get("actions") or {}).get(name, 0)
            )
            for name in REFERENCE_UNMATCHED_RETAINED_ACTIONS
        ]
        if any(value is None for value in action_retained_values):
            counts_complete = False
            action_retained = 0
        else:
            action_retained = sum(
                int(value) for value in action_retained_values
            )
        explicit_retained = _nonnegative_integer(
            orientation.get("reference_unmatched_retained", action_retained)
        )
        unmatched_removed = _nonnegative_integer(
            orientation.get("reference_unmatched")
        )
        explicit_detected = _nonnegative_integer(
            orientation.get(
                "reference_unmatched_detected",
                None
                if unmatched_removed is None or explicit_retained is None
                else unmatched_removed + explicit_retained,
            )
        )
        if (
            explicit_retained is None
            or explicit_detected is None
            or explicit_retained != action_retained
            or unmatched_removed is None
            or explicit_detected < explicit_retained
            or unmatched_removed > explicit_detected - explicit_retained
        ):
            counts_complete = False
        else:
            retained_unmatched += explicit_retained
            detected_unmatched += explicit_detected
        ambiguous_forwarded = _nonnegative_integer(
            (orientation.get("actions") or {}).get(REFERENCE_AMBIGUOUS_RETAINED_ACTION, 0)
        )
        if ambiguous_forwarded is None:
            counts_complete = False
        else:
            retained_ambiguous += ambiguous_forwarded
        for field, fallback in (
            ("palindromic_conflicts_detected", orientation.get("palindromic_frequency_conflict", 0)),
            ("palindromic_conflicts_forwarded",
             (orientation.get("actions") or {}).get(PALINDROMIC_CONFLICT_FORWARDED_ACTION, 0)),
            ("palindromic_conflicts_retained_consensus", 0),
        ):
            value = _nonnegative_integer(orientation.get(field, fallback))
            if value is None:
                counts_complete = False
            else:
                conflict_totals[field] += value
        initial = _nonnegative_integer(orientation.get("initial_variants"))
        final = _nonnegative_integer(orientation.get("final_variants"))
        if initial is None or final is None:
            counts_complete = False
        else:
            evaluated += initial
            retained += final

    oriented_matched = sum(actions[name] for name in _ORIENTED_STRAND_ACTIONS)
    removed_total = sum(removed.values())
    coverage_complete = summarized == len(completed) == expected
    metadata_mixed = len(populations) > 1 or len(consensuses) > 1
    metadata_complete = (
        population_observations == summarized
        and consensus_observations == summarized
        and reference_file_observations == summarized
    )
    accounting_balanced = (
        counts_complete
        and evaluated == retained + removed_total
        and retained == (oriented_matched + retained_unmatched + retained_ambiguous
                         + conflict_totals["palindromic_conflicts_forwarded"])
    )
    if summarized == 0:
        status = "unavailable"
    elif len(statuses) > 1 or metadata_mixed:
        status = "mixed"
    elif not coverage_complete:
        status = "partial"
    elif statuses != {"success"} or not metadata_complete:
        status = "inconsistent"
    elif not accounting_balanced:
        status = "inconsistent"
    else:
        status = "success"

    def one_or_mixed(values: set[str]) -> str | None:
        if not values:
            return None
        return next(iter(values)) if len(values) == 1 else "mixed"

    return {
        "status": status,
        "chromosomes_expected": expected,
        "chromosomes_completed": len(completed),
        "chromosomes_summarized": summarized,
        "complete_chromosome_coverage": coverage_complete,
        "metadata_complete": metadata_complete,
        "reference_population": one_or_mixed(populations),
        "reference_file_count": len(reference_files),
        "reference_files": sorted(reference_files),
        "study_consensus": one_or_mixed(consensuses),
        "variants_evaluated": evaluated if counts_complete and summarized else None,
        "variants_retained": retained if counts_complete and summarized else None,
        "variants_matched": (
            None if not counts_complete or not summarized
            else oriented_matched
        ),
        "reference_unmatched_detected": (
            detected_unmatched if counts_complete and summarized else None
        ),
        "reference_unmatched_retained": (
            retained_unmatched if counts_complete and summarized else None
        ),
        "reference_ambiguous_forwarded": (
            retained_ambiguous if counts_complete and summarized else None
        ),
        "forward": actions["forward"],
        "forward_swapped": actions["forward_swapped"],
        "reverse_complement": actions["reverse_complement"],
        "reverse_complement_swapped": actions["reverse_complement_swapped"],
        "reference_unmatched": removed["reference_unmatched"],
        "palindromic_frequency_conflict": removed[
            "palindromic_frequency_conflict"
        ],
        "palindromic_orientation_unavailable": removed[
            "palindromic_orientation_unavailable"
        ],
        "palindromic_frequency_discordant": removed[
            "palindromic_frequency_discordant"
        ],
        "palindromic_ambiguous": removed["palindromic_ambiguous"],
        "reference_ambiguous": removed["reference_ambiguous"],
        "multiallelic_effect_orientation_unsupported": removed["multiallelic_effect_orientation_unsupported"],
        "native_multiallelic_eaf_swap_unsupported": removed["native_multiallelic_eaf_swap_unsupported"],
        **conflict_totals,
        "removed_total": removed_total if counts_complete and summarized else None,
        "accounting_balanced": accounting_balanced,
        **({"palindromic_resolution_counts": dict(sorted(palindrome_counts.items()))}
           if summarized and palindrome_observations == summarized else {}),
    }


def get_strand_orientation_summary(
    dataset_summary: dict[str, Any],
) -> dict[str, Any]:
    """Read the finalised summary, with a fallback for older or early-failure manifests."""
    saved = dataset_summary.get(STRAND_ORIENTATION_SUMMARY_KEY)
    if isinstance(saved, dict) and saved:
        return saved
    return summarise_strand_orientation(dataset_summary)


def effect_allele_match_counts(
    matched: int | None, actions: Mapping[str, Any], *, accounting_balanced: bool,
) -> list[tuple[str, int]]:
    """Break down recorded reference matches by the original effect allele."""
    if not accounting_balanced or not matched:
        return []
    counts = {
        name: count for name in _ORIENTED_STRAND_ACTIONS
        if (count := _nonnegative_integer(actions.get(name))) is not None
    }
    if len(counts) != len(_ORIENTED_STRAND_ACTIONS):
        return []
    # A swap puts an original effect allele that matched REF onto ALT.
    alt = counts["forward"] + counts["reverse_complement"]
    ref = counts["forward_swapped"] + counts["reverse_complement_swapped"]
    if alt + ref != matched:
        return []
    return [("Original effect allele matched ALT", alt), ("Original effect allele matched REF", ref)]


def harmonisation_qc_summary_lines(
    pre_vcf: dict[str, Any],
    assessment: dict[str, Any],
) -> list[str]:
    """Add harmonisation context to the shared GWAS-VCF QC report."""
    return qc_summary_lines(
        assessment,
        pre_vcf=pre_vcf,
        title="Harmonisation quality-control summary",
        consolidated_outcome=True,
    )


def compact_harmonisation_lines(pre_vcf, assessment, dataset, manifest, primary_outputs):
    """Render one terminal summary from saved evidence and validated outputs."""
    status = manifest.get("status")
    dataset_id = manifest.get("sample_id") or assessment.get("dataset_id")
    outcome = "success" if status == "OK" else "warning"
    lines = [screen_line(outcome, f"Harmonisation · {dataset_id} · {status}", indent=2)]

    def section(kind, title):
        lines.extend(("", screen_line(kind, title, indent=2)))

    def field(label, value, kind="info"):
        if value is not None:
            lines.extend(screen_field(kind, label, value, indent=6).splitlines())

    def table(headers, rows):
        lines.append(screen_table(headers, rows, indent=6, right_align=range(1, len(headers))))

    audit = manifest.get("pvalue_stage_counts") or {}
    stages = audit.get("stages") or {}
    original = stages.get("input") or {}
    sent = stages.get("adapter_input") or {}

    def type_count(stage, key):
        counts = stage.get("by_variant_type")
        return counts.get(key, {}).get("records", 0) if counts is not None else None

    section("analysis", "Input and study decisions")
    source = manifest.get("sumstat_file")
    if source:
        field("Input summary statistics", source.rsplit("/", 1)[-1])
    counts = [
        ("Total variant rows", pre_vcf.get("total_variant_infile"), pre_vcf.get("total_variant_in_vcf_input")),
        *((label, type_count(original, key), type_count(sent, key)) for key, label in VARIANT_TYPES),
    ]
    table(("Variant type", "Original", "Sent to GWAS-to-VCF"), [
        (label, format_metric_count(before), format_metric_count(after))
        for label, before, after in counts
    ])
    provenance = manifest.get("vcf_provenance") or {}
    decisions = dataset.get("study_decisions") or {}
    build = dataset.get("genome_build") or {}
    inferred = build.get("inferred_build")
    tested = build.get("testable_variants")
    matched = (build.get("matches") or {}).get(inferred)
    if inferred:
        evidence = (f" · {format_metric_count(matched)} / {format_metric_count(tested)} matched"
                    if metric_available(matched) and metric_available(tested) else "")
        field("Declared input genome build" if build.get("forced") else "Inferred input genome build", inferred + evidence)
    field("Strand consensus", get_strand_orientation_summary(dataset).get("study_consensus"))
    for label, kind, keys in (
        ("Effect size", "effect_type", ("effect_input_type", "effect_input_column", "effect_output_scale")),
        ("P-value", "pvalue_type", ("pvalue_input_scale", "pvalue_input_column")),
        ("Allele frequency", None, ("af_input_type", "af_source", "af_input_column")),
        ("Imputation quality", None, ("info_source", "info_input_column")),
    ):
        parts = [str(provenance[key]).replace("_", " ") for key in keys
                 if provenance.get(key) not in {None, "not_provided"}]
        if kind and decisions.get(f"{kind}_matches_declaration") is True:
            parts.append("declaration confirmed")
        if label == "Imputation quality" and decisions.get("info_score_type"):
            parts.insert(0, str(decisions["info_score_type"]).replace("_", " "))
        field(label, " · ".join(parts) or None)

    section("decision", "Rows removed before VCF creation")
    for label, key in (
        ("Total removed", "total_variant_rejected_end_to_end"),
        ("Non-standard allele notation", "total_variant_removed_non_standard_alleles"),
        ("User-excluded chromosomes", "total_variant_removed_excluded_chromosomes"),
        ("User-excluded indels", "total_variant_removed_excluded_indels"),
        ("User-excluded region", "total_variant_removed_excluded_region"),
        ("Missing mandatory values", "total_variant_removed_missing_values"),
        ("Invalid coordinates", "total_variant_removed_null_coords"),
        ("Unsupported chromosomes", "total_variant_removed_unsupported_chromosomes"),
    ):
        if pre_vcf.get(key) or key == "total_variant_rejected_end_to_end":
            field(label, format_metric_count(pre_vcf.get(key)), "loss")
    reasons = dataset.get("reject_counts") or {}
    for label, key in (
        ("Swapped-orientation duplicate rows", "swapped_orientation_duplicate"),
        ("Conflicting duplicate rows", "conflicting_duplicate"),
        ("Unsupported multiallelic orientation", "multiallelic_effect_orientation_unsupported"),
    ):
        if reasons.get(key):
            field(label, format_metric_count(reasons[key]), "loss")
    if dataset.get("reject_reason_table"):
        field("Full removal breakdown", str(dataset["reject_reason_table"]).rsplit("/", 1)[-1])

    palindrome = palindromic_report_fields(pre_vcf)
    if any(value is not None for value in palindrome.values()):
        section("analysis", "Palindromic SNP checks")
        for label, value in palindrome.items():
            field(label, value)

    section("decision", "VCF files and quality checks")
    output_builds = [build for build in audit.get("builds", ()) if build in primary_outputs]
    assessed_build = assessment.get("genome_build")
    raw = assessment["raw"]
    if output_builds:
        def vcf_count(build, variant, metric):
            if build == assessed_build and metric in raw:
                return format_metric_count(raw[metric])
            stage = stages.get(build) or {}
            if variant == "other":
                other, nonstandard = (type_count(stage, key) for key in ("other", "nonstandard"))
                return format_metric_count(other + nonstandard if other is not None else None)
            return format_metric_count(type_count(stage, variant) if variant else stage.get("records"))

        table(("Record type", *(f"{build} VCF file" for build in output_builds)), [
            (label, *(vcf_count(build, variant, metric) for build in output_builds))
            for label, variant, metric in (
                ("Total", None, "num_records"), ("SNPs", "snp", "num_snps"),
                ("Indels", "indel", "num_indels"), ("Other variants", "other", "num_other_variants"),
            )
        ])
    total = raw.get("num_records")
    passed = assessment["qc_passed"].get("num_records")
    if assessed_build:
        lines.append(screen_line("analysis", f"{assessed_build} quality checks", indent=6))
    for kind, label, count in (
        ("success", "Passed all QC checks", passed),
        ("loss", "Did not pass every QC check", assessment.get("excluded_total")),
    ):
        field(label, f"{format_metric_count(count)} / {format_metric_count(total)} "
                     f"({format_metric_percent(count, total)})", kind)
    if metric_available(raw.get("num_snps")) and metric_available(assessment["qc_passed"].get("num_snps")):
        snps = raw["num_snps"]
        passed_snps = assessment["qc_passed"]["num_snps"]
        field("SNPs passing all QC checks", f"{format_metric_count(passed_snps)} / "
              f"{format_metric_count(snps)} ({format_metric_percent(passed_snps, snps)})", "success")
    for rule in assessment.get("rules", ()):
        field(rule["label"], f"{format_metric_count(rule.get('failed_raw'))} failed · {rule['criterion']}")
    if assessment.get("rules"):
        lines.append(screen_line("info", "A record can fail more than one check.", indent=6))

    if stages:
        section("analysis", "P-value counts by variant type")
        lines.extend(render_variant_pvalue_tables(audit))
    reports = assessment.get("reports") or {}
    if reports.get("html"):
        field("Detailed QC report", str(reports["html"]).rsplit("/", 1)[-1])
    return lines


def harmonisation_qc_takeaway_lines(
    pre_vcf: dict[str, Any],
    assessment: dict[str, Any],
    *,
    genome_build_info: dict[str, Any],
    study_decisions: dict[str, Any],
    population_frequency: dict[str, Any],
    dataset_summary: dict[str, Any],
    merge_summary: dict[str, Any],
    primary_outputs: dict[str, str],
    final_status: str,
    reference_source: str | None = None,
    reference_population: str | None = None,
    dataset_id: str | None = None,
) -> list[str]:
    """Render one outcome using the saved harmonisation and QC assessment metrics."""
    raw = assessment["raw"]
    passed = assessment["qc_passed"]
    lines = [screen_line("decision", "5. Final QC and dataset outcome", indent=4)]

    def add_card(
        kind: str,
        title: str,
        details: list[tuple[str, str, str]],
    ) -> None:
        """Append one shared summary card and its supporting evidence."""
        with terminal_presentation(terminal_settings()):
            lines.extend(screen_summary_card(kind, title, details))

    sent = pre_vcf.get("total_variant_in_vcf_input")
    final_records = raw.get("num_records")
    total_snps = raw.get("num_snps")
    total_non_snps = raw.get("num_non_snps")
    passed_snps = passed.get("num_snps")
    passed_records = passed.get("num_records")
    failed_records = assessment.get("excluded_total")
    accounting_balanced = bool(assessment.get("accounting_balanced"))
    variant_balanced = (
        metric_available(sent) and metric_available(final_records)
        and int(sent) == int(final_records)
    )
    merged_build = assessment.get("genome_build") or ""
    merged_vcf_label = "Records in merged %s VCF" % merged_build if merged_build else (
        "Records in merged VCF"
    )
    add_card(
        "success" if variant_balanced else "warning",
        "GWAS input and VCF creation",
        [
            ("count", "GWAS input data rows", format_metric_count(
                pre_vcf.get("total_variant_infile"),
            )),
            ("count", "GWAS rows parsed", format_metric_count(
                pre_vcf.get("total_variant_read"),
            )),
            ("count", "GWAS rows exported for conversion", format_metric_count(sent)),
            ("count", merged_vcf_label, format_metric_count(final_records)),
            ("genetic", "Merged VCF variant types", "%s SNPs · %s indels / other variants" % (
                format_metric_count(total_snps), format_metric_count(total_non_snps),
            )),
        ],
    )

    reconciliation = dataset_summary.get("reconciliation") or {}
    rejected_rows = dataset_summary.get("rejected_variants_rows")
    reconciled = reconciliation.get("balanced") is True
    reconciliation_complete = reconciliation.get("complete") is True
    if reconciled and reconciliation_complete:
        accounting_text = "Every parsed row was accounted for"
    elif reconciled and reconciliation.get("complete") is False:
        accounting_text = "%s parsed rows left unprocessed after chromosome failure" % (
            format_metric_count(reconciliation.get("unprocessed_failed_chromosome_rows"))
        )
    else:
        accounting_text = "Parsed-row accounting is unavailable or did not reconcile"
    removals_ok = (
        reconciled and reconciliation_complete
        and metric_available(rejected_rows)
        and dataset_summary.get("rejected_variants_file") is not None
    )
    add_card(
        "success" if removals_ok else "warning",
        "Harmonisation removals and accounting",
        [
            ("loss", "Rows excluded by chromosome selection", format_metric_count(
                pre_vcf.get("total_variant_removed_excluded_chromosomes"),
            )),
            ("loss", "Rows in the user-excluded region", format_metric_count(
                pre_vcf.get("total_variant_removed_excluded_region"),
            )),
            ("loss", "Rows excluded by indel filter", format_metric_count(
                pre_vcf.get("total_variant_removed_excluded_indels"),
            )),
            ("loss", "Palindromic SNPs excluded by request", format_metric_count(
                pre_vcf.get("total_variant_removed_palindromic_by_user"),
            )),
            ("loss", "Variants rejected", "%s · reasons in the rejection report" % (
                format_metric_count(rejected_rows)
            ) if dataset_summary.get("rejected_variants_file") else (
                format_metric_count(rejected_rows)
            )),
            ("loss", "Invalid effect / SE removals", format_metric_count(
                pre_vcf.get("total_variant_with_invalid_beta_se"),
            )),
            ("success" if removals_ok else "warning", "Parsed-row accounting", accounting_text),
        ],
    )

    def with_percentage(count: Any, total: Any) -> str:
        return "%s (%s)" % (
            format_metric_count(count), format_metric_percent(count, total),
        )

    virtual_details = [
        ("info", "Pass criteria", "Pass every one of the %s active QC rules" % (
            format_metric_count(assessment.get("active_rule_count"))
        )),
        ("success", "Variants passing QC rules", with_percentage(passed_records, final_records)),
        (
            "loss" if failed_records else "success",
            "Variants flagged by QC rules",
            with_percentage(failed_records, final_records),
        ),
    ]
    if metric_available(total_non_snps) and total_non_snps > 0 and all(
        metric_available(value) for value in (total_snps, passed_snps)
    ):
        virtual_details.append((
            "analysis", "SNP QC results",
            "%s passed · %s flagged (percentages among SNPs)" % (
                with_percentage(passed_snps, total_snps),
                with_percentage(total_snps - passed_snps, total_snps),
            ),
        ))
    if metric_available(failed_records) and failed_records > 0:
        exclusive_rules = [
            rule["label"] for rule in assessment.get("rules", [])
            if rule["unique_only_raw"] == failed_records
        ]
        if len(exclusive_rules) == 1:
            virtual_details.append((
                "loss", "Failure reason", "%s accounted for all failures" % exclusive_rules[0],
            ))
        virtual_details.append((
            "analysis", "Failure overlap", "%s failed one rule · %s failed multiple rules" % (
                format_metric_count(assessment.get("unique_rule_only_total")),
                format_metric_count(assessment.get("overlap_variants")),
            ),
        ))
    virtual_details.extend([
        (
            "success" if accounting_balanced else "warning",
            "QC variant counts",
            "Passing and flagged counts account for every assessed variant"
            if accounting_balanced else "Passing and flagged counts did not reconcile",
        ),
        (
            "info", "Delivered merged VCF",
            "Variants flagged by this assessment remain in the delivered VCF.",
        ),
    ])
    add_card(
        "success" if accounting_balanced else "warning",
        "QC assessment",
        virtual_details,
    )

    genome_build = str(
        genome_build_info.get("inferred_build") or "unavailable"
    )
    build_matches = (genome_build_info.get("matches") or {}).get(genome_build)
    testable = genome_build_info.get("testable_variants")
    input_variants = genome_build_info.get("input_variants")
    reference_markers = (
        genome_build_info.get("reference_marker_counts") or {}
    ).get(genome_build)
    matched_reference_markers = (
        genome_build_info.get("matched_reference_marker_counts") or {}
    ).get(genome_build)
    strand = str(study_decisions.get("strand") or "unresolved")
    strand_consensus = study_decisions.get("strand_consensus") or {}
    dominant_fraction = strand_consensus.get("dominant_fraction")
    strand_text = strand.capitalize()
    if metric_available(dominant_fraction):
        strand_text += " · %s dominant" % format_metric_percent(
            dominant_fraction, 1,
        )
    build_resolved = (
        genome_build != "unavailable"
        and metric_available(build_matches)
        and metric_available(testable)
        and strand in {"forward", "reverse"}
    )
    build_source = (
        "configured explicitly"
        if genome_build_info.get("forced") is True
        else "automatically detected"
    )
    if genome_build_info.get("acceptance_path") == "low_coverage_fallback":
        build_source = "experimental low-coverage fallback"
    orientation = get_strand_orientation_summary(dataset_summary)
    orientation_status = str(orientation["status"])
    reference_population_value = (
        orientation.get("reference_population") or reference_population
    )
    reference_text = " · ".join(
        str(value)
        for value in (reference_source, reference_population_value)
        if value
    ) or "unavailable"
    if orientation.get("reference_file_count"):
        reference_text += " · %s chromosome reference file%s" % (
            format_metric_count(orientation["reference_file_count"]),
            "" if orientation["reference_file_count"] == 1 else "s",
        )
    build_evidence_text = "%s · %s · %s / %s testable variants matched (%s)" % (
        genome_build, build_source,
        format_metric_count(build_matches),
        format_metric_count(testable),
        format_metric_percent(build_matches, testable),
    )
    if metric_available(input_variants):
        build_evidence_text += " · %s / %s input variants matched (%s input-wide)" % (
            format_metric_count(build_matches),
            format_metric_count(input_variants),
            format_metric_percent(build_matches, input_variants),
        )
    if metric_available(reference_markers) and metric_available(
        matched_reference_markers
    ):
        build_evidence_text += (
            " · %s / %s relevant reference markers matched (%s coverage)"
            % (
                format_metric_count(matched_reference_markers),
                format_metric_count(reference_markers),
                format_metric_percent(
                    matched_reference_markers, reference_markers,
                ),
            )
        )
    alignment_details = [
        (
            "genetic",
            "Genome build",
            build_evidence_text,
        ),
        ("genetic", "Strand consensus", strand_text),
    ]
    study_alignment = study_decisions.get("eaf_alignment")
    study_alignment_details = eaf_alignment_fields(study_alignment) if study_alignment else []
    if orientation_status != "unavailable":
        alignment_details.append(("info", "Reference panel", reference_text))
        matched_count = orientation["variants_matched"]
        matches = effect_allele_match_counts(
            matched_count, orientation, accounting_balanced=orientation["accounting_balanced"],
        )
        if matches:
            matched = format_metric_count(matched_count)
            effect_allele_details = [
                ("count", REFERENCE_ALLELE_MATCH_LABEL, "%s across %s / %s chromosomes" % (
                    matched, format_metric_count(orientation["chromosomes_summarized"]),
                    format_metric_count(orientation["chromosomes_expected"]),
                )),
                ("info", "What the count includes", REFERENCE_ALLELE_MATCH_DEFINITION),
            ]
            effect_allele_details.extend(
                ("count", label, f"{format_metric_count(count)} / {matched}") for label, count in matches
            )
            if study_alignment_details:
                study_alignment_details.extend(effect_allele_details)
            else:
                alignment_details.extend(effect_allele_details)
        palindrome_counts = orientation.get("palindromic_resolution_counts")
        if palindrome_counts is not None:
            labels = {
                "internal_eaf": "study EAF", "study_wide_consensus": "strand consensus",
                "consensus_and_internal_eaf": "strand and study EAF",
                "reference_aligned_declaration": "reference-aligned declaration",
                PALINDROMIC_CONFLICT_CONSENSUS_BASIS: "consensus override",
            }
            details = " · ".join(
                f"{labels.get(basis, basis)} {format_metric_count(count)}"
                for basis, count in palindrome_counts.items()
                if basis != PALINDROMIC_CONFLICT_FORWARDED_ACTION
            )
            alignment_details.append(("count", "Palindromic SNPs oriented", details or "0"))
        conflict_detected = orientation.get("palindromic_conflicts_detected", 0)
        if conflict_detected:
            alignment_details.append((
                "warning", "Palindromic orientation conflicts",
                "%s detected · %s forwarded as listed · %s aligned by consensus"
                % tuple(format_metric_count(value) for value in (
                    conflict_detected, orientation.get("palindromic_conflicts_forwarded", 0),
                    orientation.get("palindromic_conflicts_retained_consensus", 0),
                )),
            ))
        frequency_conflicts = orientation[
            "palindromic_frequency_conflict"
        ]
        frequency_conflict_text = (
            " · palindrome consensus/AF conflicts %s"
            % format_metric_count(frequency_conflicts)
            if frequency_conflicts
            else ""
        )
        alignment_details.extend([
            (
                "success" if orientation_status == "success" else "warning",
                "Strand matched",
                "%s total · forward %s · forward-swapped %s · "
                "reverse-complement %s · reverse-complement-swapped %s"
                % (
                    format_metric_count(orientation["variants_matched"]),
                    format_metric_count(orientation["forward"]),
                    format_metric_count(orientation["forward_swapped"]),
                    format_metric_count(orientation["reverse_complement"]),
                    format_metric_count(
                        orientation["reverse_complement_swapped"]
                    ),
                ),
            ),
            *(
                [(
                    "warning",
                    "Reference unmatched retained",
                    "%s variants were absent or allele-incompatible in the "
                    "population-frequency panel and were retained for GWAS-to-VCF; no aligned "
                    "panel AF comparison is available for them"
                    % format_metric_count(
                        orientation["reference_unmatched_retained"]
                    ),
                )]
                if orientation["reference_unmatched_retained"]
                else []
            ),
            *(
                [(
                    "warning",
                    "Reference ambiguous forwarded",
                    "%s variants forwarded to GWAS-to-VCF without a unique orientation-panel assignment"
                    % format_metric_count(orientation["reference_ambiguous_forwarded"]),
                )]
                if orientation.get("reference_ambiguous_forwarded")
                else []
            ),
            (
                "loss" if orientation["removed_total"] else "success",
                "Strand removed",
                "%s total · unmatched %s%s · palindrome orientation unavailable %s · "
                "palindrome frequency-discordant %s · palindromic ambiguous %s · "
                "reference ambiguous %s · unsupported multiallelic effects %s · "
                "unsupported native frequency swaps %s"
                % (
                    format_metric_count(orientation["removed_total"]),
                    format_metric_count(orientation["reference_unmatched"]),
                    frequency_conflict_text,
                    format_metric_count(
                        orientation["palindromic_orientation_unavailable"]
                    ),
                    format_metric_count(
                        orientation["palindromic_frequency_discordant"]
                    ),
                    format_metric_count(orientation["palindromic_ambiguous"]),
                    format_metric_count(orientation["reference_ambiguous"]),
                    format_metric_count(orientation["multiallelic_effect_orientation_unsupported"]),
                    format_metric_count(orientation["native_multiallelic_eaf_swap_unsupported"]),
                ),
            ),
            (
                "success" if orientation["accounting_balanced"] else "warning",
                "Strand accounting",
                "%s evaluated = %s retained + %s removed · %s / %s "
                "chromosomes summarized"
                % (
                    format_metric_count(orientation["variants_evaluated"]),
                    format_metric_count(orientation["variants_retained"]),
                    format_metric_count(orientation["removed_total"]),
                    format_metric_count(orientation["chromosomes_summarized"]),
                    format_metric_count(orientation["chromosomes_expected"]),
                ),
            ),
        ])
    add_card(
        (
            "success"
            if build_resolved and orientation_status == "success"
            else "warning"
        ),
        "Genome build and strand alignment",
        alignment_details,
    )
    if study_alignment_details:
        add_card("genetic", "Study EAF alignment", study_alignment_details)

    frequency_type = str(
        study_decisions.get("frequency_type") or "unresolved"
    ).replace("_", " ")
    closest_population = population_frequency.get("closest_population")
    selected_check = population_frequency.get("selected_population_check") or {}
    selected_population = (
        assessment.get("external_af_name") or selected_check.get("selected_column")
    )
    selected_status = selected_check.get("status")
    best_population_text = str(closest_population or (
        "Disabled" if population_frequency.get("status") == "disabled" else "Inconclusive"
    ))
    if not closest_population and population_frequency.get("decision_reason"):
        best_population_text += " · %s" % population_frequency["decision_reason"]
    selected_text = str(selected_population or "Unavailable")
    selected_notes = {
        "mismatch": "differs from the best match",
        "not_comparable": "outside the population comparison",
    }
    if selected_status in selected_notes:
        selected_text += " · %s" % selected_notes[selected_status]
    population_metrics = population_frequency.get("populations") or {}
    ranked = sorted(
        population_metrics,
        key=lambda population: (
            float(population_metrics[population]["pearson_correlation"])
            if metric_available(population_metrics[population].get("pearson_correlation"))
            else -math.inf
        ),
        reverse=True,
    )
    population_comparison = " · ".join(
        "%s r=%.4f" % (population, population_metrics[population]["pearson_correlation"])
        if metric_available(population_metrics[population].get("pearson_correlation"))
        else "%s unavailable" % population
        for population in ranked
    )
    filename_checks = population_frequency.get("external_file_checks") or []
    filename_matches = sum(check.get("status") == "match" for check in filename_checks)
    filename_mismatches = sum(
        check.get("status") in {"mismatch", "ambiguous"} for check in filename_checks
    )
    filename_unresolved = len(filename_checks) - filename_matches - filename_mismatches

    comparable = raw.get("af_comparable")
    mismatched = raw.get("af_difference_above_cutoff")
    concordant = (
        int(comparable) - int(mismatched)
        if metric_available(comparable) and metric_available(mismatched)
        and 0 <= int(mismatched) <= int(comparable)
        else None
    )
    study_missing = raw.get("study_af_missing")
    reference_missing = raw.get("external_af_missing")
    cutoff = assessment.get("af_difference_cutoff")
    frequency_warning = (
        frequency_type == "unresolved"
        or closest_population is None
        or selected_status in selected_notes
        or filename_mismatches
        or any(
            not metric_available(value) or int(value) != 0
            for value in (mismatched, study_missing, reference_missing)
        )
    )
    add_card(
        "warning" if frequency_warning else "success",
        "Allele frequency in the merged VCF",
        [
            ("genetic", "Study frequency", frequency_type.capitalize()),
            ("decision", "Best-matching population", best_population_text),
            ("info", "Configured QC reference population", selected_text),
            *([
                ("analysis", "Population comparison (Pearson r)", population_comparison),
                ("count", "Variants used to rank populations", format_metric_count(
                    population_frequency.get("comparable_variants"),
                )),
            ] if ranked else []),
            *([(
                "warning" if filename_mismatches else "info",
                "Population labels in reference filenames",
                "%s match, %s mismatch, %s unresolved" % (
                    format_metric_count(filename_matches),
                    format_metric_count(filename_mismatches),
                    format_metric_count(filename_unresolved),
                ),
            )] if filename_checks else []),
            (
                "analysis",
                "Match to configured QC reference",
                "%s / %s (%s) with |AF difference| ≤ %s" % (
                    format_metric_count(concordant),
                    format_metric_count(comparable),
                    format_metric_percent(concordant, comparable, 4),
                    "%g" % float(cutoff) if metric_available(cutoff) else "unavailable",
                ),
            ),
            (
                "warning" if mismatched else "info",
                "Above AF difference cutoff",
                "%s (%s)" % (
                    format_metric_count(mismatched),
                    format_metric_percent(mismatched, comparable, 4),
                ),
            ),
            ("info", "Missing AF", "%s study · %s configured reference" % (
                format_metric_count(study_missing), format_metric_count(reference_missing),
            )),
        ],
    )

    effect_type = str(study_decisions.get("effect_type") or "unresolved")
    effect_source = str(study_decisions.get("effect_type_source") or "unavailable")
    effect_detected = study_decisions.get("effect_type_detected")
    pvalue_type = str(study_decisions.get("pvalue_type") or "unresolved")
    pvalue_source = str(study_decisions.get("pvalue_type_source") or "unavailable")
    pvalue_detected = study_decisions.get("pvalue_type_detected")

    def decision_text(value: str, source: str, detected: Any) -> str:
        if source == "detector":
            return "%s · automatically detected" % value
        if detected is not None:
            agreement = "detector agrees" if str(detected) == value else (
                "detector found %s" % detected
            )
            return "%s · source %s; %s" % (value, source, agreement)
        return "%s · source %s" % (value, source)

    effect_text = effect_scale_description(effect_type)
    add_card(
        "success" if effect_type in {"beta", "odds_ratio"} else "warning",
        "Association statistics",
        [
            (
                "analysis", "Effect type",
                decision_text(effect_type, effect_source, effect_detected),
            ),
            (
                "analysis", "P-value type",
                decision_text(pvalue_type, pvalue_source, pvalue_detected),
            ),
            ("analysis", "Effect scale", effect_text),
        ],
    )

    diagnostic_fields = qc_passed_metric_fields(
        assessment, include_variant_types=total_non_snps != 0,
    )
    add_card(
        "warning" if any(kind == "warning" for kind, _, _ in diagnostic_fields) else "analysis",
        "Diagnostics for variants passing QC rules",
        diagnostic_fields,
    )

    completed = list(dataset_summary.get("completed") or [])
    failed = list(dataset_summary.get("failed") or [])
    chromosome_total = len(dataset_summary.get("chromosomes") or {})
    if chromosome_total == 0:
        chromosome_total = len(completed) + len(failed)
    merge_status = str(merge_summary.get("merge_status") or "unavailable").upper()
    required_failures = list(merge_summary.get("required_merge_failures") or [])
    integrity_ok = (
        str(final_status).upper() == "OK"
        and not failed
        and len(completed) == chromosome_total
        and merge_status == "OK"
        and not required_failures
        and bool(primary_outputs)
    )
    merged_vcf_ok = merge_status == "OK" and not required_failures
    merge_text = "Indexed and validated" if merged_vcf_ok else (
        "Required merge failures: %s"
        % (", ".join(required_failures) if required_failures else merge_status)
    )
    add_card(
        "success" if integrity_ok else "warning",
        "Output integrity",
        [
            *([("info", "Dataset", dataset_id)] if dataset_id else []),
            (
                "genetic",
                "Chromosomes",
                "%s / %s completed"
                % (
                    format_metric_count(len(completed)),
                    format_metric_count(chromosome_total),
                ),
            ),
            (
                "success" if merged_vcf_ok else "warning",
                "Final merged VCF",
                merge_text,
            ),
            (
                "success" if integrity_ok else "warning",
                "Outputs",
                "%s primary outputs completed · dataset status %s"
                % (
                    format_metric_count(len(primary_outputs)),
                    str(final_status).upper(),
                ),
            ),
        ],
    )
    report_fields = qc_report_file_fields(assessment)
    if report_fields:
        add_card("info", "Reports", report_fields)
    return lines
