"""Shared screen report for genotype-free GWAS-VCF quality control."""

from __future__ import annotations

from contextvars import ContextVar
from html import escape
from itertools import groupby
import json
import os
from typing import Any, Mapping, Sequence

from rich.cells import cell_len

from postgwas.core.io.reports import render_html_path
from postgwas.core.validation_reporting import (
    consolidate_validation_fields, flush_file_validation_display,
)
from postgwas.core.ui.screen import (
    SUMMARY_CARD_LABEL_WIDTH,
    SYMBOLS,
    render_action_plan,
    screen_field,
    screen_line,
    screen_section_lines,
    screen_summary_card,
)


_QC_DEFAULT_COLON_INDEX = 66
_QC_BASE_INDENT = 8
_QC_TERMINAL_LABEL_WIDTH: ContextVar[int | None] = ContextVar(
    "qc_terminal_label_width", default=None,
)
QC_SUMMARY_COLUMNS = (
    "dataset_id", "genome_build", "input_variants", "passed_all_checks",
    "failed_at_least_one_check", "percent_passed", "failed_multiple_checks",
)
QC_METRIC_COLUMNS = (
    "metric_group", "metric", "all_input_variants", "variants_passing_all_checks",
)
QC_RULE_COLUMNS = (
    "row_type", "rule", "pass_condition", "reason", "action", "variant_count",
    "percent_of_input", "failed_only_this_check",
    "also_failed_another_check",
)
_QC_METRICS = (
    ("Variant composition", (
        ("num_records", "Variants"),
        ("num_snps", "SNPs"),
        ("num_indels", "Indels"),
        ("num_other_variants", "Other variants"),
        ("num_non_snps", "All non-SNP variants"),
        ("transitions", "Transitions"),
        ("transversions", "Transversions"),
        ("ts_tv_ratio", "Transition/transversion ratio"),
    )),
    ("Allele frequency and imputation quality", (
        ("format_af_missing", "Missing study AF for MAF"),
        ("study_af_missing", "Missing study AF for reference comparison"),
        ("external_af_missing", "Missing reference allele frequency"),
        ("af_comparable", "Comparable study and reference frequencies"),
        ("af_difference_above_cutoff", "AF difference above cutoff"),
        ("format_si_missing", "Missing imputation quality score"),
    )),
    ("Effective sample size (Neff)", (
        ("effective_sample_size_available", "Variants with usable Neff"),
        ("effective_sample_size_missing_or_invalid", "Variants with missing or invalid Neff"),
        ("effective_sample_size_minimum", "Minimum Neff"),
        ("effective_sample_size_maximum", "Maximum Neff"),
        ("effective_sample_size_mean", "Mean Neff"),
        ("effective_sample_size_standard_deviation", "Standard deviation of Neff"),
        ("effective_sample_size_reference_quantile_value", "Neff benchmark"),
        ("effective_sample_size_minimum_threshold", "Low-Neff threshold"),
        ("effective_sample_size_below_minimum_threshold", "Variants below the low-Neff threshold"),
        ("effective_sample_size_below_minimum_threshold_fraction", "Fraction of usable Neff values below threshold"),
        ("effective_sample_size_outlier_threshold", "High-Neff diagnostic threshold"),
        ("effective_sample_size_above_outlier_threshold", "Variants above the high-Neff threshold"),
    )),
)
_QC_RULE_TITLES = {
    "significance": "P-value range",
    "allele_frequency": "Minor allele frequency",
    "imputation_quality": "Imputation quality",
    "external_af_concordance": "Study–reference frequency difference",
    "palindromic_variants": "Palindromic SNPs",
    "mhc_region": "MHC region",
    "variant_type": "Variant type",
}


def _qc_label_width(indent: int) -> int:
    """Pad labels so every QC field colon has one terminal column."""
    configured = _QC_TERMINAL_LABEL_WIDTH.get()
    if configured is None:
        return _QC_DEFAULT_COLON_INDEX - int(indent) - 4
    return int(configured) + _QC_BASE_INDENT - int(indent)


def _provenance_label(key: str) -> str:
    """Return a readable label for one reported scientific provenance field."""
    return key.replace("_", " ").title()


def metric_available(value: Any) -> bool:
    if value is None:
        return False
    try:
        return bool(value == value)
    except (TypeError, ValueError):
        return False


def format_metric_count(value: Any) -> str:
    if not metric_available(value):
        return "unavailable"
    try:
        return "{:,}".format(int(value))
    except (TypeError, ValueError):
        return str(value)


def palindromic_report_fields(pre_vcf: Mapping[str, Any]) -> dict[str, str | None]:
    """Present distinct palindromic checks using a consistent retained / removed order."""
    def count(key):
        value = pre_vcf.get(key)
        return format_metric_count(value) if metric_available(value) else None

    def tally(retained, removed):
        if not any(metric_available(value) for value in (retained, removed)):
            return None
        return f"{format_metric_count(retained)} / {format_metric_count(removed)}"

    def removal_only(reason):
        removed = pre_vcf.get(f"total_variant_removed_palindromic_{reason}")
        return tally(0 if metric_available(removed) else None, removed)

    forwarded = pre_vcf.get("palindromic_conflicts_forwarded")
    consensus = pre_vcf.get("palindromic_conflicts_retained_consensus")
    conflicts_retained = (
        forwarded + consensus if metric_available(forwarded) and metric_available(consensus) else None
    )
    cutoff = pre_vcf.get("palindromic_user_maf_cutoff")
    return {
        "User palindromic SNP filter": pre_vcf.get("palindromic_user_filter_status"),
        "Palindromic SNPs reaching user filter": count("palindromic_at_user_filter"),
        "User filter MAF cutoff": str(cutoff) if metric_available(cutoff) else None,
        "Palindromic SNPs at or above MAF cutoff": count("palindromic_at_user_maf_cutoff"),
        "Palindromic SNPs with missing EAF": count("palindromic_missing_eaf_at_user_filter"),
        "User filter · retained / removed": tally(
            pre_vcf.get("total_variant_retained_by_palindromic_user_filter"),
            pre_vcf.get("total_variant_removed_palindromic_by_user"),
        ),
        "Orientation unavailable · retained / removed": removal_only("orientation_unavailable"),
        "No frequency-supported orientation · retained / removed": removal_only("frequency_discordant"),
        "Ambiguous palindromic strand · retained / removed": removal_only("ambiguous"),
        "Strand/EAF conflict · retained / removed": tally(
            conflicts_retained, pre_vcf.get("total_variant_removed_palindromic_frequency_conflict"),
        ),
        "After orientation, discordant AF action": pre_vcf.get("palindromic_af_discordance_action"),
        "After orientation, discordant AF · retained / removed": tally(
            pre_vcf.get("strand_palindromic_af_discordant_retained"),
            pre_vcf.get("strand_palindromic_af_discordant_removed"),
        ),
    }


def _ratio(value: Any) -> str:
    if not metric_available(value):
        return "unavailable"
    return "%.2f" % float(value)


def _number(value: Any) -> str:
    if not metric_available(value):
        return "unavailable"
    return "{:,.2f}".format(float(value))


def format_metric_percent(
    numerator: Any,
    denominator: Any,
    decimals: int = 2,
) -> str:
    """Format a percentage without hiding an unavailable or zero denominator."""
    if not metric_available(numerator) or not metric_available(denominator):
        return "unavailable"
    try:
        denominator_value = float(denominator)
        if denominator_value <= 0:
            return "unavailable"
        value = 100.0 * float(numerator) / denominator_value
    except (TypeError, ValueError, ZeroDivisionError):
        return "unavailable"
    return ("%%.%df%%%%" % int(decimals)) % value


def metric_warning_kind(value: Any) -> str:
    try:
        return "warning" if int(value) else "success"
    except (TypeError, ValueError):
        return "warning"


def _rule_detail(rule: Mapping[str, Any], key: str) -> Mapping[str, Any]:
    return next(
        (detail for detail in rule.get("details") or () if detail.get("key") == key),
        {},
    )


def _field(kind: str, label: str, value: Any, indent: int) -> list[str]:
    return screen_field(
        kind, label, value, indent=indent, label_width=_qc_label_width(indent),
    ).split("\n")


def qc_passed_metric_fields(
    assessment: Mapping[str, Any],
    *,
    include_variant_types: bool = True,
) -> list[tuple[str, str, str]]:
    """Format diagnostics for the records that pass all active rules."""
    passed = assessment["qc_passed"]
    fields = assessment["field_labels"]
    format_af = fields["study_format_af"]
    format_info = fields["imputation_format"]
    format_neff = fields["effective_sample_size_format"]
    external_info_af = fields["external_info_af"]
    result = []
    if include_variant_types:
        result.extend([
            ("count", "SNPs", format_metric_count(passed.get("num_snps"))),
            ("count", "Indels / other variants", format_metric_count(passed.get("num_non_snps"))),
        ])
    for label, key, kind, formatter in (
        ("Transition / transversion", "ts_tv_ratio", "analysis", _ratio),
        (
            "Missing %s" % format_af, "format_af_missing", "warning",
            format_metric_count,
        ),
        (
            "Missing %s" % format_info, "format_si_missing", "warning",
            format_metric_count,
        ),
        (
            "Missing %s" % external_info_af, "external_af_missing", "warning",
            format_metric_count,
        ),
        (
            "AF differences above cutoff", "af_difference_above_cutoff",
            "warning", format_metric_count,
        ),
        (
            "Usable %s" % format_neff, "effective_sample_size_available", "count",
            format_metric_count,
        ),
        (
            "Missing or invalid %s" % format_neff,
            "effective_sample_size_missing_or_invalid", "warning",
            format_metric_count,
        ),
        ("Minimum %s" % format_neff, "effective_sample_size_minimum", "analysis", _number),
        ("Maximum %s" % format_neff, "effective_sample_size_maximum", "analysis", _number),
        ("Mean %s" % format_neff, "effective_sample_size_mean", "analysis", _number),
        (
            "Sample SD %s" % format_neff,
            "effective_sample_size_standard_deviation", "analysis", _number,
        ),
        (
            "%s upper outlier threshold" % format_neff,
            "effective_sample_size_outlier_threshold", "analysis", _number,
        ),
        (
            "%s upper-tail diagnostic count" % format_neff,
            "effective_sample_size_above_outlier_threshold", "analysis",
            format_metric_count,
        ),
        (
            "%s raw q=%.3f reference"
            % (format_neff, assessment["sample_size_reference_quantile"]),
            "effective_sample_size_reference_quantile_value", "analysis",
            _number,
        ),
        (
            "%s low-Neff threshold" % format_neff,
            "effective_sample_size_minimum_threshold", "analysis", _number,
        ),
        (
            "%s values below low-Neff threshold" % format_neff,
            "effective_sample_size_below_minimum_threshold", "warning",
            lambda value: "%s (%s of usable values)" % (
                format_metric_count(value),
                format_metric_percent(
                    value,
                    passed.get("effective_sample_size_available"),
                ),
            ),
        ),
    ):
        value = passed.get(key)
        resolved_kind = metric_warning_kind(value) if kind == "warning" else kind
        result.append((resolved_kind, label, formatter(value)))
    return result


def qc_report_file_fields(
    assessment: Mapping[str, Any],
) -> list[tuple[str, str, str]]:
    """Provide the terminal links to the detailed report artifacts."""
    reports = assessment.get("reports") or {}
    return [
        (kind, label, os.path.basename(reports[key]))
        for key, kind, label in (
            ("summary", "info", "Metric report"),
            ("rules", "info", "Rule report"),
            ("json", "info", "Assessment JSON"),
            ("csv", "success", "Summary CSV"),
            ("html", "success", "Detailed HTML report"),
        )
        if reports.get(key)
    ]


def _render_qc_summary_lines(
    assessment: dict[str, Any],
    *,
    pre_vcf: dict[str, Any] | None = None,
    title: str = "GWAS-VCF quality-control summary",
    consolidated_outcome: bool = False,
) -> list[str]:
    """Render the shared raw-rule and combined final QC assessment."""
    include_pre_vcf = pre_vcf is not None
    pre_vcf = pre_vcf or {}
    raw = assessment["raw"]
    passed = assessment["qc_passed"]
    cutoff = assessment["af_difference_cutoff"]
    fields = assessment["field_labels"]
    format_af = fields["study_format_af"]
    format_info = fields["imputation_format"]
    format_neff = fields["effective_sample_size_format"]
    study_info_af = fields["study_info_af"]
    external_info_af = fields["external_info_af"]
    header_validation = assessment.get("vcf_header_validation") or {}
    provenance = assessment.get("vcf_provenance") or {}
    provenance_values = provenance.get("values") or {}
    aggregation = assessment.get("aggregation") or {}
    lines = [
        screen_line("analysis", title, indent=4),
        screen_field(
            "info", "Assessment model",
            "the input GWAS-VCF is extracted once; every active configured QC "
            "condition is evaluated independently against the same records",
            indent=6, label_width=_qc_label_width(6),
        ),
    ]
    if not consolidated_outcome:
        lines.extend(_field(
            "info", "VCF output",
            "the input GWAS-VCF is unchanged; no QC-filtered VCF is created",
            6,
        ))
    if include_pre_vcf:
        lines.extend([
            "",
            screen_line("genetic", "1. Before VCF creation", indent=6),
        ])
    for label, key, kind in (
        ("Input rows", "total_variant_infile", "count"),
        ("Rows read", "total_variant_read", "count"),
        ("User-excluded chromosomes", "total_variant_removed_excluded_chromosomes", "loss"),
        ("User-excluded indels", "total_variant_removed_excluded_indels", "loss"),
        ("Rows in the user-excluded region", "total_variant_removed_excluded_region", "loss"),
        (
            "Missing read-stage mandatory values",
            "total_variant_removed_missing_values",
            "loss",
        ),
        ("Duplicate rows", "total_variant_removed_duplicates", "loss"),
        ("Invalid coordinates", "total_variant_removed_null_coords", "loss"),
        ("Unsupported chromosomes removed", "total_variant_removed_unsupported_chromosomes", "loss"),
        ("Non-standard alleles", "total_variant_removed_non_standard_alleles", "loss"),
        ("Rows ready for chromosome processing", "total_variant_remaining_for_harmonisation", "success"),
        ("SNP rows ready for chromosome processing", "total_variant_ready_snps", "genetic"),
        ("Other rows ready for chromosome processing", "total_variant_ready_indels_or_other", "genetic"),
        ("", "palindromic", "genetic"),
        ("Reference unmatched removed", "total_variant_removed_reference_unmatched", "loss"),
        ("Reference ambiguous removed", "total_variant_removed_reference_ambiguous", "loss"),
        ("Missing EAF at frequency alignment", "total_variant_with_missing_eaf", "warning"),
        ("Invalid effect statistics", "total_variant_with_invalid_beta_se", "loss"),
        ("All chromosome-stage removals", "total_variant_removed_chromosome_harmonisation", "loss"),
        (
            "Passed chromosome harmonisation",
            "total_variant_passed_chromosome_harmonisation",
            "success",
        ),
        ("Sent to GWAS-to-VCF", "total_variant_in_vcf_input", "count"),
    ):
        if key == "palindromic":
            fields = {label: value for label, value in palindromic_report_fields(pre_vcf).items()
                      if value is not None}
            if fields:
                lines.append(screen_line(kind, "Palindromic SNP checks", indent=8))
                for field_label, value in fields.items():
                    lines.extend(_field("info", field_label, value, 8))
            continue
        if key in pre_vcf and not (
            consolidated_outcome and key in {
                "total_variant_infile",
                "total_variant_read",
                "total_variant_removed_excluded_chromosomes",
                "total_variant_removed_excluded_indels",
                "total_variant_removed_excluded_region",
                "total_variant_with_invalid_beta_se",
                "total_variant_in_vcf_input",
            }
        ):
            lines.extend(_field(
                kind, label, format_metric_count(pre_vcf[key]), 8,
            ))

    initial = pre_vcf.get("total_variant_remaining_for_harmonisation")
    removed = pre_vcf.get("total_variant_removed_chromosome_harmonisation")
    passed_chromosomes = pre_vcf.get(
        "total_variant_passed_chromosome_harmonisation"
    )
    sent = pre_vcf.get("total_variant_in_vcf_input")
    if all(
        metric_available(value)
        for value in (initial, removed, passed_chromosomes, sent)
    ):
        balanced = (
            int(initial) - int(removed) == int(passed_chromosomes)
            and int(passed_chromosomes) == int(sent)
        )
        lines.extend(_field(
            "success" if balanced else "loss",
            "Pre-VCF count reconciliation",
            "%s initial = %s sent to GWAS-to-VCF + %s removed%s"
            % (
                format_metric_count(initial), format_metric_count(sent),
                format_metric_count(removed),
                "" if balanced else " — DOES NOT BALANCE",
            ),
            8,
        ))

    validation_section_number = 2 if include_pre_vcf else 1
    profile_section_number = validation_section_number + 1
    lines.extend([
        "",
        screen_line(
            "genetic",
            "%d. %s" % (
                validation_section_number,
                (
                    "Validated raw merged GWAS-VCF"
                    if include_pre_vcf
                    else "Validated input summary-statistics GWAS-VCF"
                ),
            ),
            indent=6,
        ),
    ])
    lines.extend(_field(
        "info", "Input VCF", os.path.basename(assessment["raw_vcf"]), 8,
    ))
    if header_validation:
        lines.extend(_field(
            "genetic",
            "Genome build",
            header_validation.get("genome_build") or "unavailable",
            8,
        ))
        lines.extend(_field(
            "count",
            "Declared contigs",
            format_metric_count(header_validation.get("declared_contig_count")),
            8,
        ))
    if not consolidated_outcome:
        lines.extend(_field(
            "count", "Total variants", format_metric_count(raw["num_records"]), 8,
        ))
    if header_validation:
        required_fields = list(header_validation.get("required_fields") or ())
        required_count = header_validation.get("required_field_count")
        lines.extend(_field(
            (
                "success"
                if header_validation.get("status") == "passed"
                else "loss"
            ),
            "VCF header field contract",
            "%s · %s required INFO/FORMAT fields declared"
            % (
                str(header_validation.get("status", "unavailable")).upper(),
                format_metric_count(required_count),
            ),
            8,
        ))
        lines.extend(_field(
            "info",
            "Required declared fields",
            ", ".join(required_fields) if required_fields else "unavailable",
            8,
        ))
    if provenance:
        provenance_status = provenance.get("status", "not_checked")
        lines.extend(_field(
            "success" if provenance_status == "available" else "info",
            "PostGWAS scientific provenance",
            provenance_status.replace("_", " "),
            8,
        ))
        for label, key in (
            ("Allele-frequency source", "af_source"),
            ("Allele-frequency meaning", "af_input_type"),
            ("Imputation quality score source", "info_source"),
            ("Imputation quality score interpretation", "info_interpretation"),
            ("Imputation quality score output field", "info_output_field"),
        ):
            if provenance_values.get(key):
                lines.extend(_field("info", label, provenance_values[key], 8))
    lines.extend([
        "",
        screen_line(
            "analysis",
            "%d. %s" % (
                profile_section_number,
                (
                    "Profile raw merged GWAS-VCF"
                    if include_pre_vcf
                    else "Profile input GWAS-VCF"
                ),
            ),
            indent=6,
        ),
    ])
    if aggregation:
        lines.extend(_field(
            "info",
            "Aggregation",
            "%s temporary-table scans using %s; Polars %s"
            % (
                format_metric_count(aggregation.get("temporary_table_scans")),
                aggregation.get("streaming_collection_api", "unavailable"),
                aggregation.get("polars_version", "unavailable"),
            ),
            8,
        ))
    if not consolidated_outcome:
        lines.extend(_field("count", "SNPs", format_metric_count(raw["num_snps"]), 8))
        lines.extend(_field(
            "count", "Indels / other variants",
            format_metric_count(raw["num_non_snps"]), 8,
        ))
    lines.extend(_field("analysis", "Transition / transversion", _ratio(raw["ts_tv_ratio"]), 8))
    lines.append("")
    lines.append(screen_line("analysis", "Effective sample-size distribution", indent=10))
    lines.extend(_field(
        "count", "Usable %s" % format_neff,
        format_metric_count(raw["effective_sample_size_available"]), 12,
    ))
    lines.extend(_field(
        metric_warning_kind(raw["effective_sample_size_missing_or_invalid"]),
        "Missing or invalid %s" % format_neff,
        format_metric_count(raw["effective_sample_size_missing_or_invalid"]), 12,
    ))
    for label, key in (
        ("Minimum", "effective_sample_size_minimum"),
        ("Maximum", "effective_sample_size_maximum"),
        ("Mean", "effective_sample_size_mean"),
        ("Sample standard deviation", "effective_sample_size_standard_deviation"),
        (
            "Upper outlier threshold (mean + %g SD)"
            % assessment["sample_size_outlier_standard_deviations"],
            "effective_sample_size_outlier_threshold",
        ),
    ):
        lines.extend(_field("analysis", label, _number(raw[key]), 12))
    lines.extend(_field(
        "analysis",
        "Upper-tail diagnostic count",
        format_metric_count(raw["effective_sample_size_above_outlier_threshold"]), 12,
    ))
    lines.extend(_field(
        "analysis",
        "Low-Neff reference (raw q=%.3f)"
        % assessment["sample_size_reference_quantile"],
        _number(raw["effective_sample_size_reference_quantile_value"]),
        12,
    ))
    lines.extend(_field(
        "analysis",
        "Low-Neff threshold (%.2f%% of reference)"
        % (100.0 * assessment["sample_size_minimum_fraction_of_reference"]),
        _number(raw["effective_sample_size_minimum_threshold"]),
        12,
    ))
    lines.extend(_field(
        metric_warning_kind(
            raw["effective_sample_size_below_minimum_threshold"]
        ),
        "Below low-Neff threshold",
        "%s (%s of usable values)"
        % (
            format_metric_count(
                raw["effective_sample_size_below_minimum_threshold"]
            ),
            format_metric_percent(
                raw["effective_sample_size_below_minimum_threshold"],
                raw["effective_sample_size_available"],
            ),
        ),
        12,
    ))
    lines.append("")
    lines.append(screen_line("genetic", "Frequency and imputation fields", indent=10))
    for label, key in (
        ("Missing %s" % format_af, "format_af_missing"),
        ("Missing %s" % format_info, "format_si_missing"),
        ("Missing study AF (%s)" % study_info_af, "study_af_missing"),
        ("Missing %s" % external_info_af, "external_af_missing"),
        ("Study/reference AF pairs", "af_comparable"),
        ("|%s − %s| > %s" % (study_info_af, external_info_af, cutoff),
         "af_difference_above_cutoff"),
    ):
        if consolidated_outcome and key in {
            "study_af_missing", "external_af_missing",
            "af_comparable", "af_difference_above_cutoff",
        }:
            continue
        value = raw[key]
        kind = (
            metric_warning_kind(value)
            if "Missing" in label or key == "af_difference_above_cutoff"
            else "count"
        )
        lines.extend(_field(kind, label, format_metric_count(value), 12))

    lines.extend([
        "",
        screen_line(
            "analysis", "%d. QC conditions assessed on the input GWAS-VCF"
            % (validation_section_number + 2),
            indent=6,
        ),
        screen_field(
            "info", "Assessment basis",
            "Every input record is tested against every active condition. Rule "
            "counts may overlap and must not be added together"
            if consolidated_outcome else
            "all %s input variants are tested against every active condition. Rule "
            "counts may overlap and must not be added together"
            % format_metric_count(raw["num_records"]),
            indent=8, label_width=_qc_label_width(8),
        ),
    ])
    for rule in assessment["rules"]:
        lines.extend([
            "",
            screen_line(
                "analysis",
                "Rule %d · %s" % (rule["number"], rule["label"]),
                indent=10,
            ),
        ])
        lines.extend(_field("info", "Condition", rule["criterion"], 12))
        lines.extend(_field("info", "Category", rule["category"], 12))
        lines.extend(_field("info", "Purpose", rule["purpose"], 12))
        lines.extend(_field(
            "loss" if rule["failed_raw"] else "success",
            "Flagged by this rule",
            "%s (%s of input)"
            % (
                format_metric_count(rule["failed_raw"]),
                format_metric_percent(rule["failed_raw"], raw["num_records"]),
            ),
            12,
        ))
        lines.extend(_field(
            "analysis", "Unique to this rule",
            format_metric_count(rule["unique_only_raw"]), 12,
        ))
        lines.extend(_field(
            "analysis", "Also matched another rule",
            format_metric_count(rule["overlap_raw"]), 12,
        ))
        for detail in rule["details"]:
            decision = "flagged by QC rules"
            if detail["decision"] == "retain_by_configured_policy":
                decision = "not flagged under this rule"
            lines.extend(_field(
                (
                    "loss"
                    if detail["matched_raw"]
                    and detail["decision"] == "exclude_from_virtual_subset"
                    else "info"
                ),
                detail["label"],
                "%s (%s of input); %s"
                % (
                    format_metric_count(detail["matched_raw"]),
                    format_metric_percent(
                        detail["matched_raw"], raw["num_records"],
                    ),
                    decision,
                ),
                12,
            ))

    if assessment.get("inactive_rules"):
        lines.extend([
            "",
            screen_line("info", "Inactive QC conditions", indent=10),
        ])
        for inactive in assessment["inactive_rules"]:
            lines.extend(_field(
                "info", inactive["label"], inactive["reason"], 12,
            ))

    if consolidated_outcome:
        return lines

    retained_percent = 100.0 * assessment["retained_fraction"]
    lines.extend([
        "",
        screen_line(
            "success", "%d. QC assessment results"
            % (validation_section_number + 3), indent=6,
        ),
        screen_field(
            "info", "Meaning of QC-passed", assessment["definition"],
            indent=8, label_width=_qc_label_width(8),
        ),
        screen_field(
            "decision", "Combined decision",
            "All %s active conditions are applied to every assessed variant. "
            "A variant passes QC when it meets every condition."
            % format_metric_count(assessment["active_rule_count"]),
            indent=8, label_width=_qc_label_width(8),
        ),
    ])
    lines.extend(_field(
        "count", "Input GWAS-VCF variants", format_metric_count(raw["num_records"]), 8,
    ))
    lines.extend(_field(
        "success", "QC-passed variants",
        "%s (%.2f%% of input)"
        % (format_metric_count(passed["num_records"]), retained_percent),
        8,
    ))
    lines.extend(_field(
        "loss", "Variants flagged by QC rules",
        format_metric_count(assessment["excluded_total"]),
        8,
    ))
    lines.extend(_field(
        "analysis", "Unique to one condition",
        format_metric_count(assessment["unique_rule_only_total"]),
        8,
    ))
    lines.extend(_field(
        "analysis", "Matched multiple conditions",
        format_metric_count(assessment["overlap_variants"]),
        8,
    ))
    lines.extend(_field(
        "success", "Count reconciliation",
        "%s input = %s passing QC rules + %s flagged by QC rules" % (
            format_metric_count(raw["num_records"]),
            format_metric_count(passed["num_records"]),
            format_metric_count(assessment["excluded_total"]),
        ),
        8,
    ))
    lines.extend([
        "",
        screen_line("genetic", "Metrics for variants passing QC rules", indent=10),
    ])
    for kind, label, value in qc_passed_metric_fields(assessment):
        lines.extend(_field(kind, label, value, 12))
    lines.extend(_field(
        "info", "QC-passed VCF", "not created; use the unchanged input GWAS-VCF",
        8,
    ))
    for kind, label, filename in qc_report_file_fields(assessment):
        lines.extend(_field(kind, label, filename, 8))
    return lines


def qc_summary_lines(
    assessment: dict[str, Any],
    *,
    pre_vcf: dict[str, Any] | None = None,
    title: str = "GWAS-VCF quality-control summary",
    label_width: int | None = None,
    consolidated_outcome: bool = False,
) -> list[str]:
    """Render QC fields in one configured value column at every hierarchy."""
    if label_width is not None and int(label_width) < 1:
        raise ValueError("label_width must be a positive integer")
    token = _QC_TERMINAL_LABEL_WIDTH.set(
        None if label_width is None else int(label_width)
    )
    try:
        return _render_qc_summary_lines(
            assessment, pre_vcf=pre_vcf, title=title,
            consolidated_outcome=consolidated_outcome,
        )
    finally:
        _QC_TERMINAL_LABEL_WIDTH.reset(token)


def _summary_card_options(label_width: int | None) -> dict[str, int]:
    if label_width is not None and int(label_width) < 1:
        raise ValueError("label_width must be a positive integer")
    return {} if label_width is None else {"label_width": int(label_width)}


def qc_input_validation_screen_lines(
    evidence: Mapping[str, Any],
    *,
    label_width: int | None = None,
    include_total: bool = True,
) -> list[str]:
    """Render validation using the filtering module's screen hierarchy."""
    card_options = _summary_card_options(label_width)
    raw = evidence.get("raw") or {}
    fields = evidence.get("field_labels") or {}
    header = evidence.get("vcf_header_validation") or {}
    provenance = evidence.get("vcf_provenance") or {}
    provenance_values = provenance.get("values") or {}
    header_passed = header.get("status") == "passed"
    provenance_available = provenance.get("status") == "available"
    score_source = provenance_values.get("info_source") or (
        "source not declared in VCF provenance"
    )
    card_fields = [
        (
            "info",
            "Input VCF",
            os.path.basename(str(evidence.get("raw_vcf") or "unavailable")),
        ),
        (
            "genetic",
            "Genome build",
            header.get("genome_build")
            or evidence.get("genome_build")
            or "unavailable",
        ),
        (
            "count",
            "Declared contigs",
            format_metric_count(header.get("declared_contig_count")),
        ),
    ]
    if include_total:
        card_fields.append((
            "count", "Total variants", format_metric_count(raw.get("num_records")),
        ))
    card_fields.extend([
        (
            "success" if header_passed else "warning",
            "Header contract",
            "%s · %s/%s required INFO/FORMAT fields declared"
            % (
                str(header.get("status") or "unavailable").upper(),
                format_metric_count(header.get("required_field_count")),
                format_metric_count(header.get("required_field_count")),
            ),
        ),
        (
            "success" if provenance_available else "info",
            "Field provenance",
            str(provenance.get("status") or "not checked").replace(
                "_", " ",
            ).upper(),
        ),
        (
            "genetic",
            "Allele-frequency fields",
            "%s for MAF; %s versus %s"
            % (
                fields.get("study_format_af", "unavailable"),
                fields.get("study_info_af", "unavailable"),
                fields.get("external_info_af", "unavailable"),
            ),
        ),
        (
            "analysis",
            "Imputation quality score",
            "%s · %s"
            % (fields.get("imputation_format", "unavailable"), score_source),
        ),
    ])
    card_fields = consolidate_validation_fields(card_fields)
    flush_file_validation_display()
    if not card_fields:
        return []
    lines = screen_summary_card(
        "success" if header_passed else "warning",
        "Input VCF validation",
        card_fields,
        title_indent=4,
        field_indent=8,
        **card_options,
    )
    lines.insert(2, "")
    lines.append("")
    return lines


def qc_rules_applied_screen_lines(
    rule_contract: Mapping[str, Any],
    *,
    label_width: int | None = None,
) -> list[str]:
    """Render the QC assessment plan with the shared action-plan formatter."""
    _summary_card_options(label_width)
    decision_plan = list(rule_contract.get("decision_plan") or ())
    if not decision_plan:
        decision_plan = [
            {
                "action": (
                    "EXCLUDE"
                    if detail.get("decision") == "exclude_from_virtual_subset"
                    else "KEEP"
                ),
                "label": detail.get("label") or "Unnamed QC condition",
            }
            for rule in rule_contract.get("rules") or ()
            for detail in rule.get("details") or ()
        ]

    inactive_labels = [
        str(rule.get("label") or rule.get("key") or "unknown rule")
        for rule in rule_contract.get("inactive_rules") or ()
    ]
    return render_action_plan(
        "QC assessment plan · conditions evaluated independently",
        decision_plan,
        empty_message="No QC exclusion condition is active",
        footer=(
            (
                "info",
                "EXCLUDE flags variants in the QC report. "
                "Flagged variants remain in the VCF.",
            ),
            (
                "info",
                "Inactive optional rules · %s"
                % (", ".join(inactive_labels) if inactive_labels else "none"),
            ),
        ),
    ).split("\n")


def qc_rule_results_screen_lines(
    assessment: Mapping[str, Any],
    *,
    label_width: int | None = None,
) -> list[str]:
    """Render independent QC outcomes using filtering-style rule groups."""
    card_options = _summary_card_options(label_width)
    resolved_label_width = card_options.get(
        "label_width", SUMMARY_CARD_LABEL_WIDTH,
    )
    separator_column = (
        8 + cell_len(SYMBOLS["count"]) + 2 + resolved_label_width
    )
    raw_total = (assessment.get("raw") or {}).get("num_records")
    rules = list(assessment.get("rules") or ())
    lines = screen_section_lines("analysis", "QC results by rule")
    current_group = None
    for index, rule in enumerate(rules):
        group = str(
            rule.get("display_group")
            or rule.get("category")
            or "QC rule"
        )
        group_kind = str(rule.get("display_group_kind") or "analysis")
        if group_kind not in SYMBOLS:
            group_kind = "analysis"
        if group != current_group:
            lines.extend((screen_line(group_kind, group, indent=8), ""))
            current_group = group

        failed = int(rule.get("failed_raw") or 0)
        variant_word = "variant" if failed == 1 else "variants"
        lines.extend((
            screen_line(
                "loss" if failed else "success",
                str(rule.get("label") or rule.get("key") or "QC rule"),
                indent=12,
            ),
            screen_line(
                "info",
                "%s %s failed this rule (%s of input):"
                % (
                    format_metric_count(failed),
                    variant_word,
                    format_metric_percent(failed, raw_total),
                ),
                indent=16,
            ),
            "%s• %s failed only this QC rule"
            % (" " * 20, format_metric_count(rule.get("unique_only_raw"))),
            "%s• %s also failed one or more other QC rules"
            % (" " * 20, format_metric_count(rule.get("overlap_raw"))),
        ))
        details = list(rule.get("details") or ())
        if details:
            lines.append(
                "%s• Trigger counts: %s"
                % (
                    " " * 20,
                    " · ".join(
                        "%s (%s)"
                        % (
                            detail.get("label")
                            or detail.get("key")
                            or "Trigger",
                            format_metric_count(detail.get("matched_raw")),
                        )
                        for detail in details
                    ),
                )
            )
        if index < len(rules) - 1:
            lines.append("")

    inactive = list(assessment.get("inactive_rules") or ())
    if inactive:
        lines.extend(("", screen_line("info", "Inactive QC rules", indent=8)))
        lines.extend(
            screen_field(
                "info",
                str(rule.get("label") or rule.get("key") or "QC rule"),
                rule.get("reason") or "inactive by configuration",
                indent=12,
                separator_column=separator_column,
            )
            for rule in inactive
        )
    return lines


def qc_final_screen_lines(
    assessment: Mapping[str, Any],
    *,
    label_width: int | None = None,
) -> list[str]:
    """Render the filtering-style final QC summary after report publication."""
    card_options = _summary_card_options(label_width)
    resolved_label_width = card_options.get(
        "label_width", SUMMARY_CARD_LABEL_WIDTH,
    )
    raw = assessment["raw"]
    passed = assessment["qc_passed"]
    reports = assessment.get("reports") or {}
    raw_total = raw.get("num_records")
    passed_total = passed.get("num_records")
    excluded_total = assessment.get("excluded_total")

    low_neff = raw.get("effective_sample_size_below_minimum_threshold")
    missing_neff = raw.get("effective_sample_size_missing_or_invalid")
    lines = [
        "",
        screen_line("analysis", "GWAS-VCF quality-control summary", indent=4),
        "",
        screen_field(
            "info", "Dataset", assessment.get("dataset_id") or "unavailable",
            indent=8, label_width=resolved_label_width,
        ),
        screen_field(
            "genetic", "Genome build",
            assessment.get("genome_build") or "unavailable",
            indent=8, label_width=resolved_label_width,
        ),
        screen_field(
            "info", "Assessment method",
            "Every active QC rule is evaluated independently. A variant passes QC "
            "when no active rule flags it.",
            indent=8, label_width=resolved_label_width,
        ),
    ]
    lines.extend(qc_rule_results_screen_lines(
        assessment, label_width=label_width,
    ))

    lines.extend(screen_section_lines("count", "QC variant counts"))
    lines.extend((
        screen_field(
            "analysis", "Variants failing two or more QC rules",
            format_metric_count(assessment.get("overlap_variants")),
            indent=8, label_width=resolved_label_width,
        ),
        screen_field(
            "loss" if excluded_total else "success",
            "Variants flagged by QC rules", format_metric_count(excluded_total),
            indent=8, label_width=resolved_label_width,
        ),
        screen_field(
            "success" if assessment.get("accounting_balanced") else "error",
            "QC count reconciliation",
            "%s passed + %s flagged %s %s input"
            % (
                format_metric_count(passed_total),
                format_metric_count(excluded_total),
                "=" if assessment.get("accounting_balanced") else "!=",
                format_metric_count(raw_total),
            ),
            indent=8, label_width=resolved_label_width,
        ),
    ))

    lines.extend(screen_section_lines("analysis", "Saved reports"))
    for kind, label, key in (
        ("info", "Metric report", "summary"),
        ("info", "Rule report", "rules"),
        ("info", "Assessment JSON", "json"),
        ("success", "Summary CSV", "csv"),
        ("success", "Detailed HTML report", "html"),
    ):
        value = reports.get(key)
        if value:
            lines.append(screen_field(
                kind, label, os.path.basename(str(value)),
                indent=8, label_width=resolved_label_width,
            ))

    retained_fraction = assessment.get("retained_fraction")
    retained_percent = (
        "unavailable"
        if retained_fraction is None
        else "%.2f%%" % (100.0 * float(retained_fraction))
    )
    lines.extend(screen_section_lines("count", "QC assessment results"))
    lines.extend((
        screen_field(
            "count", "Input GWAS-VCF", format_metric_count(raw_total),
            indent=8, label_width=resolved_label_width,
        ),
        screen_field(
            "count", "Variants passing QC rules", format_metric_count(passed_total),
            indent=8, label_width=resolved_label_width,
        ),
        screen_field(
            "success", "Percentage passing QC rules", retained_percent,
            indent=8, label_width=resolved_label_width,
        ),
        screen_field(
            (
                "warning"
                if int(low_neff or 0) or int(missing_neff or 0)
                else "success"
            ),
            "Effective sample size",
            "%s usable · %s missing/invalid · %s below %s"
            % (
                format_metric_count(raw.get("effective_sample_size_available")),
                format_metric_count(missing_neff),
                format_metric_count(low_neff),
                _number(raw.get("effective_sample_size_minimum_threshold")),
            ),
            indent=8, label_width=resolved_label_width,
        ),
        screen_field(
            "info", "VCF output", "unchanged · no filtered VCF created",
            indent=8, label_width=resolved_label_width,
        ),
        "",
    ))
    return lines


def qc_summary_screen_lines(
    assessment: Mapping[str, Any],
    *,
    label_width: int | None = None,
) -> list[str]:
    """Render validation, plan, and final summary when stages are not visible."""
    _summary_card_options(label_width)
    lines = qc_input_validation_screen_lines(
        assessment, label_width=label_width,
    )
    lines.extend(qc_rules_applied_screen_lines(
        assessment, label_width=label_width,
    ))
    lines.extend(qc_final_screen_lines(
        assessment, label_width=label_width,
    ))
    return lines


def qc_summary_csv_records(
    assessment: Mapping[str, Any],
) -> list[dict[str, Any]]:
    """Return one outcome row for the assessed dataset."""
    input_count = assessment["raw"]["num_records"]
    passed_count = assessment["qc_passed"]["num_records"]
    return [{
        "dataset_id": assessment.get("dataset_id"),
        "genome_build": assessment.get("genome_build"),
        "input_variants": input_count,
        "passed_all_checks": passed_count,
        "failed_at_least_one_check": assessment.get("excluded_total"),
        "percent_passed": 100 * passed_count / input_count if input_count else None,
        "failed_multiple_checks": assessment.get("overlap_variants"),
    }]


def qc_metric_records(assessment: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Pair input and passing values without changing the stored metric units."""
    return [
        {
            "metric_group": group,
            "metric": label,
            "all_input_variants": assessment["raw"].get(key),
            "variants_passing_all_checks": assessment["qc_passed"].get(key),
        }
        for group, metrics in _QC_METRICS
        for key, label in metrics
    ]


def qc_rule_records(assessment: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Report overall failures separately from observed reason counts."""
    records = []
    for rule in assessment.get("rules") or ():
        rule_label = _QC_RULE_TITLES.get(rule["key"], rule["label"])
        common = {"rule": rule_label, "pass_condition": _rule_condition(rule)}
        records.append({
            **common,
            "row_type": "rule",
            "action": _decision_label(rule["decision"]),
            "percent_of_input": 100 * rule["failed_fraction_raw"]
            if rule.get("failed_fraction_raw") is not None else None,
            "variant_count": rule["failed_raw"],
            "failed_only_this_check": rule["unique_only_raw"],
            "also_failed_another_check": rule["overlap_raw"],
        })
        for detail in rule.get("details") or ():
            matches = detail["matched_raw"]
            action = detail["decision"]
            fraction = detail.get("matched_fraction_raw")
            records.append({
                **common,
                "row_type": "reason",
                "reason": _reason_label(assessment, rule, detail),
                "action": _decision_label(action),
                "variant_count": matches,
                "percent_of_input": 100 * fraction if fraction is not None else None,
            })
    records.extend({
        "row_type": "inactive_rule",
        "rule": _QC_RULE_TITLES.get(rule["key"], rule["label"]),
        "reason": rule["reason"],
        "action": "Inactive",
    } for rule in assessment.get("inactive_rules") or ())
    return records


def _reason_label(
    assessment: Mapping[str, Any], rule: Mapping[str, Any], detail: Mapping[str, Any],
) -> str:
    label = detail["label"]
    if rule["key"] == "external_af_concordance" and detail["key"] == "missing_reference":
        return "Reference allele frequency missing"
    if rule["key"] == "significance":
        tag = (assessment.get("field_labels") or {}).get("log_pvalue_format")
        if tag:
            return label.replace(tag, "−log₁₀(p)")
    return label


def _rule_condition(rule: Mapping[str, Any]) -> str:
    criterion = str(rule.get("criterion") or "").replace(
        "exclude from the virtual subset", "fail this check",
    ).replace("retain in the virtual subset", "pass this check")
    if rule["key"] == "mhc_region":
        return "Outside " + criterion
    if rule["key"] == "palindromic_variants":
        return "Exclude " + criterion
    return criterion


def _html_value(value: Any) -> str:
    if value is None or value == "":
        return "Not available"
    if value is True:
        return "Yes"
    if value is False:
        return "No"
    if isinstance(value, int):
        return f"{value:,}"
    if isinstance(value, float):
        return f"{value:,.8g}"
    if isinstance(value, (dict, list, tuple)):
        return json.dumps(value, ensure_ascii=False, sort_keys=True)
    return str(value)


def _html_cell(value: Any) -> str:
    return escape(_html_value(value))


def _html_table(
    headers: Sequence[str], rows: Sequence[Sequence[Any]],
) -> str:
    heading = "".join(
        '<th scope="col">%s</th>' % escape(label) for label in headers
    )
    body = "".join(
        "<tr>%s</tr>" % "".join(
            "<td>%s</td>" % _html_cell(value) for value in row
        )
        for row in rows
    )
    if not rows:
        body = '<tr><td colspan="%d" class="muted">No rows</td></tr>' % len(
            headers
        )
    return (
        '<div class="table-wrap"><table><thead><tr>%s</tr></thead>'
        '<tbody>%s</tbody></table></div>' % (heading, body)
    )


def _html_key_values(
    rows: Sequence[tuple[str, Any]], *, path_labels: Sequence[str] = (),
) -> str:
    paths = set(path_labels)
    body = "".join(
        '<tr><th scope="row">%s</th><td>%s</td></tr>'
        % (
            escape(label),
            render_html_path(value) if label in paths else _html_cell(value),
        )
        for label, value in rows
    )
    return (
        '<div class="table-wrap"><table class="key-value"><tbody>%s</tbody>'
        '</table></div>' % body
    )


_QC_HTML_STYLES = """
:root{
  --ink:#172b3a;--muted:#536777;--line:#d8e2e8;--panel:#fff;
  --canvas:#f3f6f8;--brand:#165c64;
}
*{box-sizing:border-box}
html{scroll-padding-top:20px}
body{margin:0;background:var(--canvas);color:var(--ink);font:15px/1.65 system-ui,sans-serif}
a{color:#165b8c;text-underline-offset:3px}
a:focus-visible,summary:focus-visible{outline:3px solid #126f86;outline-offset:3px}
.page-header{
  padding:32px max(24px,calc((100vw - 1280px)/2));color:#fff;
  background:#173e4c;border-bottom:5px solid #6fc6bd;
}
.page-header h1{margin:0;font-size:clamp(24px,3.4vw,40px);line-height:1.2}
.page-header .lede{margin:12px 0 0;color:#e0edf0;overflow-wrap:anywhere}
.container{max-width:1280px;margin:auto;padding:24px 24px 48px}
.section-nav{
  padding:14px 20px;background:#edf5f5;border:1px solid #c7dfdf;border-radius:8px;
}
.section-nav ul{display:flex;flex-wrap:wrap;gap:6px 24px;margin:0;padding:0;list-style:none}
.report-section{
  margin:20px 0;padding:20px;background:var(--panel);
  border:1px solid var(--line);border-radius:9px;
}
.report-section>h2{
  margin:0 0 14px;padding-bottom:10px;border-bottom:2px solid #a6cfce;
  font-size:clamp(20px,2.5vw,24px);line-height:1.3;
}
.section-note,.muted{color:var(--muted)}
.section-note{margin:0 0 12px}
.metrics{display:grid;grid-template-columns:repeat(auto-fit,minmax(155px,1fr));gap:12px;margin:16px 0}
.metric{padding:14px;border:1px solid var(--line);border-top:3px solid var(--brand);border-radius:7px;background:#fbfdfd}
.metric-label{font-size:13px;font-weight:700;color:var(--muted)}
.metric-value{font-size:24px;font-weight:750;font-variant-numeric:tabular-nums;overflow-wrap:anywhere}
.notice{padding:10px 14px;background:#eef5f9;border-left:4px solid #317798;border-radius:5px}
details{margin:12px 0;border:1px solid var(--line);border-radius:7px;background:#fbfcfd}
summary{cursor:pointer;padding:8px 12px;font-weight:650}
details[open]>summary{border-bottom:1px solid var(--line)}
details>.table-wrap,details>.section-note{margin:10px}
.table-wrap{overflow:auto;max-width:100%;border:1px solid var(--line);border-radius:7px;margin:10px 0}
table{width:100%;border-collapse:collapse;background:#fff}
th,td{padding:9px 12px;border-bottom:1px solid var(--line);text-align:left;vertical-align:top;overflow-wrap:anywhere;font-variant-numeric:tabular-nums}
thead th{background:#edf3f6;font-size:13px}
tbody tr:last-child>*{border-bottom:0}
.key-value th{width:34%;background:#f8fafb;color:#445c6c;font-weight:650}
.path{overflow-wrap:anywhere}
@media(max-width:700px){
  .page-header{padding:24px 16px}.container{padding:14px 10px 32px}
  .report-section{padding:14px}
  .key-value th{width:42%}th,td{padding:7px 8px}
}
@media print{
  body,.page-header{background:#fff;color:var(--ink)}
  .page-header{padding:0;border:0}.page-header .lede{color:var(--muted)}
  .container{max-width:none;padding:0}.section-nav{display:none}
  .table-wrap{overflow:visible}
  details::details-content{display:block;content-visibility:visible}
  thead{display:table-header-group}
}
"""


def _decision_label(value: Any) -> str:
    return {
        "exclude_from_virtual_subset": "Fail this check",
        "retain_by_configured_policy": "Pass this check",
        "inactive": "Inactive",
    }.get(str(value), str(value).replace("_", " ").capitalize())


def _missing_policy_label(value: Any) -> str:
    return {
        "remove": "Fails this check if missing",
        "keep": "Passes this check if missing",
    }.get(str(value), _decision_label(value))


def _html_rule_results(assessment: Mapping[str, Any]) -> str:
    rows = []
    details = []
    inactive = []
    for title, rule_records in groupby(qc_rule_records(assessment), key=lambda row: row["rule"]):
        rule, *reasons = rule_records
        if rule["row_type"] == "inactive_rule":
            inactive.append((title, rule["reason"]))
            continue
        percentage = rule["percent_of_input"]
        rows.append((
            title, rule["pass_condition"], rule["variant_count"],
            None if percentage is None else f"{percentage:.4f}%",
            rule["failed_only_this_check"], rule["also_failed_another_check"],
        ))
        details.append(_html_disclosure(title + " — counts by reason", _html_table(
            ("Reason", "Variant count", "Action"),
            [(row["reason"], row["variant_count"], row["action"]) for row in reasons],
        )))
    return _html_table(
        ("Rule", "Pass condition", "Variants failing", "% of input",
         "Failed only this check", "Also failed another check"), rows,
    ) + "".join(details) + (
        _html_disclosure("Inactive checks", _html_table(("Rule", "Why inactive"), inactive))
        if inactive else ""
    )


def _html_variant_metrics(assessment: Mapping[str, Any]) -> str:
    return "".join(
        "<h3>%s</h3>%s" % (escape(group), _html_table(
            ("Metric", "All input variants", "Variants passing all checks"),
            [(row["metric"], row["all_input_variants"],
              row["variants_passing_all_checks"]) for row in rows],
        ))
        for group, rows in groupby(qc_metric_records(assessment), key=lambda row: row["metric_group"])
    )


def _html_main_finding(assessment: Mapping[str, Any]) -> str:
    largest = max(
        assessment.get("rules") or (), key=lambda rule: rule["failed_raw"], default=None,
    )
    if not largest or not largest["failed_raw"]:
        return ""
    count = format_metric_count(largest["failed_raw"])
    title = _QC_RULE_TITLES.get(largest["key"], largest["label"])
    failures = sorted(
        (
            detail for detail in largest.get("details") or ()
            if detail["decision"] == "exclude_from_virtual_subset" and detail["matched_raw"]
        ),
        key=lambda detail: detail["matched_raw"],
        reverse=True,
    )
    reasons = " · ".join(
        "%s (%s)" % (escape(_reason_label(assessment, largest, detail)), format_metric_count(detail["matched_raw"]))
        for detail in failures[:2]
    )
    return (
        '<p class="notice"><strong>%s</strong> had the most failures (%s variants). '
        'Pass condition: %s.%s</p>'
        % (
            escape(title), escape(count), escape(_rule_condition(largest).rstrip(".")),
            f'<br><span class="muted">{reasons}</span>' if reasons else "",
        )
    )


def _html_provenance(assessment: Mapping[str, Any]) -> str:
    provenance = assessment.get("vcf_provenance") or {}
    values = provenance.get("values") or {}
    rows = (
        ("Provenance status", provenance.get("status")),
        ("PostGWAS version", values.get("postgwas_version")),
        ("PostGWAS dataset", values.get("dataset_id")),
        ("VCF status", values.get("vcf_status")),
        ("Allele-frequency source", values.get("af_source")),
        ("Allele-frequency input column", values.get("af_input_column")),
        ("Allele-frequency meaning", values.get("af_input_type")),
        ("Allele-frequency decision", values.get("af_type_decision")),
        ("Allele-frequency harmonisation", values.get("af_harmonisation")),
        ("Allele-frequency output field", values.get("af_output_field")),
        ("Imputation quality score source", values.get("info_source")),
        ("Imputation quality score input column", values.get("info_input_column")),
        ("Imputation quality score interpretation", values.get("info_interpretation")),
        ("Imputation quality score output field", values.get("info_output_field")),
    )
    note = (
        "These values explain what the assessed AF and imputation-quality "
        "fields mean, including whether the score is a study measurement or "
        "an external proxy."
        if provenance.get("status") == "available"
        else "Complete scientific provenance was not available in the configured "
        "VCF metadata. Interpret the AF and score rules cautiously."
    )
    return '<p class="section-note">%s</p>%s' % (
        escape(note), _html_key_values(rows),
    )


def _html_disclosure(title: str, content: str) -> str:
    return "<details><summary>%s</summary>%s</details>" % (escape(title), content)


def render_qc_summary_html(assessment: Mapping[str, Any]) -> str:
    """Render a self-contained report from the reconciled assessment evidence."""
    raw = assessment["raw"]
    passed = assessment["qc_passed"]
    input_count = raw.get("num_records")
    retained = format_metric_percent(passed.get("num_records"), input_count, 4) if input_count else ""
    cards = (
        ("Input variants", format_metric_count(raw.get("num_records")), ""),
        ("Passed all checks", format_metric_count(passed.get("num_records")), retained + " of input" if retained else ""),
        ("Failed at least one check", format_metric_count(assessment.get("excluded_total")), ""),
    )
    metric_cards = '<div class="metrics">%s</div>' % "".join(
        '<div class="metric"><div class="metric-label">%s</div>'
        '<div class="metric-value">%s</div>%s</div>'
        % (escape(label), escape(value), f'<div class="muted">{escape(note)}</div>' if note else "")
        for label, value, note in cards
    )
    header = assessment.get("vcf_header_validation") or {}
    input_validation_rows = (
        ("Input VCF", os.path.basename(str(assessment.get("raw_vcf") or ""))),
        ("Validation status", header.get("status")),
        ("Reference-frequency tag", assessment.get("external_af_name")),
    )
    header_rows = (
        ("Declared contigs", header.get("declared_contig_count")),
        ("Required field count", header.get("required_field_count")),
        ("Required declared fields", header.get("required_fields")),
        ("Declared INFO fields", header.get("declared_info_field_count")),
        ("Declared FORMAT fields", header.get("declared_format_field_count")),
    )
    policy = assessment.get("variant_qc_policy") or {}
    policy_rows = (
        ("Minimum −log10(P)", "Disabled" if policy.get("minimum_neglog10_p") is None else policy.get("minimum_neglog10_p")),
        ("Maximum −log10(P)", policy.get("maximum_neglog10_p")),
        ("Missing P-value decision", _missing_policy_label(policy.get("missing_pvalue_action"))),
        ("Minimum MAF", policy.get("maf_min")),
        ("Maximum MAF", policy.get("maf_max")),
        ("Missing study AF decision", _missing_policy_label(policy.get("missing_study_af_action"))),
        ("Missing reference AF decision", _missing_policy_label(policy.get("missing_reference_af_action"))),
        ("Minimum imputation quality score", policy.get("info_min")),
        ("Maximum imputation quality score",
         "Off" if policy.get("info_max") is None else policy["info_max"]),
        ("Missing imputation quality score decision", _missing_policy_label(policy.get("missing_info_action"))),
        ("Maximum absolute AF difference", policy.get("maximum_af_difference")),
        ("Include indels/non-SNPs", policy.get("include_indels")),
        ("Multiallelic site policy", policy.get("remove_multiallelic")),
        ("Exclude frequency-ambiguous palindromic SNPs", policy.get("remove_palindromic")),
        ("Palindromic AF interval", "%s–%s" % (policy.get("palindromic_lower"), policy.get("palindromic_upper"))),
        ("Exclude configured MHC region", policy.get("remove_mhc")),
        ("Neff benchmark quantile", assessment.get("sample_size_reference_quantile")),
        ("Minimum fraction of Neff benchmark", assessment.get("sample_size_minimum_fraction_of_reference")),
        ("High-Neff standard deviation multiplier", assessment.get("sample_size_outlier_standard_deviations")),
        ("MHC interval", "%s:%s–%s" % (policy.get("mhc_chromosome"), policy.get("mhc_start"), policy.get("mhc_end")) if policy.get("remove_mhc") else "Inactive"),
    )
    fields = assessment.get("field_labels") or {}
    field_rows = (
        ("Study AF used for concordance", fields.get("study_info_af")),
        ("Reference AF used for concordance", fields.get("external_info_af")),
        ("Study AF used for MAF/palindromic rules", fields.get("study_format_af")),
        ("Imputation quality score", fields.get("imputation_format")),
        ("Association −log10(P)", fields.get("log_pvalue_format")),
        ("Effective sample size", fields.get("effective_sample_size_format")),
    )
    aggregation = assessment.get("aggregation") or {}
    execution_rows = (
        ("Aggregation strategy", aggregation.get("aggregation_strategy")),
        ("Temporary-table scans", aggregation.get("temporary_table_scans")),
        ("Streaming collection API", aggregation.get("streaming_collection_api")),
        ("Polars version", aggregation.get("polars_version")),
        ("Requested threads", aggregation.get("requested_threads")),
        ("Effective Polars threads", aggregation.get("polars_thread_pool_size")),
        ("Thread budget enforced", aggregation.get("thread_budget_enforced")),
    )
    reports = assessment.get("reports") or {}
    output_rows = (
        ("Input GWAS-VCF", assessment.get("raw_vcf")),
        ("Variant metrics TSV", reports.get("summary")),
        ("QC rule results TSV", reports.get("rules")),
        ("Assessment JSON", reports.get("json")),
        ("QC summary CSV", reports.get("csv")),
    )
    sections = (
        (
            "overview", "QC outcome",
            metric_cards + _html_main_finding(assessment)
            + '<p class="section-note">The input VCF stays intact.</p>',
        ),
        (
            "rules", "Results by QC rule",
            '<p class="section-note">%s variants failed more than one check. '
            'Count each variant once in the overall outcome.</p>'
            % _html_cell(assessment.get("overlap_variants")) + _html_rule_results(assessment),
        ),
        (
            "comparison", "Variant metrics",
            '<p class="section-note">Effective sample size diagnostics are descriptive.</p>'
            + _html_variant_metrics(assessment),
        ),
        (
            "input", "Input validation and data sources",
            _html_key_values(input_validation_rows)
            + _html_provenance(assessment)
            + _html_disclosure("VCF header fields", _html_key_values(header_rows))
            + _html_disclosure("VCF fields used for QC", _html_key_values(field_rows)),
        ),
        (
            "settings", "Run settings and files",
            _html_key_values(output_rows, path_labels=tuple(label for label, _ in output_rows))
            + _html_disclosure("QC settings", _html_key_values(policy_rows))
            + _html_disclosure("Execution details", _html_key_values(execution_rows)),
        ),
    )
    navigation = "".join(
        '<li><a href="#%s">%s</a></li>' % (section_id, escape(title))
        for section_id, title, _ in sections
    )
    content = "".join(
        '<section class="report-section" id="%s"><h2>%s</h2>%s</section>'
        % (section_id, escape(title), body)
        for section_id, title, body in sections
    )
    dataset = escape(str(assessment.get("dataset_id") or "Dataset"))
    build = escape(str(assessment.get("genome_build") or "Unknown build"))
    return """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>%s — PostGWAS QC Summary</title>
<style>%s</style>
</head>
<body>
<header class="page-header">
  <h1>GWAS-VCF QC Summary</h1>
  <p class="lede">%s · %s</p>
</header>
<main class="container">
<nav class="section-nav" aria-label="Report sections"><ul>%s</ul></nav>
%s
</main>
</body>
</html>
""" % (dataset, _QC_HTML_STYLES, dataset, build, navigation, content)


__all__ = [
    "QC_SUMMARY_COLUMNS",
    "format_metric_count",
    "format_metric_percent",
    "metric_available",
    "metric_warning_kind",
    "qc_final_screen_lines",
    "qc_input_validation_screen_lines",
    "qc_rule_results_screen_lines",
    "qc_rules_applied_screen_lines",
    "qc_summary_csv_records",
    "qc_summary_lines",
    "qc_summary_screen_lines",
    "render_qc_summary_html",
]
