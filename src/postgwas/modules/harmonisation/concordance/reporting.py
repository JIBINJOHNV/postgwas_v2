"""Shared terminal and HTML views of the GWAS–VCF comparison."""

from html import escape
from pathlib import Path

from postgwas.modules.harmonisation.html_report import (
    _data_table, _document, _key_value_table, _mapping_details, _output_links,
    _section, _status_badge,
)

TITLE = "Original GWAS summary statistics vs harmonised VCF"
SOURCE_HEADERS = ("Category", "Original GWAS", "Harmonised VCF")
METRIC_HEADERS = ("Statistic", "Compared", "Mismatched", "Missing in VCF")
MATCH_HEADING = "Statistics for chromosome, position and allele-pair matches"
MATCH_NOTE = (
    "Statistics use allele-aware matches after applying the supported orientations "
    "against VCF REF and ALT. Compared counts require values in both files. The "
    "validation verdict also counts missing VCF values when the GWAS value is usable."
)
GROUPS = (("SNVs", "snps", "snp"), ("Indels", "indels", "indel"),
          ("Other variants", "other_variants", "other"))
METRICS = (
    ("Effect size", "effect"), ("Standard error", "standard_error"),
    ("Allele frequency", "allele_frequency"), ("Z score", "z_score"),
    ("P value (−log₁₀ scale)", "p_value"),
)


def file_rows(dataset_id, context):
    return [
        ("Dataset", dataset_id),
        ("Original GWAS file", Path(context["input_file"]).name if context.get("input_file") else None),
        ("Original GWAS build", context.get("input_build")),
        ("Harmonised VCF file", Path(context["vcf"]).name if context.get("vcf") else None),
        ("Harmonised VCF build", context.get("genome_build")),
    ]


def variant_rows(summary):
    groups = summary["variant_types"]
    input_insertions = summary.get("input_insertions")
    input_deletions = summary.get("input_deletions")
    rows = [
        ("All records", summary["input_rows"], summary["vcf_records"]),
        ("Unique allele-aware variants", summary["input_unique_variants"], summary["vcf_unique_variants"]),
    ]
    for label, key, _ in GROUPS:
        values = groups[key]
        rows.append((label, values["input_unique_variants"], values["vcf_unique_variants"]))
        if key == "indels":
            rows.extend([
                ("  Insertions", input_insertions, summary.get("vcf_insertions")),
                ("  Deletions", input_deletions, summary.get("vcf_deletions")),
                ("  Direction unresolved", (
                    values["input_unique_variants"] - input_insertions - input_deletions
                    if input_insertions is not None and input_deletions is not None else None
                ), 0),
            ])
    rows.extend([
        ("Invalid records", summary["input_invalid_rows"], summary["vcf_invalid_rows"]),
        ("Duplicate records", summary["input_duplicate_rows"], summary["vcf_duplicate_records"]),
    ])
    return rows


def unmatched_rows(summary):
    return [
        ("All unique variants", summary["input_only_variants"], summary["vcf_only_variants"]),
        *((label, summary["variant_types"][key]["input_only_variants"],
           summary["variant_types"][key]["vcf_only_variants"]) for label, key, _ in GROUPS),
    ]


def position_rows(summary):
    position = summary["position_diagnostics"]
    return [
        ("Original GWAS positions", position["input_unmatched_positions"]),
        ("Harmonised VCF positions", position["vcf_unmatched_positions"]),
        ("Shared positions", position["shared_unmatched_positions"]),
    ]


def metric_groups(analysis, *, detailed=False):
    for title, group, _ in GROUPS:
        if not analysis.summary["variant_types"][group]["exact_matched_variants"]:
            continue
        rows = []
        for label, key in METRICS:
            values = analysis.metric_summary_by_variant_type[group][key]
            row = (
                label, values["observed"], values["observed"] - values["concordant"],
                values["missing_in_vcf"],
            )
            if detailed:
                row += tuple(values[field] for field in (
                    "concordant", "unavailable_in_input", "excluded_orientation",
                ))
            rows.append(row)
        yield title, rows


def render_comparison_report(analysis, context, reports, report_path, policies=None):
    summary = analysis.summary
    transitions = summary.get("matched_type_transitions")
    transition_rows = [
        (label, *(transitions.get(source, {}).get(target, 0) if transitions is not None else None for _, _, target in GROUPS))
        for label, _, source in GROUPS
    ]
    variant_body = (
        "<p>Unique variants use chromosome, minimally represented position and allele pair. "
        "VCF insertions and deletions use ALT length relative to REF. The input "
        "direction is assigned from allele-matched VCF indels. Other input indels "
        "remain unresolved. "
        "A dash indicates an unavailable count.</p>"
        + _data_table(SOURCE_HEADERS, variant_rows(summary), numeric_columns=(1, 2))
        + _key_value_table([
            ("Shared allele-aware variants", summary["matched_variants"]),
            ("Shared variants with different position or allele representation", summary.get("representation_changes")),
        ])
        + _data_table(("Category", "Only in GWAS", "Only in VCF"), unmatched_rows(summary), numeric_columns=(1, 2))
        + "<h3>Variant type among shared pairs</h3>"
        + _data_table(("Original GWAS type", *(f"VCF {label}" for label, _, _ in GROUPS)), transition_rows)
        + "<h3>Chromosome and position checks among allele-unmatched records</h3>"
        + _key_value_table(position_rows(summary))
    )
    metric_body = '<p>' + escape(MATCH_NOTE) + '</p>'
    metric_body += "".join(
        f"<h3>{escape(title)}</h3>" + _data_table(
            (*METRIC_HEADERS, "Agreed", "Unavailable in GWAS", "Orientation excluded"),
            rows, numeric_columns=range(1, 8),
        )
        for title, rows in metric_groups(analysis, detailed=True)
    )
    header = (
        '<header class="page-header"><p class="eyebrow">PostGWAS</p><h1>'
        + escape(TITLE) + "</h1></header>"
    )
    overview = _status_badge(analysis.status) + _key_value_table([
        *file_rows(context["dataset_id"], context),
        ("Variants with statistic mismatches", summary["value_mismatch_variants"]),
    ])
    reasons = summary.get("status_reasons", [])
    if reasons:
        overview += "<ul>" + "".join(f"<li>{escape(reason)}</li>" for reason in reasons) + "</ul>"
    details = (
        _mapping_details("Allele orientation and palindromic handling", {
            "Match types": summary["match_types"],
            "Comparison basis": summary["palindromic_comparison_basis"],
            "Palindromic variants compared": summary["palindromic_variants_compared"],
            "Palindromic variants excluded from orientation": summary["palindromic_variants_excluded_from_orientation"],
        })
        + _mapping_details("Position-only diagnostics", summary["position_diagnostics"])
        + _mapping_details("Position-only statistics", analysis.position_metric_summary_by_variant_type)
        + _mapping_details("Configured comparison tolerances and policies", policies or {})
        + _output_links(
            ((key.replace("_", " ").capitalize(), value) for key, value in reports.items()), report_path,
        )
    )
    return _document(
        TITLE, header, _section("Dataset and result", overview)
        + _section("1. Variant counts and matching", variant_body)
        + _section("2. " + MATCH_HEADING, metric_body)
        + _section("Diagnostics and downloads", details),
        provenance="Rendered from the GWAS–VCF comparison evidence.",
        footer="PostGWAS · GWAS–VCF comparison",
    )
