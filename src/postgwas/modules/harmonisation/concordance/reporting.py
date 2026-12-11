"""Shared terminal and HTML views of the GWAS–VCF comparison."""

from html import escape
from pathlib import Path

from postgwas.modules.harmonisation.html_report import (
    _data_table, _document, _href, _key_value_table, _mapping_details, _output_links,
    _section, _status_badge,
)

from .variant_details import DIALOG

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


def frequency_source_context(row, replacement):
    """Describe the actual selected GWAS frequency mapping."""
    external = row.external_eaf_file
    internal = row.effect_allele_frequency_column
    if replacement:
        source = "MAF replacement file"
    elif external:
        source = "External EAF file from sample sheet"
    elif internal:
        source = "GWAS summary-statistics column"
    else:
        source = "Unavailable"
    return {
        "gwas_frequency_source": source,
        "gwas_frequency_file": str(external) if external else None,
        "gwas_frequency_column": row.external_eaf_column if external else internal,
    }


def statistic_sources(context):
    frequency_source = context.get("gwas_frequency_source") or "Unavailable"
    frequency_parts = [frequency_source]
    if source_file := context.get("gwas_frequency_file"):
        frequency_parts.append(Path(source_file).name)
    if column := context.get("gwas_frequency_column"):
        frequency_parts.append(f"column {column}")
    effect_type = context.get("effect_type")
    effect = {
        "odds_ratio": "Odds ratio converted to log odds",
        "beta": "GWAS beta aligned to ALT",
    }.get(effect_type, "GWAS effect on the analysis scale")
    frequency_type = context.get("frequency_type")
    frequency = {
        "effect_allele_frequency": "Selected GWAS EAF aligned to ALT",
        "minor_allele_frequency": "Selected GWAS frequency folded to MAF",
    }.get(frequency_type, "Frequency scale unresolved; comparison unavailable")

    def vcf_field(key):
        field = context.get(f"vcf_{key.lower()}_field")
        if field and field.startswith("[%") and field.endswith("]") and field[2:-1].isidentifier():
            return f"FORMAT/{field[2:-1]}"
        return field or "Not recorded"

    def gwas_column(key, description):
        column = context.get(f"gwas_{key}_column")
        return f"{column} · {description}" if column else description

    frequency_target = vcf_field("AF")
    if frequency_type == "minor_allele_frequency":
        frequency_target += " folded to MAF"
    return [
        ("Effect size", gwas_column("effect", effect), vcf_field("ES")),
        ("Standard error", gwas_column("se", "GWAS SE aligned to the effect scale or derived where supported"), vcf_field("SE")),
        ("Allele frequency", frequency + " · " + " · ".join(frequency_parts), frequency_target),
        ("Z score", gwas_column("z", "GWAS Z from the supplied value or derived where supported"), vcf_field("EZ")),
        ("P value", gwas_column("p", "GWAS P expressed as −log₁₀(P)"), vcf_field("LP")),
    ]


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


def metric_groups(analysis, *, detailed=False, position=False):
    for title, group, _ in GROUPS:
        stats = (
            analysis.position_metric_summary_by_variant_type
            if position else analysis.metric_summary_by_variant_type
        )
        count = "unambiguous_position_pairs" if position else "exact_matched_variants"
        if not analysis.summary["variant_types"][group].get(count):
            continue
        rows = []
        for label, key in METRICS:
            values = stats[group][key]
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


def _metric_tables(analysis, linked_table, *, position=False):
    source = "same_position_matches" if position else "mismatches"
    kinds = {label: kind for label, _, kind in GROUPS}
    sections = []
    for title, values in metric_groups(analysis, detailed=True, position=position):
        rows = []
        cells = {}
        for index, (row, (_, metric)) in enumerate(zip(values, METRICS)):
            label, compared, mismatches, missing, *rest = row
            rate = f"{100 * mismatches / compared:.4g}%" if compared else None
            rows.append((label, compared, mismatches, rate, missing, *rest))
            prefix = f"{source}.{kinds[title]}.{metric}"
            for column, outcome, text in (
                (2, "mismatch", "mismatches"), (3, "mismatch", "mismatches"),
                (4, "missing", "missing VCF values"),
            ):
                cells[index, column] = (f"{prefix}.{outcome}", f"View {title} {label} {text}")
        sections.append(f"<h3>{escape(title)}</h3>" + linked_table(
            (*METRIC_HEADERS[:3], "Mismatch rate", METRIC_HEADERS[3], "Agreed",
             "Unavailable in GWAS", "Orientation excluded"), rows, cells,
        ))
    return "".join(sections)


def render_comparison_report(analysis, context, reports, report_path, policies=None, *, detail_pages=None):
    summary = analysis.summary
    detail_pages = detail_pages or {}

    def linked_table(headings, rows, cells):
        links = {
            cell: (_href(detail_pages[key], report_path), label)
            for cell, (key, label) in cells.items() if key in detail_pages
        }
        return _data_table(headings, rows, numeric_columns=range(1, len(headings)), cell_links=links)

    count_rows = variant_rows(summary)
    record_detail_cells = {
        (index, side): (key, f"View {SOURCE_HEADERS[side]} {label.lower()}")
        for index, (label, _, _) in enumerate(count_rows)
        for side, key in (
            ((1, "input_invalid"), (2, "vcf_invalid")) if label == "Invalid records"
            else ((1, "input_duplicates"), (2, "vcf_duplicates")) if label == "Duplicate records"
            else ()
        )
    }
    unmatched_detail_cells = {
        (index, side): (source + (f".{kind}" if kind else ""), f"View {label.lower()} {title}")
        for index, (label, kind) in enumerate([("All unique variants", ""), *((label, kind) for label, _, kind in GROUPS)])
        for side, source, title in ((1, "input_only", "only in GWAS"), (2, "vcf_only", "only in VCF"))
    }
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
        + linked_table(SOURCE_HEADERS, count_rows, record_detail_cells)
        + ("<p>Select a duplicate count to see each group, its removed rows, "
           "and the representative used for comparison when available.</p>"
           if "input_duplicates" in detail_pages or "vcf_duplicates" in detail_pages else "")
        + _key_value_table([
            ("Shared allele-aware variants", summary["matched_variants"]),
            ("Shared variants with different position or allele representation", summary.get("representation_changes")),
        ])
        + linked_table(("Category", "Only in GWAS", "Only in VCF"), unmatched_rows(summary), unmatched_detail_cells)
        + "<h3>Variant type among shared pairs</h3>"
        + _data_table(("Original GWAS type", *(f"VCF {label}" for label, _, _ in GROUPS)), transition_rows)
        + "<h3>Chromosome and position checks among allele-unmatched records</h3>"
        + _key_value_table(position_rows(summary))
    )
    metric_body = (
        '<p>' + escape(MATCH_NOTE) + '</p>'
        + _data_table(("Statistic", "GWAS value used", "Harmonised VCF field"), statistic_sources(context))
        + _metric_tables(analysis, linked_table)
    )
    header = (
        '<header class="page-header"><p class="eyebrow">PostGWAS</p><h1>'
        + escape(TITLE) + "</h1></header>"
    )
    overview = _status_badge(analysis.status) + _key_value_table(file_rows(context["dataset_id"], context))
    overview += linked_table(
        ("Result", "Variants"),
        [("Variants with statistic mismatches", summary["value_mismatch_variants"])],
        {(0, 1): ("mismatches", "View all variants with statistic mismatches")},
    )
    if detail_pages:
        overview += "<p>Select an underlined count or mismatch rate to inspect the affected variants.</p>"
    reasons = summary.get("status_reasons", [])
    if reasons:
        overview += "<ul>" + "".join(f"<li>{escape(reason)}</li>" for reason in reasons) + "</ul>"
    position_metrics = _metric_tables(analysis, linked_table, position=True)
    if position_metrics:
        position_metrics = (
            "<details><summary>Position-only statistics</summary>"
            "<p>These records share a position. This comparison uses effect and Z magnitudes "
            "and folded frequencies where eligible.</p>" + position_metrics + "</details>"
        )
    details = (
        _mapping_details("Allele orientation and palindromic handling", {
            "Match types": summary["match_types"],
            "Comparison basis": summary["palindromic_comparison_basis"],
            "Palindromic variants compared": summary["palindromic_variants_compared"],
            "Palindromic variants excluded from orientation": summary["palindromic_variants_excluded_from_orientation"],
        })
        + _mapping_details("Position-only diagnostics", summary["position_diagnostics"])
        + position_metrics
        + _mapping_details("Configured comparison tolerances and policies", policies or {})
        + _output_links(
            ((key.replace("_", " ").capitalize(), value) for key, value in reports.items()), report_path,
        )
    )
    return _document(
        TITLE, header, _section("Dataset and result", overview)
        + _section("1. Variant counts and matching", variant_body)
        + _section("2. " + MATCH_HEADING, metric_body)
        + _section("Diagnostics and downloads", details) + (DIALOG if detail_pages else ""),
        provenance="Rendered from the GWAS–VCF comparison evidence.",
        footer="PostGWAS · GWAS–VCF comparison",
    )
