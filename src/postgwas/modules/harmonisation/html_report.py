"""Standalone HTML views of persisted harmonisation evidence.

The renderer is deliberately presentation-only.  It accepts the already-built
run-summary records and dataset manifests; it never opens a summary-statistics
file or VCF and it does not derive scientific metrics.
"""

from __future__ import annotations

from functools import partial
from html import escape
import json
import math
import os
from pathlib import Path
import re
from typing import Any, Iterable, Mapping, Sequence
from urllib.parse import quote, urlsplit

from postgwas.core.values import chromosome_sort_key
from postgwas.core.io.reports import WORKFLOW_REPORT_STYLES, write_html_report
from postgwas.core.pipeline_logging import _elapsed
from postgwas.modules.harmonisation.multiallelic import MULTIALLELIC_SITE_TYPES
from postgwas.modules.harmonisation.population_frequency import rank_comparable_populations
from postgwas.modules.harmonisation.pvalue_stage_counts import (
    COUNT_FIELDS, VARIANT_TYPES, significance_headers, stage_labels,
)
from postgwas.modules.qc_summary.reporting import format_metric_percent, palindromic_report_fields
from postgwas.modules.harmonisation.qc_reporting import (
    REFERENCE_ALLELE_MATCH_DEFINITION, REFERENCE_ALLELE_MATCH_LABEL, effect_allele_match_counts,
    load_qc_assessment_report,
)
from postgwas.modules.harmonisation.report_steps import (
    chromosome_steps, dataset_steps, post_merge_steps, pre_vcf_audit_evidence, summarise_chromosome_evidence,
)
from postgwas.modules.harmonisation.run_report_evidence import run_report_evidence
from postgwas.modules.harmonisation.strand import RESOLVED_STRAND_ACTIONS
from postgwas.modules.harmonisation.study_z_p_qc import (
    STUDY_Z_P_SECTION, study_z_p_band_label, study_z_p_test_summary,
)
from postgwas.modules.harmonisation.study_reporting import (
    eaf_alignment_fields, frequency_summary_fields,
)


_chromosome_sort_key = partial(chromosome_sort_key, strip_chr_prefix=True)


_STATUS_STYLES = {
    "OK": "ok",
    "PARTIAL": "warning",
    "RUNNING": "running",
    "NOT_RUN": "muted",
    "COMPLETED": "ok",
    "PASS": "ok",
    "WARNING": "warning",
    "COMPLETED WITH WARNINGS": "warning",
    "NOT REQUESTED": "muted",
    "NOT NEEDED": "muted",
    "NOT RECORDED": "muted",
    "EVIDENCE RECORDED": "running",
    "NOT RUN — INCOMPLETE INPUT": "muted",
    "FAILED — CONTINUED BY POLICY": "error",
}


def _text(value: Any) -> str:
    if value is None or value == "":
        return "Not recorded"
    if value is True:
        return "Yes"
    if value is False:
        return "No"
    if isinstance(value, int):
        return f"{value:,}"
    if isinstance(value, float):
        return f"{value:,.6g}" if math.isfinite(value) else "Non-finite value recorded"
    if isinstance(value, (dict, list, tuple)):
        return json.dumps(value, ensure_ascii=False, sort_keys=True)
    return str(value)


def _cell(value: Any, *, percent: bool = False) -> str:
    if percent and isinstance(value, (int, float)) and not isinstance(value, bool):
        return escape(_percentage(value))
    return escape(_text(value))


def _status(value: Any) -> str:
    return str(value or "NOT_RUN").upper()


def _status_badge(value: Any) -> str:
    status = _status(value)
    css_class = _STATUS_STYLES.get(status, "error")
    label = status if "_" in str(value) or status in {"OK", "PARTIAL", "RUNNING"} else status.lower().capitalize()
    return '<span class="badge %s">%s</span>' % (
        css_class, escape(label.replace("_", " ")),
    )


def _safe_id(value: Any) -> str:
    # Reversible encoding keeps distinct dataset names distinct; ':' cannot
    # occur in an unencoded ID, so encoded and unencoded names cannot collide.
    text = str(value)
    return text if re.fullmatch(r"[A-Za-z0-9_.-]+", text) else "u:" + text.encode().hex()


def _href(value: Any, report_path: str | Path | None = None) -> str | None:
    if value is None or value == "":
        return None
    text = str(value)
    parsed = urlsplit(text)
    if parsed.scheme in {"file", "http", "https"}:
        return text
    if parsed.scheme:
        return None
    try:
        path = Path(text).expanduser()
        if report_path is not None:
            parent = Path(report_path).expanduser().absolute().parent
            path = path if path.is_absolute() else parent / path
            return quote(os.path.relpath(path, parent), safe="/.-_")
        return path.absolute().as_uri()
    except (OSError, ValueError):
        return None


def _path_value(value: Any, report_path: str | Path | None = None, *, check_exists: bool = False) -> str:
    if value is None or value == "":
        return '<span class="muted-text">Not recorded</span>'
    raw = str(value)
    label = escape(Path(raw).name)
    full_path = '<details class="file-path"><summary>Full path</summary><span class="path">%s</span></details>' % escape(raw)
    href = _href(value, report_path)
    if href is None:
        return '<span class="path">%s (unsupported link)</span>' % escape(raw)
    if check_exists and not urlsplit(raw).scheme:
        path = Path(raw).expanduser()
        if not path.is_absolute() and report_path is not None:
            path = Path(report_path).parent / path
        if not path.is_file():
            return '<span class="muted-text">%s — not present at report generation</span>%s' % (label, full_path)
    return '<a class="path" href="%s">%s</a>%s' % (escape(href, quote=True), label, full_path)


def _percentage(value: Any) -> str:
    """Do not round a nonzero finding to zero, or a partial result to 100%."""
    if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value):
        return _text(value)
    displayed = f"{value:.4f}"
    if 0 < value < 100 and displayed == "0.0000":
        displayed = "<0.0001"
    elif 0 < value < 100 and displayed == "100.0000":
        displayed = ">99.9999"
    return displayed + "%"


def _fraction(value: Any) -> str:
    """Display a recorded fraction as a percentage; do not invent a denominator."""
    return _percentage(value * 100) if isinstance(value, (int, float)) and not isinstance(value, bool) else _text(value)


def _ratio(numerator: Any, denominator: Any, basis: str) -> str:
    """Presentation arithmetic only, using compatible recorded counts."""
    text = f"{_text(numerator)} / {_text(denominator)}"
    if isinstance(numerator, (int, float)) and isinstance(denominator, (int, float)) and not isinstance(numerator, bool) and not isinstance(denominator, bool) and math.isfinite(numerator) and math.isfinite(denominator) and denominator > 0:
        text += f" ({_percentage(100 * numerator / denominator)} of {basis})"
    return text


def _metric_cards(items: Iterable[tuple[str, Any, str]]) -> str:
    cards = []
    for label, value, kind in items:
        if kind == "status":
            rendered = _status_badge(value)
        elif kind == "percent":
            rendered = _cell(value, percent=True)
        else:
            rendered = _cell(value)
        cards.append(
            '<div class="metric"><div class="metric-label">%s</div>'
            '<div class="metric-value">%s</div></div>'
            % (escape(label), rendered)
        )
    return '<div class="metrics">%s</div>' % "".join(cards)


def _key_value_table(
    items: Iterable[tuple[str, Any]],
    *,
    path_labels: Iterable[str] = (),
    percent_labels: Iterable[str] = (),
) -> str:
    path_names = set(path_labels)
    percent_names = set(percent_labels)
    rows = []
    for label, value in items:
        if label in path_names:
            rendered = _path_value(value)
        else:
            rendered = _cell(value, percent=label in percent_names)
        rows.append(
            "<tr><th scope=\"row\">%s</th><td>%s</td></tr>"
            % (escape(label), rendered)
        )
    return '<div class="table-wrap"><table class="key-value"><tbody>%s</tbody></table></div>' % "".join(rows)


def _section(title: str, body: str, *, subtitle: str | None = None) -> str:
    description = "" if not subtitle else '<p class="section-note">%s</p>' % escape(subtitle)
    return '<section><h4>%s</h4>%s%s</section>' % (escape(title), description, body)


def _external_filename(value):
    """Show the full filename or filename template without the directory."""
    return re.split(r"[/\\]", str(value))[-1] if value else None


def _external_input_file(manifest, kind):
    config = manifest.get("config") or {}
    return _external_filename(config.get(f"provided_external_{kind}_file") or config.get(f"{kind}file"))


def _mapping_details(title: str, mapping: Mapping[str, Any], *, external_source=False) -> str:
    if not mapping:
        return ""
    def external_field(key):
        key = str(key).lower()
        return "external" in key or key in {"eaffile", "infofile", "eaf_replacement_source_file"}

    def display(key, value):
        if isinstance(value, str) and (external_source or external_field(key)) and re.match(r"^(~?/|\.{1,2}/|[A-Za-z]:[\\/])", value):
            return _external_filename(value)
        return "Not set (null)" if value is None else "Empty string" if value == "" else value

    rows = _key_value_table(
        ("Most similar reference population" if key == "closest_population" else str(key).replace("_", " ").capitalize(), display(key, value))
        for key, value in mapping.items() if not isinstance(value, (Mapping, list, tuple))
    )
    children = []
    for key, value in mapping.items():
        label = str(key).replace("_", " ").capitalize()
        if isinstance(value, Mapping):
            children.append(_mapping_details(label, value, external_source=external_source or external_field(key)))
        elif isinstance(value, (list, tuple)):
            if not value:
                children.append(_key_value_table([(label, "None recorded")]))
            elif all(not isinstance(item, Mapping) for item in value):
                children.append(_key_value_table([(label, "; ".join(_text(display(key, item)) for item in value))]))
            else:
                children.append(_mapping_details(label, {str(i): item for i, item in enumerate(value, 1)},
                                                 external_source=external_source or external_field(key)))
    return '<details><summary>%s</summary>%s%s</details>' % (escape(title), rows, "".join(children))


def _stage_card(step: Mapping[str, Any], *, level: int = 5) -> str:
    """One shared view for dataset, chromosome and post-merge step evidence."""
    summary = "".join('<p>%s</p>' % escape(str(line)) for line in step.get("summary", []))
    rules = step.get("policies") or {}
    details = dict(step.get("details") or {})
    recorded = details.pop("Recorded stage", {})
    # The merged evidence already contains step extras. Avoid printing them a
    # second time; retain the call identity and failures for reproducibility.
    call = {key: recorded[key] for key in ("func", "error", "failure_hint") if key in recorded}
    if call:
        details["Recorded call"] = call
    return (
        '<div class="stage-card"><h{level}>{number}. {title} {badge}</h{level}>'
        '<p class="section-note">{purpose}</p>{summary}{metrics}{groups}{rules}{details}</div>'
    ).format(
        level=level, number=step["number"], title=escape(step["title"]),
        badge=_status_badge(step["status"]), purpose=escape(step["purpose"]),
        summary=summary or '<p class="muted-text">No step-specific outcome was recorded.</p>',
        metrics=_key_value_table(("Duration" if key == "Elapsed seconds" else key, _elapsed(value) if key == "Elapsed seconds" and value is not None else value)
                                 for key, value in (step.get("metrics") or {}).items()),
        rules=_mapping_details("Rule applied — recorded configuration", rules),
        details=_mapping_details("Supporting evidence and recorded decisions", details),
        groups="".join('<h{level}>{title}</h{level}><p>{note}</p>{metrics}'.format(
            level=min(level + 1, 6), title=escape(group["title"]),
            note=escape(group.get("note", "")), metrics=_key_value_table(group.get("metrics", {}).items()),
        ) for group in step.get("groups", [])),
    )


def _input_section(record: Mapping[str, Any], manifest: Mapping[str, Any]) -> str:
    values = manifest.get("pre_vcf_summary") or {}
    rows = (
        ("Input variants", values.get("total_variant_infile", record.get("input_variants"))),
        ("Rows read", values.get("total_variant_read", record.get("parsed_variants"))),
        ("User-excluded chromosomes", values.get("total_variant_removed_excluded_chromosomes", record.get("excluded_chromosome_variants"))),
        ("Missing required values", values.get("total_variant_removed_missing_values")),
        ("Invalid coordinates", values.get("total_variant_removed_null_coords")),
        ("Unsupported chromosomes", values.get("total_variant_removed_unsupported_chromosomes")),
        ("Non-standard alleles", values.get("total_variant_removed_non_standard_alleles")),
        ("User-excluded indels", values.get("total_variant_removed_excluded_indels", record.get("excluded_indel_variants"))),
        ("Rows in the user-excluded region", values.get("total_variant_removed_excluded_region", record.get("excluded_region_variants"))),
        ("Duplicate variants", values.get("total_variant_removed_duplicates")),
        ("Ready for harmonisation", values.get("total_variant_remaining_for_harmonisation", record.get("input_ready_variants"))),
        ("Ready SNPs", values.get("total_variant_ready_snps", record.get("input_ready_snps"))),
        ("Ready indels / other", values.get("total_variant_ready_indels_or_other", record.get("input_ready_indels_or_other_variants"))),
        ("Chromosome-stage removals", values.get("total_variant_removed_chromosome_harmonisation")),
        *palindromic_report_fields(values).items(),
        ("All rejected variants", values.get("total_variant_rejected_end_to_end", record.get("rejected_variants"))),
        ("Sent to GWAS-to-VCF", values.get("total_variant_in_vcf_input", record.get("harmonised_variants"))),
        ("End-to-end accounting balanced", values.get("row_accounting_balanced", record.get("row_accounting_balanced"))),
        ("End-to-end accounting complete", values.get("row_accounting_complete", record.get("row_accounting_complete"))),
    )
    return _section(
        "Input and harmonisation accounting",
        _key_value_table(rows),
        subtitle="Counts are copied from the persisted pre-VCF and reconciliation evidence.",
    )


def _decision_section(record: Mapping[str, Any], manifest: Mapping[str, Any]) -> str:
    dataset = manifest.get("dataset") or {}
    decisions = dataset.get("study_decisions") or {}
    build = dataset.get("genome_build") or {}
    fallback_accepted = (
        build.get("acceptance_path") == "low_coverage_fallback"
        or (build.get("low_coverage_fallback") or {}).get("accepted") is True
    )
    strand_consensus = decisions.get("strand_consensus") or {}
    rows = (
        ("Genome build", record.get("genome_build")),
        ("Genome-build decision source", record.get("genome_build_source")),
        ("Genome-build acceptance path", build.get("acceptance_path")),
        ("Genome-build decision reason", build.get("ambiguous_reason")),
        ("Build matches / testable", "%s / %s" % (_text((build.get("matches") or {}).get(record.get("genome_build"))), _text(build.get("testable_variants")))),
        ("Effect type", record.get("effect_type")),
        ("Effect-type decision source", record.get("effect_type_source")),
        ("Effect scale", record.get("effect_scale")),
        ("SE scale", decisions.get("se_scale")),
        ("SE-scale decision source", decisions.get("se_scale_source")),
        ("P-value type", record.get("p_value_type")),
        ("P-value decision source", record.get("p_value_type_source")),
        ("Frequency type", record.get("frequency_type")),
        ("Frequency decision source", record.get("frequency_type_source")),
        ("Strand consensus", record.get("strand_consensus")),
        ("Strand consensus support", _fraction(strand_consensus.get("dominant_fraction"))),
        ("Initial MAF suspicion", decisions.get("eaf_is_maf_initial")),
        ("Original input frequency", decisions.get("eaf_input_interpretation")),
        ("Selected frequency source", decisions.get("eaf_selected_source")),
        ("Final frequency interpretation", decisions.get("frequency_type")),
    )
    return _section(
        "Study-wide scientific decisions",
        _key_value_table(rows)
        + _mapping_details("Full recorded genome-build evidence", build)
        + _mapping_details("Full recorded study-decision evidence", decisions),
        subtitle="Effect, SE, p-value, strand decisions and whole-study frequency source approval are resolved before workers and reused unchanged. Initial MAF suspicion is provisional; final frequency interpretation also requires successful chromosome and output QC."
        + (" Experimental dominant-build inference: the match fraction is not a posterior probability and small mixed components can pass."
           if fallback_accepted else ""),
    )


def _strand_section(record: Mapping[str, Any]) -> str:
    rows = (
        ("Status", record.get("strand_status")),
        ("Metadata complete", record.get("strand_metadata_complete")),
        ("Reference panel", record.get("strand_reference_panel")),
        ("Reference population", record.get("strand_reference_population")),
        ("Chromosomes expected", record.get("strand_chromosomes_expected")),
        ("Chromosomes completed", record.get("strand_chromosomes_completed")),
        ("Variants evaluated", record.get("strand_variants_evaluated")),
        (REFERENCE_ALLELE_MATCH_LABEL, record.get("strand_matched")),
        ("Forward", record.get("strand_forward")),
        ("Forward swapped", record.get("strand_forward_swapped")),
        ("Reverse complement", record.get("strand_reverse_complement")),
        ("Reverse-complement swapped", record.get("strand_reverse_complement_swapped")),
        ("Reference unmatched detected", record.get("strand_reference_unmatched_detected")),
        ("Reference unmatched retained", record.get("strand_reference_unmatched_retained")),
        ("Reference unmatched removed", record.get("strand_reference_unmatched")),
        ("Palindromic frequency conflict", record.get("strand_palindromic_frequency_conflict")),
        ("Palindromic orientation unavailable", record.get("strand_palindromic_orientation_unavailable")),
        ("Palindromic frequency discordant", record.get("strand_palindromic_frequency_discordant")),
        ("Palindromic ambiguous", record.get("strand_palindromic_ambiguous")),
        ("Reference ambiguous", record.get("strand_reference_ambiguous")),
        ("Unsupported multiallelic effect orientations", record.get("strand_multiallelic_effect_orientation_unsupported")),
        ("Unsupported native frequency swaps", record.get("strand_native_multiallelic_eaf_swap_unsupported")),
        ("Total removed during orientation", record.get("strand_removed_total")),
        ("Orientation accounting balanced", record.get("strand_accounting_balanced")),
    )
    references = record.get("strand_reference_files")
    if isinstance(references, str):
        try:
            references = json.loads(references)
        except (ValueError, TypeError):
            references = [references]
    return _section(
        "Strand and allele orientation", _key_value_table(rows)
        + _mapping_details("All strand-reference files", {"Paths": references or []}),
        subtitle="Combined recorded chromosome evidence. Strand removals are included in the strand/EAF step total, not additional removals. Palindromic conflicts mean strand and frequency evidence supported opposite orientations.",
    )


def _vcf_section(record: Mapping[str, Any], manifest: Mapping[str, Any]) -> str:
    assessment = manifest.get("qc_assessment") or {}
    rows = (
        ("Genome build assessed", manifest.get("qc_genome_build") or record.get("genome_build")),
        ("Final merged VCF records", record.get("final_vcf_variants")),
        ("SNPs", record.get("final_vcf_snps")),
        ("Indels / other variants", record.get("final_vcf_indels_or_other_variants")),
        ("Active QC rules", record.get("qc_active_rule_count")),
        ("All variants passing QC", record.get("qc_passed_variants")),
        ("SNPs passing QC", record.get("qc_passed_snps")),
        ("SNPs failing at least one rule", record.get("qc_failed_snps")),
        ("SNP pass percentage", record.get("qc_passed_snp_percent")),
        ("SNP fail percentage", record.get("qc_failed_snp_percent")),
        ("All variants failing at least one rule", assessment.get("excluded")),
        ("All-variant QC-pass percentage", _fraction(assessment.get("retained_fraction"))),
        ("QC definition", assessment.get("definition")),
    )
    return _section(
        "VCF content and QC",
        _key_value_table(
            rows,
            percent_labels={"SNP pass percentage", "SNP fail percentage"},
        ),
        subtitle="The merged VCF retains all its records. QC counts show how many meet the rules for the build shown here. A record can fail more than one rule.",
    )


def _population_comparison_table(population: Mapping[str, Any], *, compact: bool = False) -> str:
    """Share recorded population comparisons between the overview and detail."""
    rows = []
    fields = population.get("fields") or {}
    for label, values in (population.get("populations") or {}).items():
        missing = fields.get(label) or {}
        rows.append((
            label, values.get("comparable_variants"),
            values.get("pearson_correlation"), values.get("mean_absolute_difference"),
            _ratio(missing.get("missing"), missing.get("total_records"), "VCF records")
            if compact else values.get("inverted_mean_absolute_difference"),
        ))
    if not rows:
        return '<p class="section-note">Population-frequency comparisons not recorded. This is not a passing similarity result.</p>'
    return _data_table((
        "Population", "Comparable variants", "Pearson correlation",
        "Mean absolute AF difference",
        "Missing reference AF / VCF records" if compact else "Inverted mean absolute AF difference",
    ), rows)


def _frequency_section(record: Mapping[str, Any], manifest: Mapping[str, Any]) -> str:
    population = manifest.get("population_frequency_qc") or {}
    replacement_selected = ((manifest.get("dataset") or {}).get("study_decisions") or {}).get("eaf_selected_source") == "replacement_reference"
    rows = (
        ("Frequency type", record.get("frequency_type")),
        ("Most similar reference population", record.get("closest_population")),
        ("Comparison reference", "%s / %s" % (_text(record.get("comparison_af_panel")), _text(record.get("comparison_af_population")))),
        ("Comparable variants", record.get("af_comparable_variants")),
        ("Concordant variants", record.get("af_concordant_variants")),
        ("Concordance percentage", record.get("af_concordance_percent")),
        ("Mismatched variants", record.get("af_mismatched_variants")),
        ("Mismatch percentage", record.get("af_mismatch_percent")),
        ("Missing selected output AF" if replacement_selected else "Missing study AF", record.get("study_af_missing")),
        ("Missing reference AF", record.get("reference_af_missing")),
        ("Absolute-difference cutoff", record.get("af_difference_cutoff")),
        ("Population-frequency QC status", population.get("status")),
        ("Population-frequency decision", population.get("decision_reason")),
    )
    field_rows = []
    for label, values in (population.get("fields") or {}).items():
        field_rows.append((
            label,
            values.get("total_records"),
            values.get("missing"),
            _fraction(values.get("missing_fraction")),
            values.get("invalid"),
            _fraction(values.get("invalid_fraction")),
        ))
    field_table = ""
    if field_rows:
        headings = (
            "Field", "Total records", "Missing", "Missing percentage",
            "Invalid", "Invalid percentage",
        )
        field_table = _data_table(headings, field_rows)

    return _section(
        "Allele-frequency QC",
        _key_value_table(
            rows,
            percent_labels={"Concordance percentage", "Mismatch percentage"},
        ) + _population_comparison_table(population) + field_table,
        subtitle="Population similarity is measured on the unfiltered, input-build merged VCF. Most similar reference population is based on allele-frequency similarity among the reference populations compared; it is not confirmation of ancestry. Population correlations use the common eligible comparison set; the selected-reference AF check has its own denominator. Inverted difference is a diagnostic comparison with 1 − AF, not a correction applied by this report.",
    )


def _statistical_section(record: Mapping[str, Any]) -> str:
    rows = (
        ("Effect scale", record.get("effect_scale")),
        ("Pre-VCF invalid effect-statistic removals", record.get("pre_vcf_invalid_effect_statistic_removals")),
        ("QC-passed missing / invalid Neff", record.get("qc_passed_missing_or_invalid_neff")),
        ("QC-passed missing imputation score", record.get("qc_passed_missing_imputation_score")),
        ("Low-Neff reference percentile", _fraction(record.get("neff_reference_quantile"))),
        ("Low-Neff reference value", record.get("neff_reference_value")),
        ("Low-Neff minimum relative to reference", _fraction(record.get("neff_minimum_fraction_of_reference"))),
        ("Low-Neff threshold", record.get("neff_minimum_threshold")),
        ("Raw low-Neff variants", record.get("raw_low_neff_variants")),
        ("Raw low-Neff percentage", record.get("raw_low_neff_percent")),
        ("QC-passed low-Neff variants", record.get("qc_passed_low_neff_variants")),
        ("QC-passed low-Neff percentage", record.get("qc_passed_low_neff_percent")),
        ("QC-passed Neff upper-tail diagnostic", record.get("qc_passed_neff_upper_outliers")),
    )
    return _section(
        "Statistical quality",
        _key_value_table(
            rows,
            percent_labels={
                "Raw low-Neff percentage",
                "QC-passed low-Neff percentage",
            },
        ),
        subtitle="Neff means effective sample size. Low-Neff and upper-tail findings are diagnostics unless an active rule explicitly excludes them; passing other QC rules does not remove these concerns. Low-Neff percentages use variants with available effective sample size.",
    )


def _data_table(
    headings: Sequence[str], rows: Sequence[Sequence[Any]],
    *, numeric_columns: Iterable[int] = (), column_groups: Sequence[tuple[str, int]] = (),
    paired_labels: bool = False, cell_links=None, row_spans=None, link_class="variant-count",
) -> str:
    """Render already-recorded tabular values without transforming them."""
    numeric = frozenset(numeric_columns)

    def tag_attributes(column):
        return ' class="numeric"' if column in numeric else ""

    leading = len(headings) - sum(span for _, span in column_groups)
    def header(columns, attrs=""):
        return "".join('<th scope="col"%s%s>%s</th>' % (
            tag_attributes(column), attrs, escape(headings[column]),
        ) for column in columns)

    if column_groups:
        groups = "".join(f'<th scope="colgroup" colspan="{span}">{escape(label)}</th>'
                         for label, span in column_groups)
        head = f'<tr>{header(range(leading), " rowspan=2")}{groups}</tr><tr>{header(range(leading, len(headings)))}</tr>'
    else:
        head = f'<tr>{header(range(len(headings)))}</tr>'
    def cell(row, column, value):
        span = row_spans.get((row, column), 1) if row_spans else 1
        if span == 0:
            return ""
        attributes = tag_attributes(column)
        if span > 1:
            attributes += f' rowspan="{span}"'
        content = "" if paired_labels and column == 0 and value == "" else _cell(value)
        link = cell_links.get((row, column)) if cell_links else None
        if link:
            href, label = link
            content = '<a class="%s" href="%s" aria-label="%s">%s</a>' % (
                escape(link_class, quote=True), escape(href, quote=True), escape(label, quote=True), content,
            )
        return "<td%s>%s</td>" % (attributes, content)

    body = "".join(
        "<tr>%s</tr>" % "".join(cell(index, column, value) for column, value in enumerate(row))
        for index, row in enumerate(rows)
    )
    return (
        '<div class="table-wrap subtable"><table><thead>%s</thead>'
        '<tbody>%s</tbody></table></div>' % (head, body)
    )


def _chromosome_section(manifest: Mapping[str, Any]) -> str:
    dataset = manifest.get("dataset") or {}
    summaries = dataset.get("chromosome_summaries") or {}
    states = dataset.get("chromosomes") or {}
    headers = (
        "Chromosome", "Status", "Attempt", "Rows in", "Rows out", "Rejected",
        "Balanced", "Duration", "Warnings", "Errors",
    )
    rows = []
    drilldowns = []
    chromosomes = sorted(set(summaries) | set(states), key=_chromosome_sort_key)
    for chromosome in chromosomes:
        summary = summaries.get(chromosome) or {}
        state = states.get(chromosome) or {}
        values = (
            chromosome,
            summary.get("status", state.get("status")),
            summary.get("attempt", state.get("attempts")),
            summary.get("rows_in"),
            summary.get("rows_out"),
            summary.get("rejected"),
            summary.get("balanced"),
            _elapsed(summary["elapsed"]) if summary.get("elapsed") is not None else None,
            summary.get("warnings"),
            summary.get("errors"),
        )
        rows.append(values)
        cards = "".join(_stage_card(step) for step in chromosome_steps(summary, manifest.get("policies")))
        strand = ((summary.get("stage_qc") or {}).get("eaf_qc") or {}).get("strand_orientation") or {}
        orientation = _key_value_table([
            ("Unmatched retained", strand.get("reference_unmatched_retained")),
            ("Unmatched removed", strand.get("reference_unmatched")),
        ])
        drilldowns.append('<details class="chromosome-detail"><summary>Chromosome %s — %s · all 16 steps</summary>%s%s</details>' % (
            escape(str(chromosome)), escape(_text(summary.get("status", state.get("status")))), cards, orientation,
        ))
    if not chromosomes:
        drilldowns.append('<p class="empty">No chromosome outcomes were recorded. The workflow below describes the steps, not completed work.</p>')
        drilldowns.extend(_stage_card(step) for step in chromosome_steps({}, manifest.get("policies")))
    return _section(
        "Chromosome-wise processing",
        _data_table(headers, rows) + "".join(drilldowns),
        subtitle="Open a chromosome to follow its actual steps. Rows out here means harmonised rows before VCF creation, not target-build liftover output. Only recorded evidence is displayed; warnings do not necessarily mean values changed or variants were removed.",
    )


def _flatten_report_paths(prefix: str, value: Any) -> list[tuple[str, Any]]:
    if isinstance(value, Mapping):
        rows = []
        for key, nested in value.items():
            label = "%s — %s" % (prefix, str(key).replace("_", " "))
            rows.extend(_flatten_report_paths(label, nested))
        return rows
    if isinstance(value, (list, tuple)):
        return [("%s — %d" % (prefix, index), item) for index, item in enumerate(value, start=1)]
    return [(prefix, value)] if value not in (None, "") else []


def _output_paths(record: Mapping[str, Any], manifest: Mapping[str, Any]) -> list[tuple[str, Any]]:
    """Share the recorded, retained output links between overview and detail."""
    dataset = manifest.get("dataset") or {}
    merged = manifest.get("merged_vcfs") or {}
    rows: list[tuple[str, Any]] = [
        ("Dataset manifest", record.get("manifest")),
        ("Screen report", record.get("screen_report")),
        ("Dataset log", record.get("dataset_log")),
        ("Combined log", manifest.get("combined_log")),
        ("Rejected variants", dataset.get("rejected_variants_file")),
        ("Reject-reason table", dataset.get("reject_reason_table")),
        ("Pre-VCF column statistics", (manifest.get("gwas2vcf_summary_audit") or {}).get("path")),
        ("Population-frequency QC", (manifest.get("population_frequency_qc") or {}).get("report")),
    ]
    removed = manifest.get("gwas2vcf_intermediate") or {}
    for key, value in merged.items():
        if isinstance(value, str) and _href(value) and ("/" in value or "\\" in value):
            if key == "gwas2vcf" and removed.get("retained") is False and removed.get("removed_artifacts"):
                continue
            rows.append(("Merged output — " + key, value))
    rows.extend(_flatten_report_paths("VCF QC", (manifest.get("qc_assessment") or {}).get("reports") or {}))
    comparison = ((manifest.get("concordance_validation") or {}).get("reports") or {}).get("html")
    if comparison:
        rows.append(("GWAS–VCF comparison report", comparison))
    return rows


def _output_links(rows: Iterable[tuple[str, Any]], report_path: str | Path | None) -> str:
    return '<div class="table-wrap"><table><tbody>%s</tbody></table></div>' % "".join(
        '<tr><th scope="row">%s</th><td>%s</td></tr>' % (
            escape(label), _path_value(value, report_path, check_exists=True),
        ) for label, value in rows
    )


def _outputs_section(record: Mapping[str, Any], manifest: Mapping[str, Any], report_path: str | Path | None) -> str:
    dataset = manifest.get("dataset") or {}
    merged = manifest.get("merged_vcfs") or {}
    removed = manifest.get("gwas2vcf_intermediate") or {}
    status_rows = (
        ("Dataset status", record.get("status") or manifest.get("status")),
        ("Completed chromosomes", dataset.get("completed")),
        ("Failed chromosomes", dataset.get("failed")),
        ("Merge status", merged.get("merge_status")),
        ("Required merge failures", merged.get("required_merge_failures")),
        ("Optional merge failures", merged.get("optional_merge_failures")),
        ("QC genome build", manifest.get("qc_genome_build")),
    )
    cleanup = ""
    if removed.get("retained") is False and removed.get("removed_artifacts"):
        cleanup = '<p>Raw GWAS-to-VCF intermediate: removed according to the recorded retention policy.</p>'
    return _section(
        "Outputs and provenance",
        _key_value_table(status_rows)
        + cleanup + _output_links(_output_paths(record, manifest), report_path)
        + _mapping_details("Software versions", manifest.get("versions") or {})
        + _mapping_details("Exact VCF provenance, input sources and transformations", manifest.get("vcf_provenance") or {})
        + _mapping_details("Effective scientific policies", manifest.get("policies") or {})
        + _mapping_details("Full resolved report configuration", (manifest.get("report_context") or {}).get("configuration") or {}),
        subtitle="Output links are relative to this report when possible. Missing files are labelled, not offered as downloads. Full reference paths are provenance; they may only be accessible on the original computer.",
    )


def _attention(
    record: Mapping[str, Any], manifest: Mapping[str, Any],
    report_path: str | Path | None = None,
) -> str:
    """Surface observed findings without creating new scientific QC rules."""
    messages = []
    failure = record.get("failure_reason") or (manifest.get("failure") or {}).get("message")
    failure_context = ""
    if failure:
        failure_context = (
            '<div class="callout error"><strong>Processing failure</strong><p>%s</p>%s%s</div>'
            % (
                escape(str(failure)),
                _key_value_table([("Failure stage", record.get("failure_stage"))]),
                _output_links([("Dataset log", record.get("dataset_log"))], report_path),
            )
        )
    status = _status(record.get("status") or manifest.get("status"))
    if not failure and status not in {"OK", "PARTIAL", "COMPLETED"}:
        messages.append(("warning", "Completion not established",
            f"Recorded processing status: {status}. Do not treat incomplete or unavailable results as validated outputs."))
    if record.get("effect_type_source") == "detector":
        messages.append(("warning", "Confirm the inferred effect type",
            f"Values were interpreted as {_text(record.get('effect_type'))}. Check the study documentation and explicitly declare the effect type when confirmed."))
    if record.get("p_value_type_source") == "detector":
        messages.append(("warning", "Confirm the inferred p-value type",
            f"P-values were interpreted as {_text(record.get('p_value_type'))}. Check the study documentation and set p_value_type explicitly when confirmed."))
    source = manifest.get("config") or {}
    if source.get("info_source") in {"external", "fixed_cli"}:
        messages.append(("warning", "INFO is not a study-measured score",
            f"Recorded source: {_text(source.get('info_source_detail') or source.get('info_source'))}. Passing the INFO rule does not establish measured variant-level imputation quality in this study."))
    if record.get("af_mismatched_variants"):
        messages.append(("warning", "Reference-frequency disagreements",
            f"{_ratio(record.get('af_mismatched_variants'), record.get('af_comparable_variants'), 'comparable variants')} disagreed under the recorded AF threshold. Review the reference population and AF QC below."))
    if record.get("reference_af_missing"):
        messages.append(("warning", "Reference frequencies missing",
            f"Variants lacking the selected reference AF: {_text(record['reference_af_missing'])}. Missing is different from frequency disagreement."))
    if record.get("qc_passed_low_neff_variants"):
        percent = record.get("qc_passed_low_neff_percent")
        proportion = f" ({_percentage(percent)} of those with available Neff)" if percent is not None else ""
        messages.append(("warning", "Low effective sample size remains",
            f"{_text(record['qc_passed_low_neff_variants'])} variants passing QC rules{proportion} have Neff below {_text(record.get('neff_minimum_threshold'))}. This is a diagnostic, not an additional exclusion. Review suitability for the intended downstream method."))
    if str(record.get("status", "")).upper() == "PARTIAL":
        messages.append(("warning", "Incomplete dataset", "Some required work or outputs are incomplete. Interpret counts only for the recorded completed coverage."))
    for message in (manifest.get("report_context") or {}).get("sample_sheet_warnings") or []:
        messages.append(("warning", "Sample-sheet warning", str(message)))
    if not messages:
        return failure_context or '<p class="section-note">No headline alert is recorded here. Review stage evidence and chromosome warnings; this is not a statement that every scientific check passed.</p>'
    return failure_context + "".join('<div class="callout %s"><strong>%s</strong><p>%s</p></div>' % (
        kind, escape(title), escape(message),
    ) for kind, title, message in messages)


def _inputs_section(manifest: Mapping[str, Any]) -> str:
    context = manifest.get("report_context") or {}
    inputs = context.get("input_mapping") or manifest.get("config") or {}
    rows = [(str(key).replace("_", " ").capitalize(), "Not provided" if value is None else value)
            for key, value in inputs.items() if not isinstance(value, (dict, list))]
    source = manifest.get("config") or {}
    return (
        _section("Study inputs and exact column mappings", _key_value_table(rows),
                 subtitle="Names are preserved exactly as supplied. An absent study column is not a failed check when a configured recovery path supplies its value later.")
        + _section("Resolved sources and initial checks", _key_value_table([
            ("Sample sheet", context.get("sample_sheet")),
            ("Resource directory", context.get("resource_directory") or source.get("resource_folder")),
            ("INFO source", source.get("info_source_detail")),
            ("User-assigned fixed INFO", source.get("fixed_info")),
        ]), subtitle="Study INFO, an external proxy and a user-assigned constant are distinct sources. Default strand/EAF validation references are also distinct from external study EAF and final VCF population annotations.")
        + _mapping_details("Exact resource checks and reference paths", (manifest.get("dataset") or {}).get("resource_preflight") or {})
    )


def _completeness_section(manifest: Mapping[str, Any]) -> str:
    evidence = (manifest.get("dataset") or {}).get("field_completeness") or {}
    conversion = evidence.get("numeric_conversion_by_column") or {}
    rows = []
    for field in evidence.get("fields") or []:
        column = field.get("input_column")
        numeric = conversion.get(column) or {}
        rows.append((field.get("field"), column, field.get("source_label"),
                     _ratio(field.get("post_parse_missing"), field.get("input_rows"), "input rows"),
                     numeric.get("invalid") if numeric else "Not assessed as numeric",
                     numeric.get("rounded", "Not a sample-count column"),
                     field.get("final_missing"), field.get("lifecycle_note")))
    return _section("Field completeness and recovery", _data_table(
        ("Field", "Study column", "Source", "Missing after parsing", "Numeric conversion failures", "Rounded sample counts", "Missing at final check", "Handling"), rows,
    ) + _mapping_details("Per-field recovery and final-check evidence", evidence),
        subtitle="Missing after parsing and failed numeric conversion are separate measurements. Final missing counts apply only to the assessed chromosomes and fields; absent evidence is never replaced by zero.")


def _qc_rules_section(manifest: Mapping[str, Any]) -> str:
    assessment = (manifest.get("report_context") or {}).get("qc_assessment") or {}
    blocks = []
    for rule in assessment.get("rules") or []:
        blocks.append('<div class="stage-card"><h5>%s</h5><p>%s</p>%s%s</div>' % (
            escape(str(rule.get("label") or rule.get("key"))), escape(str(rule.get("purpose") or "")),
            _key_value_table([
                ("Rule applied", rule.get("criterion")), ("Configured action", rule.get("decision")),
                ("Failing raw records", _ratio(rule.get("failed_raw"), (assessment.get("raw") or {}).get("num_records"), "raw VCF records")),
                ("Failing percentage of raw records", _fraction(rule.get("failed_fraction_raw"))),
                ("Failing this rule only", rule.get("unique_only_raw")),
                ("Also failing other rules", rule.get("overlap_raw")),
            ]), _mapping_details("Missing values and individual failure conditions", {"Conditions": rule.get("details") or []}),
        ))
    if not blocks:
        blocks.append('<p class="empty">Individual rule evidence is not recorded in this report view. Consult the linked QC report; no thresholds or passing counts are assumed.</p>')
    return _section("Active QC rules and configured actions", "".join(blocks)
        + _mapping_details("Inactive rules", {"Rules": assessment.get("inactive_rules") or []})
        + _mapping_details("Full recorded raw and QC-passed statistics", {
            "Raw merged VCF": assessment.get("raw") or {},
            "Records passing QC": assessment.get("qc_passed") or {},
        }), subtitle="Failures can overlap. Rule-specific percentages use all raw VCF records, not the QC-passed subset. Missing-value actions are shown in each recorded criterion.")


def _workflow_sections(record: Mapping[str, Any], manifest: Mapping[str, Any], report_path: str | Path | None) -> list[tuple[str, str]]:
    dataset = manifest.get("dataset") or {}
    preparation = []
    for step in dataset_steps(manifest):
        preparation.append(_stage_card(step, level=4))
        if step["number"] == 3:
            preparation.append(_completeness_section(manifest))
        if step["number"] == 7:
            preparation.append(_decision_section(record, manifest))
    post = []
    for step in post_merge_steps(manifest):
        post.append(_stage_card(step, level=4))
        if step["number"] == 2:
            post.append(_frequency_section(record, manifest))
        if step["number"] == 4:
            post.extend((_vcf_section(record, manifest), _qc_rules_section(manifest), _statistical_section(record)))
            post.append(_pvalue_stage_tables([(record, manifest)]))
    accounting = _input_section(record, manifest) + _mapping_details("Chromosome scheduling, completion and retries", {
        "Parallelism": dataset.get("parallelism") or {}, "Completed": dataset.get("completed"),
        "Failed": dataset.get("failed"), "Rounds": dataset.get("rounds"),
    }) + _mapping_details("Disjoint row accounting and recorded rejection reasons", {
        "Reconciliation": dataset.get("reconciliation") or {}, "Reject counts": dataset.get("reject_counts") or {},
    })
    return [
        ("Inputs and initial checks", _inputs_section(manifest)),
        ("Whole-study preparation", "".join(preparation)),
        ("Chromosome harmonisation", '<p>These 16 steps repeat for each chromosome. Effect-scale conversion precedes allele swapping; study-wide decisions are reused, not inferred again.</p>' + _strand_section(record) + _chromosome_section(manifest)),
        ("Chromosome completion and variant accounting", accounting),
        ("Merging and final dataset QC", "".join(post)),
        ("Final interpretation and downloads", '<p>Before downstream analysis, confirm the inferred study properties, chromosome coverage, reasons for removal, reference-frequency agreement and any remaining statistical warnings. A completed run is not a guarantee of suitability for every downstream method.</p>' + _outputs_section(record, manifest, report_path)),
    ]


def _decision_source(value: Any) -> str:
    """Translate recorded decision origins, never infer a missing origin."""
    return {
        "detector": "automatically inferred", "sample_sheet": "declared in sample sheet",
        "low_coverage_fallback": "experimental low-coverage fallback",
        "policy": "configured in YAML", "dataset_z_pvalue_cross_check": "study-wide Z/P cross-check",
        "study_level_statistic": "study-wide frequency distribution",
    }.get(value, _text(value).replace("_", " "))


def _evidence_count(group: Mapping[str, Any], key: str) -> str:
    item = (group.get("counts") or {}).get(key) or {}
    result = _text(item.get("value"))
    if item.get("value") is not None and not item.get("complete"):
        result += " — partial evidence from %s / %s chromosomes" % (
            _text(item.get("recorded_chromosomes")), _text(item.get("expected_chromosomes")),
        )
    return result


def _evidence_sources(group: Mapping[str, Any], key: str) -> str:
    values = (group.get("sources") or {}).get(key) or []
    descriptions = {
        "calculated_from_case_control": "Effective N calculated from case and control counts",
        "calculated_from_beta_se": "Calculated from harmonised BETA / SE",
        "standard_info": "Standard INFO scale",
        "warn": "warn — report disagreements and retain them at this check",
        "reject": "reject — remove affected variants at this check",
    }
    result = "; ".join(descriptions.get(value, _text(value)) for value in values) if values else "Not recorded"
    coverage = (group.get("source_coverage") or {}).get(key) or {}
    if values and coverage and not coverage.get("complete"):
        result += " — recorded for %s / %s chromosomes" % (
            _text(coverage.get("recorded_chromosomes")), _text(coverage.get("expected_chromosomes")),
        )
    return result


def _overview_inputs(record: Mapping, manifest: Mapping) -> list[tuple[str, str, int]]:
    dataset = manifest.get("dataset") or {}
    source = manifest.get("config") or {}
    pre = manifest.get("pre_vcf_summary") or {}
    chromosomes = sorted((dataset.get("chromosomes") or {}), key=_chromosome_sort_key)
    run = _key_value_table([
        ("Dataset", record.get("dataset_id") or manifest.get("sample_id")),
        ("Input file", record.get("input_file") or manifest.get("sumstat_file")),
        ("Trait type supplied", source.get("trait_type")),
        ("Recorded trait interpretation", (manifest.get("vcf_provenance") or {}).get("trait_type")),
        ("PostGWAS version", (manifest.get("vcf_provenance") or {}).get("postgwas_version")),
        ("Started", manifest.get("started")),
        ("Completed", manifest.get("completed_at")),
        ("Duration", _elapsed(manifest.get("elapsed_seconds")) if manifest.get("elapsed_seconds") is not None else None),
        ("Chromosomes included", ", ".join(chromosomes) if chromosomes else None),
        ("Chromosomes completed", _ratio(record.get("strand_chromosomes_completed"), record.get("strand_chromosomes_expected"), "expected chromosomes")),
        ("Failed chromosomes", "None" if dataset.get("failed") == [] else dataset.get("failed")),
        ("Resource validation", (dataset.get("resource_preflight") or {}).get("status")),
        ("Resource directory", source.get("resource_folder")),
        ("Dataset output directory", manifest.get("output_folder")),
    ], path_labels={"Input file", "Resource directory", "Dataset output directory"})
    input_rows = pre.get("total_variant_read", record.get("parsed_variants"))
    ready = pre.get("total_variant_remaining_for_harmonisation", record.get("input_ready_variants"))
    rows = [("Input variants", record.get("input_variants")), ("Rows read", input_rows)]
    rows.extend((label, _ratio(pre.get(key), input_rows, "rows read")) for label, key in (
        ("User-excluded chromosomes", "total_variant_removed_excluded_chromosomes"),
        ("Missing mandatory values — removed", "total_variant_removed_missing_values"),
        ("Invalid coordinates — removed", "total_variant_removed_null_coords"),
        ("Unsupported chromosomes — removed", "total_variant_removed_unsupported_chromosomes"),
        ("Non-standard alleles — removed", "total_variant_removed_non_standard_alleles"),
        ("User-excluded indels", "total_variant_removed_excluded_indels"),
        ("Rows in the user-excluded region", "total_variant_removed_excluded_region"),
        ("Duplicate variants — removed", "total_variant_removed_duplicates"),
    ))
    rows.extend([
        ("Ready for harmonisation", _ratio(ready, input_rows, "rows read")),
        ("Ready SNPs", _ratio(record.get("input_ready_snps"), ready, "ready variants")),
        ("Ready indels / other variants", _ratio(record.get("input_ready_indels_or_other_variants"), ready, "ready variants")),
    ])
    return [("Study and run", run, 2), ("Input validation", _key_value_table(rows), 3)]


def _study_z_p_table(agreement: Mapping[str, Any]) -> str:
    if "bands" not in agreement:
        return _key_value_table([("Outcome", agreement.get("reason") or "Disabled in configuration")])
    metadata = _key_value_table([
        ("Original P column and scale", f"{agreement['pvalue_column']} · {agreement['pvalue_scale']}"),
        ("Supplied Z column", agreement["z_column"]),
        ("Effect and SE columns", f"{_text(agreement['effect_column'])} / {_text(agreement['se_column'])}"),
        ("Test and tolerance", study_z_p_test_summary(agreement)),
        ("Minimum comparable pairs", agreement["minimum_pairs"]),
        ("Pairs using study-supplied Z", agreement["supplied_z_pairs"]),
        ("Pairs using calculated Z", agreement["effect_se_pairs"]),
        ("Supplied Z vs effect and SE disagreements", _ratio(
            agreement["z_beta_se_discordant"], agreement["z_beta_se_compared"], "comparable Z pairs",
        )),
        ("Reported raw P = 0 (excluded)", agreement["reported_zero"]),
        ("Missing original P", agreement["missing_pvalue"]),
        ("Invalid original P", agreement["invalid_pvalue"]),
        ("Valid P without a usable Z", agreement["missing_z_for_positive_p"]),
    ])
    recovery = ""
    minimum = agreement.get("minimum_recovery_agreement_fraction")
    if minimum is not None and agreement["pvalue_scale"] == "raw":
        recovery = _key_value_table([("Minimum agreement for zero-P recovery", _fraction(minimum))])
        recovery += _data_table(
            ("Group", "Valid positive P", "Agree", "Outside tolerance or conflicting Z",
             "No usable comparison", "Agreement among all valid positive P"),
            [
                (study_z_p_band_label(band), band["valid_positive_p"],
                 band["recovery"]["within_tolerance"], band["recovery"]["outside_tolerance"],
                 band["recovery"]["unavailable"], _fraction(band["recovery"]["agreement_fraction"]))
                for band in agreement["bands"]
            ],
        )
    return metadata + recovery + _data_table(
        ("Group", "Pairs", "Disagreed", "Disagreement", "Median signed gap (LP)",
         "95th percentile absolute gap (LP)", "Maximum absolute gap (LP)", "Outcome"),
        [
            (study_z_p_band_label(band), band["compared"], band["discordant"],
             _fraction(band.get("discordant_fraction")), band.get("median_signed_lp_gap"),
             band.get("p95_absolute_lp_gap"), band.get("max_absolute_lp_gap"),
             band["status"].replace("_", " "))
            for band in agreement["bands"]
        ],
    )


def _reference_allele_match_ratios(record: Mapping) -> dict[str, str]:
    matched = record.get("strand_matched")
    counts = effect_allele_match_counts(
        matched, {action: record.get(f"strand_{action}") for action in RESOLVED_STRAND_ACTIONS},
        accounting_balanced=record.get("strand_accounting_balanced") is True,
    )
    return {label: _ratio(count, matched, "reference-matched variants") for label, count in counts}


def _overview_alignment(record: Mapping, manifest: Mapping, evidence: Mapping) -> list[tuple[str, str, int]]:
    dataset = manifest.get("dataset") or {}
    decisions = dataset.get("study_decisions") or {}
    build = dataset.get("genome_build") or {}
    consensus = decisions.get("strand_consensus") or {}
    source = manifest.get("config") or {}
    provenance = manifest.get("vcf_provenance") or {}
    replacement = (decisions.get("eaf_replacement") or {}) if decisions.get("eaf_selected_source") == "replacement_reference" else None
    ptype = record.get("p_value_type")
    reference_checks = decisions.get("eaf_reference_decisions")
    if (decisions.get("eaf_is_maf_initial") is False and isinstance(reference_checks, Mapping)
            and reference_checks and all(value == 0 for value in reference_checks.values())):
        reference_checks = "No second-level MAF check needed: the input was not flagged as MAF-like"
    rows = [
        ("Genome build", _text(record.get("genome_build")) + " · " + _decision_source(record.get("genome_build_source"))),
        ("Build support", _ratio((build.get("matches") or {}).get(record.get("genome_build")), build.get("testable_variants"), "build-testable variants")),
        ("Effect type", _text(record.get("effect_type")) + " · " + _decision_source(record.get("effect_type_source"))),
        ("Effect transformation", record.get("effect_scale")),
        ("SE scale", _text(decisions.get("se_scale")) + " · " + _decision_source(decisions.get("se_scale_source"))),
        ("P-value type", _text(ptype) + " · " + _decision_source(record.get("p_value_type_source"))),
        ("P-value harmonisation", {"raw": "Raw probability scale retained; range policies still apply", "neglog10": "−log10(P) converted to raw P; range policies still apply"}.get(ptype)),
        ("Final frequency interpretation", _text(record.get("frequency_type")) + " · " + _decision_source(record.get("frequency_type_source"))),
        ("Initially MAF-like", decisions.get("eaf_is_maf_initial")),
        ("Original input frequency", decisions.get("eaf_input_interpretation")),
        ("Frequency reference-check outcomes", reference_checks),
        ("P-value VCF representation", provenance.get("pvalue_vcf_formula")),
    ]
    reporting_decisions = {**decisions, "report_failure": decisions.get("report_failure")
        or (manifest.get("failure") or {}).get("message") or record.get("failure_reason")}
    rows.extend((label, "; ".join(_external_filename(part) if part.startswith(("/", "~/")) else part
                                  for part in value.split("; "))
                 if label in {"Input source", "Replacement source"} and isinstance(value, str) else value)
                for _kind, label, value in frequency_summary_fields(
                    reporting_decisions, resources=(dataset.get("resource_preflight") or {}).get("resources_by_chromosome")))
    strand = [
        ("Strand reference", _text(record.get("strand_reference_panel")) + " / " + _text(record.get("strand_reference_population"))),
        ("Study strand consensus", record.get("strand_consensus")),
        ("Consensus support", _fraction(consensus.get("dominant_fraction")) + " among " + _text(consensus.get("informative")) + " informative variants"),
        ("Chromosomes with orientation evidence", _ratio(record.get("strand_chromosomes_summarized"), record.get("strand_chromosomes_expected"), "expected chromosomes")),
        (REFERENCE_ALLELE_MATCH_LABEL, _ratio(record.get("strand_matched"), record.get("strand_variants_evaluated"), "evaluated variants")),
        ("What the count includes", REFERENCE_ALLELE_MATCH_DEFINITION),
    ]
    strand.extend(_reference_allele_match_ratios(record).items())
    strand.extend((label, _ratio(record.get(key), record.get("strand_variants_evaluated"), "evaluated variants")) for label, key in (
        ("Forward / unchanged", "strand_forward"), ("Forward / allele-swapped", "strand_forward_swapped"),
        ("Reverse-complement", "strand_reverse_complement"), ("Reverse-complement + swap", "strand_reverse_complement_swapped"),
        ("Reference unmatched — retained", "strand_reference_unmatched_retained"),
        ("Reference ambiguous — forwarded", "strand_reference_ambiguous_forwarded"),
        ("Reference unmatched — removed", "strand_reference_unmatched"),
        ("Palindromic consensus/AF conflicts detected", "strand_palindromic_conflicts_detected"),
        ("Palindromic conflicts forwarded as listed", "strand_palindromic_conflicts_forwarded"),
        ("Palindromic conflicts aligned by consensus", "strand_palindromic_conflicts_retained_consensus"),
        ("Palindromic consensus/AF conflict — removed", "strand_palindromic_frequency_conflict"),
        ("Palindromic ambiguous — removed", "strand_palindromic_ambiguous"),
        ("Reference ambiguous — removed", "strand_reference_ambiguous"),
        ("Unsupported multiallelic effect orientations — removed", "strand_multiallelic_effect_orientation_unsupported"),
        ("Unsupported native frequency swaps — removed", "strand_native_multiallelic_eaf_swap_unsupported"),
        ("Total removed at strand alignment", "strand_removed_total"),
    ))
    frequency = evidence.get("frequency") or {}
    if replacement is not None:
        frequency_source = "Declared replacement population-reference proxy · " + _text(replacement.get("column"))
        reference_file = replacement.get("file")
        reference_column = replacement.get("column")
        input_frequency = decisions.get("eaf_evidence") or {}
        strand.extend([
            ("Original input frequencies usable for evidence", input_frequency.get("usable")),
            ("Original input frequencies excluded from evidence", input_frequency.get("unusable")),
        ])
    else:
        frequency_source = _text(decisions.get("eaf_provenance")) + " · " + _text(source.get("eaf_col") or source.get("eafcolumn"))
        reference_file = source.get("eaffile") or ("Not used" if decisions.get("eaf_provenance") == "study_supplied" else None)
        reference_column = source.get("eafcolumn") if source.get("eaffile") else ("Not used" if decisions.get("eaf_provenance") == "study_supplied" else None)
    strand.extend([
        ("EAF source", frequency_source),
        ("External EAF file / template", _external_filename(reference_file)),
        ("External EAF column", reference_column),
        ("Original study frequency column", source.get("eaf_col")),
        ("Reference EAF values retained", _evidence_count(frequency, "eaf_replacement_rows")),
        ("Non-palindromic AF comparisons", _evidence_count(frequency, "strand_non_palindromic_af_comparable")),
        ("Non-palindromic AF disagreements", _evidence_count(frequency, "strand_non_palindromic_af_discordant")),
        ("Non-palindromic disagreement action", _evidence_sources(frequency, "strand_af_discordance_action")),
        ("Palindromic AF comparisons", _evidence_count(frequency, "strand_palindromic_af_comparable")),
        ("Palindromic AF disagreements", _evidence_count(frequency, "strand_palindromic_af_discordant")),
        ("Palindromic disagreement action", _evidence_sources(frequency, "strand_palindromic_af_discordance_action")),
    ])
    note = '<p class="section-note">Strand and AF checks overlap within one stage; do not add their removal totals. A warning does not mean AF was changed. External EAF is a reference estimate, not a measurement from the study.</p>'
    sections = [("Study-wide decisions", _key_value_table(rows), 3)]
    if "study_z_p_agreement" in decisions:
        sections.append((STUDY_Z_P_SECTION, _study_z_p_table(decisions["study_z_p_agreement"]), 3))
    if alignment := decisions.get("eaf_alignment"):
        fields = eaf_alignment_fields(alignment)
        sections.append(("Study EAF alignment", _key_value_table(
            [(label, value) for _, label, value in fields],
        ), 3))
    sections.append(("Strand and allele-frequency harmonisation", _key_value_table(strand) + note, 4))
    return sections


def _overview_statistics(record: Mapping, manifest: Mapping, evidence: Mapping) -> str:
    source = manifest.get("config") or {}
    provenance = manifest.get("vcf_provenance") or {}
    samples = evidence.get("sample_size") or {}
    effects = evidence.get("effects") or {}
    pvalues = evidence.get("pvalues") or {}
    info = evidence.get("info") or {}
    rows = [
        ("Sample-size handling", _evidence_sources(samples, "Neff_status")),
        ("Sample-size formula", provenance.get("sample_size_formula")),
        ("Case-count source", _evidence_sources(samples, "ncase_source")),
        ("Control / total-count source", _evidence_sources(samples, "ncontrol_source")),
        ("Missing sample sizes detected", _evidence_count(samples, "variants_affected")),
        ("Missing sample-size policy", _evidence_sources(samples, "missing_action")),
        ("Missing sample sizes filled", _evidence_count(samples, "variants_imputed")),
        ("Missing sample sizes removed", _evidence_count(samples, "variants_removed")),
        ("BETA source", provenance.get("effect_source")),
        ("Effect input column", source.get("beta_or_col")),
        ("SE source", provenance.get("se_source")),
        ("SE input column", source.get("se_col")),
        ("Z source", provenance.get("z_source") or _evidence_sources(effects, "z_source")),
    ]
    rows.extend((label, _evidence_count(effects, key)) for label, key in (
        ("BETA reconstructed from Z", "beta_derived_from_z"),
        ("SE reconstructed from Z-only inputs", "se_reconstructed_from_z"),
        ("Missing SE recovered from Z", "se_recovered_from_z"),
        ("Missing SE recovered from P", "se_missing_recovered_from_pvalue"),
        ("SE using an explicit zero-P approximation", "se_from_zero_p_approximation"),
    ))
    rows.extend((label, _evidence_count(pvalues, key)) for label, key in (
        ("P-values clipped below the limit", "variants_with_pvalues_clipped_low"),
        ("P-values clipped above the limit", "variants_with_pvalues_clipped_high"),
    ))
    if ((pvalues.get("counts") or {}).get("zero_p_reported") or {}).get("value"):
        rows.append(("Reported zero P action", _evidence_sources(pvalues, "zero_p_action")))
        rows.extend((label, _evidence_count(pvalues, key)) for label, key in (
            ("Literal zeros at the P-value step", "zero_p_reported"),
            ("Zero P-values recovered", "zero_p_recovered"),
            ("Recovered P-values capped", "zero_p_recovered_capped"),
            ("Zero P-values force-capped", "zero_p_force_capped"),
            ("Reported zero P-values rejected", "zero_p_rejected"),
        ))
    rows.extend([
        ("Invalid effect-statistic removals before VCF", record.get("pre_vcf_invalid_effect_statistic_removals")),
        ("INFO source", _external_filename(source.get("provided_external_info_file") or source.get("infofile"))
         if source.get("info_source") == "external" else source.get("info_source_detail") or _evidence_sources(info, "source")),
        ("Fixed INFO assigned by user", "Not used" if source.get("info_source") in {"internal", "external"} else source.get("fixed_info")),
        ("INFO metric type", _evidence_sources(info, "info_score_type")),
        ("Missing INFO at stage end", _evidence_count(info, "missing_info_after")),
        ("INFO rounding corrections", _evidence_count(info, "rescaled_within_tolerance")),
        ("Out-of-range INFO rejected", _evidence_count(info, "rejected_out_of_range")),
        ("Missing INFO rejected", _evidence_count(info, "rejected_missing")),
    ])
    body = _key_value_table(rows)
    validation = evidence.get("validation") or {}
    checks = []
    for key, title in (("beta_se_z", "Z versus BETA / SE"), ("z_p", "Z versus P")):
        group = validation.get(key) or {}
        checks.append((title, *(_evidence_count(group, name) for name in ("checked", "discordant", "removed", "retained_discordant")), _evidence_sources(group, "action")))
    body += '<h5>Statistical consistency</h5>' + _data_table(
        ("Check", "Compared", "Disagreed", "Removed", "Retained by this check", "Policy"), checks,
    )
    ranges = []
    for column, bounds in (samples.get("ranges") or {}).items():
        coverage = bounds.get("coverage") or {}
        ranges.append((column, bounds.get("min"), bounds.get("max"),
                       _ratio(coverage.get("recorded_chromosomes"), coverage.get("expected_chromosomes"), "expected chromosomes")))
    body += '<h5>Recorded sample-size ranges</h5>' + (_data_table(("Column", "Minimum", "Maximum", "Coverage"), ranges)
        if ranges else '<p class="section-note">Sample-size ranges not recorded.</p>')
    body += _mapping_details("Missing sample-size plan", samples.get("missing_plan") or {})
    return body + '<p class="section-note">Counts refer to their own stages. Supplied and reconstructed statistics, external INFO proxies and fixed constants are different sources. A zero is displayed only when supported by recorded evidence; partial coverage is labelled.</p>'


def _overview_export(record: Mapping, manifest: Mapping, evidence: Mapping) -> str:
    dataset = manifest.get("dataset") or {}
    pre = manifest.get("pre_vcf_summary") or {}
    merged = manifest.get("merged_vcfs") or {}
    vcf = evidence.get("vcf") or {}
    configuration = ((manifest.get("report_context") or {}).get("configuration") or {}).get("harmonisation") or {}
    target_build = (configuration.get("vcf_processing") or {}).get("target_builds", {}).get(record.get("genome_build"))
    rows = [
        ("Exported to GWAS-to-VCF", pre.get("total_variant_in_vcf_input", record.get("harmonised_variants"))),
        ("Pre-VCF rejections", _ratio(record.get("rejected_variants"), record.get("parsed_variants", record.get("input_variants")), "rows read")),
        ("Unprocessed rows from failed chromosomes", record.get("unprocessed_failed_chromosome_variants")),
        ("Accounting balanced", pre.get("row_accounting_balanced", record.get("row_accounting_balanced"))),
        ("Accounting complete", pre.get("row_accounting_complete", record.get("row_accounting_complete"))),
        ("Assessed merged VCF — " + _text(manifest.get("qc_genome_build") or record.get("genome_build")), record.get("final_vcf_variants")),
        ("SNPs in assessed merged VCF", _ratio(record.get("final_vcf_snps"), record.get("final_vcf_variants"), "assessed VCF records")),
        ("Indels / other in assessed merged VCF", _ratio(record.get("final_vcf_indels_or_other_variants"), record.get("final_vcf_variants"), "assessed VCF records")),
        ("Liftover", {"skipped_by_request": "Skipped by request", "performed": "Performed"}.get(record.get("liftover_status"))),
        ("Target genome build", "Not applicable" if record.get("liftover_status") == "skipped_by_request" else target_build),
        ("Records with swapped alleles", record.get("liftover_swapped")),
        ("Records with a reference allele added", record.get("liftover_reference_added")),
    ]
    rows.extend((label, _evidence_count(vcf, key)) for label, key in (
        ("Adapter output — recorded chromosome total", "adapter_output"),
        ("After normalization — recorded chromosome total", "normalization_output"),
        ("Entering liftover", "liftover_input"), ("Liftover plugin rejections", "liftover_rejected"),
        ("Successfully lifted but excluded by swap policy", "liftover_swap_excluded"),
        ("Target output — recorded chromosome total", "target_output"),
    ))
    rows.extend([
        ("Liftover swap policy", _evidence_sources(vcf, "swap_policy")),
        ("Merge outcome", merged.get("merge_status")),
        ("Required merge failures", "None" if merged.get("required_merge_failures") == [] else merged.get("required_merge_failures")),
    ])
    reasons = dataset.get("reject_counts") or {}
    losses = _data_table(("Recorded pre-VCF rejection reason", "Rejected / rows read"), [
        (str(reason).replace("_", " "), _ratio(count, record.get("parsed_variants", record.get("input_variants")), "rows read"))
        for reason, count in reasons.items() if isinstance(count, (int, float)) and count > 0
    ]) if reasons else '<p class="section-note">Detailed rejection counts not recorded.</p>'
    return _key_value_table(rows) + losses + '<p class="section-note">Target counts above are sums of recorded chromosome liftover outcomes, not a new count of the merged target VCF. Successfully lifted variants excluded by policy are not liftover failures. Pre-VCF rejections, liftover exclusions and QC flags are separate; do not add them together.</p>'


def _overview_final_qc(record: Mapping, manifest: Mapping) -> list[tuple[str, str, int]]:
    population = manifest.get("population_frequency_qc") or {}
    replacement_selected = ((manifest.get("dataset") or {}).get("study_decisions") or {}).get("eaf_selected_source") == "replacement_reference"
    selected = (population.get("populations") or {}).get(record.get("closest_population")) or {}
    assessment = manifest.get("qc_assessment") or {}
    detail = (manifest.get("report_context") or {}).get("qc_assessment") or {}
    raw = detail.get("raw") or {}
    passed = detail.get("qc_passed") or {}
    frequencies = _key_value_table([
        ("Assessment genome build", manifest.get("qc_genome_build") or record.get("genome_build")),
        ("Comparison panel / population", _text(record.get("comparison_af_panel")) + " / " + _text(record.get("comparison_af_population"))),
        ("AF agreement criterion", "Absolute AF difference ≤ " + _text(record.get("af_difference_cutoff"))),
        ("Concordant AF", _ratio(record.get("af_concordant_variants"), record.get("af_comparable_variants"), "comparable variants")),
        ("Discordant AF", _ratio(record.get("af_mismatched_variants"), record.get("af_comparable_variants"), "comparable variants")),
        ("Missing selected output AF" if replacement_selected else "Missing study AF", _ratio(record.get("study_af_missing"), record.get("final_vcf_variants"), "assessed VCF records")),
        ("Missing reference AF", _ratio(record.get("reference_af_missing"), record.get("final_vcf_variants"), "assessed VCF records")),
        ("Most similar reference population", record.get("closest_population")),
        ("Reference-population AF correlation", selected.get("pearson_correlation")),
        ("Population-correlation comparable variants", selected.get("comparable_variants", population.get("comparable_variants"))),
        ("Population comparison status", population.get("status")),
        ("Population comparison decision", population.get("decision_reason")),
        ("Population comparison VCF", population.get("raw_merged_vcf")),
    ], path_labels={"Population comparison VCF"})
    frequencies += '<h5>GWAS AF versus every reference population</h5>' + _population_comparison_table(population, compact=True)
    frequencies += '<p class="section-note">Population correlations use the common eligible records from the unfiltered input-build merged VCF; missingness uses all its records. Higher correlation and smaller mean AF difference indicate greater similarity, not confirmed ancestry. If study AF came from a reference panel, similarity to that panel is not independent evidence. The selected-reference AF agreement check above has its own denominator.</p>'
    qc = _key_value_table([
        ("Genome build assessed", manifest.get("qc_genome_build") or record.get("genome_build")),
        ("Active QC rules", record.get("qc_active_rule_count")),
        ("All variants passing", _ratio(record.get("qc_passed_variants"), record.get("final_vcf_variants"), "assessed VCF records")),
        ("All variants failing ≥1 rule", _ratio(assessment.get("excluded"), record.get("final_vcf_variants"), "assessed VCF records")),
        ("SNPs passing", _ratio(record.get("qc_passed_snps"), record.get("final_vcf_snps"), "SNPs in the assessed VCF")),
        ("SNPs failing ≥1 rule", _ratio(record.get("qc_failed_snps"), record.get("final_vcf_snps"), "SNPs in the assessed VCF")),
        ("Indels / other passing", _ratio(passed.get("num_non_snps"), raw.get("num_non_snps"), "non-SNP records")),
        ("QC-passed missing / invalid Neff", record.get("qc_passed_missing_or_invalid_neff")),
        ("QC-passed missing INFO", record.get("qc_passed_missing_imputation_score")),
        ("QC-passed low Neff", _ratio(record.get("qc_passed_low_neff_variants"), passed.get("effective_sample_size_available"), "QC-passed variants with available Neff")),
        ("Low-Neff threshold", record.get("neff_minimum_threshold")),
        ("QC-passed Neff upper outliers", record.get("qc_passed_neff_upper_outliers")),
    ])
    rules = [(rule.get("label"), _ratio(rule.get("failed_raw"), record.get("final_vcf_variants"), "assessed VCF records"), rule.get("criterion")) for rule in detail.get("rules") or []]
    qc += _data_table(("Active rule", "Failing records", "Criterion"), rules) if rules else '<p class="section-note">Individual QC-rule outcomes not recorded.</p>'
    qc += '<p class="important-note"><strong>The merged VCF retains all its records.</strong> QC counts apply to the assessed build. A record can fail more than one rule. Low-Neff and upper-tail findings are diagnostics unless an active rule excludes them.</p>'
    return [("Reference-frequency QC", frequencies, 6), ("Final VCF QC", qc, 6)]


def _results_overview(record: Mapping, manifest: Mapping, report_path: str | Path | None) -> str:
    evidence = summarise_chromosome_evidence(manifest)
    blocks = _overview_inputs(record, manifest) + _overview_alignment(record, manifest, evidence)
    blocks.extend([
        ("Sample size and statistical handling", _overview_statistics(record, manifest, evidence), 4),
        ("Export, VCF creation, and liftover", _overview_export(record, manifest, evidence), 5),
    ])
    blocks.extend(_overview_final_qc(record, manifest))
    links = _output_paths(record, manifest)
    downloads = [(label, path) for label, path in links if label in {"Dataset manifest", "Rejected variants", "Reject-reason table", "VCF QC — html"} or label.startswith("Merged output — ")]
    blocks.append(("Final takeaway", _attention(record, manifest, report_path) + '<h5>Outputs and supporting evidence</h5>' + _output_links(downloads, report_path), 8))
    prefix = "dataset-" + _safe_id(record.get("dataset_id") or manifest.get("sample_id") or "Dataset")
    cards = _metric_cards((
        ("Processing status", record.get("status") or manifest.get("status"), "status"),
        ("Input variants", record.get("input_variants"), "number"),
        ("Pre-VCF rejected", record.get("rejected_variants"), "number"),
        ("VCF — " + _text(manifest.get("qc_genome_build") or record.get("genome_build")), record.get("final_vcf_variants"), "number"),
        ("Variants passing QC", record.get("qc_passed_variants"), "number"),
        ("Variants failing QC", (manifest.get("qc_assessment") or {}).get("excluded"), "number"),
    ))
    cards += _metric_cards((
        ("Inferred genome build", record.get("genome_build_detected"), "text"),
        ("Detected effect type", record.get("effect_type_detected"), "text"),
        ("Detected P-value type", record.get("p_value_type_detected"), "text"),
        ("Most similar reference population", record.get("closest_population"), "text"),
    ))
    navigation = '<nav class="overview-nav" aria-label="Results summary"><ol>%s</ol></nav>' % "".join(
        '<li><a href="#%s-overview-%d">%s</a></li>' % (prefix, number, escape(title))
        for number, (title, _, _) in enumerate(blocks, 1)
    )
    panels = "".join('<section class="overview-panel" id="%s-overview-%d"><header><h4>1.%d %s</h4><a href="#%s-section-%d">Detailed evidence →</a></header>%s</section>' % (
        prefix, number, number, escape(title), prefix, target, body,
    ) for number, (title, body, target) in enumerate(blocks, 1))
    return cards + '<p class="important-note">Processing completion and scientific QC are different outcomes. Detected values are recorded inference results, not proof of the study semantics; the settings actually used and their sources appear in 1.3. Counts describe the named stage and build. Missing evidence is not a zero or a passing result.</p>' + navigation + '<div class="overview-panels">' + panels + '</div>'


def _dataset_article(
    record: Mapping[str, Any],
    manifest: Mapping[str, Any],
    *,
    heading_level: int,
    include_report_link: bool,
    include_overview: bool = True,
    report_path: str | Path | None = None,
) -> str:
    dataset_id = record.get("dataset_id") or manifest.get("sample_id") or "Dataset"
    title_tag = "h%d" % heading_level
    report_link = ""
    if include_report_link and record.get("html_report"):
        report_link = '<a class="button" href="%s">Open dataset-only report</a>' % escape(
            _href(record.get("html_report"), report_path) or "#", quote=True,
        )
    contents = [("Results at a glance", _results_overview(record, manifest, report_path))] if include_overview else []
    contents.extend(_workflow_sections(record, manifest, report_path))
    prefix = "dataset-" + _safe_id(dataset_id)
    navigation = '<nav class="section-nav" aria-label="Report sections"><ol>%s</ol></nav>' % "".join(
        '<li><a href="#%s-section-%d">%s</a></li>' % (prefix, index, escape(title))
        for index, (title, _body) in enumerate(contents, 1))
    sections = "".join('<section class="report-section" id="%s-section-%d"><h3>%d. %s</h3>%s</section>' % (
        prefix, index, index, escape(title), body,
    ) for index, (title, body) in enumerate(contents, 1))
    return (
        '<article id="dataset-%s" class="dataset"><header class="dataset-header">'
        '<div><%s>%s</%s><p>Harmonisation dataset report</p></div>%s</header>'
        '%s%s</article>'
        % (
            _safe_id(dataset_id), title_tag, escape(str(dataset_id)), title_tag,
            report_link, navigation, sections,
        )
    )


def _document(
    title: str, header: str, body: str, *, provenance: str | None = None,
    footer: str | None = None,
) -> str:
    provenance = provenance or (
        "<strong>Evidence reuse:</strong> this report is rendered from the existing harmonisation "
        "run summary, dataset manifest, and QC report references. It does not reread summary "
        "statistics or VCFs and does not calculate new scientific metrics."
    )
    footer = footer or (
        "PostGWAS harmonisation report · review the linked canonical manifest and QC tables "
        "for machine-readable provenance."
    )
    return """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>%s</title>
<style>%s</style>
</head>
<body>
%s
<main class="container">
<div class="provenance-note">%s</div>
%s
</main>
<footer class="footer">%s</footer>
</body>
</html>
""" % (escape(title), WORKFLOW_REPORT_STYLES, header, provenance, body, escape(footer))


def _with_saved_qc_assessment(record, manifest):
    """Hydrate saved evidence once at the report boundary."""
    context = manifest.get("report_context") or {}
    if context.get("qc_assessment"):
        return manifest
    manifest_path = Path(record["manifest"]) if record.get("manifest") else None
    assessment = load_qc_assessment_report(manifest_path, manifest, required=False)
    return {**manifest, "report_context": {**context, "qc_assessment": assessment}} if assessment else manifest


def _outcome_assessment(manifest):
    return (manifest.get("report_context") or {}).get("qc_assessment") or {}


def _outcome_vcf_files(manifest):
    merged = manifest.get("merged_vcfs") or {}
    for build in manifest.get("output_builds") or ():
        if path := merged.get(build.lower()) or merged.get(build):
            local = Path(path)
            index = next((str(candidate) for suffix in (".tbi", ".csi")
                          if (candidate := Path(str(local) + suffix)).is_file()), None) if local.is_file() else None
            yield build, path, index


def _outcome_downloads(record, manifest):
    files = [(label, path) for label, path in _output_paths(record, manifest)
             if path and label in {"Dataset manifest", "Reject-reason table", "VCF QC — html", "GWAS–VCF comparison report"}]
    for build, path, index in _outcome_vcf_files(manifest):
        files.append((f"{build} VCF file", path))
        if index:
            files.append((f"{build} VCF index", index))
    return files


def _outcome_stage_rows(record, manifest, assessed_build, assessed_raw):
    """Compare the same variant classes at input, conversion, and VCF boundaries."""
    pre = manifest.get("pre_vcf_summary") or {}
    stages = (manifest.get("pvalue_stage_counts") or {}).get("stages") or {}
    headers = manifest.get("vcf_header_summary") or {}
    input_fields = (manifest.get("dataset") or {}).get("field_completeness") or {}

    def stage_row(label, key, total, snps=None, indels=None):
        stage = stages.get(key) or {}
        total = stage.get("records", total)
        classified = stage.get("by_variant_type")
        if classified is not None:
            if snps is None:
                snps = classified.get("snp", {}).get("records", 0)
            if indels is None:
                indels = classified.get("indel", {}).get("records", 0)
        if indels is None and total is not None and snps == total:
            indels = 0
        other = total - snps - indels if all(isinstance(n, int) for n in (total, snps, indels)) else None
        return label, total, snps, indels, other

    rows = [
        stage_row("Original summary statistics", "input", pre.get("total_variant_infile", record.get("input_variants")),
                  input_fields.get("original_input_snv_rows")),
        stage_row("Sent to GWAS-to-VCF", "adapter_input", pre.get("total_variant_in_vcf_input")),
    ]
    for build in manifest.get("output_builds") or ():
        header = headers.get(build) or {}
        raw = assessed_raw if build == assessed_build else {}
        rows.append(stage_row(
            f"{build} VCF file", build, header.get("records", raw.get("num_records")),
            header.get("snvs", raw.get("num_snps")), header.get("indels", raw.get("num_indels")),
        ))
    return rows


def _outcome_pvalue_rows(audit, builds, assessed_build, assessment):
    thresholds = audit.get("thresholds") or {}
    if not thresholds:
        return []
    stages = audit.get("stages") or {}
    passed_pvalues = assessment.get("qc_passed_pvalue_counts") or {}
    passed = assessment.get("qc_passed") or {}
    passed_counts = passed_pvalues.get("counts") if passed_pvalues.get("thresholds") == thresholds else None
    columns = ("genome_wide", "suggestive", "nominal")
    rows = []

    def add(label, total, typed, totals):
        for kind, type_label, metric in (("all", "All records", "num_records"),
                                         ("snp", "SNPs", "num_snps"),
                                         ("indel", "Indels", "num_indels")):
            counts = total if kind == "all" else (typed or {}).get(kind, {})
            records = totals.get(metric, counts.get("records"))
            if records is None and typed is not None and kind not in typed:
                records = 0
            rows.append((label, type_label, records, *(0 if records == 0 else counts.get(key) for key in columns)))

    for key, label in (("input", "Original summary statistics"), ("adapter_input", "Sent to GWAS-to-VCF"),
                       *((build, f"{build} VCF file") for build in builds)):
        if key in stages:
            counts = stages[key]
            add(label, counts, counts.get("by_variant_type"), {})
    if assessed_build and passed:
        add(f"{assessed_build} VCF · passed QC", (passed_counts or {}).get("all", {}), passed_counts, passed)
    return rows


def _outcome_pvalue_table(audit, builds, assessed_build, assessment):
    """Compare significance counts for all records, SNPs and indels at each stage."""
    rows = _outcome_pvalue_rows(audit, builds, assessed_build, assessment)
    if not rows:
        return ""
    return "<h3>Significance counts by stage and variant type</h3>" + _data_table(
        ("Stage", "Variant type", "Records", *significance_headers(audit["thresholds"])), rows, numeric_columns=(2, 3, 4, 5),
    ) + ('<p class="section-note">The columns are genome-wide, suggestive, and nominal reporting thresholds. '
         'Counts overlap. The QC-passed rows use the assessed VCF and its active QC rules.</p>')


def _dataset_outcome(record, manifest, report_path, *, heading="Dataset outcome and outputs"):
    """Show the reported results from existing counts before the detailed audit."""
    assessment = _outcome_assessment(manifest)
    rules = assessment.get("rules") or ()
    qc_summary = manifest.get("qc_assessment") or {}
    raw, passed = (assessment.get(stage) or {} for stage in ("raw", "qc_passed"))
    dataset = manifest.get("dataset") or {}
    audit = manifest.get("pvalue_stage_counts") or {}
    stages = audit.get("stages") or {}
    build = assessment.get("genome_build") or manifest.get("qc_genome_build") or record.get("genome_build")
    total = raw.get("num_records", qc_summary.get("raw_variants", record.get("final_vcf_variants")))
    qc_passed = passed.get("num_records", qc_summary.get("qc_passed_variants", record.get("qc_passed_variants")))
    status = record.get("status") or manifest.get("status")
    dataset_status = "Completed" if _status(status) == "OK" else _status(status).replace("_", " ").capitalize()
    context = [dataset_status]
    completed = dataset.get("completed")
    schedules = dataset.get("chromosomes")
    if completed is not None and schedules:
        context.append(f"{len(completed)} of {len(schedules)} chromosomes")
    vcf_files = list(_outcome_vcf_files(manifest))
    if vcf_files:
        context.append(f"{sum(index is not None for _, _, index in vcf_files)} of {len(vcf_files)} VCF files indexed")
    if build and total is not None:
        context.append(f"QC assessed on {build}")
    body = '<p class="section-note">' + escape(" · ".join(context)) + '</p>'
    if reason := record.get("failure_reason"):
        body += '<p class="important-note">' + escape(str(reason)) + '</p>'
    body += "<h3>Records by stage</h3>" + _data_table(
        ("Stage", "Total records", "SNPs", "Indels", "Other records"),
        _outcome_stage_rows(record, manifest, build, raw), numeric_columns=(1, 2, 3, 4),
    )
    body += '<p class="section-note">Other records include variant types outside SNPs and sequence-resolved indels, including non-standard input alleles.</p>'
    provenance = manifest.get("vcf_provenance") or {}
    decisions = dataset.get("study_decisions") or {}
    inferred = (dataset.get("genome_build") or {}).get("inferred_build")
    decision_fields = [
        ("Input genome build", inferred),
        ("Effect size", provenance.get("effect_harmonisation") or decisions.get("effect_type")),
        ("P-value type", provenance.get("pvalue_input_scale") or decisions.get("pvalue_type")),
        ("Allele frequency source", provenance.get("af_source")),
        ("Imputation quality source", provenance.get("info_source")),
    ]
    if total is not None:
        rows = []
        for label, key, before, after in (
            ("All records", "num_records", total, qc_passed),
            ("SNPs", "num_snps", record.get("final_vcf_snps"), record.get("qc_passed_snps")),
            ("↳ Palindromic SNPs", "num_palindromic_snps", None, None),
            ("Indels", "num_indels", None, None),
            ("↳ Insertions", "num_insertions", None, None),
            ("↳ Deletions", "num_deletions", None, None),
            ("Other variants", "num_other_variants", None, None),
        ):
            before, after = raw.get(key, before), passed.get(key, after)
            failed = before - after if isinstance(before, int) and isinstance(after, int) else None
            rate = "—" if before == 0 else format_metric_percent(after, before) if before and after is not None else None
            rows.append((label, before, after, failed, rate))
        body += f'<h3>{escape(str(build or "VCF"))} variant counts and QC</h3>' + _data_table(
            ("Variant type", "In VCF", "Passed all QC", "Failed ≥1 check", "Pass rate"), rows,
            numeric_columns=(1, 2, 3, 4),
        )
        body += '<p class="section-note">Indented rows are subsets of the variant type above them.</p>'

    thresholds = audit.get("thresholds") or {}
    significance = stages.get(build) or {}
    if "genome_wide" in thresholds and "genome_wide" in significance:
        label = f"Genome-wide reporting cutoff · P ≤ {thresholds['genome_wide']:g}"
        detail = [(label, significance["genome_wide"])]
        by_type = significance.get("by_variant_type")
        if by_type is not None:
            detail.extend((title, by_type[kind].get("genome_wide") if kind in by_type else 0)
                          for kind, title in (("snp", "SNPs meeting cutoff"), ("indel", "Indels meeting cutoff")))
        if rules:
            qc_rule = next((rule for rule in rules if rule.get("key") == "significance"), None)
            detail.append(("P-value QC filter", qc_rule["criterion"] if qc_rule else "Disabled"))
        body += "<h3>P-value reporting</h3>" + _key_value_table(detail)
    body += _outcome_pvalue_table(audit, manifest.get("output_builds") or (), build, assessment)
    major = sorted((rule for rule in rules if rule.get("failed_raw", 0)),
                   key=lambda rule: -rule["failed_raw"])[:2]
    if major:
        body += "<h3>Main contributors to QC failure</h3>" + _data_table(
            ("QC check", "Pass condition", "Records failing this check", "Failed only this check"), [
                (rule["label"], rule["criterion"], rule["failed_raw"], rule.get("unique_only_raw"))
                for rule in major
            ], numeric_columns=(2, 3),
        )
        overlap = assessment.get("overlap_variants")
        note = f"{_text(overlap)} records failed more than one check." if overlap is not None else "A record can fail more than one check."
        body += '<p class="section-note">' + escape(note) + '</p>'
    elif rules:
        body += '<p class="section-note">No records failed the active QC checks.</p>'

    palindromic_failures = assessment.get("palindromic_qc_failures")
    if palindromic_failures is not None:
        palindromic_rules = [rule for rule in rules if "palindromic_failed" in rule]
        body += '<details><summary>Palindromic SNP QC by rule</summary>' + _key_value_table([
            ("Failed exactly one check", palindromic_failures.get("failed_one_rule")),
            ("Failed multiple checks", palindromic_failures.get("failed_multiple_rules")),
        ]) + _data_table(
            ("QC check", "Palindromic SNPs failing check", "Failed only this check"),
            [(rule["label"], rule["palindromic_failed"], rule.get("palindromic_unique"))
             for rule in palindromic_rules], numeric_columns=(1, 2),
        ) + '</details>'

    if any(value for _, value in decision_fields):
        body += "<h3>Study decisions</h3>" + _key_value_table(
            (label, value) for label, value in decision_fields if value
        )
    downloads = _outcome_downloads(record, manifest)
    if downloads:
        body += "<h3>Downloads</h3>" + _output_links(downloads, report_path)
    return f'<section class="overview dataset-outcome" data-postgwas-static-tables><h2>{escape(heading)}</h2>{body}</section>'


def render_dataset_report(
    record: Mapping[str, Any], manifest: Mapping[str, Any],
    *, report_path: str | Path | None = None,
) -> str:
    """Render one complete dataset report from already-persisted evidence."""
    manifest = _with_saved_qc_assessment(record, manifest)
    dataset_id = str(record.get("dataset_id") or manifest.get("sample_id") or "Dataset")
    record = {**record, "dataset_id": dataset_id, "status": record.get("status") or manifest.get("status")}
    report_path = report_path or record.get("html_report")
    primary = _run_primary_sections(
        [record], {dataset_id: manifest},
        supplements=_dataset_report_supplements(record, manifest, report_path),
    )
    header = (
        '<header class="page-header"><p class="eyebrow">PostGWAS</p>'
        '<h1>%s</h1><p class="lede">Harmonisation input, scientific decisions, '
        'chromosome processing, VCF content, QC, and output provenance.</p></header>'
        % escape(str(dataset_id))
    )
    return _document(
        "%s — PostGWAS harmonisation report" % dataset_id,
        header,
        _dataset_outcome(record, manifest, report_path)
        + _pre_vcf_audit_report([record], {dataset_id: manifest})
        + '<details class="overview"><summary>Detailed evidence by processing step</summary>'
        + primary + _dataset_article(
            record, manifest, heading_level=2, include_report_link=False,
            include_overview=False, report_path=report_path,
        ) + '</details>',
    )


def _dataset_report_supplements(record, manifest, report_path):
    """Place dataset-only evidence beside its matching run report section."""
    def details(title, body):
        return f'<details><summary>{escape(title)}</summary>{body}</details>'

    evidence = summarise_chromosome_evidence(manifest)
    supplements = {"outcome": _attention(record, manifest, report_path)}
    for title, body, _ in _overview_inputs(record, manifest):
        supplements["prepare"] = supplements.get("prepare", "") + details(title, body)
    alignment = _overview_alignment(record, manifest, evidence)
    sections = {
        "Study-wide decisions": "build",
        STUDY_Z_P_SECTION: "pvalue",
        "Strand and allele-frequency harmonisation": "af",
    }
    for title, body, _ in alignment:
        if section := sections.get(title):
            supplements[section] = details(title, body)
    supplements["se"] = details(
        "Sample size and statistical handling", _overview_statistics(record, manifest, evidence),
    )
    supplements["vcf-qc"] = details(
        "Export, VCF creation, and liftover", _overview_export(record, manifest, evidence),
    ) + "".join(details(title, body) for title, body, _ in _overview_final_qc(record, manifest))
    return supplements


def _run_matrix(columns, rows, *, cell_links=None, row_heading="Result"):
    """Render one check per row and preserve the sample-sheet column order."""
    headings = (row_heading, *(str(record.get("dataset_id")) for record, _ in columns))
    return _data_table(headings, [
        (label, *(value(record, manifest) for record, manifest in columns))
        for label, value in rows
    ], cell_links=cell_links)


def _pvalue_stage_tables(columns):
    """Present the same saved stage evidence in the dataset and run reports."""
    audits = [manifest.get("pvalue_stage_counts") or {} for _, manifest in columns]
    stages = dict(stage for audit in audits for stage in stage_labels(audit))
    if not any(audits):
        return ""
    metrics = ("Records", "Genome-wide significant", "Below the suggestive cutoff",
               "Nominally significant", "Zero P", "Missing or invalid P")

    def counts(manifest, stage):
        return ((manifest.get("pvalue_stage_counts") or {}).get("stages") or {}).get(stage) or {}

    def thresholds(_, manifest):
        values = (manifest.get("pvalue_stage_counts") or {}).get("thresholds")
        return " · ".join(significance_headers(values)) if values else None

    def variant_count(record, manifest, stage, variant, metric):
        typed = counts(manifest, stage).get("by_variant_type")
        if typed is None:
            return None
        return typed[variant].get(metric) if variant in typed else 0

    body = (
        '<h3>P-value counts by stage</h3><p class="section-note">The original input is counted before filtering. '
        'Threshold counts overlap and use positive P-values. VCF counts use the stored −log10(P) as displayed by bcftools. '
        'Rounding at a cutoff can change the comparison.</p>'
    )
    body += _run_matrix(columns, [("Significance cutoffs", thresholds)])
    for stage, label in stages.items():
        rows = [
            (name, lambda _, m, field=field: counts(m, stage).get(field))
            for name, field in zip(metrics, COUNT_FIELDS)
        ]
        rows.extend([
            ("P-value field", lambda _, m: counts(m, stage).get("field")),
            ("P-value scale", lambda _, m: {"raw": "Raw P", "neglog10": "−log10(P)"}.get(
                counts(m, stage).get("scale"))),
            ("Records at printed VCF cutoffs", lambda _, m: " · ".join(
                f"{key.replace('_', ' ')} {value:,}"
                for key, value in counts(m, stage).get("printed_cutoff_counts", {}).items()
            ) or None),
        ])
        body += f"<h4>{escape(label)}</h4>" + _run_matrix(columns, rows)
        if any(counts(manifest, stage).get("by_variant_type") is not None for _, manifest in columns):
            breakdown = [
                (f"{title} · {metric_label}", partial(variant_count, stage=stage, variant=variant, metric=metric))
                for variant, title in VARIANT_TYPES
                if any((counts(manifest, stage).get("by_variant_type") or {}).get(variant, {}).get("records")
                       for _, manifest in columns)
                for metric_label, metric in zip(metrics, COUNT_FIELDS)
            ]
            if breakdown:
                body += '<details><summary>Counts by variant type</summary>' + _run_matrix(columns, breakdown) + '</details>'
    qc_rows_by_dataset = []
    for audit, (_, manifest) in zip(audits, columns):
        assessment = _outcome_assessment(manifest)
        build = assessment.get("genome_build") or manifest.get("qc_genome_build")
        stage = f"{build} VCF · passed QC"
        qc_rows_by_dataset.append({
            (label, variant): values
            for label, variant, *values in _outcome_pvalue_rows(audit, (), build, assessment)
            if label == stage
        })
    qc_stages = dict.fromkeys(
        stage for evidence in qc_rows_by_dataset for stage, _ in evidence
    )
    for label in qc_stages:
        qc_rows = [
            (f"{variant} · {metric}", *(evidence.get((label, variant), (None,) * 4)[index]
                                        for evidence in qc_rows_by_dataset))
            for variant in ("SNPs", "Indels")
            for index, metric in enumerate(metrics[:4])
        ]
        body += f"<h4>{escape(label)}</h4>" + _data_table(
            ("Metric", *(str(record.get("dataset_id")) for record, _ in columns)), qc_rows,
        )
    return body


def _run_primary_sections(records, manifests, *, supplements=None, pre_vcf_diagnostics=None, report_path=None, pre_vcf_links=None, publish_details=True):
    columns = [(record, manifests.get(str(record.get("dataset_id"))) or {}) for record in records]
    evidence = {id(record): summarise_chromosome_evidence(manifest) for record, manifest in columns}

    def field(key):
        return lambda record, _: record.get(key)

    def manifest_value(*keys):
        def get(_, manifest):
            value = manifest
            for key in keys:
                value = (value or {}).get(key)
            return value
        return get

    def decision(*keys):
        return manifest_value("dataset", "study_decisions", *keys)

    def count(group, key):
        return lambda record, _: _evidence_count(evidence[id(record)].get(group) or {}, key)

    def observed_range(group, low="min", high="max"):
        def get(record, manifest):
            values = decision(group)(record, manifest) or {}
            if values.get(low) is not None and values.get(high) is not None:
                return f"{_text(values[low])} to {_text(values[high])}"
            return None
        return get

    def stage_range(name):
        def get(record, _):
            bounds = (evidence[id(record)].get("ranges") or {}).get(name) or {}
            result = _run_range(bounds, "min", "max")
            if result and not bounds.get("complete"):
                result += f" · {bounds['recorded_chromosomes']} of {bounds['expected_chromosomes']} chromosomes"
            return result
        return get

    def validation(check):
        def get(record, _):
            group = evidence[id(record)]["validation"][check]
            if (group["counts"].get("checked") or {}).get("value") is None:
                return None
            return " · ".join(f"{_evidence_count(group, key)} {label}" for key, label in (
                ("checked", "checked"), ("discordant", "disagreed"), ("removed", "removed"),
            ))
        return get

    outcome = [
        ("Harmonisation", field("status")),
        ("Failure reason", field("failure_reason")),
        ("Total input variant rows", field("input_variants")),
        ("Input SNP rows before cleaning", manifest_value("dataset", "field_completeness", "original_input_snv_rows")),
        ("Other input rows before cleaning", lambda r, m: r["input_variants"] - snvs
         if isinstance(r.get("input_variants"), int) and isinstance(
             snvs := manifest_value("dataset", "field_completeness", "original_input_snv_rows")(r, m), int) else None),
        ("Closest tested reference population", field("closest_population")),
        ("Variants compared with the AF reference", field("af_comparable_variants")),
        ("Variants within the allowed AF difference", lambda r, _: _ratio(
            r.get("af_concordant_variants"), r.get("af_comparable_variants"), "compared variants")),
    ]
    setup = [
        ("Input summary statistics file", field("input_file")),
        ("Rows parsed", field("parsed_variants")),
        ("Rows ready for chromosome processing", field("input_ready_variants")),
        ("SNP rows ready for chromosome processing", field("input_ready_snps")),
        ("Indels and other rows ready for chromosome processing", field("input_ready_indels_or_other_variants")),
    ]
    setup.extend((label, manifest_value("pre_vcf_summary", key)) for label, key in (
        ("Removed · missing mandatory values", "total_variant_removed_missing_values"),
        ("Removed · duplicate variants", "total_variant_removed_duplicates"),
        ("Removed · invalid coordinates", "total_variant_removed_null_coords"),
        ("Removed · unsupported chromosomes", "total_variant_removed_unsupported_chromosomes"),
        ("Removed · excluded chromosomes", "total_variant_removed_excluded_chromosomes"),
        ("Removed · non-standard alleles", "total_variant_removed_non_standard_alleles"),
        ("Removed · user-excluded indels", "total_variant_removed_excluded_indels"),
        ("Removed · user-excluded region", "total_variant_removed_excluded_region"),
    ))
    setup.extend((label, manifest_value("config", key)) for label, key in (
        ("Chromosome column", "chr_col"), ("Position column", "pos_col"),
        ("Effect allele column", "ea_col"), ("Other allele column", "oa_col"),
    ))
    reference_matches = {id(record): _reference_allele_match_ratios(record) for record, _ in columns}
    reference_match_labels = dict.fromkeys(label for rows in reference_matches.values() for label in rows)
    build = [
        ("Source genome build", field("genome_build")),
        ("How the build was selected", field("genome_build_source")),
        ("Variants used to compare builds", manifest_value("dataset", "genome_build", "testable_variants")),
        ("Strand decision", field("strand_consensus")),
        ("Chromosomes with orientation evidence", lambda r, _: _ratio(
            r.get("strand_chromosomes_summarized"), r.get("strand_chromosomes_expected"), "expected chromosomes")),
        (REFERENCE_ALLELE_MATCH_LABEL, field("strand_matched")),
        *[(label, lambda record, _, label=label: reference_matches[id(record)].get(label))
          for label in reference_match_labels],
        ("Forward strand matches", field("strand_forward")),
        ("Reverse-complement matches", field("strand_reverse_complement")),
        ("Ambiguous matches excluded from strand inference", decision("ambiguous")),
    ]
    effect = [
        ("Study effect-size column", manifest_value("config", "beta_or_col")),
        ("Effect type recognized", field("effect_type")),
        ("Effect scale decision", field("effect_type_source")),
        ("Effect-scale conversion", field("effect_scale")),
        ("Observed input range", observed_range("effect_evidence")),
        ("Unusable input effect sizes", decision("effect_evidence", "detector_stats", "n_null_or_non_finite")),
        ("Observed beta range after conversion", stage_range("beta")),
        ("Records entering the effect conversion", count("effects", "initial_variants")),
        ("Records kept after effect conversion", count("effects", "final_total")),
        ("Non-positive odds ratios detected", count("effects", "or_non_positive_count")),
        ("Removed · invalid beta", count("validation", "removed_beta_invalid")),
        ("Removed · zero beta", count("validation", "removed_beta_zero")),
        ("Effect and Z sign discrepancies", count("effects", "beta_z_sign_mismatches")),
        ("Removed · effect and Z sign discrepancy", count("effects", "removed_beta_z_sign_mismatches")),
        ("Study-supplied Z-score column", lambda r, m:
         manifest_value("vcf_provenance", "z_input_column")(r, m) or manifest_value("config", "imp_z_col")(r, m)),
        ("Z-score used in the consistency check", lambda r, m: (m.get("vcf_provenance") or {}).get("z_source")
         or _evidence_sources(evidence[id(r)]["effects"], "z_source")),
        ("BETA–SE–Z consistency check", validation("beta_se_z")),
    ]
    se = [
        ("Study standard-error column", manifest_value("config", "se_col")),
        ("Standard-error scale used", decision("se_scale")),
        ("How the SE scale was determined", lambda r, m: {
            "reported_two_sided_pvalue": "Compared with reported two-sided P-values",
            "supplied_z": "Compared with reported Z-scores",
        }.get(decision("se_scale_evidence", "comparison_source")(r, m))
         or (m.get("vcf_provenance") or {}).get("se_scale_decision") or decision("se_scale_source")(r, m)),
        ("Variants compared to determine the SE scale", decision("se_scale_evidence", "comparable_variants")),
        ("Variants that distinguished candidate SE scales", decision("se_scale_evidence", "informative_variants")),
        ("Observed SE range after recovery", stage_range("se")),
        ("Missing SE entering the recovery step", count("effects", "se_missing_on_entry")),
        ("Records kept after SE recovery", count("effects", "variants_remaining")),
        ("Records removed at SE recovery", count("effects", "variants_removed_total")),
        ("Missing SE recovered from P", count("effects", "se_missing_recovered_from_pvalue")),
        ("Missing SE recovered from Z", count("effects", "se_recovered_from_z")),
        ("Removed · missing SE", count("validation", "removed_se_null")),
        ("Removed · non-finite SE", count("validation", "removed_se_non_finite")),
        ("Removed · non-positive SE", count("validation", "removed_se_non_positive")),
    ]
    pvalue = [
        ("Study P-value column", manifest_value("config", "pval_col")),
        ("P-value scale recognized", field("p_value_type")),
        ("How the P-value scale was determined", field("p_value_type_source")),
        ("Observed input P-value range", observed_range("pvalue_evidence")),
        ("Records entering P-value validation", count("pvalues", "pvalue_validation_initial_variants")),
        ("Records kept after P-value validation", count("pvalues", "final_total_variants_with_pvalues")),
        ("Z–P consistency check", validation("z_p")),
    ]
    pvalue.extend((label, count("pvalues", key)) for label, key in (
        ("Removed · missing or unusable P", "variants_with_null_pvalues_removed"),
        ("Removed · negative P", "variants_with_lt0_pvalues_removed"),
        ("Removed · non-finite P", "variants_with_non_finite_pvalues_removed"),
        ("Removed · P above the allowed range", "variants_with_gt1_05_pvalues_removed"),
    ))
    zero = [(label, manifest_value("dataset", "zero_p_recovery", key)) for label, key in (
        ("Input rows originally reported as P = 0", "input_zero_total"),
        ("Zero-P rows removed before the P-value step", "removed_before_recovery"),
        ("Zero-P rows still present at the P-value step", "zero_p_reported"),
        ("Zero-P rows given an estimated P-value", "zero_p_recovered"),
        ("Estimated P-values limited to the configured minimum", "zero_p_recovered_capped"),
        ("Zero-P rows assigned the configured fixed P-value", "zero_p_force_capped"),
        ("Zero-P rows removed at the P-value step", "zero_p_rejected"),
        ("Why zero-P rows were removed at that step", "rejection_reasons"),
    )]
    zero.insert(0, ("How PostGWAS handled reported zeros", manifest_value("dataset", "zero_p_recovery", "policy", "action")))
    zero.insert(1, ("Configured minimum P-value", manifest_value("dataset", "zero_p_recovery", "policy", "clip_low")))
    zero.extend((label, getter) for label, getter in (
        ("Allowed difference between reported and estimated P (−log10 scale)", manifest_value("policies", "validation.z_pval_tolerance_log10")),
        ("Minimum study-wide agreement", lambda r, m: _fraction(decision("study_z_p_agreement", "minimum_recovery_agreement_fraction")(r, m))),
    ))
    for label, key in (("Valid positive P-values checked", "valid_positive_p"),
                       ("Positive P-values within tolerance", "within_tolerance"),
                       ("Positive P-values outside tolerance or with conflicting statistics", "outside_tolerance"),
                       ("Positive P-values without a usable comparison", "unavailable")):
        def agreement(record, manifest, metric=key):
            bands = decision("study_z_p_agreement", "bands")(record, manifest) or []
            if bands:
                return bands[0].get(metric) if metric == "valid_positive_p" else (bands[0].get("recovery") or {}).get(metric)
            return None
        zero.append((label, agreement))
    zero.append(("Chromosomes with recorded zero-P outcomes", lambda r, m: _ratio(
        len(item["chromosomes"]), item.get("expected_chromosome_count"), "expected chromosomes"
    ) if (item := manifest_value("dataset", "zero_p_recovery")(r, m)) and "chromosomes" in item else None))
    info = [
        ("Nominal INFO range during input harmonisation", lambda _, m: _run_range(m.get("policies") or {}, "info.clip_min", "info.clip_max")),
        ("Upper limit for rounding INFO scores", manifest_value("policies", "info.clip_tolerance")),
        ("Study INFO score column", manifest_value("config", "imp_info_col")),
        ("External INFO score file supplied", lambda _, m: _external_input_file(m, "info")),
        ("External INFO score column", manifest_value("config", "infocolumn")),
        ("Source actually used", manifest_value("config", "info_source_detail")),
        ("INFO score recognized", decision("info_score_type")),
        ("Observed input range", observed_range("info_score_type_evidence", "minimum", "maximum")),
    ]
    info.extend((label, count("info", key)) for label, key in (
        ("Missing INFO at the check", "missing_info"), ("Records kept at the INFO check", "final_variants"),
        ("Records removed at the INFO check", "removed_total"), ("Removed · out of range", "rejected_out_of_range"),
        ("Removed · missing score", "rejected_missing"), ("INFO scores rounded", "rescaled_within_tolerance"),
    ))
    palindromic_by_record = {
        id(record): palindromic_report_fields(manifest.get("pre_vcf_summary") or {})
        for record, manifest in columns
    }
    af = [
        ("Study AF column", manifest_value("config", "eaf_col")),
        ("External AF file supplied", lambda _, m: _external_input_file(m, "eaf")),
        ("External AF column", manifest_value("config", "eafcolumn")),
        ("AF source actually used", manifest_value("vcf_provenance", "af_source")),
        ("Frequency type recognized", field("frequency_type")),
        ("Observed harmonised frequency range at alignment", stage_range("af")),
        ("Records removed at allele alignment", field("strand_removed_total")),
        ("Removed · no compatible reference allele", field("strand_reference_unmatched")),
        ("Removed · ambiguous reference alleles", field("strand_reference_ambiguous")),
        ("Removed · palindromic frequency conflict", field("strand_palindromic_frequency_conflict")),
        ("Missing EAF recorded at alignment", count("frequency", "missing_eaf_count")),
        *((label, lambda record, _, label=label: palindromic_by_record[id(record)][label])
          for label in palindromic_report_fields({})),
    ]
    alignment_rows = {}
    for record, manifest in columns:
        if alignment := decision("eaf_alignment")(record, manifest):
            if pre_vcf_diagnostics is not None and alignment.get("status") == "skipped":
                value = "Not applicable · no study EAF column was supplied" if (
                    decision("eaf_selected_source")(record, manifest) == "external_eaf"
                    or alignment.get("decision_reason") == "external frequency is used after study allele orientation"
                ) else f"Skipped · {str(alignment.get('decision_reason', '')).replace('_', ' ')}"
                alignment_rows.setdefault("Decision", {})[id(record)] = value
                continue
            for _, label, value in eaf_alignment_fields(alignment):
                alignment_rows.setdefault(label, {})[id(record)] = value
    alignment_table = (
        '<h3>Study EAF alignment</h3>' + _run_matrix(columns, [
            (label, lambda record, _, values=values: values.get(id(record)))
            for label, values in alignment_rows.items()
        ]) if alignment_rows else ""
    )
    if pre_vcf_diagnostics is not None:
        # These observations have no equivalent in the existing decision or step tables.
        # Keep them with the decision or chromosome step that produced the evidence.
        def select(rows, *names):
            by_name = dict(rows)
            return [(name, by_name[name]) for name in names]

        pre_vcf_diagnostics.update({
            0: [
                *select(se, "How the SE scale was determined", "Variants compared to determine the SE scale",
                        "Variants that distinguished candidate SE scales"),
                *select(zero, "Valid positive P-values checked", "Positive P-values within tolerance",
                        "Positive P-values outside tolerance or with conflicting statistics",
                        "Positive P-values without a usable comparison", "Why zero-P rows were removed at that step",
                        "Chromosomes with recorded zero-P outcomes"),
                *(("Study EAF alignment" if label == "Decision" else label,
                   lambda r, _, values=values: values.get(id(r)))
                  for label, values in alignment_rows.items() if label != "Study frequency column"),
            ],
            3: select(effect, "Effect-scale conversion", "Observed input range",
                      "Unusable input effect sizes", "Observed beta range after conversion"),
            4: [
                *select(af, "Observed harmonised frequency range at alignment"),
                *select(build, "Chromosomes with orientation evidence", REFERENCE_ALLELE_MATCH_LABEL,
                        *reference_match_labels),
                *((label, lambda r, _, label=label: palindromic_by_record[id(r)][label])
                  for label in palindromic_report_fields({})
                  if "retained / removed" in label or label in {
                      "User palindromic SNP filter", "Palindromic SNPs with missing EAF",
                  }),
            ],
            7: select(pvalue, "Observed input P-value range"),
            8: select(se, "Observed SE range after recovery"),
            10: select(effect, "Z-score used in the consistency check"),
            11: [("Observed INFO input range", dict(info)["Observed input range"])],
        })
        return _run_vcf_sections(
            columns, [], outcome, build, {}, consolidated=True,
            report_path=report_path if publish_details else None, pre_vcf_links=pre_vcf_links,
        )

    sections = [
        ("outcome", "Dataset outcome and outputs", _run_matrix(columns, outcome)),
        ("prepare", "Study preparation", _run_matrix(columns, setup)),
        ("build", "Genome build and strand", _run_matrix(columns, build)),
        ("effect", "Effect size", _run_matrix(columns, effect) + '<p class="section-note">If Z was calculated from BETA ÷ SE, agreement gives no independent validation of BETA or SE.</p>'),
        ("se", "Standard error", _run_matrix(columns, se)),
        ("pvalue", "P-value", _run_matrix(columns, pvalue)
         + '<div id="pvalue-stage-audit">' + _pvalue_stage_tables(columns) + "</div>"
         + '<h3>Reported zero P-value recovery</h3>' + _run_matrix(columns, zero)),
        ("info", "INFO score", _run_matrix(columns, info)),
        ("af", "Allele frequency", _run_matrix(columns, af) + alignment_table),
    ]
    return _run_vcf_sections(columns, sections, outcome, build, supplements or {})


def _run_range(values, low, high):
    if values.get(low) is not None and values.get(high) is not None:
        return f"{_text(values[low])} to {_text(values[high])}"
    return None


def _run_disclosure(title: str, body: str, *, heading_level: int = 2) -> str:
    """Keep an expandable report chapter addressable by its existing section link."""
    heading = f"h{heading_level}"
    return (
        '<details class="run-disclosure"><summary>'
        f'<{heading}>{escape(title)}</{heading}></summary>{body}</details>'
    )


def _run_vcf_sections(columns, sections, outcome, build_rows, supplements, *, consolidated=False, report_path=None, pre_vcf_links=None):
    assessments = {
        id(record): (manifest.get("report_context") or {}).get("qc_assessment") or {}
        for record, manifest in columns
    }
    rule_sets = {
        key: {rule["key"]: rule for rule in assessment.get("rules") or []}
        for key, assessment in assessments.items()
    }

    def assessed_build(record, manifest):
        return (assessments[id(record)].get("genome_build") or manifest.get("qc_genome_build")
                or record.get("genome_build"))

    def combined(record, manifest, key):
        summary = manifest.get("qc_assessment") or {}
        return assessments[id(record)].get(key, summary.get(key))

    def variant_count_for_build(genome_build, key):
        getter = vcf_count(genome_build, key)
        return getter

    def count_vcfs(_, manifest):
        return len(manifest["vcf_header_summary"]) if manifest.get("vcf_header_summary") else None

    def vcf_count(genome_build, key):
        def get(record, manifest):
            counts = (manifest.get("vcf_header_summary") or {}).get(genome_build) or {}
            if key in counts:
                return counts[key]
            if genome_build == assessed_build(record, manifest):
                return record.get({"records": "final_vcf_variants", "snvs": "final_vcf_snps"}.get(key, ""))
            return None
        return get

    genome_builds = list(dict.fromkeys(
        genome_build for record, manifest in columns
        for genome_build in (
            *(manifest.get("vcf_header_summary") or {}),
            *((assessed_build(record, manifest),) if assessed_build(record, manifest) else ()),
        )
    ))
    final_rows = [
        ("Primary VCF files generated", count_vcfs),
        ("Build assessed for variant QC", assessed_build),
    ]
    vcf_tables = []
    delivered_rows = []
    for genome_build in sorted(genome_builds):
        total = vcf_count(genome_build, "records")
        final_rows.append((f"{genome_build} · total VCF records", total))
        final_rows.append((f"{genome_build} · total passing QC",
            lambda r, m, b=genome_build, t=total: _ratio(r.get("qc_passed_variants"), t(r, m), "VCF records")
            if b == assessed_build(r, m) else "Not assessed" if t(r, m) is not None else None))
        rows = [
            ("Total records", variant_count_for_build(genome_build, "records")),
            ("SNPs", variant_count_for_build(genome_build, "snvs")),
            ("Indels", variant_count_for_build(genome_build, "indels")),
            ("Other records", vcf_count(genome_build, "other")),
            ("Chromosomes with records", vcf_count(genome_build, "chromosomes")),
        ]
        if consolidated:
            delivered_rows.extend(
                (f"{genome_build} delivered VCF · {label.lower() if label != 'SNPs' else label}", getter)
                for label, getter in rows if any(getter(r, m) is not None for r, m in columns)
            )
        elif rows:
            vcf_tables.append(f"<h4>{escape(genome_build)}</h4>" + _run_matrix(columns, rows))
    outcome[6:6] = final_rows
    build_rows[3:3] = [
        (f"Allele-compatible matches to {genome_build}",
         lambda _, m, b=genome_build: (((m.get("dataset") or {}).get("genome_build") or {}).get("matches") or {}).get(b))
        for genome_build in sorted(set(genome_builds) | {
            name for _, manifest in columns
            for name in (((manifest.get("dataset") or {}).get("genome_build") or {}).get("matches") or {})
        })
    ]
    rule_keys = list(dict.fromkeys(key for rules in rule_sets.values() for key in rules))
    cutoff_note = ""
    recorded_rules = [list(rules.values()) for rules in rule_sets.values() if rules]
    if recorded_rules:
        distinct = {tuple((r["key"], r["criterion"]) for r in rules) for rules in recorded_rules}
        labels = "QC cutoffs vary by dataset. See the individual rules in VCF quality control."
        if len(distinct) == 1:
            descriptions = " · ".join(r["criterion"].split(";")[0] for r in recorded_rules[0])
            labels = "What counted as passing QC. Records had to meet every active rule. " + descriptions
        cutoff_note = '<p class="section-note run-note">' + escape(labels) + '</p>'
        cutoff_note += ('<p class="section-note run-note" id="outcome-af-method">'
            'For the frequency check, compare the allele frequency in the harmonised output with the reference '
            'frequency for the same allele. For example, 30% and 15% are 15 percentage points apart. '
            'The agreement percentage uses only variants with both frequencies available. '
            'If either frequency is missing, the variant is left out of that percentage. '
            'The recorded reference-frequency rule below says whether missing values also fail QC.</p>')
    if not consolidated:
        sections[0] = ("outcome", "Additional dataset diagnostics", _run_matrix(columns, outcome) + cutoff_note)
        sections[2] = (
            "build", "Genome build and strand", _run_matrix(columns, build_rows)
            + '<p class="section-note">%s</p>' % escape(REFERENCE_ALLELE_MATCH_DEFINITION),
        )

    def population(manifest):
        return manifest.get("population_frequency_qc") or {}

    populations = sorted({key for _, m in columns for key in population(m).get("populations", {})})
    frequency = [
        ("Comparison panel", lambda r, _: r.get("comparison_af_panel")),
        ("Comparison population", lambda r, _: r.get("comparison_af_population")),
        ("Maximum AF difference", lambda r, _: f"{r['af_difference_cutoff'] * 100:g} percentage points"
         if r.get("af_difference_cutoff") is not None else None),
        ("Variants compared with the AF reference", lambda r, _: r.get("af_comparable_variants")),
        ("Variants within the allowed AF difference", lambda r, _: _ratio(
            r.get("af_concordant_variants"), r.get("af_comparable_variants"), "compared variants")),
        ("Variants above the allowed AF difference", lambda r, _: r.get("af_mismatched_variants")),
        ("Missing AF in the harmonised output", lambda r, _: r.get("study_af_missing")),
        ("Missing AF in the selected comparison reference", lambda r, _: r.get("reference_af_missing")),
        ("Records with usable AF across all tested populations", lambda _, m: population(m).get("comparable_variants")),
        ("Closest tested reference population", lambda r, _: r.get("closest_population")),
        ("Population ranking outcome", lambda _, m: population(m).get("status")),
        ("Population ranking reason", lambda _, m: population(m).get("decision_reason")),
    ]
    for key in populations:
        frequency.extend([
            (f"{key} · missing reference AF", lambda _, m, k=key: (population(m).get("fields") or {}).get(k, {}).get("missing")),
            (f"{key} · correlation (Pearson r)", lambda _, m, k=key: population(m)["populations"][k].get("pearson_correlation")
             if k in population(m).get("populations", {}) else None),
            (f"{key} · mean AF difference (percentage points)", lambda _, m, k=key: _text(value * 100)
             if (value := (population(m).get("populations") or {}).get(k, {}).get("mean_absolute_difference")) is not None else None),
        ])
    rule_tables = []
    for key in (key for key in rule_keys if key != "mhc_region"):
        rules = [entry[key] for entry in rule_sets.values() if key in entry]
        details = {d["key"]: d["label"] for rule in rules for d in rule.get("details") or []}
        detail_rows = [(label, lambda r, _, detail=identity, k=key: next(
            (d["matched_raw"] for d in rule_sets[id(r)].get(k, {}).get("details") or [] if d["key"] == detail), None))
            for identity, label in details.items()]
        rows = [("Criterion", lambda r, _, k=key: (rule_sets[id(r)].get(k, {}).get("criterion") or "").replace("virtual subset", "QC-passing count"))]
        rows += detail_rows
        rows.extend((label, lambda r, _, metric=metric, k=key: rule_sets[id(r)].get(k, {}).get(metric))
                    for label, metric in (
                        ("Records failing this rule", "failed_raw"),
                        ("Records failing only this rule", "unique_only_raw"),
                        ("Records failing this and another rule", "overlap_raw"),
                    ))
        title = rules[0]["label"]
        context = ""
        if key == "external_af_concordance":
            title = "Reference allele frequencies in the VCF"
            context = ('<p class="section-note">Population correlations describe similarity to reference frequencies. '
                       'When the output frequency comes from a reference proxy, it reflects that proxy.</p>'
                       + _run_matrix(columns, frequency))
        rule_tables.append(f"<h4>{escape(title)}</h4>" + context + _run_matrix(columns, rows))
    if "external_af_concordance" not in rule_keys and any(population(m) for _, m in columns):
        rule_tables.append("<h4>Reference allele frequencies in the merged VCF</h4>" + _run_matrix(columns, frequency))

    def mhc_status(record, _):
        assessment = assessments[id(record)]
        enabled = (assessment.get("variant_qc_policy") or {}).get("remove_mhc")
        return {True: "Enabled", False: "Disabled"}.get(enabled)

    mhc = '<h4 id="vcf-mhc-qc">MHC-region exclusion</h4><p class="section-note">Records in the MHC region go through the usual QC rules. The optional region rule excludes records from the passing count based on location. Overall QC results do not give a separate MHC pass or fail count.</p>' + _run_matrix(columns, [
        ("MHC exclusion rule", mhc_status),
        ("Interval used when enabled", lambda r, _: rule_sets[id(r)].get("mhc_region", {}).get("criterion")),
        ("Variants excluded by the MHC rule", lambda r, m: rule_sets[id(r)].get("mhc_region", {}).get("failed_raw")
         if mhc_status(r, m) == "Enabled" else 0 if mhc_status(r, m) == "Disabled" else None),
    ])
    combined_rows = [
        ("Records passing every active rule", lambda r, _: r.get("qc_passed_variants")),
        ("Records failing one or more rules", lambda r, m: combined(r, m, "excluded_total")
         if assessments[id(r)] else (m.get("qc_assessment") or {}).get("excluded")),
        ("Records failing exactly one rule", lambda r, m: combined(r, m, "unique_rule_only_total")),
        ("Records failing two or more rules", lambda r, m: combined(r, m, "overlap_variants")),
        ("SNPs passing all rules", lambda r, _: _ratio(r.get("qc_passed_snps"), r.get("final_vcf_snps"), "VCF SNPs")),
        ("Low effective sample size threshold", lambda r, _: r.get("neff_minimum_threshold")),
        ("VCF records below the effective sample size threshold", lambda r, _: r.get("raw_low_neff_variants")),
    ]
    if consolidated:
        combined_rows = [row for row in combined_rows if row[0] != "SNPs passing all rules"]
    combined_table = _run_matrix(columns, combined_rows)

    def major_failures(record, rank):
        major = sorted(
            (rule for rule in rule_sets[id(record)].values() if rule.get("failed_raw", 0)),
            key=lambda rule: -rule["failed_raw"],
        )[:2]
        if rank >= len(major):
            return None
        rule = major[rank]
        return f"{rule['label']} · {_text(rule['failed_raw'])} failed"

    variant_rows = [
        (label, lambda _, manifest, metric=metric: _type_count_and_percent(
            (_outcome_assessment(manifest).get("qc_passed") or {}).get(metric),
            (_outcome_assessment(manifest).get("raw") or {}).get(metric),
        ))
        for label, metric in (
            ("Palindromic SNPs", "num_palindromic_snps"),
            ("Insertions", "num_insertions"),
            ("Deletions", "num_deletions"),
        )
    ]
    qc_overview = _run_matrix(columns, [
        *([] if consolidated else [("Genome build assessed", assessed_build)]),
        ("Largest contributor", lambda r, _: major_failures(r, 0)),
        ("Second-largest contributor", lambda r, _: major_failures(r, 1)),
        *variant_rows,
    ])
    if consolidated:
        vcf_evidence = {
            id(record): summarise_chromosome_evidence(manifest).get("vcf", {})
            for record, manifest in columns
        }
        def processing_rows(definitions):
            return [
                (label, lambda r, _, metric=metric: _evidence_count(vcf_evidence[id(r)], metric))
                for label, metric in definitions
            ]

        normalisation_removal_label = "Source VCF normalisation · records removed"
        conversion = [("Original summary statistics · input rows", lambda r, m:
                       (m.get("pre_vcf_summary") or {}).get("total_variant_infile", r.get("input_variants"))),
                      ("Pre-VCF processing · rows removed", lambda _, m:
                       (m.get("pre_vcf_summary") or {}).get("total_variant_rejected_end_to_end"))]
        if any((manifest.get("pre_vcf_summary") or {}).get("total_variant_unprocessed_failed_chromosomes")
               for _, manifest in columns):
            conversion.append(("Pre-VCF processing · rows not processed after chromosome failure", lambda _, m:
                               (m.get("pre_vcf_summary") or {}).get("total_variant_unprocessed_failed_chromosomes")))
        conversion += processing_rows((
            ("GWAS-to-VCF · input rows written", "adapter_input"),
            ("GWAS-to-VCF · raw VCF records written", "adapter_output"),
            ("GWAS-to-VCF · input rows skipped", "adapter_removed"),
            (normalisation_removal_label, "normalization_removed"),
            ("Source VCF normalisation · records retained", "normalization_output"),
        ))
        liftover = [("Liftover · run status", lambda r, _: r.get("liftover_status"))]
        liftover.extend(processing_rows((
            ("Liftover · input VCF records", "liftover_input"),
            ("Liftover · records rejected by the plugin", "liftover_rejected"),
            ("Liftover · successfully lifted records removed by swap policy", "liftover_swap_excluded"),
            ("Target VCF · records retained after processing", "target_output"),
        )))
        annotation = [("Consequence annotation", lambda _, m: {
            "local_per_record": "Local per-record annotation",
            "skipped_by_request": "Skipped by request",
        }.get((m.get("vcf_provenance") or {}).get("consequence_annotation")))]
        production_rows = conversion + annotation + liftover + delivered_rows
        production_links = {}
        if report_path is not None:
            from postgwas.core.paths import validate_filename_component

            from .removal_drilldown import write_liftover_rejection_drilldown, write_removal_drilldowns
            from .report_steps import chromosome_stage_evidence

            removal_row = next(index for index, (label, _) in enumerate(conversion)
                               if label == normalisation_removal_label)
            rejection_row = next(index for index, (label, _) in enumerate(production_rows)
                                 if label == "Liftover · records rejected by the plugin")
            for column, (record, manifest) in enumerate(columns, start=1):
                dataset = str(record.get("dataset_id"))
                directory = Path(report_path).with_suffix("") / "removed-variants" / validate_filename_component(dataset, "dataset ID")
                summary = manifest.get("dataset") or {}
                pre_vcf_count = (manifest.get("pre_vcf_summary") or {}).get("total_variant_rejected_end_to_end")
                source = summary.get("rejected_variants_file")
                if pre_vcf_count and source:
                    pages = write_removal_drilldowns([source], directory, {
                        0: ("pre-vcf-removed", None, (), pre_vcf_count),
                    })
                    if path := pages.get(0):
                        link = (_href(path, report_path), f"{dataset} · Pre-VCF processing · rows removed")
                        production_links[1, column] = link
                        if pre_vcf_links is not None:
                            pre_vcf_links[dataset] = link
                rejected = vcf_evidence[id(record)]["counts"]["liftover_rejected"]
                if rejected.get("complete") and rejected.get("value"):
                    rejected_vcf = (manifest.get("merged_vcfs") or {}).get("notlifted")
                    if path := write_liftover_rejection_drilldown(rejected_vcf, directory, rejected["value"]):
                        production_links[rejection_row, column] = (_href(path, report_path),
                                                                   f"{dataset} · Liftover rejections")
                count = vcf_evidence[id(record)]["counts"]["normalization_removed"]
                if not count.get("complete") or not count.get("value"):
                    continue
                sources = [
                    path for summary in (summary.get("chromosome_summaries") or {}).values()
                    if (path := (chromosome_stage_evidence(summary)[16].get("liftover_accounting") or {})
                        .get("source_normalisation_removed_file"))
                ]
                pages = write_removal_drilldowns(sources, directory, {
                    0: ("source-normalisation", 16, ("normalisation_exact_duplicate",), count["value"]),
                })
                if path := pages.get(0):
                    production_links[removal_row, column] = (_href(path, report_path), f"{dataset} · Source normalisation removals")

        sections.append((
            "vcf-production", "2 · VCF production and record accounting",
            '<p class="section-note">GWAS-to-VCF input counts come from the saved summary-statistics tables. '
            'After conversion, counts refer to VCF records. Delivered VCF totals include other record types, such as equal-length substitutions spanning multiple bases. Select a linked count to see the records.</p>'
            + _run_matrix(columns, production_rows,
                          cell_links=production_links, row_heading="Processing stage and record status"),
        ))
    if consolidated:
        results = [
            ("VCF genome build assessed", assessed_build),
            ("VCF records assessed", lambda r, _: (assessments[id(r)].get("raw") or {}).get(
                "num_records", r.get("final_vcf_variants"))),
            ("Records passing every active rule", lambda r, _: (assessments[id(r)].get("qc_passed") or {}).get(
                "num_records", r.get("qc_passed_variants"))),
            *combined_rows[1:4],
        ]
        links = {}
        if report_path is not None:
            from postgwas.core.paths import validate_filename_component

            from .removal_drilldown import write_qc_failure_preview

            for column, (record, _) in enumerate(columns, start=1):
                assessment = assessments[id(record)]
                dataset = str(record.get("dataset_id"))
                folder = Path(report_path).with_suffix("") / "final-vcf-qc" / validate_filename_component(dataset, "dataset ID")
                if path := write_qc_failure_preview(assessment.get("qc_failure_evidence"), folder,
                                                   assessment.get("excluded_total")):
                    links[3, column] = (_href(path, report_path), f"{dataset} · Records excluded from VCF QC")
        sections.append(("vcf-qc", "3 · Final VCF quality control",
            '<p class="section-note">A record passes when it meets all active rules. Excluded records remain in the delivered VCF. '
            'Select a linked failure count to view records and download every failed rule for each record.</p>'
            + _run_matrix(columns, results, cell_links=links, row_heading="QC result")
            + "<h3>Main contributors and variant-type pass rates</h3>" + qc_overview
            + '<details><summary>Active QC conditions and rule results</summary>'
            + '<p class="section-note">A record can fail more than one condition.</p>'
            + "".join(rule_tables) + mhc
            + _run_matrix(columns, combined_rows[-2:]) + "</details>"))
    else:
        sections.append(("vcf-qc", "VCF quality control",
            "<h3>Main contributors to QC failure and variant pass rates</h3>" + qc_overview
            +
            ("<h3>VCF contents and chromosome coverage</h3>" + "".join(vcf_tables))
            + '<h3>Variant QC rules and results</h3><p class="section-note">A variant can be flagged by more than one rule. Variants flagged by this assessment remain in the delivered VCF.</p>'
            + "".join(rule_tables) + mhc + "<h4>Combined QC results</h4>" + combined_table
            + "<h4>Other rule settings</h4>" + _run_matrix(columns, [
                ("Inactive rules", lambda r, _: " · ".join(
                    item["label"] for item in assessments[id(r)].get("inactive_rules") or []
                    if item["key"] != "mhc_region") or None),
            ])
            ))
    heading_links = "".join(f'<a href="#{anchor}">{escape(title)}</a>' for anchor, title, _ in sections)
    body = "".join(
        f'<section class="overview run-matrix" style="--datasets:{len(columns)}" id="{anchor}"'
        + (' data-postgwas-no-table-filters' if anchor in {"vcf-production", "vcf-qc"} else '') + '>'
        + (_run_disclosure(title, markup + supplements.get(anchor, "")) if consolidated
           else f'<h2>{escape(title)}</h2>{markup}{supplements.get(anchor, "")}')
        + '</section>'
        for anchor, title, markup in sections
    )
    return f'<nav class="run-primary-nav" aria-label="Run report sections">{heading_links}</nav>{body}'


def _input_study_evidence(manifest):
    """Return saved diagnostics for the expandable evidence table."""
    dataset = manifest.get("dataset") or {}
    decisions = dataset.get("study_decisions") or {}
    provenance = manifest.get("vcf_provenance") or {}
    build = dataset.get("genome_build") or {}
    attachments = decisions.get("sample_annotations") or {}

    def parts(*values):
        return " · ".join(str(value) for value in values if value not in (None, "", "not_provided")) or None

    evidence = {
        label: getter(dataset) for label, getter in (
            ("Genome-build testable variants", lambda d: (d.get("genome_build") or {}).get("testable_variants")),
            ("Allele-compatible matches to inferred build", lambda d: ((d.get("genome_build") or {}).get("matches") or {}).get((d.get("genome_build") or {}).get("inferred_build"))),
            ("Strand-informative variants", lambda d: ((d.get("study_decisions") or {}).get("strand_consensus") or {}).get("informative")),
            ("Forward strand evidence", lambda d: ((d.get("study_decisions") or {}).get("strand_consensus") or {}).get("forward")),
            ("Reverse strand evidence", lambda d: ((d.get("study_decisions") or {}).get("strand_consensus") or {}).get("reverse")),
            ("Reference preflight status", lambda d: (d.get("resource_preflight") or {}).get("status")),
        )
    }
    evidence["Genome-build reference matches"] = parts(*(
        f"{reference}: {_type_count_and_percent(matches, build.get('testable_variants'))}"
        for reference, matches in (build.get("matches") or {}).items()
    ))
    if decisions.get("eaf_selected_source") == "replacement_reference":
        initial = decisions.get("eaf_initial_frequency") or {}
        source = initial.get("source") or attachments.get("eaf") or {}
        evidence["Original frequency before EAF replacement"] = parts(
            "MAF", _external_filename(source.get("file")),
            source.get("column") or provenance.get("af_native_input_column"),
        )
    return {
        **{
            f"{role.upper()} file matching": parts(
                f"{_text(source['direct_key_matches'] + source['swapped_key_matches'])} allele matches",
                f"{_text(source['unmatched_rows'])} unmatched",
                f"{_text(source['missing_values'])} missing values after matching",
                f"{_text(source['reference_non_identical_duplicate_groups'])} conflicting source allele keys",
            ) if (source := attachments.get(role)) else None
            for role in ("eaf", "info")
        },
        **evidence,
    }


def _study_decision_summary(manifest):
    dataset = manifest.get("dataset") or {}
    decisions = dataset.get("study_decisions") or {}
    provenance = manifest.get("vcf_provenance") or {}
    build = dataset.get("genome_build") or {}
    strand = (decisions.get("strand_consensus") or {}).get("strand") or decisions.get("strand")
    effect = decisions.get("effect_type") or provenance.get("effect_input_type")
    pvalue = decisions.get("pvalue_type") or provenance.get("pvalue_input_scale")
    selected_eaf = decisions.get("eaf_selected_source")
    if selected_eaf != "replacement_reference" and (decisions.get("sample_annotations") or {}).get("eaf"):
        selected_eaf = "external_eaf"
    frequency = {
        "study_supplied": "EAF from GWAS column",
        "external_eaf": "EAF from sample-sheet file",
        "replacement_reference": "EAF from MAF replacement file",
    }.get(selected_eaf, provenance.get("af_source"))
    if decisions.get("eaf_is_maf") is True:
        frequency = "MAF retained" + (f" · {frequency.removeprefix('EAF ')}" if frequency else "")
    return {
        "Input genome build": (
            f"{build['inferred_build']} (forced)" if build.get("forced") and build.get("inferred_build")
            else build.get("inferred_build")
        ),
        "Study strand": str(strand).capitalize() if strand else None,
        "Effect-size scale": {
            "beta": "Beta", "odds_ratio": "OR converted to log odds", "z_score": "Z score",
        }.get(effect, effect),
        "Standard-error scale": provenance.get("se_input_scale") or {
            "log_odds": "Log-odds scale", "as_given": "Supplied scale",
            "exponentiated_log_odds": "Exponentiated log-odds scale",
        }.get(decisions.get("se_scale"), "Beta scale" if effect == "beta" and decisions.get("se_column") else None),
        "P-value scale": {"raw": "Raw P", "raw P-value": "Raw P", "neglog10": "−log₁₀(P)"}.get(pvalue, pvalue),
        "Frequency used for export": frequency,
        "INFO interpretation": {"standard_info": "Standard INFO", "mach_rsq": "MaCH Rsq"}.get(
            decisions.get("info_score_type"), decisions.get("info_score_type"),
        ),
    }


def _decision_popup_rows(label, result, manifest, evidence):
    dataset = manifest.get("dataset") or {}
    decisions = dataset.get("study_decisions") or {}
    provenance = manifest.get("vcf_provenance") or {}
    policies = manifest.get("policies") or {}
    build = dataset.get("genome_build") or {}
    strand = decisions.get("strand_consensus") or {}
    effect = decisions.get("effect_evidence") or {}
    effect_detector = effect.get("detector_stats") or {}
    se = decisions.get("se_scale_evidence") or {}
    pvalue = decisions.get("pvalue_evidence") or {}
    p_detector = pvalue.get("detector_stats") or {}
    frequency = decisions.get("eaf_evidence") or {}
    screen = decisions.get("eaf_effective_frequency_screen") or {}
    info = decisions.get("info_score_type_evidence") or {}

    def percentage(value):
        if not isinstance(value, (int, float)) or not math.isfinite(value):
            return None
        return f"{value:.6%}" if 0 < abs(value) < 0.0001 else f"{value:.2%}"

    def bound(value, comparator="≥", percent=False):
        if value is None:
            return None
        return f"{comparator} {percentage(value) if percent else _text(value)}"

    def interval(low, high):
        return f"{_text(low)} to {_text(high)}" if low is not None and high is not None else None

    def ratio(count, total):
        if count is None:
            return None
        return f"{_text(count)} / {_text(total)}" if total is not None else _text(count)

    def source(key):
        value = decisions.get(f"{key}_source")
        return _decision_source(value) if value else None

    def saved(*labels):
        return [(name, evidence.get(name), None) for name in labels]

    def range_count(stats, count_key, lower, upper):
        minimum, maximum, count = stats.get("min"), stats.get("max"), stats.get(count_key)
        if isinstance(minimum, (int, float)) and isinstance(maximum, (int, float)) and lower <= minimum <= maximum <= upper:
            return ratio(count, count)
        return None

    def threshold(detector, key, policy):
        return detector.get(key, policies.get(policy))

    build_matches = build.get("matches") or {}
    tested = build.get("testable_variants")
    normal_build = build.get("acceptance_path") == "normal"
    effect_count = effect_detector.get("n_usable", effect.get("non_null"))
    median_range = threshold(effect_detector, "median_range", "effect.or_detection_require_median_range") or ()
    effect_median_cutoff = interval(*median_range) if len(median_range) == 2 else None
    p_threshold = p_detector.get("detect_threshold", pvalue.get("detect_threshold"))
    p_count = p_detector.get("n_usable", pvalue.get("non_null"))
    p_above = p_detector.get("n_above_threshold", pvalue.get("above_threshold"))
    p_median_range = p_detector.get("median_acceptance_range") or ()
    se_count = se.get("informative_variants")
    info_count = info.get("finite_values")
    selected_eaf_field = {"field": "eaf"}
    selected_info_field = {"field": "info"}
    for item in (dataset.get("field_completeness") or {}).get("fields", ()):
        if item.get("field") == "eaf":
            selected_eaf_field = item
        elif item.get("field") == "info":
            selected_info_field = item

    rows = {
        "Input genome build": [
            ("Selection mode", "Forced" if build.get("forced") else build.get("mode"), None),
            *((f"{reference} allele-compatible matches", ratio(count, tested),
               bound(policies.get("build.min_match_count"))
               if reference == build.get("inferred_build") and normal_build else None)
              for reference, count in build_matches.items()),
            *saved("Genome-build testable variants", "Reference preflight status"),
            ("Winner share of testable variants", percentage(build.get("match_fraction")),
             bound(policies.get("build.min_match_fraction"), percent=True) if normal_build else None),
            ("Winner reference coverage", percentage(build.get("reference_match_fraction")),
             bound(policies.get("build.min_reference_match_fraction"), percent=True) if normal_build else None),
            ("Winner share of matches across builds", percentage(build.get("confidence")),
             bound(policies.get("build.confidence_ratio"), percent=True) if normal_build else None),
            ("Acceptance path", build.get("acceptance_path"), None),
            ("Recorded reason", build.get("ambiguous_reason"), None),
        ],
        "Study strand": [
            ("Strand mode", strand.get("strand_mode"), None),
            ("Informative variants", strand.get("informative"), bound(strand.get("minimum_informative_variants"))),
            *saved("Forward strand evidence", "Reverse strand evidence"),
            ("Ambiguous variants", strand.get("ambiguous"), None),
            ("Dominant-strand share", percentage(strand.get("dominant_fraction")),
             bound(strand.get("consensus_threshold"), percent=True)),
            ("Recorded reason", strand.get("reason"), None),
        ],
        "Effect-size scale": [
            ("Input column", effect.get("column") or provenance.get("effect_input_column"), None),
            ("Decision source", source("effect_type"), None),
            ("Usable effects", effect_count, None),
            ("Zero or negative effects", ratio(effect_detector.get("non_positive_value_count", effect.get("non_positive")), effect_count),
             bound(threshold(effect_detector, "max_non_positive_fraction", "effect.or_detection_max_non_positive_fraction"), "≤", percent=True)),
            ("Effect median", effect_detector.get("median", effect.get("median")), effect_median_cutoff),
            ("Observed effect range", interval(effect.get("min"), effect.get("max")), None),
            ("Transformation", provenance.get("effect_formula"), None),
        ],
        "Standard-error scale": [
            ("Input column", provenance.get("se_input_column") or decisions.get("se_column"), None),
            ("Decision source", provenance.get("se_scale_decision") or source("se_scale"), None),
            ("Variants compared", se.get("comparable_variants"), None),
            ("Variants distinguishing SE scales", se_count, bound(se.get("minimum_informative_variants"))),
            ("Log-odds agreement", ratio(se.get("log_odds_matches"), se_count) or percentage(se.get("log_odds_agreement_fraction")),
             bound(se.get("minimum_agreement_fraction"), percent=True)),
            ("Supplied odds-ratio scale agreement", ratio(se.get("raw_odds_ratio_matches"), se_count) or percentage(se.get("raw_odds_ratio_agreement_fraction")), None),
            ("Exponentiated log-odds agreement", ratio(se.get("exponentiated_log_odds_matches"), se_count), None),
            ("Agreement margin", percentage(se.get("observed_agreement_margin")),
             bound(se.get("minimum_agreement_margin"), percent=True)),
            ("SE handling", provenance.get("se_harmonisation"), None),
            ("SE recovery formula", provenance.get("se_formula"), None),
        ],
        "P-value scale": [
            ("Input column", pvalue.get("column") or provenance.get("pvalue_input_column"), None),
            ("Decision source", source("pvalue_type"), None),
            ("Usable P values", p_count, None),
            ("Values in the raw P range", range_count(pvalue, "non_null", 0, 1), "0 to 1"),
            ("Observed P-value range", interval(pvalue.get("min"), pvalue.get("max")), None),
            (f"Values above {_text(p_threshold)} for −log₁₀(P) detection", ratio(p_above, p_count),
             bound(p_detector.get("detect_min_count"))),
            ("Share above the −log₁₀(P) detection threshold",
             percentage(p_detector.get("above_threshold_fraction", pvalue.get("above_threshold_fraction_of_non_null"))),
             bound(p_detector.get("detect_proportion"), percent=True)),
            ("P-value median", pvalue.get("median"),
             interval(*p_median_range) if len(p_median_range) == 2 and p_detector.get("on_log_scale") else None),
        ],
        "Frequency used for export": [
            ("Selected source", _input_field_source(selected_eaf_field, manifest), None),
            ("Usable frequencies", frequency.get("usable", screen.get("usable")), None),
            ("Frequencies at or below 0.50", ratio(frequency.get("at_or_below_0_5", screen.get("at_or_below_0_5")),
                                                 frequency.get("usable", screen.get("usable"))), None),
            ("Share at or below 0.50 for the MAF-like flag", percentage(frequency.get("low_fraction_of_usable", screen.get("low_fraction_of_usable"))),
             bound(screen.get("decision_cutoff", policies.get("eaf.maf_decision_cutoff")), ">", percent=True)),
            ("Outside the frequency range", frequency.get("out_of_range"), "Valid range 0 to 1"),
            *saved("Original frequency before EAF replacement", "EAF file matching"),
        ],
        "INFO interpretation": [
            ("Input source", info.get("source") or _input_field_source(selected_info_field, manifest), None),
            ("Decision source", info.get("decision_source"), None),
            ("Finite INFO values", info_count, None),
            ("Values in the standard INFO range", ratio(info.get("standard_range_values"), info_count),
             interval(policies.get("info.clip_min"), info.get("standard_info_maximum"))),
            ("Values in the MaCH Rsq range", ratio(info.get("mach_range_values"), info_count),
             f">{_text(info['standard_info_maximum'])} to ≤{_text(info['mach_rsq_maximum'])}"
             if info.get("standard_info_maximum") is not None and info.get("mach_rsq_maximum") is not None else None),
            ("Share in the MaCH Rsq range for MaCH classification", percentage(info.get("mach_range_fraction")),
             bound(info.get("auto_mach_rsq_fraction"), percent=True)),
            ("Above the MaCH maximum", ratio(info.get("above_mach_maximum"), info_count),
             bound(info.get("maximum_invalid_fraction"), "≤", percent=True)),
            *saved("INFO file matching"),
        ],
    }[label]
    return [
        ("Decision", result, "—"),
        *((name, observed, cutoff if cutoff is not None else "—") for name, observed, cutoff in rows
          if observed not in (None, "", "not_provided")),
    ]


_STUDY_DECISION_DIALOG = """
<style>
.study-decision-link{text-decoration:underline;text-underline-offset:.15em}
#study-decision-popup{width:min(92vw,54rem);max-height:85vh;border:1px solid var(--line);border-radius:.6rem}
#study-decision-popup::backdrop{background:rgb(16 29 42 / .62)}
#study-decision-popup header{display:flex;justify-content:space-between;align-items:center;gap:1rem}
</style>
<dialog id="study-decision-popup" aria-labelledby="study-decision-popup-title">
<header><strong id="study-decision-popup-title">Decision evidence</strong>
<form method="dialog"><button type="submit">Close</button></form></header>
<div class="study-decision-content"></div>
</dialog>
<script>
(() => {
  const dialog = document.querySelector('#study-decision-popup');
  if (!dialog || typeof dialog.showModal !== 'function') return;
  let trigger;
  document.addEventListener('click', (event) => {
    const link = event.target.closest('a.study-decision-link');
    if (!link || event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
    const template = document.getElementById(link.hash.slice(1));
    if (!(template instanceof HTMLTemplateElement)) return;
    event.preventDefault();
    trigger = link;
    dialog.querySelector('strong').textContent = link.getAttribute('aria-label');
    dialog.querySelector('.study-decision-content').replaceChildren(template.content.cloneNode(true));
    dialog.showModal();
  });
  dialog.addEventListener('close', () => trigger?.focus());
})();
</script>
"""


def _run_input_study_table(records, manifests):
    datasets = [str(record.get("dataset_id")) for record in records]
    resolved = [manifests.get(dataset) or {} for dataset in datasets]
    decisions = [_study_decision_summary(manifest) for manifest in resolved]
    headings = ("Decision", *datasets)
    rows = [
        (label, *(item.get(label) for item in decisions))
        for label in decisions[0] if any(item.get(label) is not None for item in decisions)
    ] if decisions else []
    evidence = [_input_study_evidence(manifest) for manifest in resolved]
    if not rows:
        return ""
    links = {}
    templates = []
    for index, (label, *values) in enumerate(rows):
        for column, (name, value, manifest, saved_evidence) in enumerate(zip(datasets, values, resolved, evidence), 1):
            if value is None:
                continue
            popup = _decision_popup_rows(label, value, manifest, saved_evidence)
            if len(popup) <= 1:
                continue
            target = f"study-decision-{index}-{column}"
            links[index, column] = (f"#{target}", f"{name} · {label}")
            templates.append(f'<template id="{target}">' + _data_table(("Check", "Observed", "Required cutoff"), popup) + "</template>")
    body = _data_table(
        headings, rows, cell_links=links, link_class="study-decision-link",
    ) if rows else ""
    if templates:
        body += "".join(templates) + _STUDY_DECISION_DIALOG
    return '<h3 id="input-study-decisions">Study-wide decisions before GWAS-to-VCF</h3>' + body


def _input_field_source(field, manifest):
    """Describe the supplied or derived input without repeating QC counters."""
    if not field:
        return None
    key = field.get("field")
    column = field.get("input_column")
    config = manifest.get("config") or {}
    provenance = manifest.get("vcf_provenance") or {}
    source = field.get("source_values") or {}
    attachments = ((manifest.get("dataset") or {}).get("study_decisions") or {}).get("sample_annotations") or {}
    decisions = ((manifest.get("dataset") or {}).get("study_decisions") or {})
    if key in attachments and not (key == "eaf" and decisions.get("eaf_selected_source") == "replacement_reference"):
        attached = attachments[key]
        return f"Sample-sheet file · {_external_filename(attached['file'])} · {attached['column']}"

    def describe(*parts):
        return " · ".join(str(part) for part in parts if part not in (None, "", "not_provided"))

    if key == "n":
        sample_source = provenance.get("sample_size_source")
        formula = provenance.get("sample_size_formula")
        if sample_source == "case and control counts supplied by column or fixed value":
            inputs = [config[f"n{kind}_col"] if config.get(f"n{kind}_col")
                      else f"{_text(int(config[f'n{kind}']))} {kind}s" if config.get(f"n{kind}") is not None else None
                      for kind in ("case", "control")]
            return " / ".join(str(value) for value in inputs if value)
        if column:
            return describe("Internal", column)
        if formula and sample_source:
            return describe(sample_source, formula)

    if key == "eaf":
        selected = decisions.get("eaf_selected_source")
        replacement = (decisions.get("eaf_replacement") or {}) if selected == "replacement_reference" else {}
        filename = _external_filename(replacement.get("file") or source.get("eaffile")) or _external_input_file(manifest, "eaf")
        if filename and (not column or selected in {"external_eaf", "replacement_reference"}):
            return describe("Selected EAF replacement" if replacement else "Sample-sheet file", filename,
                            replacement.get("column") or source.get("eafcolumn")
                            or config.get("eafcolumn") or provenance.get("af_input_column"))
    if key == "info":
        filename = _external_filename(source.get("infofile")) or _external_input_file(manifest, "info")
        if filename and (config.get("info_source") == "external" or not column and config.get("info_source") is None):
            return describe("External INFO", filename, source.get("infocolumn") or config.get("infocolumn")
                            or provenance.get("info_input_column"))
        if config.get("info_source") == "fixed_cli" or not column and (
            config.get("fixed_info") is not None or source.get("fixed_info") is not None
        ):
            value = config.get("fixed_info")
            if value is None:
                value = source.get("fixed_info")
            return describe("Fixed value", _text(value) if value is not None else None)
    if column:
        return describe("Internal", column)

    formula_key = {"beta": "effect_formula", "zscore": "z_formula", "se": "se_formula"}.get(key)
    formula = provenance.get(formula_key)
    if formula and key == "se":
        formula = formula.removeprefix("No SE-scale conversion; ")
    if formula and not formula.startswith("No "):
        return describe("Calculated", formula)
    if key == "snp" and field.get("source_kind") in {"configured_alternative", "recovery_step", "not_configured"}:
        coordinates = [config.get(name) for name in ("chr_col", "pos_col", "oa_col", "ea_col")]
        if all(coordinates):
            return describe("Generated identifier", "_".join(coordinates), "chromosome, position, other allele, effect allele")
    if columns := field.get("source_input_columns"):
        return describe("Internal", ", ".join(columns))
    if field.get("source_kind") == "configured_column_absent":
        return describe("Configured column absent", field.get("configured_column"))
    return "Source not recorded" if field.get("source_kind") == "configured_alternative" else "Not supplied"


def _input_coordinate_source(fields, manifest):
    config = manifest.get("config") or {}
    combined = config.get("chr_pos_col")
    chrom = (fields.get("chr") or {}).get("input_column")
    position = (fields.get("pos") or {}).get("input_column")
    if not combined and chrom and chrom == position:
        combined = chrom
    if combined and not (chrom and position and chrom != position and combined not in (chrom, position)):
        return f"{combined} → chromosome and position"
    return " / ".join(str(value) for value in (chrom, position) if value) or None


def _alignment_qc_rows(manifest, metrics, observed):
    """Describe saved stage-04 coverage and outcomes in reporting order."""
    dataset = manifest.get("dataset") or {}
    decisions = dataset.get("study_decisions") or {}
    policies = manifest.get("policies") or {}
    frequency = decisions.get("eaf_evidence") or {}
    counts = metrics["counts"]

    def count(key):
        return observed(counts.get(key))

    def exact(key):
        item = counts.get(key) or {}
        value = item.get("value")
        return value if item.get("complete") and isinstance(value, int) else None

    def pair(left, right):
        values = (count(left), count(right))
        return " / ".join(_text(value) for value in values) if any(value is not None for value in values) else None

    def difference(total, *parts):
        if isinstance(total, int) and all(isinstance(value, int) for value in parts):
            remaining = total - sum(parts)
            return remaining if remaining >= 0 else None
        return None

    def disagreement(comparison, discordance, cutoff, action):
        compared, flagged = exact(comparison), exact(discordance)
        if flagged is None or compared is None:
            value = pair(discordance, comparison)
        else:
            value = f"{flagged:,} / {compared:,}" + (f" ({flagged / compared:.2%})" if compared else "")
        if value is None:
            return None
        tolerance, policy = policies.get(cutoff), policies.get(action)
        return " · ".join(part for part in (
            value, f"absolute difference > {_text(tolerance)}" if tolerance is not None else None,
            policy,
        ) if part)

    final_missing = exact("final_eaf_null_rows")
    final_total = exact("rows_out")
    final_present = difference(final_total, final_missing)
    maf_cutoff = policies.get("allele.palindromic_maf_min")
    minimum, maximum = frequency.get("min"), frequency.get("max")
    return {
        "Rows entering the step": count("rows_in"),
        "Rows leaving the step": count("rows_out"),
        "Rows removed at this step": count("removed"),
        "GWAS rows with usable EAF before alignment": _type_count_and_percent(frequency.get("usable"), frequency.get("rows")),
        "GWAS rows missing EAF before alignment": _type_count_and_percent(frequency.get("input_missing"), frequency.get("rows")),
        "Non-finite EAF values before alignment": frequency.get("non_finite"),
        "EAF values outside 0–1 before alignment": frequency.get("out_of_range"),
        "Variants with EAF after alignment": _type_count_and_percent(final_present, final_total),
        "Variants missing EAF after alignment": _type_count_and_percent(final_missing, final_total) or count("final_eaf_null_rows"),
        "EAF values outside 0–1 at alignment QC": count("out_of_bound_eaf_count"),
        "Variants removed by the EAF endpoint check": count("eaf_degenerate_removed"),
        "Non-palindromic AF disagreements · flagged / compared": disagreement(
            "strand_non_palindromic_af_comparable", "strand_non_palindromic_af_discordant",
            "strand.af_tolerance", "strand.af_discordance_action",
        ),
        "Palindromic AF disagreements · flagged / compared": disagreement(
            "strand_palindromic_af_comparable", "strand_palindromic_af_discordant",
            "strand.palindromic_af_max_difference", "strand.palindromic_af_discordance_action",
        ),
        "Selected EAF range before alignment": f"{_text(minimum)} to {_text(maximum)}" if minimum is not None and maximum is not None else None,
        "Selected EAF mean before alignment": frequency.get("mean"),
        "Selected EAF median before alignment": frequency.get("median"),
        "Selected EAF at or below 0.50": _type_count_and_percent(frequency.get("at_or_below_0_5"), frequency.get("usable")),
        "Final EAF at 0 / at 1": pair("final_eaf_eq_0_rows", "final_eaf_eq_1_rows"),
        "EAF obtained for the allele that became ALT": count("swapped_eaf_from_supplied_allele"),
        "Allele-swapped variants left without EAF": count("swapped_eaf_retained_missing"),
        "Unresolved multiallelic variants left without EAF": count("unresolved_multiallelic_eaf_retained_missing"),
        "Reference-unmatched variants · retained / removed": pair("reference_unmatched_retained", "reference_unmatched"),
        "Ambiguous reference matches · retained / removed": pair("reference_ambiguous_forwarded", "reference_ambiguous"),
        "Aligned rows retained because original allele keys differ": count("distinct_original_allele_rows_retained"),
        "Multiallelic effects aligned as allele pairs": count("multiallelic_pairwise_effect_swaps"),
        "Palindromic SNPs reaching the MAF filter": count("palindromic_at_user_filter"),
        "Palindromic SNPs meeting the MAF cutoff": (
            f"{count('palindromic_at_user_maf_cutoff')} · MAF ≥ {_text(maf_cutoff)}"
            if count("palindromic_at_user_maf_cutoff") is not None and maf_cutoff is not None
            else count("palindromic_at_user_maf_cutoff")
        ),
    }


def _alignment_reference_label(manifest):
    """Summarise recorded alignment resources without enumerating chromosomes."""
    provenance = manifest.get("vcf_provenance") or {}
    patterns = {}
    for path in (provenance.get("strand_reference_files") or "").split(" | "):
        filename = _external_filename(path.strip())
        if not filename or filename == "not_provided":
            continue
        match = re.fullmatch(r"(?P<build>[^_]+)_(?P<panel>.+)_freq_chr[^.]+(?P<extension>\..+)", filename)
        if match:
            build, panel, extension = match.group("build", "panel", "extension")
            label = f"{panel} ({build}) · {build}_{panel}_freq_chr{{chr}}{extension}"
        else:
            label = re.sub(r"(?<=_chr)(?:[0-9]+|X|Y|MT)(?=\.)", "{chr}", filename)
        patterns[label] = None
    return " / ".join(patterns) or None


def _pre_vcf_audit_report(records, manifests, diagnostics=None, *, numbered=False, report_path=None, pre_vcf_links=None):
    """Show the checks and their recorded outcomes at the pre-conversion boundary."""
    columns = [(str(record.get("dataset_id")), manifests.get(str(record.get("dataset_id"))) or {})
               for record in records]
    if not columns:
        return ""
    datasets = [manifest.get("dataset") or {} for _, manifest in columns]
    audits = [pre_vcf_audit_evidence(manifest) for _, manifest in columns]
    headings = ("Check or outcome", *(name for name, _ in columns))

    def table(title, rows):
        return f"<h3>{escape(title)}</h3>" + _data_table(headings, rows)

    def observed(evidence):
        if not evidence or evidence.get("value") is None:
            return None
        value = _text(evidence["value"])
        return value if evidence["complete"] else (
            f"{value} ({evidence['recorded_chromosomes']} / {evidence['expected_chromosomes']} chromosomes recorded)"
        )

    pre = [manifest.get("pre_vcf_summary") or {} for _, manifest in columns]
    def classified_rows(stage_key):
        return [
            (((manifest.get("pvalue_stage_counts") or {}).get("stages") or {}).get(stage_key) or {})
            .get("by_variant_type")
            for _, manifest in columns
        ]

    def variant_rows(stage_key):
        classified = classified_rows(stage_key)
        return [
            (label, *(counts.get(key, {}).get("records", 0) if counts is not None else None
                      for counts in classified))
            for label, key in (("SNPs", "snp"), ("Indels", "indel"),
                               ("Other variants", "other"), ("Non-standard alleles", "nonstandard"))
        ] if any(counts is not None for counts in classified) else []

    def accounting_row(label, key):
        return (label, *(counts.get(key) for counts in pre))

    input_exclusions = [
        accounting_row(label, key) for label, key in (
            ("Excluded by chromosome selection", "total_variant_removed_excluded_chromosomes"),
            ("Removed for missing mandatory input values", "total_variant_removed_missing_values"),
            ("Removed for invalid coordinates", "total_variant_removed_null_coords"),
            ("Removed for unsupported chromosomes", "total_variant_removed_unsupported_chromosomes"),
            ("Removed for non-standard input alleles", "total_variant_removed_non_standard_alleles"),
            ("Excluded by indel filter", "total_variant_removed_excluded_indels"),
            ("Excluded by region filter", "total_variant_removed_excluded_region"),
            ("Excluded by multiallelic filter", "total_variant_removed_excluded_multiallelic"),
            ("Removed as input duplicates", "total_variant_removed_duplicates"),
        )
    ]
    chromosome_removals = []
    for index, stage in enumerate(audits[0]["chromosome_stages"]):
        number = stage["number"]
        if not 3 <= number <= 13:
            continue
        metrics = [audit["chromosome_stages"][index]["metrics"]["counts"] for audit in audits]
        chromosome_removals.append((
            f"Removed at {number:02d} · {stage['title']}",
            *(observed(counts.get("removed")) for counts in metrics),
        ))
        if number == 11:
            chromosome_removals.extend(
                (label, *(observed(counts.get(key)) for counts in metrics))
                for label, key in (
                    ("Of these · out-of-range INFO", "rejected_out_of_range"),
                    ("Of these · missing INFO", "rejected_missing"),
                )
            )

    flow_rows = [
        accounting_row("Input summary-statistics rows read", "total_variant_read"),
        accounting_row("Original input rows", "total_variant_infile"),
        *variant_rows("input"),
        *input_exclusions,
        accounting_row("Rows ready for chromosome processing", "total_variant_remaining_for_harmonisation"),
        *chromosome_removals,
        accounting_row("Subtotal · removed during chromosome processing", "total_variant_removed_chromosome_harmonisation"),
        accounting_row("Total unique rows removed before conversion", "total_variant_rejected_end_to_end"),
        accounting_row("Rows unprocessed after chromosome failure", "total_variant_unprocessed_failed_chromosomes"),
        accounting_row("Row counts reconcile", "row_accounting_balanced"),
        *((f"Sent to conversion · {label}", *values) for label, *values in variant_rows("adapter_input")),
        accounting_row("Total rows sent to GWAS-to-VCF", "total_variant_in_vcf_input"),
    ]
    links = {}
    if report_path is not None:
        from postgwas.core.paths import validate_filename_component

        from .removal_drilldown import write_removal_drilldowns

        input_reasons = (
            (2, ("chromosome_excluded_by_user",)), (1, ("missing_read_mandatory_value",)),
            (2, ("invalid_chromosome", "invalid_position")), (2, ("unsupported_chromosome",)),
            (2, ("non_standard_allele", "null_allele")), (2, ("indel_excluded_by_user",)),
            (2, ("region_excluded_by_user",)), (2, ("multiallelic_excluded_by_user",)),
            (2, ("conflicting_duplicate", "duplicate_variant")),
        )
        targets = {row[0]: match for row, match in zip(input_exclusions, input_reasons)}
        for row in chromosome_removals:
            if row[0].startswith("Removed at "):
                targets[row[0]] = (int(row[0].split()[2]), ())
        targets["Of these · out-of-range INFO"] = (11, ("info_out_of_range",))
        targets["Of these · missing INFO"] = (11, ("info_missing",))
        targets["Total unique rows removed before conversion"] = (None, ())
        targets["Subtotal · removed during chromosome processing"] = ("chromosome", ())

        for column, (dataset, manifest) in enumerate(columns, start=1):
            source = (manifest.get("dataset") or {}).get("rejected_variants_file")
            if not source:
                continue
            requests = {}
            for index, (label, *values) in enumerate(flow_rows):
                value = values[column - 1]
                if label == "Total unique rows removed before conversion" and dataset in (pre_vcf_links or {}):
                    links[index, column] = pre_vcf_links[dataset]
                    continue
                if label in targets and re.fullmatch(r"[0-9][0-9,]*", str(value)):
                    count = int(str(value).replace(",", ""))
                    if count:
                        requests[index] = (f"removed-{index}", *targets[label], count)
            directory = Path(report_path).with_suffix("") / "removed-variants" / validate_filename_component(dataset, "dataset ID")
            for index, path in write_removal_drilldowns([source], directory, requests).items():
                links[index, column] = (_href(path, report_path), f"{dataset} · {flow_rows[index][0]}")

    accounting = '<div id="pre-vcf-row-accounting"><h3>Variant flow from input to GWAS-to-VCF</h3>'
    accounting += _data_table(headings, flow_rows, cell_links=links)
    multiallelic = [(dataset.get("field_completeness") or {}).get("multiallelic") or {} for dataset in datasets]
    if any(multiallelic):
        accounting += table("Reported multiallelic sites", [
            ("Filter mode", *(values.get("mode") for values in multiallelic)),
            *((f"{kind} · sites / rows removed", *(
                f"{_text(counts['sites'])} / {_text(counts['removed_rows'])}"
                if (counts := (values.get("by_type") or {}).get(kind)) else None
                for values in multiallelic
            )) for kind in MULTIALLELIC_SITE_TYPES),
        ])
    reasons = [dataset.get("reject_counts") or {} for dataset in datasets]
    recorded_reasons = dict.fromkeys(key for counts in reasons for key, value in counts.items() if value)
    if recorded_reasons:
        accounting += '<details><summary>Removal reasons across pre-VCF steps</summary>'
        accounting += '<p class="section-note">These reasons describe removals already counted in the variant flow.</p>'
        accounting += _data_table(headings, [
            (key.replace("_", " ").capitalize(), *(counts.get(key) for counts in reasons)) for key in recorded_reasons
        ]) + "</details>"
    accounting += "</div>"
    completeness = [{item["field"]: item for item in (dataset.get("field_completeness") or {}).get("fields", ())}
                    for dataset in datasets]
    field_rows = (
        ("Chromosome / position", ("chr", "pos")),
        ("Effect / other allele", ("ea", "oa")),
        ("Effect size / SE", ("beta", "se")),
        ("Z score", ("zscore",)), ("P value", ("pval",)),
        ("GWAS EAF", ("eaf",)), ("GWAS INFO", ("info",)), ("Sample size", ("n",)),
        ("Variant ID", ("snp",)),
    )

    def field_cell(keys, fields, manifest):
        if keys == ("chr", "pos"):
            return _input_coordinate_source(fields, manifest)
        values = [_input_field_source(fields.get(key), manifest) for key in keys]
        return " / ".join(value.removeprefix("Internal · ") for value in values if value) or None

    inputs = table("Input field checks", [
        (label, *(field_cell(keys, values, manifest) for values, (_, manifest) in zip(completeness, columns)))
        for label, keys in field_rows if any(key in values for key in keys for values in completeness)
    ]) if any(completeness) else ""

    def recorded_diagnostics(stage_number):
        rows = []
        for label, getter in (diagnostics or {}).get(stage_number, ()):
            values = [getter(record, manifest) for record, (_, manifest) in zip(records, columns)]
            if label == REFERENCE_ALLELE_MATCH_LABEL or any(value is not None for value in values):
                rows.append((label, *values))
        return rows

    study = _run_input_study_table(records, manifests)

    labels = {
        "rows_in": "Rows entering the step", "rows_out": "Rows leaving the step", "removed": "Rows removed at this step",
        "swapped_eaf_from_supplied_allele": "Swaps using the supplied frequency of the output allele",
        "swapped_eaf_retained_missing": "Swapped rows retained with missing EAF",
        "unresolved_multiallelic_eaf_retained_missing": "Unresolved multiallelic rows retained with missing EAF",
        "multiallelic_pairwise_effect_swaps": "Multiallelic effects aligned as pairwise contrasts",
        "out_of_bound_eaf_count": "Working EAF outside 0–1", "eaf_degenerate_count": "Working EAF exactly 0 or 1",
        "eaf_degenerate_removed": "EAF endpoints removed", "palindromic_at_user_filter": "Palindromic SNPs reaching the optional MAF filter",
        "palindromic_at_user_maf_cutoff": "Palindromic SNPs at or above the configured MAF cutoff",
        "strand_palindromic_af_discordant": "Palindromic SNPs with AF disagreement after orientation",
        "strand_non_palindromic_af_discordant": "Non-palindromic variants with AF disagreement after orientation",
        "retained_out_of_range": "Out-of-range INFO retained", "nullified_out_of_range": "Out-of-range INFO set to missing",
    }

    def action_cell(evidence):
        if not evidence:
            return None
        parts = [f"{label} {value}" for key, label in (("before", "assessed"), ("matched", "met this check’s condition"), ("changed", "changed"), ("removed", "removed"))
                 if (value := observed(evidence["counts"].get(key))) is not None]
        outcomes = evidence["sources"].get("outcome") or ()
        parts.extend(str(item).replace("_", " ") for item in outcomes)
        return " · ".join(parts) or None

    scientific = [summarise_chromosome_evidence(manifest) for _, manifest in columns]

    def scientific_counts(group, definitions):
        return [(label, *(_evidence_count(item[group], key) for item in scientific))
                for label, key in definitions]

    def comparison_counts(group, stat, denominator):
        return tuple(
            " / ".join(_evidence_count(item["validation"][group], key) for key in (stat, denominator))
            for item in scientific
        )

    steps = []
    policies = [audit["policies"] for audit in audits]
    for index, stage in enumerate(audits[0]["chromosome_stages"]):
        by_study = [audit["chromosome_stages"][index] for audit in audits]
        if stage["number"] == 4:
            saved = [_alignment_qc_rows(manifest, item["metrics"], observed)
                     for (_, manifest), item in zip(columns, by_study)]
            rows = [(label, *(item[label] for item in saved))
                    for label in saved[0] if any(item[label] is not None for item in saved)]
            grouped = {
                "eaf": [],
                "alignment": [("Alignment reference", *(
                    _alignment_reference_label(manifest) for _, manifest in columns
                ))],
                "palindromic": [],
            }
            eaf_details = {"Observed harmonised frequency range at alignment"}
            alignment_details = {
                "Chromosomes with orientation evidence", REFERENCE_ALLELE_MATCH_LABEL,
                "Original effect allele matched ALT", "Original effect allele matched REF",
            }
            palindromic_details = set(palindromic_report_fields({}))
            for row in recorded_diagnostics(4):
                label, *values = row
                if label in eaf_details:
                    grouped["eaf"].append(row)
                elif label in alignment_details:
                    grouped["alignment"].append(row)
                elif label in palindromic_details:
                    grouped["palindromic"].append(row)

            alignment_rows = {
                "Rows entering the step", "Rows leaving the step", "Rows removed at this step",
                "Non-palindromic AF disagreements · flagged / compared",
                "Reference-unmatched variants · retained / removed",
                "Ambiguous reference matches · retained / removed",
                "Aligned rows retained because original allele keys differ",
                "Multiallelic effects aligned as allele pairs",
            }
            for label, *values in rows:
                group = ("palindromic" if label.startswith("Palindromic ")
                         else "alignment" if label in alignment_rows else "eaf")
                grouped[group].append((label, *values))

            # Historical manifests record these stage-specific metrics across
            # variant types. Counts from another stage cannot split them.
            unavailable = (None,) * len(columns)
            grouped["eaf"].extend(
                (f"Missing EAF after alignment · {kind}", *unavailable)
                for kind in ("SNPs", "indels")
            )
            grouped["alignment"].extend(
                (f"Reference matches · {kind}", *unavailable)
                for kind in ("SNPs", "indels")
            )
            sections = (
                ("eaf", "04A · Effect allele frequency"),
                ("alignment", "04B · Allele alignment"),
                ("palindromic", "04C · Palindromic SNPs"),
            )
            steps.append('<p class="section-note">' + " · ".join(
                f'<a href="#pre-vcf-{key}">{escape(title)}</a>' for key, title in sections
            ) + "</p>")
            for key, title in sections:
                details = (
                    '<p class="section-note">This step matches GWAS allele pairs to the alignment reference, '
                    'checks strand when applicable, and determines whether the original effect allele maps '
                    'to REF or ALT. When the effect allele changes, directional statistics are re-expressed '
                    'for the aligned allele.</p>' if key == "alignment" else ""
                )
                steps.append(f'<div id="pre-vcf-{key}"><h3>{escape(title)}</h3>'
                             + details + _data_table(headings, grouped[key]) + "</div>")
            continue
        if stage["number"] == 8:
            rows = scientific_counts("effects", (
                ("Missing SE before BETA and P recovery", "se_missing_on_entry"),
                ("SE recovered using Z", "se_recovered_from_z"),
                ("SE reconstructed from Z alone", "se_reconstructed_from_z"),
                ("Missing SE recovered using BETA and P", "se_missing_recovered_from_pvalue"),
                ("SE estimated using clipped P", "se_from_clipped_pval"),
                ("SE estimated using the zero-P approximation", "se_from_zero_p_approximation"),
            ))
            rows.extend(recorded_diagnostics(8))
            rows.extend(scientific_counts("validation", (
                ("Missing SE at final validation", "se_null"),
                ("Non-finite SE at final validation", "se_non_finite"),
                ("SE ≤ 0 at final validation", "se_non_positive"),
                ("Removed for missing SE", "removed_se_null"),
                ("Removed for non-finite SE", "removed_se_non_finite"),
                ("Removed for SE ≤ 0", "removed_se_non_positive"),
            )))
            steps.append(table("08 · Standard error", rows))
            continue
        if stage["number"] == 10:
            rows = scientific_counts("validation", (
                ("Invalid BETA", "beta_invalid"),
                ("BETA = 0", "beta_zero"),
                ("Zero BETA removed", "removed_beta_zero"),
                ("Invalid Z", "z_invalid"),
            ))
            rows.extend(recorded_diagnostics(10))
            for label, group in (("BETA ÷ SE vs. Z", "beta_se_z"), ("Z vs. P", "z_p")):
                rows.extend((
                    (f"{label} · flagged / compared", *comparison_counts(group, "discordant", "checked")),
                    (f"{label} · retained / removed", *comparison_counts(group, "retained_discordant", "removed")),
                ))
            rows.extend(scientific_counts("validation", (
                ("Unique rows removed at final validation", "removed_total"),
            )))
            steps.append(table("10 · Effect estimates and P-value consistency", rows)
                         + '<p class="section-note">When Z is calculated from BETA ÷ SE, agreement '
                           'with that ratio is expected. The removal total includes final SE checks.</p>')
            continue
        if stage["number"] == 11:
            counts = [item["metrics"]["counts"] for item in by_study]
            rows = [
                (label, *(observed(metrics.get(key)) for metrics in counts))
                for label, key in (
                    ("Rows checked", "rows_in"),
                    ("Missing or non-finite INFO at input", "missing_info"),
                    ("INFO values clipped within rounding tolerance", "rescaled_within_tolerance"),
                    ("INFO outside the valid range", "out_of_range"),
                    ("Out-of-range INFO retained", "retained_out_of_range"),
                    ("Out-of-range INFO set to missing", "nullified_out_of_range"),
                    ("Rows removed for out-of-range INFO", "rejected_out_of_range"),
                    ("Missing INFO after range handling", "missing_info_after"),
                    ("Rows removed for missing INFO", "rejected_missing"),
                    ("Total rows removed at this step", "removed"),
                    ("Rows remaining", "rows_out"),
                )
            ]
            for label, key in (("Missing INFO policy", "info_on_missing_action"),
                               ("Out-of-range INFO policy", "info_out_of_range_action")):
                values = tuple(
                    " / ".join(item["info"]["sources"].get(key) or ()) or None for item in scientific
                )
                if any(values):
                    rows.append((label, *values))
            rows.extend(recorded_diagnostics(11))
            steps.append('<div id="pre-vcf-info-qc"><h3>11 · Imputation quality (INFO)</h3>'
                         '<p class="section-note">Counts describe the assigned study INFO. '
                         'Missing values are counted before and after range handling.</p>'
                         + _data_table(headings, rows) + "</div>")
            continue
        if stage["number"] == 13:
            continue
        counts = [item["metrics"]["counts"] for item in by_study]
        row_order = dict.fromkeys(("rows_in", "rows_out", "removed", *(key for rows in counts for key in rows)))
        rows = [("Recorded status", *(" / ".join(item["metrics"]["sources"].get("status") or ()) or None for item in by_study))]
        rows.extend((labels.get(key, key.replace("_", " ").capitalize()), *(observed(metrics.get(key)) for metrics in counts))
                    for key in row_order if key in ("rows_in", "rows_out", "removed") or any(
                        observed(metrics.get(key)) is not None for metrics in counts)
                    or key in {"palindromic_at_user_filter", "palindromic_at_user_maf_cutoff"})
        checks = [item["checks"] for item in by_study]
        identities = dict.fromkeys(identity for check in checks for identity in check)
        for identity in identities:
            step, name, reason, occurrence = identity
            substep = step.split(maxsplit=1)[-1].replace("_", " ")
            label = f"{name} · {substep}"
            if occurrence > 1:
                label += f" · occurrence {occurrence}"
            rows.append((label, *(action_cell(check.get(identity)) for check in checks)))
        rows.extend(recorded_diagnostics(stage["number"]))
        steps.append(table(f"{stage['number']:02d} · {stage['title']}", rows))

    keys = dict.fromkeys(key for values in policies for key in values)
    policy_table = _data_table(("Resolved pre-VCF setting", *headings[1:]), [
        (key, *(values.get(key) for values in policies)) for key in keys
    ]) if keys else ""
    title = "1 · Summary-statistics processing before VCF creation" if numbered else "Pre-VCF checks and outcomes"
    body = (
        '<p class="section-note">Reads the GWAS summary statistics and prepares the records sent to GWAS-to-VCF.</p>'
        + inputs + study + '<h3>Chromosome processing</h3>' + "".join(steps) + accounting
        + ('<details><summary>All resolved pre-VCF settings</summary>' + policy_table + '</details>' if policy_table else "")
    )
    return (
        '<section class="overview" id="pre-vcf-audit" data-postgwas-static-tables>'
        + (_run_disclosure(title, body) if numbered else f"<h2>{title}</h2>{body}") + '</section>'
    )


def _stage_significance_table(stage_titles, rows, cell_links=None):
    return (
        '<div class="compact-significance"><h3>P-value counts by stage</h3>'
        '<p class="section-note">Counts at the two cutoffs overlap. Select a linked count to view its variants.</p>'
        + _data_table(
            ("Dataset", "Variant type", "P-value cutoff", *stage_titles), rows,
            numeric_columns=range(3, 3 + len(stage_titles)), paired_labels=True, cell_links=cell_links,
        ) + "</div>"
    )


def _outcome_qc_conditions(columns):
    """Summarise the active conditions from the saved VCF assessments."""
    groups = {}
    for record, manifest in columns:
        assessment = _outcome_assessment(manifest)
        criteria = tuple(rule["criterion"] for rule in assessment.get("rules") or () if rule.get("criterion"))
        if criteria:
            groups.setdefault((assessment.get("genome_build"), criteria), []).append(str(record.get("dataset_id")))
    if not groups:
        return ""
    complete = sum(map(len, groups.values())) == len(columns)
    notes = []
    for (build, criteria), datasets in groups.items():
        qualifiers = [build] if build else []
        if len(groups) > 1 or not complete:
            qualifiers.append(", ".join(datasets))
        label = "VCF QC conditions"
        if qualifiers:
            label += f" ({' · '.join(qualifiers)})"
        conditions = " · ".join(criteria)
        notes.append(
            f'<p class="section-note"><small><strong>{escape(label)}</strong> — '
            f'All active rules apply: {escape(conditions)}. '
            '<a href="#vcf-qc">Final VCF quality control</a>.</small></p>'
        )
    return "".join(notes)


def _population_reference_filenames(paths):
    """Summarise saved per-chromosome reference paths without exposing directories."""
    filenames = [_external_filename(path) for path in (paths or "").split(" | ") if path and path != "not_provided"]
    templates = {re.sub(r"(chr)(?:[0-9]+|[XY]|MT?)(?=\.)", r"\1{chromosome}", name) for name in filenames}
    if len(filenames) > 1 and len(templates) == 1:
        return templates.pop()
    return ", ".join(filenames) or None


def _population_reference_review(columns):
    """Show recorded population labels and the evidence behind the frequency ranking."""
    rows, links, templates = [], {}, []
    for index, (record, manifest) in enumerate(columns):
        dataset = record.get("dataset_id")
        study = (manifest.get("config") or {}).get("study_population")
        frequencies = manifest.get("population_frequency_qc") or {}
        closest = frequencies.get("closest_population") or record.get("closest_population")
        metrics = frequencies.get("populations") or {}
        comparable = frequencies.get("comparable_variants")
        thresholds = frequencies.get("decision_thresholds") or {}
        ranked = rank_comparable_populations(
            metrics, comparable or 0, thresholds.get("minimum_comparable_variants") or 0,
        )
        provenance = manifest.get("vcf_provenance") or {}
        comparison_paths = provenance.get("population_af_reference_files")
        comparison_file = _population_reference_filenames(comparison_paths)
        panel = record.get("comparison_af_panel")
        # The reference filename records its own build, which can differ from the delivered VCF.
        build = re.match(r"(GRCh[0-9]+)_", comparison_file or "")
        reference = f"{panel} ({build.group(1)})" if panel and build else panel
        label = closest
        if closest and closest in ranked:
            label = f"{closest} (r = {float(metrics[closest]['pearson_correlation']):.4f})"
            target = f"population-ranking-{index}"
            links[index, 5] = (f"#{target}", f"{dataset} · Population frequency ranking")
            references = (
                ("Allele orientation", record.get("strand_reference_panel"),
                 record.get("strand_reference_population"),
                 _population_reference_filenames(provenance.get("strand_reference_files"))),
                ("Frequency comparison", reference, record.get("comparison_af_population"), comparison_file),
            )
            ranking = [
                (rank, population, f"{float(metrics[population]['pearson_correlation']):.4f}")
                for rank, population in enumerate(ranked, 1)
            ]
            templates.append(
                f'<template id="{target}"><p>{_text(comparable)} shared variants</p>'
                + _data_table(("Rank", "Reference population", "Pearson’s r"), ranking, numeric_columns=(0, 2))
                + _data_table(("Purpose", "Panel", "Configured population", "Reference files"), references)
                + "</template>"
            )
        rows.append((
            dataset, study or "Not declared", record.get("strand_reference_population"),
            record.get("comparison_af_population"), reference, label,
        ))
    if not rows:
        return ""
    body = (
        _data_table(
            ("Dataset", "Declared study population", "Orientation reference population",
             "Comparison reference population", "Reference panel used for frequency comparison",
             "Closest reference population"),
            rows, cell_links=links, link_class="study-decision-link",
        )
        + '<p class="section-note">Pearson’s r compares study and reference ALT-allele frequencies for the same allele '
          'at shared variants with valid frequencies in the study and all tested populations, as an exploratory QC check.</p>'
        + "".join(templates)
    )
    return ('<section class="overview" id="population-reference-review" data-postgwas-static-tables>'
            + _run_disclosure("Study population and reference review", body) + "</section>")


def _run_outcome_front(records, manifests, diagnostics=None, *, report_path=None, pre_vcf_links=None, publish_details=True):
    """Show paired SNP and indel rows before the comparison tables."""
    from .concordance.variant_details import DIALOG
    from .pvalue_drilldown import stage_drilldowns
    from .pvalue_transition import stage_losses
    from postgwas.core.io.significance_evidence import DETAIL_BANDS
    from postgwas.core.paths import validate_filename_component

    counts = []
    significance = {}
    significance_links = {}
    loss_rows = []
    loss_links = {}
    for record in records:
        name = str(record.get("dataset_id"))
        manifest = manifests.get(name) or {}
        assessment = _outcome_assessment(manifest)
        build = assessment.get("genome_build") or manifest.get("qc_genome_build") or record.get("genome_build")
        raw = assessment.get("raw") or {}
        passed = assessment.get("qc_passed") or {}
        original, sent, *outputs = _outcome_stage_rows(record, manifest, build, raw)
        vcf = next((row for row in outputs if row[0] == f"{build} VCF file"), (None,) * 5)
        assessed = (raw.get("num_records", vcf[1]), raw.get("num_snps", vcf[2]), raw.get("num_indels", vcf[3]))
        population_evidence = manifest.get("population_frequency_qc") or {}
        populations = population_evidence.get("populations") or {}
        closest = record.get("closest_population") or population_evidence.get("closest_population")
        ranked = rank_comparable_populations(
            populations, population_evidence.get("comparable_variants") or 0,
            (population_evidence.get("decision_thresholds") or {}).get("minimum_comparable_variants") or 0,
        )
        second = ranked[1] if len(ranked) > 1 and ranked[0] == closest else None

        def population_label(name):
            correlation = populations.get(name, {}).get("pearson_correlation")
            return (
                f"{name} ({correlation:.2%})"
                if name and isinstance(correlation, (float, int)) and math.isfinite(correlation) else name
            )

        audit = manifest.get("pvalue_stage_counts") or {}
        thresholds = audit.get("thresholds") or {}
        pvalue_rows = {
            (stage, variant): values
            for stage, variant, _, *values in _outcome_pvalue_rows(audit, (build,) if build else (), build, assessment)
        }
        stages = (original[0], sent[0], f"{build} VCF file", f"{build} VCF · passed QC")
        details = stage_drilldowns(
            name, manifest, assessment,
            directory=Path(report_path).with_suffix("") / "pvalue" / validate_filename_component(name, "dataset ID"),
        ) if report_path and publish_details else {}
        losses = stage_losses(
            manifest, assessment,
            Path(report_path).with_suffix("") / "pvalue-losses" / validate_filename_component(name, "dataset ID"),
        ) if report_path and publish_details and thresholds else {}
        for position, (variant, metric) in enumerate((("SNPs", "num_snps"), ("Indels", "num_indels"))):
            dataset_cell = name if position == 0 else ""
            type_label = "SNVs" if position == 0 else variant
            counts.append((dataset_cell, type_label,
                _type_count_and_percent(original[position + 2], original[1]),
                _type_count_and_percent(sent[position + 2], sent[1]),
                _type_count_and_percent(assessed[position + 1], assessed[0]),
                _type_count_and_percent(passed.get(metric), assessed[position + 1]),
                population_label(closest), population_label(second),
            ))
            if thresholds:
                all_cutoffs = significance_headers(thresholds)
                cutoffs = all_cutoffs[:2]
                rows = significance.setdefault(cutoffs, [])
                kind = "snp" if position == 0 else "indel"
                for band_index, (band, cutoff) in enumerate(zip(DETAIL_BANDS, cutoffs)):
                    for stage_index, stage in enumerate(stages):
                        if path := details.get((name, stage, kind, band)):
                            significance_links.setdefault(cutoffs, {})[len(rows), 3 + stage_index] = (
                                _href(path, report_path), f"View {name} · {type_label} · {stage} · {cutoff}",
                            )
                    rows.append((
                        dataset_cell if band_index == 0 else "",
                        type_label if band_index == 0 else "",
                        cutoff,
                        *(pvalue_rows.get((stage, variant), (None,) * len(DETAIL_BANDS))[band_index]
                          for stage in stages),
                    ))

                for band_index, (band, cutoff) in enumerate(zip(DETAIL_BANDS, all_cutoffs)):
                    cells = []
                    for transition in range(len(stages) - 1):
                        result = losses.get((transition, kind, band))
                        if result is None:
                            cells.append(None)
                            continue
                        confirmed, unresolved, page = result
                        cells.append(f"{confirmed:,} · {unresolved:,} unresolved" if unresolved else confirmed)
                        if page:
                            loss_links[len(loss_rows), 3 + transition] = (
                                _href(page, report_path),
                                f"{name} · {type_label} · {cutoff} · {stages[transition]} to {stages[transition + 1]}",
                            )
                    loss_rows.append((dataset_cell if band_index == 0 else "", type_label, cutoff, *cells))

    stage_titles = ("Input summary statistics", "Sent to GWAS-to-VCF", "Variants in VCF", "VCF variants passed QC")
    row_spans = {
        (index, column): 2 if index % 2 == 0 else 0
        for index in range(len(counts)) for column in (6, 7)
    }
    body = _data_table(
        ("Dataset", "Variant type", *stage_titles, "Closest population", "Second closest population"),
        counts, numeric_columns=range(2, 6), paired_labels=True, row_spans=row_spans,
    )
    for cutoffs, rows in significance.items():
        body += _stage_significance_table(stage_titles, rows, significance_links.get(cutoffs))
    if loss_rows:
        loss_body = (
            '<p class="section-note">Each cell gives confirmed losses first, followed by any unresolved records. '
            'Unresolved records have no matching key in the next cutoff evidence or have an ambiguous duplicate key. '
            'They cannot be confirmed as removals. Select a linked count to view records and download the CSV.</p>'
            + _data_table(
                ("Dataset", "Variant type", "P-value cutoff", "Input → sent to GWAS-to-VCF",
                 "Sent to GWAS-to-VCF → in VCF", "In VCF → passed QC"),
                loss_rows, numeric_columns=range(3, 6), paired_labels=True, cell_links=loss_links,
            )
        )
        body += ('<div id="pvalue-stage-losses" class="compact-significance">'
                 + _run_disclosure("Variants lost between stages", loss_body, heading_level=3) + '</div>')
    body += _outcome_qc_conditions([(record, manifests.get(str(record.get("dataset_id"))) or {})
                                    for record in records])
    population_review = _population_reference_review([(record, manifests.get(str(record.get("dataset_id"))) or {})
                                                       for record in records])
    pre_vcf = _pre_vcf_audit_report(records, manifests, diagnostics, numbered=True,
                                   report_path=report_path if publish_details else None, pre_vcf_links=pre_vcf_links)
    if 'class="study-decision-link"' in population_review and _STUDY_DECISION_DIALOG not in pre_vcf:
        population_review += _STUDY_DECISION_DIALOG
    if significance_links or loss_links or 'class="variant-count"' in pre_vcf:
        body += DIALOG
    return '<section class="overview" id="dataset-outcomes" data-postgwas-static-tables><h2>Dataset outcomes</h2>' + body + '</section>' + (
        population_review + pre_vcf
    )


def _type_count_and_percent(count, total):
    if count is None:
        return None
    if total is None:
        return _text(count)
    if not total:
        return f"{_text(count)} (—)"
    percentage = 100 * count / total
    rate = ("<0.01%" if 0 < percentage < 0.01 else ">99.99%" if 99.99 < percentage < 100
            else format_metric_percent(count, total))
    return f"{_text(count)} ({rate})"


_COMPACT_RUN_STYLES = """
.page-header h1 { font-size: clamp(1.45rem, 3vw, 2.1rem); }
.page-header .lede { font-size: .9rem; }
.compact-run { font-size: .875rem; }
.compact-run h2 { font-size: 1.2rem; }
.compact-run h3 { font-size: 1rem; }
.compact-run h4 { font-size: .875rem; }
.compact-run th, .compact-run td { font-size: .8125rem; padding: .38rem .55rem; }
.compact-run .run-matrix th { overflow-wrap: anywhere; }
.run-disclosure > summary { cursor: pointer; }
.run-disclosure > summary :is(h2, h3) { display: inline; }
.run-primary-nav a { white-space: nowrap; }
.compact-run .run-matrix nav, .compact-run > .run-primary-nav { display: none; }
.compact-run #dataset-outcomes th, .compact-run #dataset-outcomes td,
.compact-run #pvalue-stage-audit th, .compact-run #pvalue-stage-audit td {
  font-size: .75rem;
  line-height: 1.3;
  padding: .26rem .38rem;
}
"""


_RUN_NAV_SCRIPT = """
<script>
(() => {
  function reveal(hash) {
    if (!hash) return;
    let id;
    try { id = decodeURIComponent(hash.slice(1)); } catch { return; }
    const target = document.getElementById(id);
    if (!target) return;
    const chapter = target.querySelector(':scope > .run-disclosure');
    if (chapter) chapter.open = true;
    if (target.matches('details')) target.open = true;
    for (let parent = target.parentElement; parent; parent = parent.parentElement) {
      if (parent.matches('details')) parent.open = true;
    }
    target.scrollIntoView();
  }
  document.addEventListener('click', (event) => {
    const link = event.target.closest('.run-primary-nav a[href^="#"]');
    if (link && !event.ctrlKey && !event.metaKey && !event.shiftKey && !event.altKey) reveal(link.hash);
  });
  window.addEventListener('hashchange', () => reveal(location.hash));
  reveal(location.hash);
})();
</script>
"""


def _run_navigation(body: str) -> str:
    sections = (
        ("dataset-outcomes", "Dataset outcomes"),
        ("pvalue-stage-losses", "Variants lost"),
        ("population-reference-review", "Population and references"),
        ("pre-vcf-audit", "1 · Summary statistics"),
        ("vcf-production", "2 · VCF production"),
        ("vcf-qc", "3 · Final VCF QC"),
        ("run-output-files", "Output files"),
    )
    links = "".join(f'<a href="#{anchor}">{title}</a>' for anchor, title in sections if f'id="{anchor}"' in body)
    return f'<nav class="run-primary-nav" aria-label="Report sections">{links}</nav>'


def render_run_report(
    records: Sequence[Mapping[str, Any]],
    manifests: Mapping[str, Mapping[str, Any]],
    *, report_path: str | Path | None = None,
    summary_fields: Sequence[str] = (),
    csv_evidence: dict[str, dict[str, str]] | None = None,
    publish_details: bool = True,
) -> str:
    """Render one multi-dataset report containing every selected dataset."""
    manifests = {
        str(record.get("dataset_id")): _with_saved_qc_assessment(
            record, manifests.get(str(record.get("dataset_id"))) or {},
        )
        for record in records
    }
    diagnostics = {}
    pre_vcf_links = {}
    quality_control = _run_primary_sections(records, manifests, pre_vcf_diagnostics=diagnostics,
                                            report_path=report_path, pre_vcf_links=pre_vcf_links,
                                            publish_details=publish_details)
    comparison = _run_outcome_front(records, manifests, diagnostics, report_path=report_path,
                                    pre_vcf_links=pre_vcf_links, publish_details=publish_details)
    if 'class="variant-count"' in quality_control and 'id="variant-details"' not in comparison:
        from .concordance.variant_details import DIALOG

        comparison += DIALOG
    if csv_evidence is not None:
        dataset_articles = {
            str(record.get("dataset_id")): _dataset_article(
                record, manifests.get(str(record.get("dataset_id"))) or {},
                heading_level=2, include_report_link=True, report_path=report_path,
            )
            for record in records
        }
        csv_evidence.update(run_report_evidence(_run_primary_sections(records, manifests), dataset_articles))
    output_rows = [
        (f"{record.get('dataset_id')} · {label}", path)
        for record in records
        for label, path in _outcome_downloads(record, manifests.get(str(record.get("dataset_id"))) or {})
    ]
    outputs = (
        '<details class="overview" id="run-output-files"><summary>Output files</summary>'
        + _output_links(output_rows, report_path) + '</details>'
        if output_rows else ""
    )
    header = (
        '<header class="page-header"><p class="eyebrow">PostGWAS</p>'
        '<h1>Harmonisation run report</h1><p class="lede">%d selected dataset%s '
        'with input statistics, study-wide decisions, chromosome evidence, VCF '
        'statistics, QC, and output provenance.</p></header>'
        % (len(records), "" if len(records) == 1 else "s")
    )
    if not publish_details:
        header = header.removesuffix("</header>") + (
            '<p class="lede">Variant-detail tables are generated when the run finishes.</p></header>'
        )
    body = comparison + quality_control + outputs
    return _document(
        "PostGWAS harmonisation run report",
        header,
        '<style>' + _COMPACT_RUN_STYLES + '</style>' + _run_navigation(body)
        + '<div class="compact-run">' + body + '</div>' + _RUN_NAV_SCRIPT,
    )


def write_dataset_report(
    path: str | Path,
    record: Mapping[str, Any],
    manifest: Mapping[str, Any],
) -> Path:
    """Atomically write one dataset HTML report."""
    return write_html_report(render_dataset_report(record, manifest, report_path=path), path)


def write_run_report(
    path: str | Path,
    records: Sequence[Mapping[str, Any]],
    manifests: Mapping[str, Mapping[str, Any]],
    *, summary_fields: Sequence[str] = (),
    csv_evidence: dict[str, dict[str, str]] | None = None,
    publish_details: bool = True,
) -> Path:
    """Atomically write the combined HTML report in sample-sheet order."""
    return write_html_report(render_run_report(
        records, manifests, report_path=path, summary_fields=summary_fields, csv_evidence=csv_evidence,
        publish_details=publish_details,
    ), path)


__all__ = [
    "render_dataset_report",
    "render_run_report",
    "write_dataset_report",
    "write_run_report",
]
