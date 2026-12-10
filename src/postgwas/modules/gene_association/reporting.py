"""Publish a single report from the validated results of a grouped run."""

from html import escape
from pathlib import Path

from postgwas.config.cli_overrides import get_dotted
from postgwas.core.io.reports import (
    REPORT_SECTION_SUFFIX,
    WORKFLOW_REPORT_STYLES,
    collect_html_reports,
    read_static_report_content,
    render_html_path,
    write_html_report,
)
from postgwas.core.paths import configured_output_path
from postgwas.modules.gene_association.overview import render_overview
from postgwas.modules.gene_association.overlap_plots import DIALOG, PLOT_STYLES


def section_path_override(args, key, module):
    """Keep native renderings as checkpoint-owned sections in grouped runs."""
    group = getattr(args, "_gene_association_reporting", None)
    if group is None:
        return {}
    configuration = args._gene_association_report_configuration
    value = get_dotted(configuration, f"modules.{module}.{key}")
    if value is None:
        return {}
    template = Path(value)
    return {key: str(Path(group.report_sections_directory) / template.with_suffix(REPORT_SECTION_SUFFIX))}


def _report_section(title, index, body):
    return (
        f'<section class="dataset" id="section-{index}">'
        f'<h2>{escape(title)}</h2>{body}</section>'
    )


def _read_section(path):
    content = read_static_report_content(path)
    if not content.strip():
        raise ValueError(f"Gene association report section has no results: {path}")
    return content


def _embed_gene_results(path, title):
    """Keep the native GCTA table's pagination, search and complete row data."""
    document = Path(path).read_text(encoding="utf-8")
    head_end = document.lower().find("</head>")
    if head_end < 0:
        raise ValueError(f"Malformed GCTA report section: {path}")
    base = escape(Path(path).resolve().parent.as_uri() + "/", quote=True)
    document = document[:head_end] + f'<base href="{base}">' + document[head_end:]
    return (
        f'<iframe class="gene-results" title="{escape(title, quote=True)}" loading="lazy" '
        f'sandbox="allow-scripts allow-downloads" srcdoc="{escape(document, quote=True)}">'
        '</iframe>'
    )


def write_gene_association_report(directory, dataset, settings, context, *, dry_run=False, provenance=None):
    """Combine analysis sections without recomputing statistics or rereading GWAS data."""
    sections = []
    formatter_reports = collect_html_reports({"formatter": context.get("formatter")})
    for report in formatter_reports:
        sections.append(("Input preparation and QC", _read_section(report["path"])))

    if magma := context.get("magma"):
        sections.append((
            "MAGMA",
            _read_section(magma["magma_pipeline_summary_html"])
            + "<p>MAGMA summary table " + render_html_path(magma.get("magma_pipeline_summary_csv"), filename_only=True) + "</p>",
        ))

    if gcta := context.get("gcta_gene"):
        for name, artifact in gcta.artifacts.items():
            if name.rsplit(".", 1)[-1] != "html_report":
                continue
            method_prefix, _, _ = name.rpartition(".")
            normalized_key = f"{method_prefix}.normalized_results" if method_prefix else "normalized_results"
            normalized = gcta.artifacts[normalized_key]
            method = method_prefix or gcta.metrics["method"]
            label = {"fastbat_gene": "GCTA fastBAT", "mbat_combo": "GCTA mBAT-combo"}[method]
            sections.append((
                label,
                "<p>Complete gene results " + render_html_path(normalized.path, filename_only=True) + "</p>"
                + _embed_gene_results(artifact.path, label),
            ))

    if properties := context.get("gene_property"):
        sections.append((
            "MAGMA gene properties",
            "<p>Corrected property results " + render_html_path(properties["corrected_results"], filename_only=True)
            + "</p><p>Native results " + render_html_path(properties["raw_results"], filename_only=True) + "</p>",
        ))

    title = f"Gene association for {dataset}"
    methods = escape(", ".join(settings.methods))
    navigation = "".join(
        f'<li><a href="#section-{index}">{escape(label)}</a></li>'
        for index, (label, _) in enumerate(sections, 1)
    )
    body = "".join(
        _report_section(label, index, content)
        for index, (label, content) in enumerate(sections, 1)
    )
    status = "<p>Dry run. GCTA tests were validated without calculating association results.</p>" if dry_run else ""
    document = (
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        f"<title>{escape(title)}</title><style>{WORKFLOW_REPORT_STYLES}{PLOT_STYLES}"
        ".gene-results{width:100%;height:70vh;border:1px solid var(--line);border-radius:6px}"
        "</style></head>"
        f'<body><header class="page-header"><h1>{escape(title)}</h1>'
        f'<p class="lede">Selected methods: {methods}</p></header>'
        f'<main class="container">{status}<nav class="run-nav" aria-label="Report sections">'
        f'<ul><li><a href="#results-overview">Results overview</a></li>'
        f'<li><a href="#significant-overlap">Significant gene overlap</a></li>'
        f'<li><a href="#files-used">Files used</a></li><li><a href="#references-used">References</a></li>'
        f'<li><a href="#reference-qc">Quality control</a></li>'
        f"{navigation}</ul></nav>{render_overview(context, provenance)}{body}</main>{DIALOG}</body></html>"
    )
    destination = configured_output_path(
        directory, settings.html_report, error_type=ValueError, dataset_id=dataset,
    )
    return write_html_report(document, destination)
