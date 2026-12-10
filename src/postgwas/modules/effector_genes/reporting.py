"""Compare validated effector-gene results through the fine-mapping index."""

from html import escape
from pathlib import Path

import pandas as pd

from postgwas.core.io.reports import (
    WORKFLOW_REPORT_STYLES,
    collect_html_reports,
    render_html_path,
    write_delimited_report,
    write_html_report,
)
from postgwas.core.paths import configured_output_path
from postgwas.modules.caldera.service import _finemap_source_paths
from postgwas.modules.effector_genes import caldera, flames


def _rank(rows, score, label):
    key = ["Credible-set file", "Ensembl gene ID"]
    if rows["Credible-set file"].isna().any() or rows.duplicated(key).any():
        raise ValueError(f"{label} results have unmatched credible sets or duplicate credible-set/gene rows.")
    rows[score] = pd.to_numeric(rows[score], errors="raise")
    rows[f"{label} rank"] = rows.groupby("Credible-set file")[score].rank(
        ascending=False, method="min",
    )
    return rows.set_index(key)


def _comparison(context, modules):
    _, index, paths = _finemap_source_paths(
        Path(context["finemap"]["flames_input"]).resolve(), modules.caldera,
    )
    locus_column = modules.caldera.pipeline_input.index_locus_column
    credible_sets = dict(zip(paths, index[locus_column].astype(str).str.strip()))
    if len(credible_sets) != len(paths):
        raise ValueError("The fine-mapping index contains duplicate credible-set files.")
    methods = modules.effector_genes.methods
    tables = []
    if "caldera" in methods:
        tables.append(_rank(
            caldera.report_rows(context, modules.caldera, credible_sets),
            "CALDERA probability", "CALDERA",
        ))
    if "flames" in methods:
        tables.append(_rank(
            flames.report_rows(context, modules.flames, credible_sets),
            "FLAMES scaled score", "FLAMES",
        ))
    joined = pd.concat(tables, axis=1, join="outer").reset_index()
    joined.insert(0, "Genomic locus", joined["Credible-set file"].map(
        {str(path): locus for path, locus in credible_sets.items()}
    ))
    joined["Credible-set file"] = joined["Credible-set file"].map(
        lambda path: str(Path(path).relative_to(Path(context["finemap"]["flames_input"]).resolve()))
    )
    return joined.sort_values(["Genomic locus", "Credible-set file", "Ensembl gene ID"])


def _links(files):
    return "<ul>" + "".join(
        f"<li>{render_html_path(path, filename_only=True)}</li>" for path in dict.fromkeys(files) if path
    ) + "</ul>"


def write_effector_genes_report(output, dataset, modules, context, *, validation_audit):
    settings = modules.effector_genes
    sections = []
    upstream = collect_html_reports({key: context.get(key) for key in ("formatter", "finemap")})
    magma = context.get("magma", {})
    gene_property = context.get("gene_property", {})
    sections.append(("Upstream analyses and QC", _links([
        validation_audit, *(item["path"] for item in upstream),
        magma.get("magma_pipeline_summary_html"), context.get("pops_integrated_report"),
        gene_property.get("raw_results"),
    ])))
    for method, label in (("caldera", "CALDERA"), ("flames", "FLAMES")):
        if method in settings.methods:
            result = context[method]
            sections.append((label, _links(result["published_files"])))

    outputs = {}
    comparison = _comparison(context, modules)
    if len(settings.methods) == 2:
        caldera = comparison["CALDERA rank"].notna()
        flames = comparison["FLAMES rank"].notna()
        top = comparison[["CALDERA rank", "FLAMES rank"]].eq(1).all(axis=1)
        summary = pd.DataFrame([
            ("Gene rows scored by both methods", int((caldera & flames).sum())),
            ("Gene rows scored by CALDERA only", int((caldera & ~flames).sum())),
            ("Gene rows scored by FLAMES only", int((~caldera & flames).sum())),
            ("Credible sets with a shared top-ranked gene", comparison.loc[top, "Credible-set file"].nunique()),
        ], columns=["Measure", "Count"])
        tsv = configured_output_path(
            output, settings.comparison_table, dataset_id=dataset, reject_symlinks=True,
        )
        write_delimited_report(
            comparison.astype(object).where(comparison.notna(), None).to_dict("records"),
            tsv, fieldnames=list(comparison.columns), delimiter="\t", null_value="",
        )
        outputs["comparison_table"] = str(tsv)
        sections.insert(0, ("Results overview", summary.to_html(index=False)))
        sections.append((
            "Credible-set and gene comparison",
            "<p>Ranks are calculated within each method and credible set. Ties share their best rank. "
            "CALDERA reports a locus-relative probability. FLAMES reports a scaled ranking score.</p>"
            + _links([tsv]) + comparison.to_html(index=False, na_rep="—", float_format="%.8g"),
        ))
    else:
        summary = pd.DataFrame([
            ("Scored gene rows", len(comparison)),
            ("Credible sets with scores", comparison["Credible-set file"].nunique()),
        ], columns=["Measure", "Count"])
        sections.insert(0, ("Results overview", summary.to_html(index=False)))
        sections.append(("Scored genes", comparison.to_html(index=False, na_rep="—", float_format="%.8g")))

    title = escape(f"Effector Genes for {dataset}")
    navigation = []
    body = []
    for index, (label, text) in enumerate(sections, 1):
        navigation.append(f'<li><a href="#section-{index}">{escape(label)}</a></li>')
        body.append(f'<section class="dataset" id="section-{index}"><h2>{escape(label)}</h2>{text}</section>')
    html = (
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        f"<title>{title}</title><style>{WORKFLOW_REPORT_STYLES}</style></head>"
        f'<body><header class="page-header"><h1>{title}</h1></header><main class="container">'
        f'<nav class="run-nav" aria-label="Report sections"><ul>{"".join(navigation)}</ul></nav>'
        f'{"".join(body)}</main></body></html>'
    )
    report = configured_output_path(output, settings.html_report, dataset_id=dataset, reject_symlinks=True)
    outputs["html_report"] = str(write_html_report(html, report))
    return outputs
