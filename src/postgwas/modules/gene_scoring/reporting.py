"""Compare validated scoring outputs by exact Ensembl gene identifier."""

from html import escape

import numpy as np
import pandas as pd

from postgwas.core.io.reports import (
    WORKFLOW_REPORT_STYLES,
    collect_html_reports,
    read_static_report_content,
    render_html_path,
    write_html_report,
)
from postgwas.core.paths import configured_output_path


def _read_scores(path, *, delimiter, identifier, score, label, status=None):
    table = pd.read_csv(
        path, sep=delimiter, usecols=lambda column: column in (identifier, score, status),
        dtype={identifier: str},
    )
    if {identifier, score}.difference(table.columns):
        raise ValueError(f"Expected gene identifier and score columns in {path}")
    if table[identifier].isna().any() or table[identifier].duplicated().any():
        raise ValueError(f"Expected unique, non-missing gene identifiers in {path}")
    values = pd.to_numeric(table[score], errors="raise")
    if not np.isfinite(values.dropna()).all():
        raise ValueError(f"Non-finite gene scores in {path}")
    results = pd.DataFrame({
        "Gene ID": table[identifier],
        f"{label} score": values,
        f"{label} rank": values.rank(ascending=False, method="average"),
    })
    if status in table.columns:
        results[f"{label} analysis status"] = table[status]
    return results.set_index("Gene ID")


def _file_list(files):
    entries = [
        f"<li>{escape(role)} {render_html_path(path, filename_only=True)}</li>"
        for role, path in files if path
    ]
    return "<ul>" + "".join(entries) + "</ul>" if entries else "<p>No files recorded.</p>"


def _upstream_sections(context):
    sections = []
    formatter = collect_html_reports({"formatter": context.get("formatter")})
    for report in formatter:
        path = report["path"]
        sections.append((
            "Input preparation and QC",
            read_static_report_content(path) + _file_list([("Formatter report", path)]),
        ))
    magma = context.get("magma") or {}
    if magma:
        path = magma.get("magma_pipeline_summary_html")
        sections.append((
            "MAGMA gene association",
            (read_static_report_content(path) if path else "") + _file_list([
                ("MAGMA HTML summary", path),
                ("MAGMA table", magma.get("magma_pipeline_summary_csv")),
                ("MAGMA gene results", magma.get("magma_genes_out")),
                ("MAGMA raw gene results", magma.get("magma_genes_raw")),
            ]),
        ))
    return sections


def _reference_files(context, methods):
    if not hasattr(context, "validation"):
        return []
    files = []
    magma = context.validation("magma")
    if magma is not None:
        files.extend(("MAGMA preflight file", identity.path) for identity in magma.resources.file_identities)
    if "pops" in methods and (pops := context.validation("pops")) is not None:
        _, features, annotation, controls = pops.resources
        files.extend([
            ("PoPS annotation", annotation["path"]),
            ("PoPS feature rows", features["rows_path"]),
            ("PoPS feature selection list", (controls.get("feature_subset") or {}).get("path")),
            ("PoPS control feature list", (controls.get("controls") or {}).get("path")),
        ])
        for chunk in features["chunks"]:
            files.extend((
                ("PoPS feature columns", chunk["columns_path"]),
                ("PoPS feature matrix", chunk["matrix_path"]),
            ))
    if "kpops" in methods and (kpops := context.validation("kpops")) is not None:
        _, resources = kpops.resources
        files.extend((
            ("K-POPS annotation", resources["annotation"]),
            ("K-POPS kernel gene order", resources["kernel_genes"]),
            ("K-POPS kernel", resources["kernel"]),
        ))
    return files


def write_gene_scoring_report(
    directory, dataset, configuration, context, *, analysis_vcf=None, validation_audit=None,
):
    """Publish an overview, source links and an outer-joined score table."""
    methods = configuration.gene_scoring.methods
    pops = configuration.pops.integrated_results
    kpops = configuration.kpops.input_schema
    kpops_result = context.get("kpops") or {}
    inputs = {
        "pops": (
            "PoPS", context.get("pops_integrated_results"), pops.delimiter,
            pops.columns.gene_id, pops.columns.pops_score,
            (context.get("pops_output"), context.get("pops_integrated_report")),
        ),
        "kpops": (
            "K-POPS", kpops_result.get("kpops_file"),
            kpops.published_table_delimiter, kpops.published_gene_id_column,
            kpops.predictions_score_column, kpops_result.get("published_files", ()),
        ),
    }

    tables = []
    overview = []
    sections = _upstream_sections(context)
    sources = [("Analysis GWAS-VCF", analysis_vcf)]
    for method in methods:
        label, path, delimiter, identifier, score, artifacts = inputs[method]
        if not path:
            raise ValueError(f"Validated {label} output is missing")
        status = pops.columns.gene_analysis_status if method == "pops" else None
        table = _read_scores(
            path, delimiter=delimiter, identifier=identifier, score=score, label=label, status=status,
        )
        tables.append(table)
        overview.append((label, len(table), table[f"{label} score"].count()))
        files = [(label, artifact) for artifact in dict.fromkeys((path, *artifacts))]
        sources.extend(files)
        details = _file_list(files)
        if status and f"{label} analysis status" in table:
            details = table[f"{label} analysis status"].value_counts().rename_axis(
                "Recorded analysis status",
            ).reset_index(name="Genes").to_html(index=False) + details
        if method == "kpops":
            summary = kpops_result.get("summary", {})
            fields = [
                (name, summary[key])
                for name, key in (
                    ("Training design", "training_design"),
                    ("MAGMA targets before compatibility checks", "original_target_genes"),
                    ("MAGMA targets excluded by compatibility checks", "excluded_target_genes"),
                )
                if key in summary
            ]
            if fields:
                details = pd.DataFrame(fields, columns=["Finding", "Value"]).to_html(index=False) + details
            warnings = summary.get("warnings", ())
            if warnings:
                details += "<ul>" + "".join(f"<li>{escape(warning)}</li>" for warning in warnings) + "</ul>"
        sections.append((label, details))

    comparison = pd.concat(tables, axis=1, join="outer").sort_index()
    overlap = ""
    if len(tables) == 2:
        scores = comparison[["PoPS score", "K-POPS score"]]
        paired = scores.dropna()
        rho = paired.rank().corr().iloc[0, 1]
        comparison.insert(
            len(comparison.columns), "Rank difference (PoPS − K-POPS)",
            comparison["PoPS rank"] - comparison["K-POPS rank"],
        )
        overlap_table = pd.DataFrame(
            [
                ("Scored by both", len(paired)),
                ("Scored only by PoPS", scores["PoPS score"].count() - len(paired)),
                ("Scored only by K-POPS", scores["K-POPS score"].count() - len(paired)),
                ("Spearman rank correlation among shared scored genes",
                 f"{rho:.4f}" if np.isfinite(rho) else "Unavailable"),
            ],
            columns=["Comparison", "Result"],
        )
        overlap = overlap_table.to_html(index=False)

    title = f"Gene scoring for {dataset}"
    overview_html = pd.DataFrame(
        overview, columns=["Method", "Genes in output", "Genes with a finite score"],
    ).to_html(index=False)
    results_html = comparison.reset_index().to_html(index=False, na_rep="—", float_format="%.8g")
    sections.insert(0, (
        "Results overview",
        overview_html + "<p>Scores are method-specific. Ranks use descending finite scores "
        "in each full method output, with average ranks for ties.</p>",
    ))
    if overlap:
        sections.append(("Score agreement and coverage", overlap))
    sections.extend((
        ("Gene scores",
         "<p>Genes are matched by exact identifier. A dash indicates an unavailable value. "
         "The method sections give recorded exclusions and analysis status where available.</p>"
         + results_html),
        ("Files used", _file_list(dict.fromkeys(sources))),
        ("References", _file_list(_reference_files(context, methods))),
        ("Quality control", _file_list([("Pipeline input validation audit", validation_audit)])),
    ))
    navigation = []
    body = []
    for index, (label, content) in enumerate(sections, 1):
        navigation.append(f'<li><a href="#section-{index}">{escape(label)}</a></li>')
        body.append(f'<section class="dataset" id="section-{index}"><h2>{escape(label)}</h2>{content}</section>')
    document = (
        '<!doctype html><html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        f"<title>{escape(title)}</title><style>{WORKFLOW_REPORT_STYLES}</style></head>"
        f'<body><header class="page-header"><h1>{escape(title)}</h1></header>'
        '<main class="container"><nav class="run-nav" aria-label="Report sections">'
        f"<ul>{''.join(navigation)}</ul></nav>{''.join(body)}</main></body></html>"
    )
    destination = configured_output_path(
        directory, configuration.gene_scoring.html_report, error_type=ValueError, dataset_id=dataset,
    )
    return write_html_report(document, destination)
