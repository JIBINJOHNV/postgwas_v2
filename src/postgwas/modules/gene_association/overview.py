"""Summarize validated gene findings and comparable overlaps in the HTML report."""

import csv
import re
from collections import defaultdict
from dataclasses import dataclass, field
from html import escape
from pathlib import Path

from postgwas.core.io.reports import render_html_path
from postgwas.modules.gene_association.overlap_plots import render_plots


CRITERIA = ("Nominal", "BH FDR", "Bonferroni")


@dataclass(frozen=True)
class Findings:
    label: str
    tested: int | None
    counts: tuple
    alphas: tuple
    genes: frozenset
    hits: tuple
    identifier_system: str | None
    reference: tuple
    prepared: int | None
    matched: int | None
    results: Path
    annotation: str | None
    scope: dict
    qc_contract: str
    gene_statistics: dict = field(default_factory=dict)


def _gene_statistics(row, identifier, columns, name_column):
    names = tuple(dict.fromkeys(
        value for key, value in row.items()
        if value and value.strip().casefold() not in {"na", ".", "nan", "n/a"}
        and (key == name_column or key.casefold().replace("_", "") in {"genename", "genesymbol", "symbol"})
    ))
    other = {
        key: value for key, value in row.items()
        if key not in {identifier, name_column, *columns} and value
        and key.casefold().replace("_", "") not in {"genename", "genesymbol", "symbol"}
    }
    return {
        **dict(zip(("p", "fdr", "bonferroni"), (row.get(column) for column in columns))),
        "names": names, "statistics": other,
    }


def _memberships(path, identifier, predicates, *, statistics=None, columns=(), name_column=None):
    """Read only the published gene table, once, without adjusting P values."""
    if not any(predicates):
        return frozenset(), (None,) * len(predicates)
    with Path(path).open(newline="", encoding="utf-8") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        genes = set()
        hits = [set() if predicate is not None else None for predicate in predicates]
        for row in rows:
            gene = row[identifier]
            if not gene or gene in genes:
                # Ambiguous identifiers still retain their original result counts.
                return frozenset(), (None,) * len(predicates)
            genes.add(gene)
            if statistics is not None:
                statistics[gene] = _gene_statistics(row, identifier, columns, name_column)
            for predicate, significant in zip(predicates, hits):
                if predicate is not None and predicate(row):
                    significant.add(gene)
    return frozenset(genes), tuple(hits)


def _p_at_most(column, alpha):
    return lambda row: float(row[column]) <= alpha if row[column] else False


def _flag(column):
    return lambda row: row[column].lower() == "true"


def _reference(prefix, build, population):
    prefix = Path(prefix).resolve() if prefix else None
    return prefix, getattr(build, "value", build), getattr(population, "value", population)


def _magma_findings(result, config, prepared):
    schema = config.result_schema
    qc = result.get("variant_preparation", {}).get("qc", {})
    reference = _reference(config.input.ld_reference_prefix, config.genome_build, config.population)
    for mapping in result.get("mapping_analyses", {}).values():
        path = mapping["magma_gene_results"]
        stats = mapping.get("gene_significance") or {}
        alpha = stats.get("significance_threshold")
        adjusted = stats.get("adjusted_significant", {})
        counts = (stats.get("nominal_significant"), adjusted.get("fdr_bh"), adjusted.get("bonferroni"))
        columns = (schema.gene_p_value_column, *(
            schema.global_correction_column_pattern.format(method=method)
            for method in ("fdr_bh", "bonferroni")
        ))
        calibrated = mapping.get("result_statistic_type") == "calibrated_gene_p_value"
        predicates = tuple(
            _p_at_most(column, alpha) if calibrated and count is not None else None
            for column, count in zip(columns, counts)
        )
        statistics = {}
        genes, hits = _memberships(
            path, schema.gene_id_column, predicates, statistics=statistics, columns=columns,
        )
        namespace = (
            "ensembl" if mapping.get("gene_id_type") == "ensembl" and _ensembl(genes)
            else mapping.get("gene_id_type")
        )
        yield Findings(
            mapping["display_name"], stats.get("tested") if calibrated else None,
            counts if calibrated else (None,) * len(CRITERIA),
            tuple(alpha if predicate is not None else None for predicate in predicates),
            genes, hits, namespace, reference, prepared, qc.get("retained_rows"), Path(path),
            mapping.get("gene_location_reference") or mapping.get("source_gene_annotation"),
            mapping.get("analysis_scope", {}), "MAGMA retained", statistics,
        )


def _ensembl(genes):
    return bool(genes) and all(re.fullmatch(r"ENSG[0-9]+(?:\.[0-9]+)?", gene) for gene in genes)


def _gcta_findings(result, config, prepared):
    reference = _reference(config.reference.prefix, config.genome_build, config.reference.population)
    for method, label in (("fastbat_gene", "GCTA fastBAT"), ("mbat_combo", "GCTA mBAT-combo")):
        metrics = result.metrics if result.metrics.get("method") == method else result.metrics.get(method, {})
        summary = metrics.get("scientific_summary")
        if not summary:
            continue
        key = "normalized_results" if "normalized_results" in result.artifacts else f"{method}.normalized_results"
        path = result.artifacts[key].path
        columns = summary["correction_columns"]
        identifiers = config.results.schemas[method].identifier_columns
        predicates = tuple(_flag(columns[key]) for key in (
            "nominal_significant", "fdr_bh_significant", "bonferroni_significant",
        ))
        statistics = {}
        genes, hits = _memberships(
            path, identifiers[0], predicates, statistics=statistics,
            columns=(summary["p_value_column"], columns["fdr_bh_adjusted_p"], columns["bonferroni_adjusted_p"]),
        ) if len(identifiers) == 1 else (frozenset(), (None,) * len(CRITERIA))
        yield Findings(
            label, summary["tested_units"],
            tuple(summary[key] for key in ("nominal_significant", "fdr_bh_significant", "bonferroni_significant")),
            tuple(summary[key] for key in ("nominal_alpha", "fdr_alpha", "familywise_alpha")),
            genes, hits, "ensembl" if _ensembl(genes) else f"GCTA annotation: {config.gene_annotation.file}",
            reference, prepared, summary.get("resolved_variants"), path,
            config.gene_annotation.file, summary.get("analysis_scope", {}), "GCTA matched", statistics,
        )


def _number(value):
    return "Unavailable" if value is None else f"{value:,}"


def _table(headers, rows):
    head = "".join(f'<th scope="col">{escape(header)}</th>' for header in headers)
    body = "".join("<tr>" + "".join(f"<td>{cell}</td>" for cell in row) + "</tr>" for row in rows)
    return f'<div class="table-wrap"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def _overlaps(findings):
    groups = defaultdict(list)
    for row in findings:
        if row.identifier_system and row.genes and row.reference[1]:
            groups[(row.identifier_system, row.reference[1])].append(row)
    sections = []
    for index, criterion in enumerate(CRITERIA):
        opened = " open" if index == 0 else ""
        sections.append(f'<details class="ga-overlap"{opened}><summary>{criterion}</summary>')
        comparable = [
            [row for row in group if row.hits[index] is not None]
            for group in groups.values()
        ]
        comparable = [group for group in comparable if len(group) >= 2]
        if not comparable:
            sections.append("<p>At least two tests with compatible gene IDs and results are needed.</p>")
        for group_number, group in enumerate(comparable):
            shared = frozenset.intersection(*(row.genes for row in group))
            labels = tuple(row.label for row in group)
            sections.append(f"<p>{escape(', '.join(labels))} · {_number(len(shared))} genes tested by every listed analysis.</p>")
            if not shared:
                continue
            patterns = defaultdict(list)
            hit_sets = [row.hits[index] & shared for row in group]
            for gene in set.union(*hit_sets):
                mask = sum(1 << i for i, hits in enumerate(hit_sets) if gene in hits)
                patterns[mask].append(gene)
            if not patterns:
                sections.append("<p>Zero significant genes among the shared tested genes.</p>")
            analyses = tuple((row.label, row.gene_statistics) for row in group)
            sections.append(render_plots(
                labels, dict(sorted(patterns.items())), f"ga-{index}-{group_number}", analyses,
            ))
            outside = "; ".join(f"{row.label}: {len(row.hits[index] - shared):,}" for row in group)
            sections.append(f"<p>Significant genes outside the shared tested set · {escape(outside)}</p>")
        sections.append("</details>")
    return "".join(sections)


def _total_tested(findings):
    tested = [row for row in findings if row.tested is not None]
    if len(tested) == 1:
        return _number(tested[0].tested)
    if not tested or any(not row.genes or not row.identifier_system or not row.reference[1] for row in tested):
        return "Unavailable"
    if len({(row.identifier_system, row.reference[1]) for row in tested}) != 1:
        return "Unavailable"
    return _number(len(frozenset.union(*(row.genes for row in tested))))


def _file_link(path):
    return render_html_path(path, filename_only=True)


def _record_file(files, path, role):
    if path:
        files[Path(path).expanduser().resolve()].add(role)


def _render_files(files):
    return _table(("File", "Used for"), (
        (_file_link(path), escape(", ".join(sorted(roles)))) for path, roles in files.items()
    ))


def _files_used(context, indexed, provenance, formatter):
    files = defaultdict(set)
    source = indexed.vcf if indexed is not None else provenance.get("entry_vcf")
    _record_file(files, source, "Input GWAS-VCF")
    _record_file(files, provenance.get("analysis_vcf"), "VCF used for gene analyses")
    indexes = (item[0] for item in indexed.index_identities) if indexed is not None else provenance.get("indexes", ())
    for path in indexes:
        _record_file(files, path, "GWAS-VCF index")
    for target, fields in (
        ("magma", (("snp_loc_file", "MAGMA SNP locations"), ("pval_file", "MAGMA P values"))),
        ("gcta_gene", (("summary_statistics_input_file", "GCTA summary statistics"),)),
    ):
        for field, role in fields:
            _record_file(files, formatter.get(target, {}).get(field), role)
    if context.get("gene_property"):
        _record_file(files, context.get("magma", {}).get("magma_genes_raw"), "MAGMA gene results for Gene Property Analysis")
        evidence = context.validation("gene_property")
        if evidence is not None:
            _record_file(files, evidence.resources["configuration"].modules.gene_property.input.covariates_file,
                         "Gene-property covariates")
    return _render_files(files)


def _reference_files(tools, findings, reference_labels):
    files = defaultdict(set)
    for row in findings:
        _record_file(files, row.annotation, f"{row.label} gene annotation")
    for name, resources in tools.items():
        if name == "magma":
            config = resources.configuration.modules.magma
            extensions = config.input.required_reference_extensions
            prefix = config.input.ld_reference_prefix
            role = "MAGMA"
        else:
            config = resources.configuration.modules.gcta_gene
            extensions = config.reference.required_extensions
            prefix = config.reference.prefix
            role = "GCTA"
        ld_paths = {Path(f"{prefix}{suffix}").resolve() for suffix in extensions} if prefix else set()
        for path in sorted(ld_paths):
            _record_file(files, path, f"{role} LD panel")
        executables = resources.configuration.resources.executables
        executable = Path(str(executables.magma if name == "magma" else executables.gcta)).name
        for identity in getattr(resources, "file_identities", ()):
            path = Path(identity.path).resolve()
            if path not in ld_paths and path.name != executable and path not in files:
                _record_file(files, path, f"{role} additional reference")
    panels = _table(("LD reference", "PLINK prefix", "Build", "Population"), (
        (label, escape(prefix.name if prefix else "Unavailable"), escape(build or "Unavailable"),
         escape(population or "Unavailable"))
        for (prefix, build, population), label in reference_labels.items()
    ))
    return panels + _render_files(files)


def _variant_identifier_qc(formatter, observations):
    groups = defaultdict(list)
    for target, label in (("magma", "MAGMA"), ("gcta_gene", "GCTA")):
        result = formatter.get(target)
        if not result:
            continue
        observed = observations.get(target, {})
        groups[(
            result.get("variant_id_type"), observed.get("bim_file"), observed.get("variants"),
            observed.get("rsids"), observed.get("unique_ids"),
            result.get("identifier_missing_rows_excluded"),
            result.get("identifier_duplicate_rows_excluded"), result.get("identifier_duplicate_policy"),
        )].append(label)
    if not groups:
        return ""
    table = _table(("Methods", "Export ID", "Reference BIM", "BIM records", "BIM rsIDs",
                    "BIM coordinate IDs", "Rows missing IDs", "Duplicate rows excluded", "Duplicate policy"), (
        (escape(", ".join(labels)), escape(kind or "Unavailable"), _file_link(bim),
         *map(_number, (total, rsids, unique, missing, duplicates)), escape(policy or "Unavailable"))
        for (kind, bim, total, rsids, unique, missing, duplicates, policy), labels in groups.items()
    ))
    return (
        "<h3>Variant identifier selection</h3>"
        "<p>The formatter uses the identifier convention detected in each required PLINK BIM so "
        "the downstream tools can match variants to the LD panel. Coordinate-and-allele IDs require "
        "a reference panel with compatible identifiers.</p>" + table
    )


def render_overview(context, provenance=None):
    """Use preflight evidence for input/reference QC and native result families for significance."""
    provenance = provenance or {}
    entry = context.validation("input_vcf") or {}
    indexed = entry.get("indexed")
    formatter = context.get("formatter") or {}
    counts = {data["rows_in"] for data in formatter.values() if isinstance(data, dict) and "rows_in" in data}
    variants = indexed.variant_count if indexed is not None else next(iter(counts)) if len(counts) == 1 else None
    findings = []
    tools = {}
    for tool, collect, target in (
        ("magma", _magma_findings, "magma"),
        ("gcta_gene", _gcta_findings, "gcta_gene"),
    ):
        evidence = context.validation(tool)
        if context.get(tool) and evidence is not None:
            tools[tool] = evidence.resources
            config = getattr(evidence.resources.configuration.modules, tool)
            findings.extend(collect(context[tool], config, formatter.get(target, {}).get("rows_out")))
    reference_labels = {
        reference: f"LD{index}"
        for index, reference in enumerate(dict.fromkeys(row.reference for row in findings), 1)
    }
    summary = _table(("Analysis", "LD reference", "Genes tested", *CRITERIA, "Results"), (
        (
            escape(row.label), reference_labels[row.reference], _number(row.tested),
            *map(_number, row.counts),
            _file_link(row.results),
        )
        for row in findings
    )) if findings else "<p>Validated gene association results are unavailable.</p>"
    cutoff_groups = defaultdict(list)
    for row in findings:
        if any(alpha is not None for alpha in row.alphas):
            cutoff_groups[row.alphas].append(row.label)
    cutoffs = "".join(
        "<p><strong>Significance cutoffs</strong>"
        + (f" · {escape(', '.join(labels))}" if len(cutoff_groups) > 1 else "")
        + " · " + " · ".join(f"{label} ≤ {alpha:g}" for label, alpha in zip(CRITERIA, alphas) if alpha is not None)
        + "</p>"
        for alphas, labels in cutoff_groups.items()
    )
    input_meta = next((item["input_vcf_metadata"] for item in formatter.values()
                       if isinstance(item, dict) and item.get("input_vcf_metadata")), {})
    sample = (indexed.sample if indexed is not None else input_meta.get("postgwas_dataset_id"))
    build = indexed.genome_build if indexed is not None else input_meta.get("genome_build")
    source = indexed.vcf if indexed is not None else provenance.get("entry_vcf")
    input_details = (
        f"<p><strong>Input GWAS</strong> {_file_link(source)}"
        f" · {escape(str(sample or 'Sample unavailable'))} · {escape(str(build or 'Build unavailable'))}</p>"
        if source or sample or build else ""
    )
    qc_groups = defaultdict(list)
    for row in findings:
        qc_groups[(
            row.qc_contract, row.reference, row.prepared, row.matched, row.annotation,
            row.scope.get("mhc_policy"), tuple(row.scope.get("exclude_chromosomes") or ()),
        )].append(row.label)
    qc = _table(("Analyses", "LD reference", "Variants formatted", "Reference QC",
                 "Gene annotation", "Analysis scope"), (
        (
            escape(", ".join(labels)), reference_labels[reference], _number(prepared),
            f"{contract}: {_number(matched)}", _file_link(annotation),
            escape(f"MHC: {mhc or 'Unavailable'} · Chromosomes excluded: {', '.join(chromosomes) or 'None'}"),
        )
        for (contract, reference, prepared, matched, annotation, mhc, chromosomes), labels in qc_groups.items()
    ))
    return (
        '<section class="overview" id="results-overview"><h2>Results at a glance</h2>'
        f'<div class="ga-kpi"><strong>{_number(variants)}</strong><span>Input GWAS variants</span></div> '
        f'<div class="ga-kpi"><strong>{_total_tested(findings)}</strong><span>Distinct genes tested</span></div>'
        f"{input_details}{cutoffs}"
        f"{summary}<p>Counts use each analysis’s original tested family and configured thresholds. "
        "Distinct gene totals require compatible identifiers and genome builds across tests. Nominal significance is unadjusted. Ranking-only mappings have no calibrated gene significance counts.</p>"
        "</section>"
        '<section class="dataset" id="significant-overlap"><h2>Overlap of significant genes</h2>'
        "<p>Select a Venn count or UpSet bar to view its genes. Intersections use exact gene IDs within the shared tested set. "
        "Counts use the original significance calls, including when reference panels or cutoffs differ.</p>"
        f"{_overlaps(findings) if len(findings) > 1 else '<p>Overlap requires multiple analyses.</p>'}</section>"
        '<section class="dataset" id="files-used"><h2>Files used</h2>'
        f"{_files_used(context, indexed, provenance, formatter)}</section>"
        '<section class="dataset" id="references-used"><h2>Reference files and usage</h2>'
        f"{_reference_files(tools, findings, reference_labels)}</section>"
        '<section class="dataset" id="reference-qc"><h2>Quality control</h2>'
        "<p>Input VCF checks and formatting are shared where possible. MAGMA retained counts "
        "and GCTA matched counts reflect their own variant rules.</p>"
        f"{qc}{_variant_identifier_qc(formatter, provenance.get('variant_id_observations') or {})}</section>"
    )
