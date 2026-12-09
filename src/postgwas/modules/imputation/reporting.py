"""Summarise a completed PRED-LD run in the harmonisation report style."""

from collections import Counter
import csv
import gzip
from html import escape
import json
from math import ulp
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import polars as pl

from postgwas.core.io.artifacts import publish_artifact_set
from postgwas.core.io.reports import write_delimited_report, write_html_report
from postgwas.core.paths import configured_output_path
from postgwas.core.values import chromosome_sort_key
from postgwas.modules.harmonisation.html_report import (
    _data_table, _document, _metric_cards, _path_value, _run_matrix,
)


_LD_COUNTS = re.compile(
    r"^TOP-LD chr(\w+) exact allele links: kept (\d+) of (\d+); rejected (\d+)\.$", re.M,
)
_STUDY_ID = "ID"  # GWAS-VCF adapter FORMAT tag for the original study identifier.
_REMOVAL_LABELS = {
    "palindromic_orientation_unverified": "Palindromic orientation unverified",
    "palindromic_maf_above_cutoff": "Palindromic MAF above cutoff",
    "reference_discordant": "Reference AF disagrees",
    "estimate_unavailable": "Estimated AF unavailable",
    "association_ld_unverified": "Signed LD unverified",
    "reference_unmatched": "No matching reference allele pair",
    "reference_ambiguous": "Reference allele orientation ambiguous",
    "native_multiallelic_eaf_swap_unsupported": "Multiallelic AF swap unsupported",
}
_REFERENCE_AF_NOTE = (
    "The estimate and reference frequency refer to the same ALT allele on the same build. "
    "The reference match also requires the same chromosome, position, REF and ALT. "
    "Agreement means the absolute difference between the two ALT frequencies is at or below "
    "the configured cutoff. Variants without either frequency are counted separately."
)


def _reference_af_sources(settings):
    method = str(settings.get("AF method", "")).removeprefix("signed_ld_")
    estimate = (
        "PostGWAS uses observed effect-allele frequencies from verified LD-linked GWAS input variants. "
        "After aligning allele order, positive LD contributes AF and negative LD contributes 1 − AF."
    )
    if method:
        estimate += f" The {method} of these aligned values estimates the target ALT frequency."
    panel, population = settings.get("AF reference"), settings.get("Population")
    tag = settings.get("AF INFO tag", population)
    reference = "PostGWAS reads the precomputed ALT frequency from the comparison VCF."
    if panel and tag:
        reference = f"{panel} comparison VCF, INFO/{tag}. {reference}"
    return [
        ("Estimated ALT frequency source", estimate),
        ("Reference ALT frequency source", reference),
        ("Maximum absolute AF difference", settings.get("Maximum AF difference")),
    ]


def _reference_af_difference_bands(imputed, cutoff, breakpoints):
    """Count mutually exclusive bands among the variants classified as agreeing."""
    agreeing = imputed.filter(pl.col("af_qc") == "concordant")
    edges = [edge for edge in breakpoints if edge < cutoff]
    difference = pl.col("af_reference_difference")
    # Treat nominal ties as equal, using the same roundoff allowance as AF QC.
    cumulative = agreeing.select(
        (difference < edge - ulp(1.0)).sum().alias(str(index))
        for index, edge in enumerate(edges)
    ).row(0) if edges else ()

    def percentage_points(value):
        return f"{100 * value:g}"

    rows = []
    previous_edge = None
    previous_count = 0
    for edge, count in zip(edges, cumulative, strict=True):
        upper = percentage_points(edge)
        label = f"Below {upper}" if previous_edge is None else f"{percentage_points(previous_edge)} to below {upper}"
        rows.append((label, count - previous_count, count))
        previous_edge, previous_count = edge, count
    upper = percentage_points(cutoff)
    label = f"At or below {upper}" if previous_edge is None else f"{percentage_points(previous_edge)} to {upper} inclusive"
    rows.append((label, agreeing.height - previous_count, agreeing.height))
    return rows


def _build_counts(path, imputed_ids):
    """Count imputed rows and unique study IDs in a final, single-sample VCF."""
    counts, seen = Counter(), set()
    total = missing = 0
    layout = index = None
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            total += 1
            columns = line.rstrip("\n").split("\t")
            if len(columns) != 10:
                raise ValueError(f"Expected a single-sample final GWAS-VCF: {path}")
            if columns[8] != layout:
                layout = columns[8]
                tags = layout.split(":")
                index = tags.index(_STUDY_ID) if _STUDY_ID in tags else None
            parts = columns[9].split(":") if index is not None else ()
            study_id = parts[index] if index is not None and len(parts) > index else "."
            if study_id in ("", "."):
                missing += 1
            elif study_id in imputed_ids:
                seen.add(study_id)
                counts[imputed_ids[study_id]] += 1
    return total, missing, counts, seen


def _reject_counts(path, eligible_ids):
    imputed, observed, identifiers = Counter(), Counter(), set()
    if path:
        with gzip.open(path, "rt") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                if row["imputed"] == "yes":
                    if row["snp"] not in eligible_ids:
                        raise ValueError("Re-harmonisation rejected an imputed ID absent from its handoff.")
                    imputed[row["reject_reason"]] += 1
                    identifiers.add(row["snp"])
                elif row["imputed"] == "no":
                    observed[row["reject_reason"]] += 1
    return imputed, observed, identifiers


def _chromosome_total(correlations, column):
    if column not in correlations.columns or correlations[column].null_count():
        return None
    return correlations[column].sum()


def _correlation_range(values):
    if values.len() == values.null_count():
        return None
    return f"{values.min():.4f} to {values.max():.4f}"


def _overlap_sections(correlations, settings):
    if "overlap_minimum_af_pairs" not in correlations.columns:
        return []
    minimum_af = settings["Overlap minimum observed AF"]
    maximum_maf = settings["Overlap maximum palindromic MAF"]
    cases = (
        ("All overlapping variants", "overlap_pairs", "beta_corr", "z_corr"),
        (f"Observed effect-allele frequency ≥ {minimum_af:g}", "overlap_minimum_af_pairs",
         "overlap_minimum_af_beta_corr", "overlap_minimum_af_z_corr"),
        (f"Exclude palindromic variants with MAF > {maximum_maf:g}", "overlap_palindromic_maf_pairs",
         "overlap_palindromic_maf_beta_corr", "overlap_palindromic_maf_z_corr"),
    )

    total = _chromosome_total(correlations, "overlap_pairs")
    missing = _chromosome_total(correlations, "overlap_pairs_missing_af")
    summary = []
    details = []
    chromosomes = sorted(correlations.to_dicts(), key=lambda row: chromosome_sort_key(row["chromosome"]))
    for label, count, beta, z in cases:
        retained = _chromosome_total(correlations, count)
        summary.append((label, retained, total - retained,
                        _correlation_range(correlations[beta]), _correlation_range(correlations[z])))
        details.extend((f'{row["chromosome"]} / {label}', row[count], row[beta], row[z]) for row in chromosomes)

    method = settings["Correlation method"].title()
    return [
        ("Overlapping variant comparisons",
         ("Comparison", "Matched pairs", "Pairs excluded", "Beta correlation range", "Z-score correlation range"),
         summary, f"{method} correlations compare observed and imputed associations before the overlapping "
         "imputed rows are removed. Both filtered comparisons start from all matched pairs. "
         f"Both omit {missing:,} pairs with missing or invalid observed effect-allele frequency. "
         "The cutoffs apply only to the comparisons."),
        ("Overlapping variant comparisons by chromosome",
         ("Chromosome and comparison", "Matched pairs", "Beta correlation", "Z-score correlation"),
         details, "A correlation is unavailable when either statistic has fewer than two finite pairs "
         "or one side has no variation."),
    ]


def _field_distributions(imputed, case_control):
    fields = [
        ("Estimated ALT frequency", pl.col("AF"),
         pl.col("af_positive_links") + pl.col("af_negative_links")),
        ("Estimated INFO", pl.col("SI"), pl.col("info_score_input_variants")),
        ("Estimated total sample count", pl.col("SS"), pl.col("sample_count_input_variants")),
    ]
    if case_control:
        fields.extend([
            ("Estimated case count", pl.col("ncase_col"), pl.col("sample_count_input_variants")),
            ("Estimated control count", pl.col("NC"), pl.col("sample_count_input_variants")),
        ])
    rows = []
    for name, expression, contributors in fields:
        valid = expression.is_finite()
        values = expression.filter(valid)
        available, p25, median, p75, support = imputed.select(
            values.count().alias("available"), values.quantile(.25, "linear").alias("p25"),
            values.median().alias("median"), values.quantile(.75, "linear").alias("p75"),
            contributors.filter(valid).median().alias("contributors"),
        ).row(0)
        rows.append((name, available, imputed.height - available, p25, median, p75, support))
    return rows


def _write_pair(output_directory, basename, dataset_id, sections, cards, files):
    html = configured_output_path(output_directory, f"{basename}.html", reject_symlinks=True)
    table = configured_output_path(output_directory, f"{basename}.csv", reject_symlinks=True)
    if {html, table} & {Path(path).resolve() for path in files.values()}:
        raise ValueError("Imputation report filename collides with an existing evidence file.")
    record = {"dataset_id": dataset_id}
    panels, links = [], []
    for index, (title, columns, rows, note) in enumerate(sections, 1):
        anchor = f"section-{index}"
        links.append(f'<li><a href="#{anchor}">{escape(title)}</a></li>')
        if len(columns) == 2 and columns[1] == "Value":
            matrix = _run_matrix([({"dataset_id": dataset_id}, {})], [
                (name, lambda _record, _manifest, value=value: value) for name, value in rows
            ])
        else:
            matrix = _data_table(columns, rows)
        panels.append(
            f'<section class="overview-panel" id="{anchor}"><header><h4>{escape(title)}</h4>'
            f'</header><p class="section-note">{escape(note)}</p>{matrix}</section>'
        )
        for name, *values in rows:
            for column, value in zip(columns[1:], values, strict=True):
                key = f"Report / {title} / {name}"
                record[key if columns[1:] == ("Value",) else f"{key} / {column}"] = value
    file_rows = []
    for label, path in files.items():
        record[f"Report / Output files / {label}"] = str(path)
        link = _path_value(path, html, check_exists=not Path(path).is_dir())
        file_rows.append(f'<tr><th scope="row">{escape(label)}</th><td>{link}</td></tr>')
    header = ('<header class="page-header"><p class="eyebrow">PostGWAS</p>'
              '<h1>Imputation run report</h1><p class="lede">Variant counts from the input GWAS-VCF '
              'through PRED-LD and re-harmonisation to the final VCFs.</p></header>')
    body = (
        f'<article class="dataset"><header class="dataset-header"><h2>{escape(dataset_id)}</h2></header>'
        f'<p><a class="button" href="{escape(table.name, quote=True)}">Download summary CSV</a></p>'
        f'{_metric_cards(cards)}<nav class="overview-nav" aria-label="Report sections">'
        f'<ol>{"".join(links)}<li><a href="#output-files">Input and output files</a></li></ol></nav>'
        f'{"".join(panels)}<section class="overview-panel" id="output-files"><header>'
        f'<h4>Input and output files</h4></header><div class="table-wrap"><table class="key-value">'
        f'<tbody>{"".join(file_rows)}</tbody></table></div></section></article>'
    )
    document = _document(
        "PostGWAS imputation run report", header, body,
        provenance="Counts come from the indexed input, formatter, PRED-LD outputs, and saved rejection records. "
                   "The final VCFs are checked using their original study variant identifiers.",
        footer="PostGWAS imputation report · see the output links for the underlying evidence.",
    )
    with TemporaryDirectory(prefix=".imputation-report-", dir=output_directory) as staging:
        temporary_html = write_html_report(document, Path(staging) / html.name)
        temporary_csv = write_delimited_report(
            [record], Path(staging) / table.name, fieldnames=list(record), delimiter=",", null_value="",
        )
        publish_artifact_set([(temporary_html, html), (temporary_csv, table)])
    return {"imputation_html_report": str(html), "imputation_csv_report": str(table)}


def write_imputation_run_report(
    *, output_directory, basename, dataset_id, input_build, target_builds, combined,
    correlations, outputs, files, case_control, settings, formatter_result=None, input_vcf_records=None,
):
    """Publish matching HTML and CSV summaries after the final VCFs are available."""
    formatter = formatter_result or {}
    formatter_rows = formatter.get("rows_out")
    raw_rows = _chromosome_total(correlations, "pred_ld_output_rows")
    raw_observed = _chromosome_total(correlations, "pred_ld_observed_rows")
    raw_imputed = _chromosome_total(correlations, "pred_ld_imputed_rows")
    linked_inputs = _chromosome_total(correlations, "verified_ld_input_variants")
    imputed = combined.filter(pl.col("imputed") == "yes")
    observed_rows = combined.height - imputed.height
    eligible = imputed.filter(pl.col("af_harmonisation_handoff") == "eligible")
    handoff_rows = observed_rows + eligible.height
    before_handoff = imputed.height - eligible.height
    consolidated_out = raw_imputed - imputed.height if raw_imputed is not None else None
    eligible_ids = dict(eligible.select("snp", pl.col("chr").cast(pl.String)).iter_rows())
    if len(eligible_ids) != eligible.height or None in eligible_ids:
        raise ValueError("Imputation report requires unique study identifiers in the handoff.")
    if imputed.height != correlations["imputed_markers"].sum():
        raise ValueError("Imputed variant counts disagree with the chromosome summary.")
    manifest_path = Path(outputs["manifest"])
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    dataset = manifest["dataset"]
    reconciliation = dataset.get("reconciliation") or {}
    rows_read_by_harmonisation = reconciliation.get("rows_read")
    reject_path = dataset.get("rejected_variants_file")
    total_rejection_rows = dataset.get("rejected_variants_rows")
    rejection_counts_available = bool(reject_path) or total_rejection_rows == 0
    rejected, observed_rejected, rejected_ids = _reject_counts(reject_path, eligible_ids)
    final = {build: _build_counts(Path(outputs[build]), eligible_ids) for build in target_builds}
    primary_total, missing_ids, _, primary_ids = final[input_build]
    accounted = primary_ids | rejected_ids
    unknown = len(eligible_ids) - len(accounted)
    overlap = len(primary_ids & rejected_ids)
    link_rows = _LD_COUNTS.findall(Path(files["PRED-LD run log"]).read_text(encoding="utf-8"))
    matches = {ch: (int(kept), int(total), int(removed)) for ch, kept, total, removed in link_rows}
    if len(matches) != len(link_rows):
        raise ValueError("The PRED-LD log contains repeated Step 2 chromosome counts.")
    if any(kept + removed != total for kept, total, removed in matches.values()):
        raise ValueError("A Step 2 count does not reconcile with the logged total.")
    passed, checked, excluded = (sum(row[i] for row in matches.values()) for i in range(3))
    reasons = Counter(imputed["af_harmonisation_handoff"])
    af = Counter(imputed["af_qc"])
    comparable = af["concordant"] + af["discordant"]
    difference_bands = []
    if "AF difference report breakpoints" in settings:
        difference_bands.append((
            "Reference AF difference bands",
            ("Absolute difference (percentage points)", "Variants in band", "Cumulative variants"),
            _reference_af_difference_bands(
                imputed, settings["Maximum AF difference"], settings["AF difference report breakpoints"],
            ),
            "Counts include only imputed variants whose estimated effect-allele frequency agrees "
            "with the reference. The cumulative total includes all bands up to that row.",
        ))
    removals = [
        (f"Before re-harmonisation / {_REMOVAL_LABELS.get(reason, reason)}", count)
        for reason, count in sorted(reasons.items()) if reason != "eligible"
    ]
    removals += [(f"During re-harmonisation / {_REMOVAL_LABELS.get(reason, reason)}", count)
                 for reason, count in sorted(rejected.items())]
    removals += [
        (f"During re-harmonisation / Observed / {_REMOVAL_LABELS.get(reason, reason)}", count)
        for reason, count in sorted(observed_rejected.items())
    ]
    by_chromosome = Counter(eligible_ids.values())
    formatted_by_chromosome = formatter.get("rows_out_by_chromosome") or {}
    chromosome_rows = []
    for row in sorted(correlations.to_dicts(), key=lambda value: chromosome_sort_key(value["chromosome"])):
        ch = str(row["chromosome"])
        triplet = matches.get(ch, (None, None, None))
        chromosome_rows.append((
            ch, formatted_by_chromosome.get(ch), row.get("pred_ld_output_rows"),
            row.get("pred_ld_observed_rows"), row.get("pred_ld_imputed_rows"),
            row["imputed_markers"], row["imputed_markers"] - by_chromosome[ch],
            by_chromosome[ch], triplet[1], triplet[2],
            row["beta_corr"], row["z_corr"], *(final[build][2][ch] for build in target_builds),
        ))
    if raw_observed is not None and raw_observed != observed_rows:
        raise ValueError("Raw PRED-LD observed counts disagree with the combined table.")
    if raw_rows is not None and raw_observed is not None and raw_imputed is not None:
        if raw_rows != raw_observed + raw_imputed or consolidated_out < 0:
            raise ValueError("Raw PRED-LD output counts do not reconcile with the combined table.")
    if formatter_rows is not None and raw_observed is not None and formatter_rows != raw_observed:
        raise ValueError("The formatted input count disagrees with the observed rows returned by PRED-LD.")
    if formatted_by_chromosome and sum(formatted_by_chromosome.values()) != formatter_rows:
        raise ValueError("The chromosome PRED-LD input counts disagree with the formatter total.")
    status = "COMPLETED WITH WARNINGS" if (
        unknown or overlap or len(matches) != correlations.height
        or (rows_read_by_harmonisation is not None and rows_read_by_harmonisation != handoff_rows)
        or any(result[1] for result in final.values()) or outputs.get("status") not in (None, "OK")
    ) else "COMPLETED"
    sections = [
        ("Imputation summary", ("Result", "Value"), [
            ("Status", status), ("Input build", input_build), ("Chromosomes completed", correlations.height),
            ("Imputation engine", settings.get("Engine")),
            ("LD reference mode", settings.get("Reference mode")),
            ("Input GWAS-VCF records", input_vcf_records),
            ("Rows supplied to PRED-LD", formatter_rows),
            ("Total raw PRED-LD output rows", raw_rows),
            ("Observed rows in raw PRED-LD output", raw_observed),
            ("Imputed rows in raw PRED-LD output", raw_imputed),
            ("Imputed rows removed during consolidation", consolidated_out),
            ("Observed rows in combined table", observed_rows),
            ("Newly imputed variants", imputed.height),
            ("Total rows in combined table", combined.height),
            ("Imputed rows removed before re-harmonisation", before_handoff),
            ("Imputed rows sent to re-harmonisation", eligible.height),
            ("Observed rows sent to re-harmonisation", observed_rows),
            ("Total rows sent to re-harmonisation", handoff_rows),
            ("Rows read by re-harmonisation", rows_read_by_harmonisation),
            ("Rows ready for re-harmonisation chromosome processing", reconciliation.get("rows_ready_for_chromosomes")),
            ("Rows exported by re-harmonisation chromosome processing", reconciliation.get("rows_exported")),
            ("Imputed rows rejected during re-harmonisation",
             sum(rejected.values()) if rejection_counts_available else None),
            ("Observed rows rejected during re-harmonisation",
             sum(observed_rejected.values()) if rejection_counts_available else None),
            ("Total rejection rows during re-harmonisation", total_rejection_rows),
            ("Input-build VCF records", primary_total),
            ("Input-build records missing a study identifier", missing_ids),
            ("Imputed variants in final input-build VCF", len(primary_ids)),
            ("Handoff IDs without a recorded outcome", unknown),
            ("Handoff IDs both rejected and retained", overlap),
        ], "Raw PRED-LD output can include an imputed estimate for an already observed ID. "
           "Consolidation keeps the observed row in that case. The handoff total includes "
           "observed rows and eligible imputed rows. Rejection counts are unavailable "
           "when no re-harmonisation rejection audit was recorded."),
        ("PRED-LD input preparation", ("Result", "Value"), [
            ("Rows read by the formatter", formatter.get("rows_in")),
            ("Rows excluded by the formatter", formatter.get("rows_excluded")),
            ("Rows excluded for missing or invalid IDs", formatter.get("identifier_missing_rows_excluded")),
            ("Rows excluded when resolving duplicate IDs", formatter.get("identifier_duplicate_rows_excluded")),
            ("Rows on unconfigured chromosomes", formatter.get("rows_excluded_unconfigured_chromosome")),
            ("Rows excluded by PRED-LD input field checks", formatter.get("schema_rows_excluded")),
            ("PRED-LD chromosome input files", len(formatter["files"]) if "files" in formatter else None),
            ("Input variants with verified LD links to newly imputed variants", linked_inputs),
        ], "The formatter supplies one summary statistics table per chromosome. The last count "
           "counts each input ID once per chromosome across verified links to newly imputed variants."),
        ("Step 2 TOP-LD validation", ("Result", "Value"), [
            ("Chromosomes with link counts", len(matches)), ("LD links checked", checked if matches else None),
            ("LD links accepted", passed if matches else None), ("LD links rejected", excluded if matches else None),
        ], "Counts describe LD links after the position join."),
        *_overlap_sections(correlations, settings),
        ("Reference AF agreement", ("Result", "Value"), [
            *_reference_af_sources(settings),
            ("Comparable imputed variants", comparable), ("Reference AF agrees", af["concordant"]),
            ("Reference AF disagrees", af["discordant"]), ("Reference AF unavailable", af["reference_unavailable"]),
            ("Estimated AF unavailable", af["estimate_unavailable"]),
            ("Agreement (% of comparable variants)", 100 * af["concordant"] / comparable if comparable else None),
            ("Median absolute AF difference", imputed["af_reference_difference"].median()),
        ], _REFERENCE_AF_NOTE),
        *difference_bands,
        ("Estimated fields", ("Field", "Available", "Missing", "25th percentile", "Median", "75th percentile",
                              "Median LD-linked contributors"),
         _field_distributions(imputed, case_control),
         "These distributions describe the available estimates across newly imputed variants."),
        ("Removed variants", ("Stage and reason", "Value"), removals,
         "Rows removed before re-harmonisation remain in the combined imputation table. "
         "Re-harmonisation counts are rejection rows."),
        ("Chromosome results", ("Chromosome", "PRED-LD input rows", "Raw PRED-LD output rows",
                                "Raw observed rows", "Raw imputed rows", "Newly imputed variants",
                                "Imputed rows removed before re-harmonisation", "Imputed rows sent to re-harmonisation",
                                "LD links checked", "LD links rejected", "Beta correlation", "Z correlation",
                                *(f"{build} final imputed records" for build in target_builds)),
         chromosome_rows, "Chromosome refers to the input build. Correlations describe overlapping associations."),
        ("Final VCF counts", ("Build", "Unique imputed variants", "Imputed records", "All records", "Missing study IDs"),
         [(build, len(seen), sum(counts.values()), total, missing)
          for build, (total, missing, counts, seen) in final.items()],
         "A study variant can produce more than one output record."),
        ("Run settings", ("Setting", "Value"), [
            *settings.items(), *((f"Version / {tool}", version) for tool, version in
                                 manifest.get("versions", {}).items()),
        ], ""),
    ]
    cards = [("Status", status, "status"), ("Input GWAS-VCF records", input_vcf_records, ""),
             ("Rows supplied to PRED-LD", formatter_rows, ""), ("Raw PRED-LD output rows", raw_rows, ""),
             ("Imputed rows also present in the input", consolidated_out, ""),
             ("β correlation range across chromosomes", _correlation_range(correlations["beta_corr"]), ""),
             ("Z-score correlation range across chromosomes", _correlation_range(correlations["z_corr"]), ""),
             ("Newly imputed variants", imputed.height, ""),
             ("Imputed rows removed before re-harmonisation", before_handoff, ""),
             ("Total rows sent to re-harmonisation", handoff_rows, ""),
             (f"Final {input_build} imputed variants", len(primary_ids), "")]
    files = {**files, "Re-harmonisation manifest": manifest_path,
             **{f"Final {build} GWAS-VCF": outputs[build] for build in target_builds}}
    if reject_path:
        files["Re-harmonisation rejected rows"] = reject_path
    return _write_pair(output_directory, basename, dataset_id, sections, cards, files)
