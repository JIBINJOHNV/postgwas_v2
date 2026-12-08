"""Summarise a completed PRED-LD run in the harmonisation report style."""

from collections import Counter
import csv
import gzip
from html import escape
import json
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
    counts, identifiers = Counter(), set()
    if path:
        with gzip.open(path, "rt") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                if row["imputed"] == "yes":
                    if row["snp"] not in eligible_ids:
                        raise ValueError("Re-harmonisation rejected an imputed ID absent from its handoff.")
                    counts[row["reject_reason"]] += 1
                    identifiers.add(row["snp"])
    return counts, identifiers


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
        file_rows.append(f'<tr><th scope="row">{escape(label)}</th>'
                         f'<td>{_path_value(path, html, check_exists=True)}</td></tr>')
    header = ('<header class="page-header"><p class="eyebrow">PostGWAS</p>'
              '<h1>Imputation run report</h1><p class="lede">Imputed variants, LD validation, '
              'frequency agreement, and final VCF retention.</p></header>')
    body = (
        f'<article class="dataset"><header class="dataset-header"><h2>{escape(dataset_id)}</h2></header>'
        f'<p><a class="button" href="{escape(table.name, quote=True)}">Download summary CSV</a></p>'
        f'{_metric_cards(cards)}<nav class="overview-nav" aria-label="Report sections">'
        f'<ol>{"".join(links)}<li><a href="#output-files">Output files</a></li></ol></nav>'
        f'{"".join(panels)}<section class="overview-panel" id="output-files"><header>'
        f'<h4>Output files</h4></header><div class="table-wrap"><table class="key-value">'
        f'<tbody>{"".join(file_rows)}</tbody></table></div></section></article>'
    )
    document = _document(
        "PostGWAS imputation run report", header, body,
        provenance="Counts use the consolidated PRED-LD results and saved rejection records. "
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
    correlations, outputs, files, case_control, settings,
):
    """Publish matching HTML and CSV summaries after the final VCFs are available."""
    imputed = combined.filter(pl.col("imputed") == "yes")
    eligible = imputed.filter(pl.col("af_harmonisation_handoff") == "eligible")
    eligible_ids = dict(eligible.select("snp", pl.col("chr").cast(pl.String)).iter_rows())
    if len(eligible_ids) != eligible.height or None in eligible_ids:
        raise ValueError("Imputation report requires unique study identifiers in the handoff.")
    if imputed.height != correlations["imputed_markers"].sum():
        raise ValueError("Imputation candidate counts disagree with the chromosome summary.")
    manifest_path = Path(outputs["manifest"])
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    reject_path = manifest["dataset"].get("rejected_variants_file")
    rejected, rejected_ids = _reject_counts(reject_path, eligible_ids)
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
    removals = [
        (f"Before re-harmonisation / {_REMOVAL_LABELS.get(reason, reason)}", count)
        for reason, count in sorted(reasons.items()) if reason != "eligible"
    ]
    removals += [(f"During re-harmonisation / {_REMOVAL_LABELS.get(reason, reason)}", count)
                 for reason, count in sorted(rejected.items())]
    by_chromosome = Counter(eligible_ids.values())
    chromosome_rows = []
    for row in sorted(correlations.to_dicts(), key=lambda value: chromosome_sort_key(value["chromosome"])):
        ch = str(row["chromosome"])
        triplet = matches.get(ch, (None, None, None))
        chromosome_rows.append((
            ch, row["imputed_markers"], by_chromosome[ch], triplet[1], triplet[2],
            row["beta_corr"], row["z_corr"], *(final[build][2][ch] for build in target_builds),
        ))
    status = "COMPLETED WITH WARNINGS" if (
        unknown or overlap or len(matches) != correlations.height
        or any(result[1] for result in final.values()) or outputs.get("status") not in (None, "OK")
    ) else "COMPLETED"
    sections = [
        ("Imputation summary", ("Result", "Value"), [
            ("Status", status), ("Input build", input_build), ("Chromosomes completed", correlations.height),
            ("Observed variants in combined table", combined.height - imputed.height),
            ("Newly imputed candidates", imputed.height),
            ("Removed before re-harmonisation", imputed.height - eligible.height),
            ("Sent to re-harmonisation", eligible.height),
            ("Rejected during re-harmonisation", sum(rejected.values())),
            ("Input-build VCF records", primary_total),
            ("Input-build records missing a study identifier", missing_ids),
            ("Imputed variants in final input-build VCF", len(primary_ids)),
            ("Handoff IDs without a recorded outcome", unknown),
            ("Handoff IDs both rejected and retained", overlap),
        ], "Handoff accounting uses unique imputed study identifiers on the input build."),
        ("Step 2 TOP-LD validation", ("Result", "Value"), [
            ("Chromosomes with link counts", len(matches)), ("LD links checked", checked if matches else None),
            ("LD links accepted", passed if matches else None), ("LD links rejected", excluded if matches else None),
        ], "Counts describe LD links after the position join."),
        ("Reference AF agreement", ("Result", "Value"), [
            *_reference_af_sources(settings),
            ("Comparable imputed variants", comparable), ("Reference AF agrees", af["concordant"]),
            ("Reference AF disagrees", af["discordant"]), ("Reference AF unavailable", af["reference_unavailable"]),
            ("Estimated AF unavailable", af["estimate_unavailable"]),
            ("Agreement (% of comparable variants)", 100 * af["concordant"] / comparable if comparable else None),
            ("Median absolute AF difference", imputed["af_reference_difference"].median()),
        ], _REFERENCE_AF_NOTE),
        ("Estimated fields", ("Field", "Available", "Missing", "25th percentile", "Median", "75th percentile",
                              "Median LD-linked contributors"),
         _field_distributions(imputed, case_control),
         "These distributions describe the available estimates across newly imputed candidates."),
        ("Removed variants", ("Stage and reason", "Value"), removals,
         "The combined imputation table retains candidates removed before re-harmonisation."),
        ("Chromosome results", ("Chromosome", "Imputed candidates", "Sent to re-harmonisation",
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
    cards = [("Status", status, "status"), ("Newly imputed candidates", imputed.height, ""),
             ("Removed before re-harmonisation", imputed.height - eligible.height, ""),
             (f"Final {input_build} imputed variants", len(primary_ids), "")]
    files = {**files, "Re-harmonisation manifest": manifest_path,
             **{f"Final {build} GWAS-VCF": outputs[build] for build in target_builds}}
    if reject_path:
        files["Re-harmonisation rejected rows"] = reject_path
    return _write_pair(output_directory, basename, dataset_id, sections, cards, files)
