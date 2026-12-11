"""Write paginated comparison evidence that can be opened from a local HTML report."""

from collections import defaultdict
from csv import DictReader
from html import escape
from pathlib import Path
from urllib.parse import quote

from postgwas.core.io.delimiters import open_text
from postgwas.core.io.reports import write_text_lines_report
from postgwas.modules.harmonisation.html_report import _data_table, _href

PAGE_ROWS = 200
FIELDS = (
    ("Input row", "input_row"), ("VCF row", "vcf_row"), ("VCF ID", "vcf_id"),
    ("GWAS chromosome", "input_chrom"), ("GWAS position", "input_pos"),
    ("GWAS effect allele", "input_effect_allele"), ("GWAS other allele", "input_other_allele"),
    ("VCF chromosome", "vcf_chrom"), ("VCF position", "vcf_pos"),
    ("VCF REF", "vcf_ref"), ("VCF ALT", "vcf_alt"),
    ("GWAS beta", "input_beta"), ("Expected effect", "expected_effect"), ("VCF effect", "vcf_effect"),
    ("GWAS SE", "input_se"), ("GWAS SE source", "input_se_source"), ("VCF SE", "vcf_se"),
    ("GWAS frequency used", "input_af"), ("Expected comparison AF", "expected_allele_frequency"), ("VCF ALT AF", "vcf_af"),
    ("GWAS Z", "input_z"), ("GWAS Z source", "input_z_source"), ("Expected Z", "expected_z_score"), ("VCF Z", "vcf_z"),
    ("Reported GWAS P", "input_p_source"), ("GWAS P", "input_p"), ("GWAS −log₁₀(P)", "input_lp"), ("VCF −log₁₀(P)", "vcf_lp"),
    ("Match orientation", "match_type"), ("Failed checks", "failure_reasons"),
    ("Duplicate classification", "duplicate_class"), ("Recorded duplicate action", "duplicate_decision"),
    ("GWAS record reason", "not_retained_reason"), ("VCF record reason", "vcf_only_reason"),
    ("VCF duplicate reason", "vcf_duplicate_reason"), ("Position diagnosis", "position_comparison"),
)

SOURCES = (
    "mismatches", "input_only", "vcf_only", "vcf_duplicates", "same_position_matches",
)
SOURCE_LABELS = {
    "mismatches": "Variants with statistic mismatches",
    "input_only": "Original GWAS only",
    "vcf_only": "Harmonised VCF only",
    "input_duplicates": "Original GWAS duplicate groups",
    "vcf_duplicates": "Harmonised VCF duplicate groups",
    "same_position_matches": "Position-only diagnostic pairs",
}


def _metric_categories(row, prefix, kind, metric_names):
    for metric in metric_names:
        if row.get(f"{metric}_checked") == "true" and row.get(f"{metric}_concordant") == "false":
            outcome = "mismatch" if row.get(f"{metric}_observed") == "true" else "missing"
            yield f"{prefix}.{kind}.{metric}.{outcome}"


def _categories(source, row, metric_names):
    if source in {"mismatches", "same_position_matches"}:
        yield source
        yield from _metric_categories(row, source, row["input_variant_type"], metric_names)
        return
    if source == "vcf_duplicates":
        yield source
        return
    side = "input" if source == "input_only" else "vcf"
    reason = row.get("not_retained_reason" if side == "input" else "vcf_only_reason")
    if reason in {"no_coordinate_and_allele_match", "no_input_coordinate_and_allele_match"}:
        yield source
        yield f"{source}.{row[f'{side}_variant_type']}"
    elif reason in {"duplicate_input_variant", "deferred_variant_not_retained"}:
        yield "input_duplicates"
    elif row.get(f"valid_{side}_variant") == "false":
        yield f"{side}_invalid"


def _page(directory, key, number, table, source_path, has_next, *, csv_path=None):
    path = directory / f"{key}.{number}.html"
    title = SOURCE_LABELS.get(key, key.replace(".", " · ").replace("_", " ").capitalize())
    parts = [f"<strong>Page {number:,}</strong>"]
    for label, page, enabled in (("Previous", number - 1, number > 1), ("Next", number + 1, has_next)):
        if enabled:
            href = escape(quote(f"{key}.{page}.html"), quote=True)
            parts.append(f'<a href="{href}">{label}</a>')
    if source_path is not None:
        href = escape(_href(source_path, path), quote=True)
        parts.append(f'<a href="{href}" download>Download complete source TSV</a>')
    if csv_path is not None:
        csv_href = escape(_href(csv_path, path), quote=True)
        parts.append(f'<a href="{csv_href}" download>Download CSV</a>')
    controls = '<nav aria-label="Variant table pages">' + " &nbsp; ".join(parts) + "</nav>"
    header = f'<header class="page-header"><h1>{escape(title)}</h1></header>'
    write_text_lines_report((
        '<!doctype html><html lang="en"><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        f'<title>{escape(title)}</title><link rel="stylesheet" href="variant-details.css">',
        '<body>', header, controls, table, controls, '</body></html>',
    ), path)
    return path


def _duplicate_pages(directory, key, groups, fields, source_path):
    """Write consecutive pages with complete groups and their representative."""
    page_number = 1
    page = []
    row_count = 0
    first_page = None
    headings = ("Decision", *(label for label, _ in fields))
    row_field = "vcf_row" if key == "vcf_duplicates" else "input_row"
    def genomic_order(group_key):
        chrom, position, alleles = group_key.split(":", 2)
        return (not chrom.isdecimal(), int(chrom) if chrom.isdecimal() else chrom, int(position), alleles)

    for group_key in sorted(groups, key=genomic_order):
        records = groups[group_key]
        representative = next((row for row in records if row.get(f"kept_{row_field}")), None)
        rows = []
        if representative:
            rows.append(("Kept for comparison", *(representative.get(f"kept_{column}") for _, column in fields)))
        rows.extend(("Removed from comparison", *(row.get(column) for _, column in fields)) for row in records)
        if page and row_count + len(rows) > PAGE_ROWS:
            path = _page(directory, key, page_number, "".join(page), source_path, True)
            first_page = first_page or path
            page_number += 1
            page.clear()
            row_count = 0
        if representative:
            outcome = "One representative kept"
        elif f"kept_{row_field}" in records[0]:
            outcome = "All rows removed"
        else:
            outcome = "Kept representative unavailable in this export"
        title = escape(f"{group_key} · {outcome} · {len(records):,} removed")
        page.append(f"<section><h2>{title}</h2>" + _data_table(headings, rows) + "</section>")
        row_count += len(rows)
    if page:
        final_page = _page(directory, key, page_number, "".join(page), source_path, False)
        return first_page or final_page
    return None


def write_variant_details(directory, reports, delimiter, metric_names):
    """Stream existing exports, buffering a single page per diagnostic category."""
    directory = Path(directory)
    first_pages = {}
    for source in SOURCES:
        if source not in reports:
            continue
        pending = defaultdict(list)
        duplicate_groups = defaultdict(list)
        page_numbers = defaultdict(lambda: 1)
        source_path = Path(reports[source])

        def flush(key, has_next):
            table = _data_table(tuple(label for label, _ in fields), pending[key])
            path = _page(directory, key, page_numbers[key], table, source_path, has_next)
            first_pages.setdefault(key, path)
            pending[key].clear()
            page_numbers[key] += 1

        with open_text(source_path) as stream:
            reader = DictReader(stream, delimiter=delimiter)
            fields = tuple((label, column) for label, column in FIELDS if column in (reader.fieldnames or ()))
            group_columns = [
                key for _, column in fields for key in (column, f"kept_{column}")
                if key in (reader.fieldnames or ())
            ]
            for row in reader:
                compact = tuple(row[column] for _, column in fields)
                for key in _categories(source, row, metric_names):
                    if key in {"input_duplicates", "vcf_duplicates"}:
                        group_field = "vcf_key"
                        if key == "input_duplicates":
                            group_field = "input_duplicate_key" if "input_duplicate_key" in row else "direct_key"
                        duplicate_groups[row[group_field]].append({column: row[column] for column in group_columns})
                        continue
                    if len(pending[key]) == PAGE_ROWS:
                        flush(key, has_next=True)
                    pending[key].append(compact)
        for key in pending:
            if pending[key]:
                flush(key, has_next=False)
        if duplicate_groups:
            key = "input_duplicates" if source == "input_only" else "vcf_duplicates"
            first_pages[key] = _duplicate_pages(directory, key, duplicate_groups, fields, source_path)
    if first_pages:
        write_text_lines_report(DETAIL_STYLES.strip().splitlines(), directory / "variant-details.css")
    return first_pages


DETAIL_STYLES = """
body{font:15px system-ui,sans-serif;color:#172b3a;background:#f5f8fa;margin:1rem}
h1{font-size:1.25rem;margin:.25rem 0 .75rem}
h2{font-size:1rem;margin:1rem 0 .4rem}
nav{display:flex;flex-wrap:wrap;gap:.65rem;margin:.65rem 0}
a{color:#125782}
.table-wrap{overflow:auto;max-height:62vh;border:1px solid #cad5df;background:white}
table{border-collapse:collapse;white-space:nowrap;font-variant-numeric:tabular-nums}
th,td{text-align:left;padding:.45rem .65rem;border-bottom:1px solid #dde6ee}
th{position:sticky;top:0;background:#e8eff5}
tbody tr:nth-child(even){background:#f5f8fa}
"""

DIALOG = """
<style>
.variant-count{font-weight:650;text-decoration:underline;text-underline-offset:.15em}
#variant-details{width:min(94vw,100rem);max-width:none;padding:0;border:1px solid #a3b3bf;border-radius:.65rem}
#variant-details::backdrop{background:rgb(16 29 42 / .65)}
#variant-details form{display:flex;justify-content:space-between;align-items:center;padding:.75rem 1rem}
#variant-details iframe{display:block;width:100%;height:75vh;border:0;border-top:1px solid #a3b3bf}
</style>
<dialog id="variant-details" aria-labelledby="variant-details-title">
  <form method="dialog"><strong id="variant-details-title">Affected variants</strong>
    <button type="submit">Close</button></form>
  <iframe title="Affected variants table" sandbox="allow-same-origin allow-downloads"></iframe>
</dialog>
<script>
(() => {
  const dialog = document.querySelector('#variant-details');
  if (!dialog || typeof dialog.showModal !== 'function') return;
  const frame = dialog.querySelector('iframe');
  let trigger;
  document.addEventListener('click', (event) => {
    const link = event.target.closest('a.variant-count');
    if (!link || event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
    event.preventDefault();
    trigger = link;
    dialog.querySelector('strong').textContent = link.getAttribute('aria-label');
    frame.src = link.href;
    dialog.showModal();
  });
  dialog.addEventListener('close', () => {
    frame.removeAttribute('src');
    if (trigger) trigger.focus();
  });
})();
</script>
"""
