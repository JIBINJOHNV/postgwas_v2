"""Compare cutoff membership across assessed stages by an exact full allele key."""

from collections import Counter
from contextlib import ExitStack, closing
from csv import DictReader, writer
import json
from pathlib import Path
from sqlite3 import connect
from tempfile import TemporaryDirectory

from postgwas.core.io.delimiters import open_text
from postgwas.core.io.reports import write_text_lines_report
from postgwas.core.io.significance_evidence import DETAIL_BANDS, DETAIL_FLAGS, DETAIL_TYPE
from .concordance.variant_details import DETAIL_STYLES, PAGE_ROWS, _page
from .html_report import _data_table

VCF_KEY = ("CHROM", "POS", "REF", "ALT")
TYPES = ("snp", "indel")
HEADINGS = ("Chromosome", "Position", "Allele pair", "Outcome", "Before record ID",
            "Before effect or REF allele", "Before other or ALT allele", "Before P or −log10(P)",
            "After record ID", "After effect or REF allele", "After other or ALT allele",
            "After P or −log10(P)", "Recorded removal reason or QC failure rules")


def _allele_key(row, columns):
    observed = [str(row.get(column) or "").strip() for column in columns]
    chrom, position, first, second = observed
    chrom = chrom.upper().removeprefix("CHR")
    if not chrom or not position.isdecimal() or int(position) < 1 or not first or not second:
        return None
    return (chrom, int(position), "/".join(sorted((first.upper(), second.upper()))))


def _load_cutoff_stage(db, number, stage):
    """Index bounded batches and reconcile flags against saved stage counts."""
    paths, columns, id_column, p_column, expected = stage
    if not paths or not expected or len(columns) != 4 or not all(columns):
        return False
    counts = Counter()
    missing = False
    for path in paths:
        if not Path(path).is_file():
            return False
        with Path(path).open(encoding="utf-8", newline="") as stream:
            source = DictReader(stream, delimiter="\t")
            required = {*columns, p_column, DETAIL_TYPE, *DETAIL_FLAGS.values()}
            if not required.issubset(source.fieldnames or ()):
                return False

            def rows():
                nonlocal missing
                for row in source:
                    kind = row[DETAIL_TYPE]
                    if kind not in TYPES:
                        continue
                    mask = 0
                    for index, band in enumerate(DETAIL_BANDS):
                        if row[DETAIL_FLAGS[band]] == "true":
                            counts[kind, band] += 1
                            mask |= 1 << index
                    key = _allele_key(row, columns)
                    if not key:
                        missing = True
                        continue
                    yield (number, *key, kind, mask, row.get(p_column), json.dumps([
                        row.get(id_column), row[columns[2]], row[columns[3]], row.get(p_column),
                    ], ensure_ascii=False))
            db.executemany("INSERT INTO variants VALUES (?, ?, ?, ?, ?, ?, ?, ?)", rows())
    return not missing and all(counts[kind, band] == expected.get(kind, {}).get(band, 0)
                               for kind in TYPES for band in DETAIL_BANDS)


def _write_transition(db, first, second, directory, last_step):
    """Join each adjacent stage pair once and route records to affected cutoff tables."""
    # The matching key deliberately keeps the complete allele strings and only
    # ignores allele order. Changed coordinates/representations are unresolved.
    sql = """
        SELECT a.chrom,a.pos,a.alleles,a.payload,a.kind,a.mask,prior.copies,
               next.copies,next.payload,next.mask,reason.detail,reason.copies,
               CASE WHEN reason.copies=1 AND next.copies IS NULL THEN (
                   SELECT count(*) FROM variants same WHERE same.stage=a.stage AND same.chrom=a.chrom
                       AND same.pos=a.pos AND same.alleles=a.alleles AND same.pvalue=a.pvalue
               ) END AS same_p_copies
        FROM variants a
        JOIN grouped prior ON prior.stage=a.stage AND prior.chrom=a.chrom
            AND prior.pos=a.pos AND prior.alleles=a.alleles
        LEFT JOIN grouped next ON next.stage=? AND next.chrom=a.chrom
            AND next.pos=a.pos AND next.alleles=a.alleles
        LEFT JOIN reasons reason ON reason.stage=a.stage AND reason.chrom=a.chrom
            AND reason.pos=a.pos AND reason.alleles=a.alleles AND reason.pvalue=a.pvalue
        WHERE a.stage=? AND a.mask != 0 AND
          (next.mask IS NULL OR (a.mask & ~next.mask) != 0 OR prior.copies>1 OR next.copies>1)
    """
    result = {(first, kind, band): (0, 0, None) for kind in TYPES for band in DETAIL_BANDS}
    tables, previews = {}, {}
    confirmed, unresolved = Counter(), Counter()
    with TemporaryDirectory(dir=directory) as temporary:
        with ExitStack() as stack:
            for (chrom, pos, alleles, before, kind, mask, before_n, after_n, after, after_mask,
                 reason, reason_n, same_p_n) in db.execute(sql, (second, first)):
                duplicate = before_n > 1 or (after_n or 0) > 1
                lost_mask = mask if duplicate else mask & ~(after_mask or 0)
                if reason and reason_n == 1 and same_p_n == 1:
                    outcome = ("Excluded from the VCF QC-passing subset" if last_step
                               else "Removed at this transition according to the saved rejection evidence")
                    counts = confirmed
                elif duplicate:
                    outcome = "Unresolved: multiple records share the allele key"
                    counts = unresolved
                elif after_n:
                    outcome = "Matching record no longer qualifies"
                    counts = confirmed
                else:
                    outcome = "No matching allele key in the next cutoff evidence"
                    counts = unresolved
                row = (chrom, pos, alleles, outcome, *json.loads(before),
                       *(json.loads(after) if after_n == 1 else (None,) * 4), reason if reason_n == 1 else None)
                for index, band in enumerate(DETAIL_BANDS):
                    if not lost_mask & (1 << index):
                        continue
                    key = (kind, band)
                    if key not in tables:
                        name = f"stage-{first + 1}-to-{second + 1}.{kind}.{band}"
                        path = Path(temporary, f"{name}.csv")
                        output = writer(stack.enter_context(path.open("w", encoding="utf-8", newline="")))
                        output.writerow(HEADINGS)
                        tables[key] = (path, output)
                        previews[key] = []
                    tables[key][1].writerow(row)
                    counts[key] += 1
                    if len(previews[key]) < PAGE_ROWS:
                        previews[key].append(row)
        for key, (pending, _) in tables.items():
            path = directory / pending.name
            pending.replace(path)
            preview = previews[key]
            summary = (f"<p>Showing {len(preview):,} of {confirmed[key] + unresolved[key]:,} records. "
                       "Download the CSV for the complete list.</p>")
            page = _page(directory, path.stem, 1, summary + _data_table(HEADINGS, preview),
                         None, False, csv_path=path)
            result[(first, *key)] = (confirmed[key], unresolved[key], page)
    return result


def _load_removal_reasons(db, manifest, assessment, input_key):
    dataset = manifest.get("dataset") or {}
    input_p = (manifest.get("config") or {}).get("pval_col")
    references = [
        (0, dataset.get("rejected_variants_file"), "\t", input_key, input_p, "reject_reason"),
        (2, (assessment.get("qc_failure_evidence") or {}).get("path"), ",", VCF_KEY, "FORMAT_LP", "failed_qc_rules"),
    ]
    for stage, path, delimiter, fields, p_column, reason_column in references:
        if not path or not Path(path).is_file() or not all(fields):
            continue
        with open_text(path) as stream:
            source = DictReader(stream, delimiter=delimiter)
            if not {*fields, p_column, reason_column}.issubset(source.fieldnames or ()):
                continue

            def rows():
                for row in source:
                    if (identity := _allele_key(row, fields)) and (detail := row.get(reason_column)):
                        yield (stage, *identity, row.get(p_column), detail)

            db.executemany("INSERT INTO removal_records VALUES (?, ?, ?, ?, ?, ?)", rows())


def stage_losses(manifest, assessment, directory):
    """Publish loss tables only for adjacent stages with reconciled evidence."""
    audit = manifest.get("pvalue_stage_counts") or {}
    saved = audit.get("stages") or {}
    build = assessment.get("genome_build") or manifest.get("qc_genome_build")
    passed = assessment.get("qc_passed_pvalue_counts") or {}
    config = manifest.get("config") or {}
    source_build = ((manifest.get("dataset") or {}).get("genome_build") or {}).get("inferred_build")
    input_key = tuple(config.get(name) for name in ("chr_col", "pos_col", "ea_col", "oa_col"))
    stages = []
    for name in ("input", "adapter_input", build):
        item = saved.get(name) or {}
        key = input_key if name != build else VCF_KEY
        stages.append((item.get("detail_files"), key, config.get("snp_id_col") if name != build else "ID",
                       item.get("field") if name != build else "log_p", item.get("by_variant_type")))
    stages.append((passed.get("detail_files"), VCF_KEY, None, "FORMAT_LP",
                   passed.get("counts") if passed.get("thresholds") == audit.get("thresholds") else None))
    if not any(stages[index][0] and stages[index + 1][0] for index in range(len(stages) - 1)):
        return {}
    directory.mkdir(parents=True, exist_ok=True)
    results = {}
    with TemporaryDirectory(dir=directory) as temporary, closing(connect(Path(temporary) / "cutoffs.sqlite")) as db:
        db.execute("CREATE TABLE variants(stage INTEGER, chrom TEXT, pos INTEGER, alleles TEXT, kind TEXT, mask INTEGER, pvalue TEXT, payload TEXT)")
        ready = [_load_cutoff_stage(db, index, stage) for index, stage in enumerate(stages)]
        db.execute("CREATE INDEX variant_key ON variants(stage,chrom,pos,alleles)")
        db.execute("""CREATE TABLE grouped AS SELECT stage,chrom,pos,alleles,count(*) AS copies,
                      max(mask) AS mask,max(payload) AS payload
                      FROM variants GROUP BY stage,chrom,pos,alleles""")
        db.execute("CREATE UNIQUE INDEX grouped_key ON grouped(stage,chrom,pos,alleles)")
        db.execute("CREATE TABLE removal_records(stage INTEGER, chrom TEXT, pos INTEGER, alleles TEXT, pvalue TEXT, detail TEXT)")
        _load_removal_reasons(db, manifest, assessment, input_key)
        db.execute("""CREATE TABLE reasons AS SELECT stage,chrom,pos,alleles,pvalue,max(detail) AS detail,
                      count(*) AS copies FROM removal_records GROUP BY stage,chrom,pos,alleles,pvalue""")
        db.execute("CREATE UNIQUE INDEX reason_key ON reasons(stage,chrom,pos,alleles,pvalue)")
        write_text_lines_report(DETAIL_STYLES.strip().splitlines(), directory / "variant-details.css")
        for first in range(len(stages) - 1):
            second = first + 1
            if not (ready[first] and ready[second]) or (first == 1 and source_build and source_build != build):
                continue
            if any(stages[first][4].get(kind, {}).get(band, 0) for kind in TYPES for band in DETAIL_BANDS):
                results.update(_write_transition(db, first, second, directory, second == len(stages) - 1))
            else:
                results.update({
                    (first, kind, band): (0, 0, None) for kind in TYPES for band in DETAIL_BANDS
                })
    return results
