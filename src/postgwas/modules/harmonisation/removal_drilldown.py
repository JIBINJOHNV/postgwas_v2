"""Publish count-validated detail pages for pre-VCF rejections."""

from collections import defaultdict
from contextlib import ExitStack
from csv import DictReader, DictWriter, reader, writer
from itertools import islice
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

from postgwas.core.io.delimiters import open_text
from postgwas.core.io.reports import write_text_lines_report
from postgwas.core.paths import validate_filename_component
from postgwas.modules.harmonisation.concordance.variant_details import DETAIL_STYLES, PAGE_ROWS, _page
from postgwas.modules.harmonisation.html_report import _data_table


def write_removal_drilldowns(sources, directory, requests):
    """Read rejection evidence once and link only proven matching row counts."""
    paths = tuple(dict.fromkeys(Path(path) for path in sources))
    if not paths or any(not path.is_file() for path in paths) or not requests:
        return {}
    headers = []
    for path in paths:
        with open_text(path) as stream:
            header = tuple(DictReader(stream, delimiter="\t").fieldnames or ())
            if not {"reject_step", "reject_reason"}.issubset(header):
                return {}
            headers.extend(header)
    columns = tuple(dict.fromkeys(headers))
    directory.mkdir(parents=True, exist_ok=True)
    lookup = defaultdict(list)
    for index, (name, stage, reasons, count) in requests.items():
        validate_filename_component(name, "removal detail table")
        for reason in reasons or (None,):
            lookup[stage, reason].append(index)

    results = {}
    with TemporaryDirectory(dir=directory) as tmp, ExitStack() as stack:
        staging = Path(tmp)
        pages = {index: [] for index in requests}
        seen = dict.fromkeys(requests, 0)
        numbers = dict.fromkeys(requests, 1)
        writers = {}
        for index, (name, _, _, _) in requests.items():
            writers[index] = []
            for extension, delimiter in (("tsv", "\t"), ("csv", ",")):
                handle = stack.enter_context((staging / f"{name}.{extension}").open("w", encoding="utf-8", newline=""))
                writer = DictWriter(handle, fieldnames=columns, delimiter=delimiter)
                writer.writeheader()
                writers[index].append(writer)

        def publish(index, has_next):
            name = requests[index][0]
            _page(staging, name, numbers[index], _data_table(columns, pages[index]),
                  staging / f"{name}.tsv", has_next, csv_path=staging / f"{name}.csv")
            numbers[index] += 1
            pages[index].clear()

        for path in paths:
            with open_text(path) as stream:
                for row in DictReader(stream, delimiter="\t"):
                    step = row["reject_step"].split(maxsplit=1)
                    stage = int(step[0]) if step and step[0].isdigit() else None
                    reason = row["reject_reason"]
                    keys = [(None, None), (None, reason), (stage, None), (stage, reason)]
                    if stage is not None and 3 <= stage <= 13:
                        keys.append(("chromosome", None))
                    for key in dict.fromkeys(keys):
                        for index in lookup.get(key, ()):
                            if len(pages[index]) == PAGE_ROWS:
                                publish(index, True)
                            pages[index].append(tuple(row.get(column) for column in columns))
                            for writer in writers[index]:
                                writer.writerow(row)
                            if row.get("decision") != "Retained":
                                seen[index] += 1
        stack.close()
        for index, (name, _, _, count) in requests.items():
            if seen[index] != count:
                continue
            publish(index, False)
            for extension in ("tsv", "csv"):
                filename = f"{name}.{extension}"
                (staging / filename).replace(directory / filename)
            for number in range(1, numbers[index]):
                filename = f"{name}.{number}.html"
                (staging / filename).replace(directory / filename)
            results[index] = directory / f"{name}.1.html"
    if results:
        write_text_lines_report(DETAIL_STYLES.strip().splitlines(), directory / "variant-details.css")
    return results

def write_liftover_rejection_drilldown(source, directory, expected_count):
    """Render the source-build records saved by the liftover plugin."""
    if not source or not Path(source).is_file() or not expected_count:
        return None
    directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=directory) as temporary:
        table = Path(temporary) / "rejected.tsv"
        with open_text(source) as stream, table.open("w", encoding="utf-8", newline="") as out:
            header = next((line.rstrip("\r\n").removeprefix("#").split("\t")
                           for line in stream if line.startswith("#CHROM\t")), None)
            if header is None:
                return None
            rows = writer(out, delimiter="\t")
            rows.writerow([*header, "reject_step", "reject_reason"])
            for line in stream:
                record = line.rstrip("\r\n").split("\t")
                if len(record) != len(header):
                    return None
                rows.writerow([*record, "16 bcftools_annotate_liftover", "Rejected by liftover plugin"])
        return write_removal_drilldowns([table], directory, {
            0: ("liftover-rejected", None, (), expected_count),
        }).get(0)

def write_qc_failure_preview(evidence, directory, expected_count):
    """Publish a bounded HTML preview alongside the complete QC CSV."""
    if not evidence or not expected_count or evidence.get("rows") != expected_count:
        return None
    path = evidence.get("path")
    if not path or not Path(path).is_file():
        return None
    source = Path(path)
    with source.open(encoding="utf-8", newline="") as stream:
        rows = reader(stream)
        columns = next(rows, ())
        preview = list(islice(rows, PAGE_ROWS))
    if "failed_qc_rules" not in columns or len(preview) != min(expected_count, PAGE_ROWS):
        return None
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / source.name
    if source.resolve() != target.resolve():
        with TemporaryDirectory(dir=directory) as temporary:
            pending = Path(temporary) / target.name
            copyfile(source, pending)
            pending.replace(target)
    write_text_lines_report(DETAIL_STYLES.strip().splitlines(), directory / "variant-details.css")
    summary = f"<p>Showing {len(preview):,} of {expected_count:,} excluded records. The CSV contains every excluded record and its failed rules.</p>"
    return _page(directory, "final-vcf-qc-exclusions", 1, summary + _data_table(columns, preview),
                 None, False, csv_path=target)
