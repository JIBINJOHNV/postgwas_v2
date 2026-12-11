"""Publish linked detail tables from persisted significance evidence."""

from contextlib import ExitStack
from csv import DictReader, DictWriter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from postgwas.core.io.reports import write_text_lines_report
from postgwas.core.paths import validate_filename_component
from postgwas.modules.harmonisation.concordance.variant_details import (
    DETAIL_STYLES, PAGE_ROWS, _page,
)
from postgwas.modules.harmonisation.html_report import _data_table
from postgwas.core.io.significance_evidence import DETAIL_BANDS, DETAIL_FLAGS, DETAIL_TYPE


def write_stage_drilldowns(stage, evidence, expected_counts, *, directory=None, report_bands=DETAIL_BANDS):
    """Write one TSV and bounded HTML pages per available variant type and cutoff."""
    paths = [Path(path) for path in evidence]
    if not paths or any(not path.is_file() for path in paths):
        return {}
    stage = validate_filename_component(stage, "P-value report stage")
    wanted = {
        (kind, band): count
        for kind, counts in expected_counts.items()
        for band in report_bands if (count := counts.get(band))
    }
    if not wanted:
        return {}
    directory = (Path(directory) if directory is not None else paths[0].parent / "tables") / stage
    names = {key: ".".join(key) for key in wanted}
    index = directory / "evidence-index.json"
    signature = {
        "sources": [[str(path), path.stat().st_size, path.stat().st_mtime_ns] for path in paths],
        "counts": {names[key]: count for key, count in wanted.items()},
        "page_rows": PAGE_ROWS,
    }
    if index.is_file():
        try:
            saved = json.loads(index.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            saved = {}
        if saved == signature and all(
            (directory / f"{names[key]}.tsv").is_file()
            and all((directory / f"{names[key]}.{page}.html").is_file()
                    for page in range(1, 2 + (count - 1) // PAGE_ROWS))
            for key, count in wanted.items()
        ):
            return {key: directory / f"{name}.1.html" for key, name in names.items()}
    with paths[0].open(encoding="utf-8", newline="") as stream:
        columns = tuple(column for column in (DictReader(stream, delimiter="\t").fieldnames or ())
                        if column not in {DETAIL_TYPE, *DETAIL_FLAGS.values()})
    if not columns:
        return {}
    directory.mkdir(parents=True, exist_ok=True)
    write_text_lines_report(DETAIL_STYLES.strip().splitlines(), directory / "variant-details.css")
    first = {}
    pages = {key: [] for key in wanted}
    seen = dict.fromkeys(wanted, 0)
    number = dict.fromkeys(wanted, 1)

    def publish_page(key, has_next):
        name = names[key]
        table = _data_table(columns, pages[key])
        first.setdefault(
            key, _page(directory, name, number[key], table, directory / f"{name}.tsv", has_next),
        )
        number[key] += 1
        pages[key].clear()

    with TemporaryDirectory(dir=directory) as temporary:
        with ExitStack() as stack:
            writers = {}
            for key, name in names.items():
                handle = stack.enter_context(Path(temporary, f"{name}.tsv").open("w", encoding="utf-8", newline=""))
                writer = DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
                writer.writeheader()
                writers[key] = writer
            for path in paths:
                with path.open(encoding="utf-8", newline="") as stream:
                    for row in DictReader(stream, delimiter="\t"):
                        for band in report_bands:
                            key = row[DETAIL_TYPE], band
                            if key not in wanted or row[DETAIL_FLAGS[band]] != "true":
                                continue
                            if len(pages[key]) == PAGE_ROWS:
                                publish_page(key, True)
                            pages[key].append(tuple(row.get(column) for column in columns))
                            writers[key].writerow(row)
                            seen[key] += 1
        for key, count in wanted.items():
            if seen[key] != count:
                first.pop(key, None)
                continue
            Path(temporary, f"{names[key]}.tsv").replace(directory / f"{names[key]}.tsv")
            publish_page(key, False)
    if first.keys() == wanted.keys():
        write_text_lines_report([json.dumps(signature)], index)
    return first


def stage_drilldowns(dataset, manifest, assessment, *, directory=None):
    """Resolve exact detail links using the same saved counts as the outcome."""
    audit = manifest.get("pvalue_stage_counts") or {}
    build = assessment.get("genome_build") or manifest.get("qc_genome_build")
    passes = assessment.get("qc_passed_pvalue_counts") or {}
    results = {}
    stages = {
        label: (stage, data.get("detail_files"), data.get("by_variant_type"))
        for label, stage in (("Original summary statistics", "input"),
                             ("Sent to GWAS-to-VCF", "adapter_input"), (f"{build} VCF file", build))
        if (data := (audit.get("stages") or {}).get(stage))
    }
    if passes.get("thresholds") == audit.get("thresholds") and passes.get("detail_files"):
        stages[f"{build} VCF · passed QC"] = ("qc-passed", passes["detail_files"], passes["counts"])
    for label, (stage, evidence, counts) in stages.items():
        if evidence and counts:
            result = write_stage_drilldowns(stage, evidence, {
                kind: counts.get(kind, {}) for kind in ("snp", "indel")
            }, directory=directory, report_bands=DETAIL_BANDS[:2])
            results.update({(dataset, label, kind, band): path for (kind, band), path in result.items()})
    return results
