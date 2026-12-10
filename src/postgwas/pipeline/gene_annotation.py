"""Prepare native gene annotations from the shared pipeline input contract."""

import csv
import hashlib
import io
import re

from postgwas.core.input_validation import record_file_validation
from postgwas.core.io.reports import write_text_lines_report
from postgwas.core.paths import configured_output_path, require_nonempty_file
from postgwas.core.required_arguments import RequiredArgument

TARGETS = {"gene_association", "gene_set_association", "gene_scoring", "effector_genes"}
# Column names and native field order are file-format contracts.
COLUMNS = ("ENSGID", "CHR", "START", "END", "STRAND", "NAME", "TSS")
FLAG = "--gene-annotation"
CONFIG_KEY = "pipeline.gene_annotation.file"
GENERATED_DESTINATIONS = frozenset({
    "gene_location_file", "gene_list", "pops_gene_location_file", "kpops_gene_annotation_file",
})


def add_option(parser):
    parser.add_argument(
        FLAG, metavar="PATH",
        help="Shared gene annotation with columns " + ", ".join(COLUMNS) + ".",
    )


def requirement(args, configuration):
    settings = configuration.pipeline.gene_annotation
    return RequiredArgument(FLAG, CONFIG_KEY, getattr(args, "gene_annotation", None) or settings.file)


def _read_annotation(value):
    label = f"Invalid argument {FLAG}"
    path = require_nonempty_file(value, label)
    try:
        payload = path.read_bytes()
        contents = payload.decode("utf-8-sig")
        heading_line = contents.partition("\n")[0]
        if "\t" in heading_line or "," in heading_line:
            delimiter = "\t" if "\t" in heading_line else ","
            reader = csv.reader(io.StringIO(contents, newline=""), delimiter=delimiter, strict=True)
        else:
            reader = (line.split() for line in io.StringIO(contents))
        headings = [name.strip().upper() for name in next(reader, ())]
        if len(headings) != len(set(headings)):
            raise ValueError("duplicate header names")
        missing = set(COLUMNS).difference(headings)
        if missing:
            raise ValueError("missing columns: " + ", ".join(sorted(missing)))
        indexes = [headings.index(column) for column in COLUMNS]
        seen = set()
        rows = []
        for line_number, record in enumerate(reader, 2):
            if not record or all(not value.strip() for value in record):
                continue
            if len(record) != len(headings):
                raise ValueError(f"line {line_number} has the wrong number of fields")
            gene, chrom, start, end, strand, name, tss = (record[index].strip() for index in indexes)
            if not re.fullmatch(r"ENSG[0-9]+(?:\.[0-9]+)?", gene) or gene in seen:
                raise ValueError(f"line {line_number} has an invalid or duplicate ENSGID: {gene}")
            if any(not token or any(ch.isspace() for ch in token) for token in (chrom, name)):
                raise ValueError(f"line {line_number} has an empty or whitespace-containing CHR or NAME")
            if (
                strand not in {"+", "-"}
                or any(re.fullmatch(r"[0-9]+", pos) is None for pos in (start, end, tss))
                or not 0 < int(start) <= int(tss) <= int(end)
            ):
                raise ValueError(f"line {line_number} has invalid START, END, STRAND, or TSS")
            seen.add(gene)
            rows.append((gene, chrom, start, end, strand, name, tss))
        if not rows:
            raise ValueError("no gene rows")
    except (ValueError, OSError, csv.Error) as exc:
        raise ValueError(f"{label} {path}: {exc}") from exc
    return path, hashlib.sha256(payload).hexdigest(), rows


def prepare_annotation(args, configuration, plan):
    """Resolve validated run-owned artifacts before backend resource preflight."""
    option = requirement(args, configuration)
    try:
        path, digest, rows = _read_annotation(option.value)
    except (ValueError, OSError) as exc:
        record_file_validation(option.value, "Shared gene annotation", status="failed", message=str(exc))
        raise
    settings = configuration.pipeline.gene_annotation
    directory = configured_output_path(
        args.output_directory, settings.output_directory,
        reject_symlinks=True,
    )
    args.gene_annotation = str(path)
    args.gene_annotation_sha256 = digest
    record_file_validation(path, "Shared gene annotation", checks=("named columns", "gene coordinates"),
                           metrics={"genes": len(rows), "sha256": digest})

    def publish(name, lines):
        destination = configured_output_path(directory, f"{digest}/{name}", reject_symlinks=True)
        text = "".join(f"{line}\n" for line in lines)
        if destination.exists():
            if destination.read_bytes() != text.encode("utf-8"):
                raise ValueError(f"Generated gene annotation differs from the validated source: {destination}")
        else:
            write_text_lines_report(lines, destination)
        return str(destination)

    pathways = "gene_set_association" in plan.requested_modules
    if "magma" in plan.active_modules or pathways:
        args.gene_location_file = publish(
            settings.magma_file, ["\t".join(row[:6]) for row in rows],
        )
        args.magma_positional_gene_id_type = "ensembl"
        args.gene_location_alternate_id_type = "symbol"
    if "gcta_gene" in plan.active_modules:
        args.gene_list = args.gene_location_file if pathways else publish(
            settings.gcta_file, ["\t".join((row[1], row[2], row[3], row[0])) for row in rows],
        )
    if {"pops", "kpops"}.intersection(plan.active_modules):
        scoring = publish(settings.scoring_file, ["ENSGID\tCHR\tTSS\tNAME", *(
            "\t".join((row[0], row[1], row[6], row[5])) for row in rows
        )])
        if "pops" in plan.active_modules:
            args.pops_gene_location_file = scoring
        if "kpops" in plan.active_modules:
            args.kpops_gene_annotation_file = scoring
