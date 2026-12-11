"""Identify records removed by exact deduplication at source normalisation."""

from csv import writer
from pathlib import Path
from subprocess import PIPE, Popen
from tempfile import NamedTemporaryFile


def write_normalisation_removals(without_dedup, retained_records, output, before, after):
    """Replay without exact deduplication and validate the record-level difference."""
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with (
            Popen(without_dedup, stdout=PIPE, text=True) as all_records,
            Popen(retained_records, stdout=PIPE, text=True) as retained,
            NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=output.parent, delete=False) as stream,
        ):
            temporary = Path(stream.name)
            table = writer(stream, delimiter="\t")
            columns = next((line.lstrip("#").rstrip("\n").split("\t")
                            for line in all_records.stdout if line.startswith("#CHROM\t")), None)
            if not columns:
                raise ValueError("Normalisation replay did not produce a VCF header")
            table.writerow(["duplicate_group", "decision", *columns, "reject_step", "reject_reason", "reject_detail"])

            def records(process):
                return (line.rstrip("\n").split("\t") for line in process.stdout if not line.startswith("#"))

            retained_rows = iter(records(retained))
            current = next(retained_rows, None)
            observed_before = observed_after = removed = 0
            coordinate = None
            representatives = {}
            displayed_groups = set()
            for record in records(all_records):
                observed_before += 1
                locus = tuple(record[:2])
                if locus != coordinate:
                    coordinate = locus
                    representatives.clear()
                    displayed_groups.clear()
                key = (*locus, *record[3:5])
                if record == current:
                    representatives[key] = record
                    current = next(retained_rows, None)
                    observed_after += 1
                else:
                    representative = representatives.get(key)
                    if representative is None:
                        raise ValueError("Normalisation replay did not identify the retained duplicate")
                    group = ":".join(key)
                    if key not in displayed_groups:
                        table.writerow([group, "Retained", *representative, "16 bcftools_annotate_liftover",
                                        "normalisation_exact_duplicate", "Exact duplicate group representative"])
                        displayed_groups.add(key)
                    table.writerow([group, "Removed", *record, "16 bcftools_annotate_liftover",
                                    "normalisation_exact_duplicate",
                                    "Removed by exact deduplication after source VCF normalisation"])
                    removed += 1
            has_extra = current is not None
            for _ in retained_rows:
                has_extra = True
            codes = (all_records.wait(), retained.wait())
            if any(codes) or has_extra or (observed_before, observed_after, removed) != (before, after, before - after):
                raise ValueError("Normalisation replay did not reconcile with the recorded counts")
        temporary.replace(output)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
