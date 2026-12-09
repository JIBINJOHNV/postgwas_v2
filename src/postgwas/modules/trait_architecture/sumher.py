"""LDAK SumHer adapter using the shared signed-Z formatter output."""

import csv
from pathlib import Path

from postgwas.core.io.delimiters import open_text
from postgwas.core.paths import require_nonempty_file

from .native import evidence_for, finite, reference_parser, run_native, settings_for


def get_parser():
    return reference_parser(
        "SumHer reference",
        ("--sumher-tagging-file", str, "LDAK tagging file for the selected heritability model."),
    )


def preflight(args, *, preflight_evidence=None):
    config, settings = settings_for(args, "sumher")
    tagging = require_nonempty_file(settings.tagging_file, "SumHer tagging file")
    return evidence_for("sumher", preflight_evidence, config.resources.executables.ldak,
                        (tagging,), tagging=tagging)


def analyze(resources, summary, prefix, invoke):
    formatted = Path(f"{prefix}.summaries")
    with open_text(summary) as source, formatted.open("w", encoding="utf-8", newline="") as dest:
        rows = csv.DictReader(source, delimiter="\t")
        columns = ("SNP", "A1", "A2", "N", "Z")
        if not set(columns).issubset(rows.fieldnames or ()):
            raise ValueError("Missing signed-Z columns required by SumHer.")
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(("Predictor", "A1", "A2", "n", "Z"))
        writer.writerows(tuple(row[name] for name in columns) for row in rows)
    invoke([resources["executable"], "--sum-hers", str(prefix), "--summary",
            str(formatted), "--tagfile", str(resources["tagging"])])
    rows = Path(f"{prefix}.hers").read_text().splitlines()
    total = rows[-1].split() if len(rows) > 1 else []
    if len(total) < 3 or total[0] != "Her_All":
        raise ValueError("SumHer did not report a total heritability row.")
    return {"SNP h²": finite(total[1], "h2"), "SE": finite(total[2], "SE"),
            "Scale": "SumHer native scale"}


def run(args, ctx):
    return run_native(args, ctx, "sumher", "mixer", "mixer_input", analyze)
