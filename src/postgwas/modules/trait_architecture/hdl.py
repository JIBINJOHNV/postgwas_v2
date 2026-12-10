"""Single-trait HDL using its native LD eigen-decomposition reference."""

import csv
from pathlib import Path

from postgwas.core.execution.runtime import run_cmd
from postgwas.core.paths import resolve_executable

from .native import evidence_for, finite, reference_parser, run_native, settings_for

_R_SCRIPT = Path(__file__).with_name("hdl_h2.R")


def get_parser():
    return reference_parser(
        "HDL reference",
        ("--hdl-ld-directory", str, "Directory with the HDL LD eigen-decomposition reference."),
        ("--hdl-reference-n", int, "Sample size used to estimate HDL reference LD."),
        ("--hdl-r-library", str, "Optional R library directory containing HDL."),
    )


def preflight(args, *, preflight_evidence=None):
    config, settings = settings_for(args, "hdl")
    directory = Path(settings.ld_directory).expanduser().resolve()
    if not directory.is_dir() or not settings.reference_n or settings.reference_n < 2:
        raise ValueError("HDL requires a reference directory and a reference sample size greater than one.")
    files = tuple(path for path in directory.iterdir() if path.is_file() and path.stat().st_size)
    if any(sum(marker in path.name for path in files) != 1 for marker in ("_snp_counter", "_snp_list")):
        raise ValueError("HDL requires one SNP counter and one SNP list in the LD reference directory.")
    eigen_files = tuple(path for path in files if path.suffix.lower() == ".rda")
    bim_files = tuple(path for path in files if path.suffix.lower() == ".bim")
    if not eigen_files or len(eigen_files) != len(bim_files):
        raise ValueError("HDL requires matching LD eigen and BIM blocks in the reference directory.")
    library = str(Path(settings.r_library).expanduser().resolve()) if settings.r_library else ""
    executable = resolve_executable(config.resources.executables.rscript, "HDL Rscript")
    run_cmd([executable, "--vanilla", "-e",
             'lib <- commandArgs(TRUE)[1]; .libPaths(c(if (nzchar(lib)) lib, .Library, .libPaths())); '
             'stopifnot(requireNamespace("HDL", quietly=TRUE))', library])
    return evidence_for(
        "hdl", preflight_evidence, executable, files,
        directory=directory, reference_n=settings.reference_n, library=library,
    )


def analyze(resources, summary, prefix, invoke):
    destination = Path(f"{prefix}.tsv")
    invoke([resources["executable"], "--vanilla", str(_R_SCRIPT), str(summary),
            str(resources["directory"]), str(resources["reference_n"]),
            str(destination), resources["library"]])
    with destination.open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if len(rows) != 1:
        raise ValueError("HDL must return exactly one result for the selected trait.")
    estimate = finite(rows[0]["h2"], "h2")
    se = finite(rows[0]["se"], "SE")
    p_value = rows[0]["p"]
    if se < 0:
        raise ValueError("HDL reported a negative standard error.")
    return {
        "SNP h²": estimate, "SE": se,
        "P value": None if se == 0 and p_value == "NA" else finite(p_value, "P"),
        "Uncertainty": "Unavailable at zero standard error" if se == 0 else "Wald",
        "Scale": "HDL native scale",
    }


def run(args, ctx):
    return run_native(args, ctx, "hdl", "mixer", "mixer_input", analyze)
