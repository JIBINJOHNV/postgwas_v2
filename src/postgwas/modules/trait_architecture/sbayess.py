"""GCTB SBayesS adapter using the shared .ma formatter output."""

from pathlib import Path

from postgwas.core.paths import require_nonempty_file

from .native import evidence_for, finite, reference_parser, run_native, settings_for


def get_parser():
    return reference_parser(
        "SBayesS reference",
        ("--sbayess-ld-prefix", str, "GCTB LD matrix prefix, including the native LD format suffix."),
    )


def preflight(args, *, preflight_evidence=None):
    config, settings = settings_for(args, "sbayess")
    if settings.burn_in >= settings.chain_length:
        raise ValueError("SBayesS burn-in must be shorter than the chain length.")
    prefix = Path(settings.ld_prefix).expanduser().resolve()
    files = tuple(require_nonempty_file(f"{prefix}.{ext}", "GCTB LD matrix") for ext in ("info", "bin"))
    return evidence_for("sbayess", preflight_evidence, config.resources.executables.gctb, files,
                        prefix=prefix, settings=settings,
                        threads=getattr(args, "threads", None) or config.execution.threads,
                        seed=getattr(args, "seed", None) or config.execution.random_seed)


def analyze(resources, summary, prefix, invoke):
    settings = resources["settings"]
    invoke([resources["executable"], "--sbayes", "S", "--gwas-summary", str(summary),
            "--ldm", str(resources["prefix"]), "--out", str(prefix),
            "--num-chains", str(settings.chains), "--chain-length", str(settings.chain_length),
            "--burn-in", str(settings.burn_in), "--thread", str(resources["threads"]),
            "--seed", str(resources["seed"])])
    parameters = {}
    for line in Path(f"{prefix}.parRes").read_text().splitlines():
        values = line.split()
        if values and values[0] in {"hsq", "Pi", "S"} and len(values) >= 4:
            parameters[values[0]] = [finite(value, values[0]) for value in values[1:4]]
    if parameters.keys() != {"hsq", "Pi", "S"}:
        raise ValueError("GCTB did not report hsq, Pi and S with multi-chain diagnostics.")
    hsq, pi, selection = (parameters[name] for name in ("hsq", "Pi", "S"))
    return {"SNP h²": hsq[0], "Posterior SD": hsq[1], "Polygenicity π": pi[0],
            "Selection parameter S": selection[0], "h² R-hat": hsq[2],
            "π R-hat": pi[2], "S R-hat": selection[2], "Scale": "GCTB native scale"}


def run(args, ctx):
    return run_native(args, ctx, "sbayess", "gcta_gene", "summary_statistics_input_file", analyze)
