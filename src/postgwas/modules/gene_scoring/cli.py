"""Compose existing PoPS and K-POPS pipeline stages."""

import argparse
from typing import get_args

from postgwas.config.models.modules.gene_scoring import GeneScoringMethod
from postgwas.core.errors import ConfigurationError
from postgwas.core.ui import help_with_default
from postgwas.core.ui.help import cli_option_values

METHODS = get_args(GeneScoringMethod)
SELECTOR = "--gene-scoring-method"
SHARED_BOOLEANS = {
    "use_magma_covariates": (
        "Project out technical MAGMA covariates", "use_magma_covariates",
        "kpops_use_magma_covariates",
    ),
    "remove_hla_during_training": (
        "Exclude HLA-region genes during model fitting", "remove_hla_during_training",
        "kpops_remove_hla_during_training",
    ),
    "verbose": ("Capture verbose scoring output", "verbose", "kpops_verbose"),
}


def method_dependencies(arguments, configuration):
    if arguments and "gene_scoring" not in cli_option_values(arguments, "--modules"):
        return {}
    if sum(arg == SELECTOR or arg.startswith(SELECTOR + "=") for arg in arguments) > 1:
        raise ConfigurationError(f"Provide {SELECTOR} once, followed by the selected methods.")
    explicit = cli_option_values(arguments, SELECTOR)
    if explicit == ("all",):
        return {"gene_scoring": METHODS}
    if set(explicit).difference(METHODS):
        raise ConfigurationError(f"Choose pops, kpops, or all on its own for {SELECTOR}.")
    selected = explicit or configuration.modules.gene_scoring.methods
    return {"gene_scoring": tuple(method for method in METHODS if method in selected)}


def get_parser(configuration):
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    group = parser.add_argument_group("Common gene scoring settings")
    group.add_argument(
        SELECTOR, nargs="+", metavar="METHOD", choices=(*METHODS, "all"),
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Select PoPS, K-POPS, or both", " ".join(configuration.modules.gene_scoring.methods),
        ),
    )
    group.add_argument(
        "--gene-scoring-genome-build", choices=list(configuration.resources.genomes),
        default=argparse.SUPPRESS, metavar="BUILD",
        help=help_with_default(
            "Declare the build for all selected scoring methods. Supply this or each "
            "selected method’s build",
            configuration.modules.gene_scoring.genome_build,
        ),
    )
    for field, (description, _, _) in SHARED_BOOLEANS.items():
        group.add_argument(
            "--gene-scoring-" + field.replace("_", "-"), action=argparse.BooleanOptionalAction,
            default=argparse.SUPPRESS,
            help=help_with_default(description, getattr(configuration.modules.gene_scoring, field)),
        )
    return parser


def configure(args, methods, configuration):
    """Apply shared CLI settings to the existing independently scoped destinations."""
    settings = configuration.modules.gene_scoring
    resolved = {"methods": list(methods)}
    for field, destinations in (
        ("genome_build", ("pops_genome_build", "kpops_genome_build")),
        *((field, destinations) for field, (_, *destinations) in SHARED_BOOLEANS.items()),
    ):
        common = getattr(args, "gene_scoring_" + field, getattr(settings, field))
        resolved[field] = common
        if common is None:
            continue
        for method, destination in zip(METHODS, destinations):
            if method in methods and not hasattr(args, destination):
                setattr(args, destination, getattr(common, "value", common))
    settings = type(settings).model_validate({**settings.model_dump(), **resolved})
    modules = configuration.modules.model_copy(update={"gene_scoring": settings})
    args._gene_scoring_configuration = configuration.model_copy(update={"modules": modules})
    return args._gene_scoring_configuration


def get_pipeline_examples():
    from postgwas.modules.kpops.cli import get_kpops_pipeline_examples
    from postgwas.modules.pops.cli import get_pops_pipeline_examples

    pops = get_pops_pipeline_examples()[0][2]
    kpops = get_kpops_pipeline_examples()[0][2]
    kpops_resources = tuple(option for option in kpops if option.startswith(
        ("--kernel-matrix-prefix ",)
    ))
    common_flags = {"--vcf", "--magma-ld-reference", "--gene-location-file",
                    "--dataset-id", "--output-directory"}
    common = tuple(option for option in pops if option.split()[0] in common_flags - {"--gene-location-file"})
    pops_resources = tuple(
        option for option in pops
        if option.split()[0] not in common_flags | {"--modules", "--pops-genome-build", "--pops-gene-location-file"}
    )
    return tuple(
        (
            f"Run gene scoring with {method}:",
            "postgwas pipeline",
            (
                "--modules gene_scoring", f"{SELECTOR} {method}",
                "--gene-scoring-genome-build GRCh37",
                "--gene-annotation genes.tsv",
                "--magma-positional-gene-id-type ensembl",
                "--magma-positional-source-name GENE_LOCATION_SOURCE",
                "--magma-positional-source-version SOURCE_RELEASE",
                "--magma-positional-source-url https://example.org/SOURCE_RECORD",
                "--magma-positional-context GENE_LOCATION_CONTEXT",
                *common, *resources,
            ),
        )
        for method, resources in (
            ("pops", pops_resources),
            ("kpops", kpops_resources),
            ("all", (*pops_resources, *kpops_resources)),
        )
    )
