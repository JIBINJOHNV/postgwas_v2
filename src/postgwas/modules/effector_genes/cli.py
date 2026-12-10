"""Select existing CALDERA and FLAMES pipeline backends."""

import argparse
from typing import get_args

from postgwas.config.models.common import GenomeBuild
from postgwas.config.models.modules.effector_genes import EffectorGeneMethod
from postgwas.core.errors import ConfigurationError
from postgwas.core.ui import help_with_default
from postgwas.core.ui.help import cli_option_values

METHODS = get_args(EffectorGeneMethod)
SELECTOR = "--effector-gene-method"


def method_dependencies(arguments, configuration):
    if arguments and "effector_genes" not in cli_option_values(arguments, "--modules"):
        return {}
    if sum(arg == SELECTOR or arg.startswith(SELECTOR + "=") for arg in arguments) > 1:
        raise ConfigurationError(f"Provide {SELECTOR} once, followed by the selected methods.")
    explicit = cli_option_values(arguments, SELECTOR)
    if explicit == ("all",):
        return {"effector_genes": METHODS}
    if set(explicit).difference(METHODS):
        raise ConfigurationError(f"Choose caldera, flames, or all on its own for {SELECTOR}.")
    selected = explicit or configuration.modules.effector_genes.methods
    return {"effector_genes": tuple(method for method in METHODS if method in selected)}


def get_parser(configuration):
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    group = parser.add_argument_group("Effector Genes")
    group.add_argument(
        SELECTOR, nargs="+", metavar="METHOD", choices=(*METHODS, "all"),
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Select CALDERA, FLAMES, or both",
            " ".join(configuration.modules.effector_genes.methods),
        ),
    )
    return parser


def configure(args, methods, configuration):
    build = getattr(args, "genome_build", configuration.modules.fine_mapping.genome_build)
    if "caldera" in methods and build != GenomeBuild.GRCH37:
        raise ConfigurationError("CALDERA pipeline mode requires GRCh37 fine-mapping inputs.")
    group = configuration.modules.effector_genes.model_copy(update={"methods": list(methods)})
    modules = configuration.modules.model_copy(update={"effector_genes": group})
    args._effector_genes_configuration = configuration.model_copy(update={"modules": modules})
    return args._effector_genes_configuration


def get_pipeline_examples():
    from postgwas.modules.caldera.cli import get_caldera_pipeline_examples
    from postgwas.modules.flames.cli import get_flames_pipeline_examples

    generated = {
        "--modules", "--gene-location-file", "--pops-gene-location-file",
        "--ld-region-dir", "--ld-block-populations",
    }
    caldera = get_caldera_pipeline_examples()[0][2]
    flames = get_flames_pipeline_examples()[0][2]
    both = (*flames, *(flag for flag in caldera if flag.startswith("--caldera-")))
    return tuple(
        (
            f"Run Effector Genes with {method}:",
            "postgwas pipeline",
            (
                "--modules effector_genes", f"{SELECTOR} {method}", "--gene-annotation genes.tsv",
                "--methods standard",
                *(flag for flag in options if flag.split()[0] not in generated),
            ),
        )
        for method, options in (("caldera", caldera), ("flames", flames), ("all", both))
    )
