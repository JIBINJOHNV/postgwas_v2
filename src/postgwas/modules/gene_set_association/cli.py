"""Compose the existing pathway backends under a single CLI."""

import argparse
from typing import get_args

from postgwas.config.models.modules.gene_set_association import GeneSetMethod
from postgwas.core.errors import ConfigurationError
from postgwas.core.ui import help_with_default
from postgwas.core.ui.help import cli_option_values
from postgwas.pipeline.registry import RequiredOption

METHODS = get_args(GeneSetMethod)
BACKENDS = {"magma": "magma", "fastbat": "gcta_gene", "mbat_combo": "gcta_gene"}
ARGUMENTS = {
    "ld_reference": ("PREFIX", "Shared PLINK LD reference prefix."),
    "gene_set_file": ("PATH", "Pathway membership in GMT format."),
    "gene_location_file": ("PATH", "Stranded MAGMA gene locations with optional alternate IDs."),
    "genome_build": ("BUILD", "Build shared by the GWAS and both reference inputs."),
    "reference_population": ("CODE", "Population represented by the LD reference."),
    "window_upstream": ("KB", "Extend gene intervals upstream in transcriptional direction."),
    "window_downstream": ("KB", "Extend gene intervals downstream in transcriptional direction."),
}
REQUIRED = tuple(
    RequiredOption(name, "--" + name.replace("_", "-"), "modules.gene_set_association." + name)
    for name in ARGUMENTS if not name.startswith("window_")
)


def get_parser(configuration):
    parser = argparse.ArgumentParser(add_help=False)
    group = parser.add_argument_group("Shared pathway inputs")
    settings = configuration.modules.gene_set_association
    group.add_argument(
        "--method", nargs="+", metavar="METHOD", choices=(*METHODS, "all"),
        default=argparse.SUPPRESS,
        help=help_with_default("Choose %s, or all." % ", ".join(METHODS), " ".join(settings.methods)),
    )
    group.add_argument(
        "--minimum-gene-id-overlap", type=float, metavar="FRACTION",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Minimum exact overlap for the shared MAGMA gene ID resolver.",
            configuration.modules.magma.gene_sets.minimum_gene_id_overlap_fraction,
        ),
    )
    for name, (metavar, description) in ARGUMENTS.items():
        group.add_argument(
            "--" + name.replace("_", "-"),
            metavar=metavar,
            default=argparse.SUPPRESS,
            type=int if name.startswith("window_") else str,
            help=description,
        )
    return parser


def method_dependencies(arguments, configuration):
    targets = cli_option_values(arguments, "--modules")
    if arguments and "gene_set_association" not in targets:
        return {}
    if set(targets) - {"gene_set_association"}:
        raise ConfigurationError("Select gene_set_association as the only --modules target.")
    methods = resolve_methods(arguments, configuration)
    return {"gene_set_association": tuple(dict.fromkeys(BACKENDS[m] for m in methods))}


def resolve_methods(arguments, configuration):
    explicit = cli_option_values(arguments, "--method")
    if sum(a == "--method" or a.startswith("--method=") for a in arguments) > 1:
        raise ConfigurationError("Provide --method once, followed by the selected methods.")
    methods = METHODS if explicit == ("all",) else (
        explicit or configuration.modules.gene_set_association.methods
    )
    if set(methods) - set(METHODS):
        raise ConfigurationError("Select %s, or all on its own." % ", ".join(METHODS))
    return tuple(method for method in METHODS if method in methods)


def backend_parser(parser, methods):
    """Remove options owned by the group or specific to other analysis modes."""
    shared = set(ARGUMENTS) | {
        "magma_ld_reference", "magma_mapping", "primary_magma_mapping",
        "sample_size_column", "gene_set_identifier_mismatch", "minimum_gene_id_overlap",
        "gcta_reference_prefix", "gcta_reference_population", "gene_list",
        "gmt", "fastbat_set_list", "gene_window_kb", "fastbat_segment_size_kb",
        "gcta_minimum_gene_id_overlap",
    }
    if "mbat_combo" not in methods:
        shared.update(("mbat_svd_gamma", "print_component_p_values"))
    for action in list(parser._actions):
        if action.dest in shared:
            for option in action.option_strings:
                parser._option_string_actions.pop(option)
            parser._remove_action(action)
            for group in parser._action_groups:
                if action in group._group_actions:
                    group._group_actions.remove(action)
    return parser


def get_examples():
    common = (
        "--modules gene_set_association", "--vcf study.vcf.gz",
        "--gene-set-file pathways.gmt", "--gene-location-file genes.loc",
        "--ld-reference reference/1000G_EUR", "--genome-build GRCh37",
        "--reference-population EUR", "--dataset-id STUDY",
        "--output-directory results/pathways",
    )
    return tuple(
        (f"Run pathway association with {method}:", "postgwas pipeline",
         (*common, f"--method {method}"))
        for method in (*METHODS, "all")
    )


def configure(args, configuration, methods):
    from postgwas.config.loader import load_configuration

    overrides = {
        "modules.gene_set_association." + name: getattr(args, name)
        for name in ARGUMENTS if hasattr(args, name)
    }
    overrides["modules.gene_set_association.methods"] = list(methods)
    args.gene_set_methods = tuple(methods)
    settings = load_configuration(
        getattr(args, "run_config", None), cli_overrides=overrides,
    ).modules.gene_set_association
    values = settings.model_dump()
    if (settings.window_upstream is None) != (settings.window_downstream is None):
        raise ConfigurationError("Provide --window-upstream and --window-downstream together.")
    for name in ARGUMENTS:
        if values[name] is not None:
            setattr(args, name, values[name])
    args.magma_ld_reference = args.gcta_reference_prefix = settings.ld_reference
    args.gcta_reference_population = settings.reference_population
    args.gene_list = settings.gene_location_file
    args.gmt = settings.gene_set_file
    args.gcta_gene_method = "fastbat_set"
    args.magma_mapping = ["positional"]
    args.primary_magma_mapping = "positional"
    args.gene_set_identifier_mismatch = "error"
    configuration = configuration.model_copy(deep=True)
    configuration.modules.gene_set_association = settings
    return configuration
