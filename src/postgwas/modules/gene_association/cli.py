"""Select existing gene association stages before composing pipeline options."""

import argparse
from typing import get_args

from postgwas.config.models.modules.gene_association import GeneAssociationMethod
from postgwas.core.errors import ConfigurationError
from postgwas.core.ui import help_with_default
from postgwas.core.ui.help import cli_option_values

METHODS = get_args(GeneAssociationMethod)


def get_method_parser(configuration):
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    parser.add_argument(
        "--method",
        dest="gene_association_methods",
        metavar="METHOD",
        nargs="+",
        choices=(*METHODS, "all"),
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Choose magma, fastbat_gene, mbat_combo, or all. "
            "Use --magma-mapping to select configured MAGMA mappings.",
            " ".join(configuration.modules.gene_association.methods),
        ),
    )
    return parser


def resolve_methods(arguments, configuration):
    if sum(arg == "--method" or arg.startswith("--method=") for arg in arguments) > 1:
        raise ConfigurationError("Provide --method once, followed by the selected methods.")
    explicit = cli_option_values(arguments, "--method")
    if explicit == ("all",):
        return METHODS
    if set(explicit).difference(METHODS):
        raise ConfigurationError(
            "Invalid gene association --method. Choose %s, or use all on its own."
            % ", ".join(METHODS)
        )
    selected = explicit or configuration.modules.gene_association.methods
    return tuple(method for method in METHODS if method in selected)


def method_dependencies(arguments, configuration):
    targets = cli_option_values(arguments, "--modules")
    if arguments and "gene_association" not in targets:
        return {}
    if {"trait_architecture", "gcta_gene"}.intersection(targets):
        raise ConfigurationError(
            "gene_association owns --method. Select trait_architecture or "
            "the independent gcta_gene target in a separate invocation."
        )
    methods = resolve_methods(arguments, configuration)
    stages = []
    if "magma" in methods:
        stages.append("magma")
    if any(method != "magma" for method in methods):
        stages.append("gcta_gene")
    return {"gene_association": tuple(stages)}


def get_pipeline_examples(methods, *, gene_properties=False):
    from postgwas.modules.gcta_gene.cli import get_gcta_gene_pipeline_examples
    from postgwas.modules.magma.cli import get_magma_pipeline_examples

    targets = "gene_association gene_property" if gene_properties else "gene_association"
    selector = "all" if methods == METHODS else " ".join(methods)
    common = (
        f"--modules {targets}",
        f"--method {selector}",
        "--vcf study_GRCh37.vcf.gz",
        "--gene-annotation genes.tsv",
        "--dataset-id STUDY",
        "--output-directory results/gene_association",
    )
    gcta_methods = [method for method in methods if method != "magma"]
    gcta_resources = (
        tuple(flag for flag in get_gcta_gene_pipeline_examples(gcta_methods[0])[0][2][5:]
              if not flag.startswith("--gene-list ")) if gcta_methods else ()
    )
    if gene_properties:
        from postgwas.modules.gene_property.cli import get_gene_property_pipeline_examples

        return tuple(
            (title, command, (*common, *(flag for flag in options[2:-2] if not flag.startswith("--gene-location-file ")), *gcta_resources))
            for title, command, options in get_gene_property_pipeline_examples()
        )
    if "magma" in methods:
        return tuple(
            (title, command, (*common, *(flag for flag in options[4:] if not flag.startswith("--gene-location-file ")), *gcta_resources))
            for title, command, options in get_magma_pipeline_examples()
        )
    return (("Run the selected GCTA gene tests:", "postgwas pipeline", (*common, *gcta_resources)),)
