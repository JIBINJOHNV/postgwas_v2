"""Pipeline options for MAGMA gene-property analysis."""

from __future__ import annotations

import argparse

from postgwas.config import load_configuration
from postgwas.config.models.modules.gene_property import MagmaCovarConfig
from typing import get_args

from postgwas.cli.common import get_common_magma_covar_parser
from postgwas.core.ui import help_with_default
from postgwas.modules.gene_property.contract import (
    GENE_PROPERTY_EXCLUDED_PATHWAY_OPTIONS,
)


def get_magma_covar_gene_results_parser(add_help=False):
    """Expose the MAGMA gene-results input for the standalone single-cell workflow."""
    parser = argparse.ArgumentParser(add_help=add_help)
    group = parser.add_argument_group("MAGMA gene-property input")
    group.add_argument(
        "--magma-gene-results-file",
        metavar="PATH",
        default=argparse.SUPPRESS,
        help=(
            "MAGMA .genes.raw file produced by a completed gene-association run."
        ),
    )
    return parser


def get_gene_property_pipeline_examples():
    """Return complete examples for context-sensitive pipeline help."""
    common_arguments = (
        "--vcf study.vcf.gz",
        "--magma-ld-reference reference/1000G_EUR",
        "--gene-location-file reference/NCBI37.3.gene.loc",
    )
    return (
        (
            "Run marginal gene-property tests, as in the original FLAMES README:",
            "postgwas pipeline",
            (
                "--modules gene_property",
                "--method magma",
                *common_arguments,
                "--covariates reference/GTEx/gtex_v8_ts_avg_log2TPM.txt",
                "--dataset-id STUDY",
                "--output-directory results",
            ),
        ),
        (
            "Run FUMA-style tissue-specific gene-property tests:",
            "postgwas pipeline",
            (
                "--modules gene_property",
                "--method magma",
                *common_arguments,
                "--covariates "
                "reference/GTEx/gtex_v8_ts_general_avg_log2TPM.txt",
                "--covariate-model condition-hide=Average",
                "--covariate-direction greater",
                "--dataset-id STUDY",
                "--output-directory results",
            ),
        ),
    )


def _add_method_option(parser, *, configuration=None, method_option="--method"):
    configuration = configuration or load_configuration()
    group = parser.add_argument_group("Gene Property Analysis")
    group.add_argument(
        method_option,
        dest="gene_property_method",
        choices=get_args(MagmaCovarConfig.model_fields["method"].annotation),
        metavar="METHOD",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Backend for gene-property tests",
            configuration.modules.gene_property.method,
        ),
    )
    return parser


def get_gene_property_pipeline_parser(
    add_help=False, *, configuration=None, method_option="--method",
):
    parser = get_common_magma_covar_parser(add_help=add_help, compact_help=True)
    return _add_method_option(
        parser, configuration=configuration, method_option=method_option,
    )


def customize_gene_property_only_pipeline_help(
    parser: argparse.ArgumentParser,
) -> None:
    """Remove pathway-only dependency controls from Gene Property Analysis-only help."""
    excluded_destinations = {
        destination
        for destination, _flag in GENE_PROPERTY_EXCLUDED_PATHWAY_OPTIONS
    }
    for action in parser._actions:
        if action.dest in excluded_destinations:
            action.required = False
            action.help = argparse.SUPPRESS
        elif action.dest == "mhc_policy" and isinstance(action.help, str):
            action.help = action.help.replace(
                "removes overlapping annotated units from gene and competitive "
                "gene-set analysis",
                "removes overlapping annotated genes before downstream "
                "gene-property analysis",
            )
        elif action.dest == "exclude_chromosomes" and isinstance(action.help, str):
            action.help = action.help.replace(
                "Chromosomes excluded from SNP, gene, and competitive gene-set "
                "analysis",
                "Chromosomes excluded from SNP and gene analysis",
            )
    parser._postgwas_pipeline_step_descriptions = {
        "magma": (
            "Run the MAGMA gene-association analysis required by Gene Property Analysis."
        ),
    }


__all__ = [
    "customize_gene_property_only_pipeline_help",
    "get_magma_covar_gene_results_parser",
    "get_gene_property_pipeline_parser",
    "get_gene_property_pipeline_examples",
]
