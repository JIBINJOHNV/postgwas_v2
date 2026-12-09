"""CLI options and examples for the imputation pipeline."""

import argparse

from postgwas.config import load_configuration
from postgwas.core.ui import help_with_default


def get_imputation_genome_build_parser(add_help=False):
    """Expose the reference-build declaration without an argparse default."""
    configuration = load_configuration()
    module = configuration.modules.imputation
    parser = argparse.ArgumentParser(add_help=add_help)
    group = parser.add_argument_group("Genome coordinates")
    group.add_argument(
        "--genome-build",
        choices=list(configuration.resources.genomes),
        metavar="BUILD",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Genome build explicitly declared for the PRED-LD reference; it "
            "must match the harmonised GWAS-VCF",
            module.genome_build,
        ),
    )
    return parser


def get_imputation_pipeline_examples():
    command = "postgwas pipeline"
    shared = (
        "--modules imputation",
        "--vcf study_GRCh38.vcf.gz",
        "--imputation-ld-reference reference/pred_ld",
        "--resource-directory reference/gwas2vcf",
        "--genome-build GRCh38",
        "--population EUR",
        "--dataset-id STUDY",
    )
    return (
        (
            "Impute using the configured comparison reference:",
            command,
            (*shared, "--output-directory results/imputation"),
        ),
        (
            "Impute using a custom frequency reference and explicit handoff settings:",
            command,
            (
                *shared,
                "--imputation-af-reference reference/GRCh38_EUR.vcf.gz",
                "--imputation-af-info-tag EUR",
                "--imputation-maximum-af-difference 0.10",
                "--imputation-af-method median",
                "--imputation-sample-count-method median",
                "--imputation-info-score-method median",
                "--imputation-palindromic-action exclude",
                "--imputation-palindromic-maf-cutoff 0.40",
                "--output-directory results/imputation_custom_reference",
            ),
        ),
        (
            "Exclude indels and palindromic SNPs with MAF of at least 0.42 during re-harmonisation:",
            command,
            (
                *shared,
                "--remove-indels",
                "--remove-palindromic",
                "--palindromic-maf-min 0.42",
                "--output-directory results/imputation_variant_scope",
            ),
        ),
    )
