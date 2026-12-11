#!/usr/bin/env python3
"""Command-line options and workflow examples for Locus Analysis."""

from __future__ import annotations

import argparse
from collections.abc import Sequence
import sys

from postgwas.cli.common import (
    get_common_out_parser,
    get_inputvcf_parser,
    get_ld_clumping_genome_build_parser,
    get_ld_clumping_population_parser,
    get_tabix_binary_parser,
)
from postgwas.cli.compute import get_compute_parser
from postgwas.core.errors import ConfigurationError
from postgwas.core.ui import (
    AlignedRichHelpFormatter,
    cli_option_values,
    format_cli_examples,
    mark_cli_required_help,
)


from postgwas.modules.locus_analysis.arguments import (
    expand_locus_method_selection,
    get_locus_analysis_parser,
)


def resolve_locus_methods(arguments: Sequence[str], configuration) -> tuple[str, ...]:
    return expand_locus_method_selection(cli_option_values(arguments, "--methods")) or tuple(
        configuration.modules.locus_analysis.methods
    )


def get_ld_clumping_pipeline_dependency_overrides(
    arguments: Sequence[str], configuration,
) -> dict[str, tuple[str, ...]]:
    """Resolve method-specific pipeline prerequisites for LD clumping.

    Annotated LD blocks are consumed only by ``region``. COJO consumes the
    formatter's GCTA table, while standard clumping reads the harmonised VCF
    and indexed LD reference directly.
    """
    methods = resolve_locus_methods(arguments, configuration)
    dependencies = []
    if "region" in methods:
        dependencies.append("annot_ldblock")
    if "cojo-slct" in methods:
        dependencies.append("formatter")
    return {"locus_analysis": tuple(dependencies)}


def organize_locus_analysis_help(parser: argparse.ArgumentParser) -> None:
    """Put the method selector ahead of general run options."""
    parser._action_groups.sort(key=lambda group: group.title != "Method selection")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="postgwas locus_analysis",
        usage=(
            "postgwas locus_analysis --vcf PATH "
            "[--ld-folder PATH | --cojo-reference-prefix PREFIX] [options]"
        ),
        description=(
            "Identify association signals using annotated LD blocks, a "
            "manifest-validated bidirectional population LD reference, GCTA-COJO "
            "stepwise selection with physical locus grouping, or a configured "
            "combination."
        ),
        epilog=format_cli_examples(
            (
                "Run both configured analyses (the packaged default):",
                "postgwas locus_analysis",
                (
                    "--vcf study_ldblock.vcf.gz",
                    "--ld-folder reference/ld",
                    "--genome-build GRCh37",
                    "--population EUR",
                    "--dataset-id STUDY",
                    "--output-directory results",
                ),
            ),
            (
                "Run only annotated-region pruning:",
                "postgwas locus_analysis",
                (
                    "--vcf study_ldblock.vcf.gz",
                    "--methods region",
                    "--genome-build GRCh37",
                    "--population EUR",
                    "--dataset-id STUDY",
                    "--output-directory results",
                ),
            ),
            (
                "Run only standard r² clumping:",
                "postgwas locus_analysis",
                (
                    "--vcf study.vcf.gz",
                    "--methods standard",
                    "--ld-folder reference/ld",
                    "--genome-build GRCh37",
                    "--population EUR",
                    "--dataset-id STUDY",
                    "--output-directory results",
                ),
            ),
            (
                "Run GCTA-COJO stepwise selection and 250 kb locus grouping:",
                "postgwas locus_analysis",
                (
                    "--vcf study.vcf.gz",
                    "--methods cojo-slct",
                    "--cojo-reference-prefix reference/EUR_plink",
                    "--genome-build GRCh37",
                    "--population EUR",
                    "--dataset-id STUDY",
                    "--output-directory results",
                ),
            ),
            (
                "Export a reusable LD-clumping configuration:",
                "postgwas config export",
                ("--module locus_analysis", "--style full", "--output locus_analysis.yaml"),
            ),
        ),
        formatter_class=AlignedRichHelpFormatter,
        parents=[
            get_compute_parser(),
            get_tabix_binary_parser(),
            get_inputvcf_parser(),
            get_common_out_parser(),
            get_ld_clumping_genome_build_parser(),
            get_ld_clumping_population_parser(),
            get_locus_analysis_parser(add_help=False),
        ],
    )
    parser.add_argument(
        "--run-config",
        metavar="PATH",
        default=argparse.SUPPRESS,
        help=(
            "YAML file containing LD-clumping settings or a complete PostGWAS "
            "run configuration."
        ),
    )
    mark_cli_required_help(
        parser, ("vcf", "dataset_id", "output_directory"),
    )
    organize_locus_analysis_help(parser)
    return parser


def main() -> int:
    parser = build_parser()
    if len(sys.argv) == 1:
        parser.print_help()
        return 0
    args = parser.parse_args()
    from postgwas.modules.locus_analysis.service import (
        resolve_ld_clumping_configuration,
        run_ld_clump_direct,
    )

    try:
        configuration = resolve_ld_clumping_configuration(args)
        run_ld_clump_direct(args, configuration=configuration)
    except ConfigurationError as exc:
        # LDClumpingError derives from ConfigurationError, so preflight and
        # missing-argument failures report cleanly instead of as a traceback.
        parser.error(str(exc))
    return 0


__all__ = [
    "build_parser",
    "get_ld_clumping_pipeline_dependency_overrides",
    "main",
]


def get_ld_clumping_pipeline_examples():
    region_reference = ("--ld-region-dir reference/ld_blocks", "--ld-block-populations EUR")
    standard_reference = ("--ld-folder reference/pairwise_ld",)
    cojo_reference = ("--cojo-reference-prefix reference/EUR_plink",)
    return tuple(
        (
            label,
            "postgwas pipeline",
            (
                f"--methods {methods}",
                "--modules locus_analysis",
                "--vcf study.vcf.gz",
                *references,
                "--genome-build GRCh37",
                "--population EUR",
                "--dataset-id STUDY",
                "--output-directory results",
            ),
        )
        for label, methods, references in (
            ("Run region-based pruning:", "region", region_reference),
            ("Run standard r² clumping:", "standard", standard_reference),
            ("Run GCTA-COJO selection:", "cojo-slct", cojo_reference),
            ("Run region and standard clumping:", "region standard", (*region_reference, *standard_reference)),
            (
                "Run all three locus analysis methods:",
                "all",
                (*region_reference, *standard_reference, *cojo_reference),
            ),
        )
    )
