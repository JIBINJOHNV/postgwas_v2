"""Shared CLI options for Locus Analysis and its pipeline consumers."""

import argparse
from typing import get_args

from postgwas.config.models.modules.locus_analysis import LDClumpingMethod
from postgwas.core.errors import ConfigurationError


LOCUS_METHODS = get_args(LDClumpingMethod)


def expand_locus_method_selection(methods):
    """Expand the CLI shorthand before planning or resolving run settings."""
    selected = tuple(methods)
    if selected == ("all",):
        return LOCUS_METHODS
    if "all" in selected:
        raise ConfigurationError("Use --methods all on its own.")
    return selected


class _LocusMethodSelection(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        try:
            methods = expand_locus_method_selection(values)
        except ConfigurationError as exc:
            raise argparse.ArgumentError(self, str(exc)) from exc
        setattr(namespace, self.dest, list(methods))


def get_locus_analysis_parser(
    add_help=False, *, configuration=None, filtering_selected=False, pipeline=True,
):
    """Return YAML-backed locus analysis options without argparse defaults."""
    from postgwas.config import load_configuration
    from postgwas.core.ui import help_with_default
    from postgwas.modules.gcta_cojo.cli import get_gcta_cojo_selection_parser

    configuration = configuration or load_configuration()
    defaults = configuration.modules.locus_analysis
    parser = argparse.ArgumentParser(
        add_help=add_help,
        parents=[get_gcta_cojo_selection_parser(
            include_genome_build=False,
            include_reference_population=False,
            include_executable=False,
            reference_requirement=None,
        )],
    )
    selection = parser.add_argument_group("Method selection")
    selection.add_argument(
        "--methods",
        dest="clumping_methods",
        nargs="+",
        choices=(*LOCUS_METHODS, "all"),
        action=_LocusMethodSelection,
        metavar="METHOD",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Analyses to run: region selects one association per annotated LD "
            "block; standard performs two-stage r² clumping against the tabix "
            "LD reference; cojo-slct runs GCTA stepwise selection and groups "
            "the selected signals into physical loci. Use all on its own to run all three",
            " ".join(defaults.methods),
        ),
    )
    if pipeline:
        selection.add_argument(
            "--ld-block-annotation", choices=("reuse", "refresh"),
            default=argparse.SUPPRESS,
            help=help_with_default(
                "For region analysis, reuse the selected population's LD-block "
                "INFO tag. If the tag is absent, reuse annotates when a BED "
                "directory is supplied. Refresh always annotates and requires "
                "--ld-region-dir or its run configuration value",
                defaults.ld_block_annotation,
            ),
        )
    general = parser.add_argument_group("Locus Analysis")
    general.add_argument(
        "--lead-p", metavar="P", type=float, default=argparse.SUPPRESS,
        help=help_with_default(
            "P-value threshold for lead SNPs", defaults.lead_pvalue,
        ),
    )
    general.add_argument(
        "--candidate-p", metavar="P", type=float, default=argparse.SUPPRESS,
        help=help_with_default(
            "Maximum P-value for GWAS variants included as candidate SNPs",
            defaults.candidate_pvalue,
        ),
    )
    mhc_description = "Exclude the build-specific MHC interval before each selected analysis"
    mhc_default = defaults.remove_mhc
    if filtering_selected:
        mhc_description = (
            "Set MHC exclusion for the filtering and downstream QC or clumping steps. "
            "Filtering coordinate overrides apply to filtering only"
        )
        mhc_default = (
            f"filtering {str(configuration.modules.filtering.remove_mhc).lower()}"
            f"; LD clumping {str(defaults.remove_mhc).lower()}"
        )
    general.add_argument(
        "--remove-mhc",
        action=argparse.BooleanOptionalAction,
        default=argparse.SUPPRESS,
        help=help_with_default(
            mhc_description, mhc_default,
        ),
    )

    standard = parser.add_argument_group("Standard r² clumping")
    standard.add_argument(
        "--ld-folder",
        metavar="PATH",
        default=argparse.SUPPRESS,
        # Deliberately unvalidated here. The directory is checked once, against
        # the resolved configuration, so the same message is reported whether
        # the value came from the command line or from YAML.
        help=(
            "Directory containing "
            "the configured LD manifest, variant inventories, and orientation-"
            "specific tabix-indexed files."
        ),
    )
    standard.add_argument(
        "--r2-clump", metavar="R2", type=float, default=argparse.SUPPRESS,
        help=help_with_default(
            "Minimum r² for defining independent significant SNPs",
            defaults.clump_r2,
        ),
    )
    standard.add_argument(
        "--r2-lead", metavar="R2", type=float, default=argparse.SUPPRESS,
        help=help_with_default(
            "Minimum r² for the second clumping step that defines lead SNPs",
            defaults.lead_r2,
        ),
    )
    standard.add_argument(
        "--ld-window-kb", dest="ld_window_kb", metavar="KB", type=int,
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Maximum distance from an index SNP for assigning LD partners",
            defaults.window_kb,
        ),
    )
    standard.add_argument(
        "--merge-dist", metavar="BP", type=int, default=argparse.SUPPRESS,
        help=help_with_default(
            "Maximum distance between independent-significant-SNP LD blocks "
            "that are merged into one genomic locus",
            defaults.merge_distance_bp,
        ),
    )
    standard.add_argument(
        "--missing-index-action",
        choices=("error", "warning_skip"),
        metavar="ACTION",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Action when a significant index SNP is absent from, allele-"
            "incompatible with, or below the configured MAF threshold of the "
            "LD-reference inventory. warning_skip excludes and audits the index; "
            "error stops the analysis. A verified index without LD pairs is "
            "always retained as self-only",
            defaults.missing_index_action,
        ),
    )
    standard.add_argument(
        "--missing-chromosome-action",
        choices=("error", "warning"),
        metavar="ACTION",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Action when a chromosome containing significant variants has no "
            "required LD, reverse-index, inventory, or tabix resource. warning "
            "skips that chromosome and records the excluded variant count; "
            "error stops the analysis",
            defaults.missing_chromosome_action,
        ),
    )
    cojo = parser.add_argument_group("GCTA-COJO physical locus definition")
    cojo.add_argument(
        "--cojo-merge-dist", type=int, metavar="BP",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Maximum consecutive distance between GCTA-selected signals "
            "grouped into one physical locus after model fitting",
            defaults.cojo.merge_distance_bp,
        ),
    )
    return parser
