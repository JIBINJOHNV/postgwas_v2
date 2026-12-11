"""Canonical registry of PostGWAS modules.

This is the only place where module descriptions, dependencies, parser
components, runner entry points, and required CLI inputs are declared.
References are strings so listing or planning modules does not import optional
analysis dependencies.
"""

from __future__ import annotations

from dataclasses import dataclass
from importlib import import_module
from typing import Callable, Iterable, Literal

from postgwas.core.errors import PipelinePlanningError


@dataclass(frozen=True)
class RequiredOption:
    dest: str
    flag: str
    config_path: str | None = None


@dataclass(frozen=True)
class ModuleSpec:
    name: str
    description: str
    cli_entrypoint: str | None = None
    command_name: str | None = None
    dependencies: tuple[str, ...] = ()
    parser_factories: tuple[str, ...] = ()
    genome_build_config_path: str | None = None
    pipeline_example_factory: str | None = None
    pipeline_title_factory: str | None = None
    pipeline_progress_factory: str | None = None
    pipeline_dependency_override_factory: str | None = None
    single_target_help_customizer: str | None = None
    pipeline_supplied_options: tuple[str, ...] = ()
    required_options: tuple[RequiredOption, ...] = ()
    preflight: str | None = None
    runner: str | None = None
    pipeline_enabled: bool = True
    unavailable_reason: str | None = None
    internal: bool = False
    pipeline_target: bool = True
    pipeline_group: bool = False
    owns_top_level_progress: bool = False
    owns_direct_progress: bool = False
    compact_file_validation: bool = False
    pipeline_output_name: str | None = None
    pipeline_outputs_at_root: bool = False
    direct_checkpoint: Literal[
        "orchestrated", "native", "not_applicable"
    ] = "orchestrated"
    direct_configuration_resolver: str | None = None
    # A complete resource inventory replaces recursive resource-root discovery.
    # The callback may report a preflight error and return its exit status.
    direct_input_discovery: str | None = None
    # Startup validation returns resolved executables or a reported exit status.
    direct_startup_validation: str | None = None


def _options(*names: str) -> tuple[RequiredOption, ...]:
    preferred_flags = {
        "dataset_id": "--dataset-id",
        "output_directory": "--output-directory",
        "genome_build": "--genome-build",
    }
    configuration_paths = {
        "dataset_id": "run.dataset_id",
        "output_directory": "run.output_directory",
    }
    return tuple(
        RequiredOption(
            name.replace("-", "_"),
            preferred_flags.get(name, "--" + name.replace("_", "-")),
            configuration_paths.get(name),
        )
        for name in names
    )


COMMON = (
    "postgwas.cli.compute:get_compute_parser",
    "postgwas.cli.common:get_inputvcf_parser",
    "postgwas.cli.common:get_common_out_parser",
)

PIPELINE_REQUIRED_OPTIONS = _options("vcf", "dataset_id", "output_directory")


def locus_reference_options(methods) -> tuple[RequiredOption, ...]:
    """Return the external reference inputs selected by each locus method."""
    options = {
        "region": RequiredOption(
            "ld_block_populations", "--ld-block-populations", "modules.ld_annotation.populations",
        ),
        "standard": RequiredOption(
            "ld_folder", "--ld-folder", "modules.locus_analysis.reference.directory",
        ),
        "cojo-slct": RequiredOption(
            "cojo_reference_prefix", "--cojo-reference-prefix",
            "modules.gcta_cojo.reference.prefix",
        ),
    }
    return tuple(options[method] for method in methods if method in options)


FINEMAP_REQUIRED_OPTIONS = PIPELINE_REQUIRED_OPTIONS + (
    *locus_reference_options(("standard",)),
    RequiredOption(
        "finemap_ld_reference",
        "--finemap-ld-reference",
        "modules.fine_mapping.input.ld_reference_prefix",
    ),
)
HERITABILITY_REQUIRED_OPTIONS = PIPELINE_REQUIRED_OPTIONS + _options(
    "merge_alleles", "ref_ld_chr", "w_ld_chr",
)
IMPUTATION_REQUIRED_OPTIONS = PIPELINE_REQUIRED_OPTIONS + (
    RequiredOption(
        "imputation_ld_reference",
        "--imputation-ld-reference",
        "modules.imputation.ld_reference_directory",
    ),
    RequiredOption(
        "resource_directory",
        "--resource-directory",
        "resources.root",
    ),
    RequiredOption(
        "genome_build",
        "--genome-build",
        "modules.imputation.genome_build",
    ),
)
MAGMA_REQUIRED_OPTIONS = PIPELINE_REQUIRED_OPTIONS + (
    RequiredOption(
        "magma_ld_reference",
        "--magma-ld-reference",
        "modules.magma.input.ld_reference_prefix",
    ),
    RequiredOption(
        "gene_location_file",
        "--gene-location-file",
        "modules.magma.input.gene_location_file",
    ),
)
KPOPS_REQUIRED_OPTIONS = PIPELINE_REQUIRED_OPTIONS + (
    RequiredOption(
        "kpops_gene_annotation_file",
        "--kpops-gene-annotation-file",
        "modules.kpops.gene_annotation_file",
    ),
    RequiredOption(
        "kernel_matrix_prefix",
        "--kernel-matrix-prefix",
        "modules.kpops.kernel_matrix_prefix",
    ),
    RequiredOption(
        "kpops_genome_build",
        "--kpops-genome-build",
        "modules.kpops.genome_build",
    ),
)
POPS_REQUIRED_OPTIONS = PIPELINE_REQUIRED_OPTIONS + (
    RequiredOption(
        "feature_matrix_prefix",
        "--feature-matrix-prefix",
        "modules.pops.feature_matrix_prefix",
    ),
    RequiredOption(
        "pops_gene_location_file",
        "--pops-gene-location-file",
        "modules.pops.gene_location_file",
    ),
    RequiredOption(
        "pops_genome_build",
        "--pops-genome-build",
        "modules.pops.genome_build",
    ),
)
GCTA_COJO_REQUIRED_OPTIONS = PIPELINE_REQUIRED_OPTIONS + (
    RequiredOption(
        "cojo_reference_prefix",
        "--cojo-reference-prefix",
        "modules.gcta_cojo.reference.prefix",
    ),
    RequiredOption(
        "genome_build",
        "--genome-build",
        "modules.gcta_cojo.genome_build",
    ),
    RequiredOption(
        "cojo_reference_population",
        "--cojo-reference-population",
        "modules.gcta_cojo.reference.population",
    ),
)
GCTA_GENE_REQUIRED_OPTIONS = PIPELINE_REQUIRED_OPTIONS + (
    RequiredOption(
        "gcta_reference_prefix",
        "--gcta-reference-prefix",
        "modules.gcta_gene.reference.prefix",
    ),
    RequiredOption(
        "genome_build",
        "--genome-build",
        "modules.gcta_gene.genome_build",
    ),
    RequiredOption(
        "gcta_reference_population",
        "--gcta-reference-population",
        "modules.gcta_gene.reference.population",
    ),
)
GENE_PROPERTY_REQUIRED_OPTIONS = PIPELINE_REQUIRED_OPTIONS + (
    RequiredOption(
        "covariates",
        "--covariates",
        "modules.gene_property.input.covariates_file",
    ),
)
FLAMES_REQUIRED_OPTIONS = PIPELINE_REQUIRED_OPTIONS + (
    RequiredOption(
        "annotation_resource_directory",
        "--flames-annotation-directory",
        "modules.flames.annotation_resource_directory",
    ),
)


MODULES = (
    ModuleSpec(
        "config",
        "Validate and inspect resolved PostGWAS configuration.",
        cli_entrypoint="postgwas.config.cli:main",
        pipeline_enabled=False,
        pipeline_target=False,
        unavailable_reason="configuration inspection is not an analysis pipeline step",
        direct_checkpoint="not_applicable",
    ),
    ModuleSpec(
        "resources",
        "Install and validate pinned reference bundles.",
        cli_entrypoint="postgwas.resources.cli:main",
        pipeline_enabled=False,
        pipeline_target=False,
        unavailable_reason="resource installation is not an analysis pipeline step",
        direct_checkpoint="not_applicable",
    ),
    ModuleSpec(
        "sample_sheet_generator",
        "Draft a harmonisation sample sheet and mapping-review reports.",
        cli_entrypoint="postgwas.modules.harmonisation.sample_sheet_generator:main",
        pipeline_enabled=False,
        pipeline_target=False,
        unavailable_reason="sample-sheet preparation is not an analysis pipeline step",
        direct_checkpoint="not_applicable",
    ),
    ModuleSpec(
        "harmonisation",
        "Standardise raw summary statistics and create GWAS-VCF artifacts.",
        cli_entrypoint="postgwas.modules.harmonisation.cli:main",
        compact_file_validation=True,
        direct_configuration_resolver="postgwas.modules.harmonisation.cli:resolve_harmonisation_configuration",
        direct_input_discovery="postgwas.modules.harmonisation.cli:harmonisation_checkpoint_inputs",
        direct_startup_validation="postgwas.modules.harmonisation.cli:validate_harmonisation_startup",
        pipeline_enabled=False,
        unavailable_reason="full-pipeline adapter is not implemented; use `postgwas harmonisation`",
    ),
    ModuleSpec(
        "sumstat_filter",
        "Filter summary statistics using explicit QC policies.",
        parser_factories=COMMON + (
            "postgwas.cli.common:get_common_sumstat_filter_parser",
        ),
        required_options=PIPELINE_REQUIRED_OPTIONS,
        preflight="postgwas.pipeline.preflight:preflight_sumstat_filter",
        runner="postgwas.pipeline.runners:run_sumstat_filter_runner",
        pipeline_output_name="filter_pre_imp",
    ),
    ModuleSpec(
        "post_imputation_filter",
        "Apply the configured QC policy after imputation.",
        dependencies=("imputation",),
        parser_factories=COMMON + (
            "postgwas.cli.common:get_common_sumstat_filter_parser",
        ),
        required_options=PIPELINE_REQUIRED_OPTIONS,
        preflight=(
            "postgwas.pipeline.preflight:preflight_post_imputation_filter"
        ),
        runner="postgwas.pipeline.runners:run_sumstat_filter_runner",
        internal=True,
        pipeline_output_name="filter_post_imp",
    ),
    ModuleSpec(
        "annot_ldblock",
        "Annotate variants with population-specific LD blocks.",
        pipeline_example_factory="postgwas.modules.ld_annotation.cli:get_ld_annotation_pipeline_examples",
        parser_factories=COMMON + (
            "postgwas.cli.common:get_annot_ldblock_parser",
        ),
        required_options=PIPELINE_REQUIRED_OPTIONS + (
            RequiredOption(
                "ld_region_dir",
                "--ld-region-dir",
                "modules.ld_annotation.inputs.ld_region_dir",
            ),
        ),
        preflight=(
            "postgwas.modules.ld_annotation.service:preflight_ld_annotation"
        ),
        runner="postgwas.pipeline.runners:run_annot_ldblock_runner",
    ),
    ModuleSpec(
        "formatter",
        "Validate the GWAS-VCF and create the input tables required by the selected analyses.",
        cli_entrypoint="postgwas.modules.formatting.cli:main",
        parser_factories=COMMON + (
            "postgwas.cli.common:get_formatter_parser",
        ),
        required_options=PIPELINE_REQUIRED_OPTIONS,
        preflight="postgwas.pipeline.preflight:preflight_formatter",
        runner="postgwas.pipeline.runners:run_formatter_runner",
    ),
    ModuleSpec(
        "imputation",
        "Impute associations for unobserved variants and re-harmonise results.",
        dependencies=("formatter",),
        parser_factories=COMMON + (
            "postgwas.cli.common:get_common_imputation_parser",
            "postgwas.cli.common:get_imputation_population_parser",
            "postgwas.modules.imputation.cli:get_imputation_genome_build_parser",
        ),
        genome_build_config_path="modules.imputation.genome_build",
        pipeline_example_factory="postgwas.modules.imputation.cli:get_imputation_pipeline_examples",
        required_options=IMPUTATION_REQUIRED_OPTIONS,
        preflight=(
            "postgwas.modules.imputation.service:preflight_imputation_pipeline"
        ),
        runner="postgwas.pipeline.runners:run_imputation_runner",
    ),
    ModuleSpec(
        "locus_analysis",
        "Identify GWAS association signals and genomic loci.",
        pipeline_example_factory="postgwas.modules.locus_analysis.cli:get_ld_clumping_pipeline_examples",
        single_target_help_customizer=(
            "postgwas.modules.locus_analysis.cli:organize_locus_analysis_help"
        ),
        dependencies=("annot_ldblock",),
        parser_factories=COMMON + (
            "postgwas.cli.common:get_pipeline_genome_build_parser",
            "postgwas.cli.common:get_tabix_binary_parser",
            "postgwas.cli.common:get_ld_clumping_population_parser",
            "postgwas.modules.locus_analysis.arguments:get_locus_analysis_parser",
        ),
        genome_build_config_path="modules.locus_analysis.genome_build",
        pipeline_dependency_override_factory=(
            "postgwas.modules.locus_analysis.cli:"
            "get_ld_clumping_pipeline_dependency_overrides"
        ),
        required_options=PIPELINE_REQUIRED_OPTIONS,
        preflight="postgwas.modules.locus_analysis.service:preflight_ld_clumping",
        runner="postgwas.pipeline.runners:run_ld_clump_runner",
    ),
    ModuleSpec(
        "finemap",
        "Run SuSiE or FINEMAP fine-mapping.",
        cli_entrypoint="postgwas.modules.fine_mapping.cli:main",
        dependencies=("locus_analysis", "formatter"),
        parser_factories=COMMON + (
            "postgwas.modules.fine_mapping.arguments:get_finemap_common_parser",
            "postgwas.modules.fine_mapping.arguments:get_common_susie_arguments",
            "postgwas.modules.fine_mapping.arguments:get_common_finemap_finemap_arguments",
            "postgwas.cli.common:get_plink_binary_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.fine_mapping.cli:get_finemap_pipeline_examples"
        ),
        single_target_help_customizer=(
            "postgwas.modules.fine_mapping.cli:"
            "organize_finemap_pipeline_help"
        ),
        pipeline_supplied_options=("locus_file",),
        required_options=FINEMAP_REQUIRED_OPTIONS,
        preflight=(
            "postgwas.modules.fine_mapping.service:"
            "preflight_fine_mapping_pipeline"
        ),
        runner="postgwas.pipeline.runners:run_finemap_runner",
    ),
    ModuleSpec(
        "magma",
        "Run MAGMA gene and gene-set association analysis.",
        cli_entrypoint="postgwas.modules.magma.cli:main",
        dependencies=("formatter",),
        parser_factories=COMMON + (
            "postgwas.modules.magma.cli:get_magma_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.magma.cli:get_magma_pipeline_examples"
        ),
        pipeline_progress_factory=(
            "postgwas.modules.magma.reporting:magma_pipeline_progress_plan"
        ),
        pipeline_supplied_options=(
            "snp_location_file", "p_value_file", "variant_id_type",
        ),
        required_options=MAGMA_REQUIRED_OPTIONS,
        preflight="postgwas.modules.magma.service:preflight_magma_pipeline",
        runner="postgwas.pipeline.runners:run_magma_runner",
        direct_checkpoint="native",
    ),
    ModuleSpec(
        "gcta_cojo",
        "Run GCTA-COJO conditional, joint, or stepwise association analysis.",
        cli_entrypoint="postgwas.modules.gcta_cojo.cli:main",
        dependencies=("formatter",),
        parser_factories=COMMON + (
            "postgwas.modules.gcta_cojo.cli:get_gcta_cojo_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.gcta_cojo.cli:get_gcta_cojo_pipeline_examples"
        ),
        pipeline_title_factory=(
            "postgwas.modules.gcta_cojo.service:gcta_cojo_pipeline_title"
        ),
        pipeline_supplied_options=("gcta_cojo_input_file", "variant_id_type"),
        genome_build_config_path="modules.gcta_cojo.genome_build",
        required_options=GCTA_COJO_REQUIRED_OPTIONS,
        preflight=(
            "postgwas.modules.gcta_cojo.service:"
            "preflight_gcta_cojo_pipeline"
        ),
        runner="postgwas.pipeline.runners:run_gcta_cojo_runner",
        direct_checkpoint="native",
    ),
    ModuleSpec(
        "gcta_gene",
        "Run GCTA fastBAT gene/segment/set or mBAT-combo association analysis.",
        cli_entrypoint="postgwas.modules.gcta_gene.cli:main",
        dependencies=("formatter",),
        parser_factories=COMMON + (
            "postgwas.modules.gcta_gene.cli:get_gcta_gene_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.gcta_gene.cli:get_gcta_gene_pipeline_examples"
        ),
        pipeline_progress_factory=(
            "postgwas.modules.gcta_gene.stages:gcta_gene_pipeline_progress_plan"
        ),
        single_target_help_customizer=(
            "postgwas.modules.gcta_gene.cli:organize_gcta_gene_help"
        ),
        pipeline_supplied_options=("gcta_input_file",),
        genome_build_config_path="modules.gcta_gene.genome_build",
        required_options=GCTA_GENE_REQUIRED_OPTIONS,
        preflight=(
            "postgwas.modules.gcta_gene.service:"
            "preflight_gcta_gene_pipeline"
        ),
        runner="postgwas.pipeline.runners:run_gcta_gene_runner",
    ),
    ModuleSpec(
        "gene_property",
        "Run MAGMA gene-property analysis.",
        dependencies=("magma",),
        parser_factories=COMMON + (
            "postgwas.modules.gene_property.cli:get_gene_property_pipeline_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.gene_property.cli:"
            "get_gene_property_pipeline_examples"
        ),
        pipeline_progress_factory=(
            "postgwas.modules.gene_property.stages:"
            "gene_property_pipeline_progress_plan"
        ),
        single_target_help_customizer=(
            "postgwas.modules.gene_property.cli:"
            "customize_gene_property_only_pipeline_help"
        ),
        pipeline_supplied_options=("magma_gene_results_file",),
        required_options=GENE_PROPERTY_REQUIRED_OPTIONS,
        preflight=(
            "postgwas.modules.gene_property.service:preflight_gene_property_pipeline"
        ),
        runner="postgwas.pipeline.runners:run_gene_property_runner",
    ),
    ModuleSpec(
        "single_cell",
        "Identify GWAS-associated cell types using single-cell expression data.",
        cli_entrypoint="postgwas.modules.single_cell.cli:main",
        dependencies=("magma",),
        parser_factories=COMMON + (
            "postgwas.modules.gene_property.cli:get_magma_covar_gene_results_parser",
            "postgwas.modules.single_cell.cli:get_single_cell_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.single_cell.cli:get_single_cell_pipeline_examples"
        ),
        pipeline_supplied_options=(
            "magma_gene_results_file", "scdrs_magma_gene_results_file",
            "scdrs_gene_set_file", "scdrs_gene_set_source",
            "ldsc_celltype_sumstats_file", "ldsc_celltype_sumstats_source",
        ),
        required_options=PIPELINE_REQUIRED_OPTIONS,
        preflight=(
            "postgwas.modules.single_cell.service:preflight_single_cell_pipeline"
        ),
        runner="postgwas.pipeline.runners:run_single_cell_runner",
        direct_checkpoint="native",
    ),
    ModuleSpec(
        "pops",
        "Prioritise genes with PoPS.",
        cli_entrypoint="postgwas.modules.pops.cli:main",
        dependencies=("magma",),
        parser_factories=COMMON + (
            "postgwas.cli.common:get_common_pops_parser",
            "postgwas.modules.pops.cli:get_pops_pipeline_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.pops.cli:get_pops_pipeline_examples"
        ),
        single_target_help_customizer=(
            "postgwas.modules.pops.cli:organize_pops_help"
        ),
        pipeline_supplied_options=("magma_association_prefix",),
        required_options=POPS_REQUIRED_OPTIONS,
        preflight="postgwas.modules.pops.service:preflight_pops_pipeline",
        pipeline_progress_factory=(
            "postgwas.modules.pops.stages:pops_pipeline_progress_plan"
        ),
        runner="postgwas.pipeline.runners:run_pops_runner",
        owns_direct_progress=True,
    ),
    ModuleSpec(
        "kpops",
        "Prioritise genes with kernel-based K-POPS.",
        cli_entrypoint="postgwas.modules.kpops.cli:main",
        dependencies=("magma",),
        parser_factories=COMMON + (
            "postgwas.modules.kpops.cli:get_kpops_pipeline_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.kpops.cli:get_kpops_pipeline_examples"
        ),
        single_target_help_customizer=(
            "postgwas.modules.kpops.cli:organize_kpops_help"
        ),
        pipeline_supplied_options=("magma_association_prefix",),
        required_options=KPOPS_REQUIRED_OPTIONS,
        preflight="postgwas.modules.kpops.service:preflight_kpops_pipeline",
        runner="postgwas.pipeline.runners:run_kpops_runner",
        direct_checkpoint="native",
        owns_direct_progress=True,
    ),
    ModuleSpec(
        "caldera",
        "Prioritise causal genes with PoPS and fine-mapped credible sets.",
        cli_entrypoint="postgwas.modules.caldera.cli:main",
        dependencies=("pops", "finemap"),
        parser_factories=COMMON + (
            "postgwas.modules.caldera.cli:get_caldera_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.caldera.cli:get_caldera_pipeline_examples"
        ),
        single_target_help_customizer=(
            "postgwas.modules.caldera.cli:organize_caldera_help"
        ),
        pipeline_supplied_options=("pops_file", "credible_set_file"),
        required_options=PIPELINE_REQUIRED_OPTIONS,
        preflight="postgwas.modules.caldera.service:preflight_caldera_pipeline",
        runner="postgwas.pipeline.runners:run_caldera_runner",
        direct_checkpoint="native",
        owns_direct_progress=True,
    ),
    ModuleSpec(
        "flames",
        "Integrate fine-mapping, MAGMA, gene-property, and PoPS evidence.",
        cli_entrypoint="postgwas.modules.flames.cli:main",
        dependencies=("finemap", "gene_property", "pops"),
        parser_factories=COMMON + (
            "postgwas.cli.common:get_flames_common_parser",
            "postgwas.cli.common:get_tabix_binary_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.flames.cli:get_flames_pipeline_examples"
        ),
        required_options=FLAMES_REQUIRED_OPTIONS,
        preflight="postgwas.modules.flames.service:preflight_flames_pipeline",
        runner="postgwas.pipeline.runners:run_flames_runner",
        direct_checkpoint="native",
    ),
    ModuleSpec(
        "effector_genes",
        "Prioritise effector genes with CALDERA, FLAMES, or both.",
        dependencies=("caldera",),
        parser_factories=("postgwas.modules.effector_genes.cli:get_parser",),
        pipeline_dependency_override_factory=(
            "postgwas.modules.effector_genes.cli:method_dependencies"
        ),
        pipeline_example_factory="postgwas.modules.effector_genes.cli:get_pipeline_examples",
        pipeline_supplied_options=(
            "target_score_file", "target_covariates_file", "target_error_covariance_file",
        ),
        runner="postgwas.pipeline.runners:run_effector_genes_report",
        pipeline_group=True,
    ),
    ModuleSpec(
        "gene_scoring",
        "Compare gene prioritisation scores from PoPS and K-POPS.",
        dependencies=("pops",),
        parser_factories=("postgwas.modules.gene_scoring.cli:get_parser",),
        pipeline_dependency_override_factory=(
            "postgwas.modules.gene_scoring.cli:method_dependencies"
        ),
        pipeline_example_factory="postgwas.modules.gene_scoring.cli:get_pipeline_examples",
        pipeline_supplied_options=("target_score_file", "target_covariates_file", "target_error_covariance_file"),
        runner="postgwas.pipeline.runners:run_gene_scoring_report",
        pipeline_group=True,
    ),
    ModuleSpec(
        "gene_set_association",
        "Run positional MAGMA and fastBAT pathway association.",
        dependencies=("magma",),
        parser_factories=("postgwas.modules.gene_set_association.cli:get_parser",),
        pipeline_dependency_override_factory=(
            "postgwas.modules.gene_set_association.cli:method_dependencies"
        ),
        pipeline_example_factory="postgwas.modules.gene_set_association.cli:get_examples",
        pipeline_group=True,
    ),
    ModuleSpec(
        "gene_association",
        "Run selected MAGMA and GCTA gene association tests.",
        dependencies=("magma",),
        parser_factories=("postgwas.modules.gene_association.cli:get_method_parser",),
        pipeline_dependency_override_factory=(
            "postgwas.modules.gene_association.cli:method_dependencies"
        ),
        runner="postgwas.pipeline.runners:run_gene_association_report",
        pipeline_group=True,
    ),
    ModuleSpec(
        "hdl",
        "Estimate SNP heritability with HDL.h2.",
        dependencies=("formatter",),
        parser_factories=("postgwas.modules.trait_architecture.hdl:get_parser",),
        required_options=(
            RequiredOption("hdl_ld_directory", "--hdl-ld-directory",
                           "modules.trait_architecture.hdl.ld_directory"),
            RequiredOption("hdl_reference_n", "--hdl-reference-n",
                           "modules.trait_architecture.hdl.reference_n"),
        ),
        preflight="postgwas.modules.trait_architecture.hdl:preflight",
        runner="postgwas.modules.trait_architecture.hdl:run",
        internal=True,
    ),
    ModuleSpec(
        "sumher",
        "Estimate SNP heritability with LDAK SumHer.",
        dependencies=("formatter",),
        parser_factories=("postgwas.modules.trait_architecture.sumher:get_parser",),
        required_options=(
            RequiredOption("sumher_tagging_file", "--sumher-tagging-file",
                           "modules.trait_architecture.sumher.tagging_file"),
        ),
        preflight="postgwas.modules.trait_architecture.sumher:preflight",
        runner="postgwas.modules.trait_architecture.sumher:run",
        internal=True,
    ),
    ModuleSpec(
        "sbayess",
        "Estimate heritability and genetic architecture with GCTB SBayesS.",
        dependencies=("formatter",),
        parser_factories=("postgwas.modules.trait_architecture.sbayess:get_parser",),
        required_options=(
            RequiredOption("sbayess_ld_prefix", "--sbayess-ld-prefix",
                           "modules.trait_architecture.sbayess.ld_prefix"),
        ),
        preflight="postgwas.modules.trait_architecture.sbayess:preflight",
        runner="postgwas.modules.trait_architecture.sbayess:run",
        internal=True,
    ),
    ModuleSpec(
        "trait_architecture",
        "Estimate SNP heritability and characterize genetic effects.",
        parser_factories=(
            "postgwas.modules.trait_architecture.cli:get_method_parser",
        ),
        pipeline_dependency_override_factory=(
            "postgwas.modules.trait_architecture.cli:method_dependencies"
        ),
        pipeline_group=True,
        required_options=PIPELINE_REQUIRED_OPTIONS,
        runner="postgwas.modules.trait_architecture.reporting:run_report",
    ),
    ModuleSpec(
        "heritability",
        "Estimate SNP heritability with LDSC.",
        dependencies=("formatter",),
        parser_factories=COMMON + (
            "postgwas.cli.common:get_ldsc_pipeline_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.ldsc.cli:get_ldsc_pipeline_examples"
        ),
        required_options=HERITABILITY_REQUIRED_OPTIONS,
        preflight="postgwas.modules.ldsc.service:preflight_ldsc_pipeline",
        runner="postgwas.pipeline.runners:run_heritability_runner",
    ),
    ModuleSpec(
        "visualization",
        "Visualize GWAS association results with Manhattan and QQ plots.",
        parser_factories=COMMON + ("postgwas.cli.common:get_assoc_plot_parser",),
        required_options=PIPELINE_REQUIRED_OPTIONS,
        pipeline_example_factory=(
            "postgwas.modules.visualization.cli:get_visualization_pipeline_examples"
        ),
        preflight="postgwas.pipeline.preflight:preflight_visualization",
        runner="postgwas.pipeline.runners:run_visualization_runner",
        pipeline_outputs_at_root=True,
    ),
    ModuleSpec(
        "qc_summary",
        "Assess the summary-statistics GWAS-VCF and generate QC reports.",
        parser_factories=COMMON + (
            "postgwas.cli.common:sumstat_summary_arg_parser",
        ),
        required_options=PIPELINE_REQUIRED_OPTIONS,
        preflight="postgwas.pipeline.preflight:preflight_qc_summary",
        runner="postgwas.pipeline.runners:run_qc_summary_runner",
    ),
    ModuleSpec(
        "mixer",
        "Run single-trait MiXeR architecture and/or GSA gene-set analysis.",
        cli_entrypoint="postgwas.modules.mixer.cli:main",
        dependencies=("formatter",),
        parser_factories=COMMON + (
            "postgwas.cli.common:get_pipeline_genome_build_parser",
            "postgwas.modules.mixer.cli:get_mixer_parser",
        ),
        pipeline_example_factory=(
            "postgwas.modules.mixer.cli:get_mixer_pipeline_examples"
        ),
        genome_build_config_path="modules.mixer.genome_build",
        pipeline_supplied_options=("mixer_input_file",),
        required_options=PIPELINE_REQUIRED_OPTIONS,
        preflight="postgwas.modules.mixer.service:preflight_mixer_pipeline",
        runner="postgwas.pipeline.runners:run_mixer_runner",
    ),
    ModuleSpec(
        "allele_orientation",
        "Audit and repair allele orientation against a compatible reference.",
        pipeline_enabled=False,
        unavailable_reason="the prototype is not validated for pipeline use",
    ),
    ModuleSpec(
        "enrichment",
        "Run pathway and interaction enrichment analyses.",
        cli_entrypoint="postgwas.modules.enrichment.main:main",
        command_name="pathway_enrichment",
        pipeline_enabled=False,
        unavailable_reason="enrichment currently runs as a standalone terminal analysis",
    ),
    ModuleSpec(
        "pipeline",
        "Plan and execute a validated multi-module workflow.",
        cli_entrypoint="postgwas.pipeline.cli:main",
        pipeline_enabled=False,
        pipeline_target=False,
        unavailable_reason="the pipeline orchestrator cannot be selected as its own target",
        owns_top_level_progress=True,
        direct_checkpoint="not_applicable",
    ),
)


class ModuleRegistry:
    def __init__(self, specs: Iterable[ModuleSpec] = MODULES):
        self._specs = {}
        for spec in specs:
            if spec.name in self._specs:
                raise ValueError("Duplicate module registration: %s" % spec.name)
            self._specs[spec.name] = spec
        self._validate_dependencies()

    def _validate_dependencies(self) -> None:
        for spec in self._specs.values():
            unknown = [name for name in spec.dependencies if name not in self._specs]
            if unknown:
                raise ValueError("%s has unknown dependencies: %s" % (spec.name, ", ".join(unknown)))

    def names(self, include_internal: bool = False) -> tuple[str, ...]:
        return tuple(
            name
            for name, spec in self._specs.items()
            if spec.pipeline_target and (include_internal or not spec.internal)
        )

    def get(self, name: str) -> ModuleSpec:
        try:
            return self._specs[name]
        except KeyError as exc:
            choices = ", ".join(self.names())
            raise PipelinePlanningError(
                "Unknown module '%s'. Available modules: %s" % (name, choices)
            ) from exc

    def commands(self) -> dict[str, ModuleSpec]:
        return {
            (spec.command_name or spec.name): spec
            for spec in self._specs.values()
            if spec.cli_entrypoint and not spec.internal
        }

    def require_pipeline_enabled(self, name: str) -> ModuleSpec:
        spec = self.get(name)
        if not spec.pipeline_enabled or not (spec.runner or spec.pipeline_group):
            reason = spec.unavailable_reason or "no pipeline runner is registered"
            raise PipelinePlanningError("Module '%s' is unavailable in pipeline mode: %s" % (name, reason))
        return spec


def resolve_reference(reference: str) -> Callable:
    module_name, separator, attribute = reference.partition(":")
    if not separator or not module_name or not attribute:
        raise ValueError("Invalid callable reference: %r" % reference)
    return getattr(import_module(module_name), attribute)


REGISTRY = ModuleRegistry()
