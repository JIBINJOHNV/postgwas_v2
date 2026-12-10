"""Validated configuration and execution boundary for PRED-LD imputation."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

from postgwas.config import load_run_configuration_for_module
from postgwas.config.cli_overrides import explicit_overrides
from postgwas.core.execution.runtime import safe_thread_count, validate_dataset_identifier
from postgwas.core.paths import require_nonempty_file
from postgwas.core.preflight import (
    PipelinePreflightEvidence,
    PreflightFileIdentity,
    capture_preflight_file_identities,
    pipeline_preflight_evidence,
    require_pipeline_input_vcf,
    require_unchanged_preflight_files,
)
from postgwas.core.required_arguments import (
    RequiredArgument,
    require_resolved_arguments,
)
from postgwas.core.reference_resources import contained_resource_path
from postgwas.core.ui.progress import elapsed_progress
from postgwas.core.validation_reporting import register_file_validation_bundle
from postgwas.core.vcf import declared_vcf_metadata_values, read_vcf_header
from postgwas.modules.formatting.reference_identifiers import configure_required_variant_identifier_type
from postgwas.modules.harmonisation.cli import (
    harmonisation_executable_requirements,
    reharmonisation_override_paths,
    run_harmonisation,
)
from postgwas.modules.harmonisation.vcf_processing import require_binaries
from postgwas.modules.harmonisation.policies import (
    load_policies, published_output_builds, requires_liftover,
)
from postgwas.modules.harmonisation.resource_preflight import (
    preflight_resource_identities,
    resource_preflight_file_paths,
    validate_harmonisation_resource_maps,
)
from postgwas.modules.imputation.allele_frequency import SignedFrequencyReference
from postgwas.modules.imputation.reference_identifiers import inspect_top_ld_identifier_type
from postgwas.modules.imputation.reporting import write_imputation_run_report
from postgwas.modules.imputation.engines.pred_ld.pred_ld_runner import (
    pred_ld_report_sources,
    pred_ld_script_path,
    process_pred_ld_results_all_parallel,
    run_pred_ld_parallel,
    validate_pred_ld_reference,
)


@dataclass(frozen=True)
class PredLDPipelineResources:
    """External PRED-LD and harmonisation resources validated before formatting."""

    configuration: Any
    reference_directory: Path
    reference_files: tuple[Path, ...]
    pred_ld_script: Path
    harmonisation_executables: Mapping[str, str]
    resource_root: Path
    file_identities: tuple[PreflightFileIdentity, ...]
    signed_frequency_reference: SignedFrequencyReference
    support_files: tuple[Path, ...] = ()
    explicit_af_inputs: tuple[Path, ...] = ()


def resolve_imputation_configuration(args):
    """Resolve canonical YAML and only explicitly supplied CLI overrides."""
    module_overrides = explicit_overrides(args, {
        "imputation_engine": "engine",
        "imputation_ld_reference": "ld_reference_directory",
        "genome_build": "genome_build",
        "population": "population",
        "imputation_r2_threshold": "engines.pred_ld.minimum_r2",
        "imputation_minimum_maf": "engines.pred_ld.minimum_maf",
        "imputation_af_method": "allele_frequency.method",
        "imputation_af_reference": "allele_frequency.reference_vcf",
        "imputation_af_info_tag": "allele_frequency.reference_info_tag",
        "imputation_maximum_af_difference": "allele_frequency.maximum_difference",
        "imputation_sample_count_method": "sample_counts.method",
        "imputation_info_score_method": "info_score.method",
        "imputation_palindromic_action": "palindromic_action",
        "imputation_palindromic_maf_cutoff": "palindromic_maf_cutoff",
        "ref": "engines.pred_ld.mode",
        "corr_method": "engines.pred_ld.correlation_method",
        **reharmonisation_override_paths(),
    })
    global_overrides = explicit_overrides(args, {
        "dataset_id": "run.dataset_id",
        "output_directory": "run.output_directory",
        "resource_directory": "resources.root",
        "threads": "execution.threads",
        "memory_gb": "execution.memory_gb",
        "seed": "execution.random_seed",
        "resume": "run.resume",
        "overwrite": "run.overwrite",
    })
    return load_run_configuration_for_module(
        "imputation",
        getattr(args, "run_config", None),
        module_overrides=module_overrides,
        global_overrides=global_overrides,
    )


def _require_imputation_arguments(configuration) -> None:
    """Report every independently missing resolved imputation value together."""
    module = configuration.modules.imputation
    requirements = [
        RequiredArgument("--dataset-id", "run.dataset_id", configuration.run.dataset_id),
        RequiredArgument(
            "--imputation-ld-reference",
            "modules.imputation.ld_reference_directory",
            module.ld_reference_directory,
        ),
        RequiredArgument(
            "--genome-build",
            "modules.imputation.genome_build",
            module.genome_build,
        ),
        RequiredArgument(
            "--resource-directory",
            "resources.root",
            configuration.resources.root,
        ),
    ]
    af = module.allele_frequency
    if af.reference_vcf is not None:
        requirements.append(RequiredArgument(
            "--imputation-af-info-tag", "modules.imputation.allele_frequency.reference_info_tag",
            af.reference_info_tag,
        ))
    if af.reference_info_tag is not None:
        requirements.append(RequiredArgument(
            "--imputation-af-reference", "modules.imputation.allele_frequency.reference_vcf",
            af.reference_vcf,
        ))
    require_resolved_arguments(requirements)
    validate_dataset_identifier(configuration.run.dataset_id, label="--dataset-id (run.dataset_id)")


def _validate_signed_frequency_reference(configuration, resource_root, bcftools):
    module = configuration.modules.imputation
    af = module.allele_frequency
    harmonisation = configuration.modules.harmonisation
    qc = configuration.modules.qc_summary
    population = module.population.value
    comparison = harmonisation.comparison_af
    if population != comparison.column or comparison.column != qc.reference_af_column:
        raise ValueError(
            "Signed-LD AF requires --population, modules.harmonisation.comparison_af.column, "
            "and modules.qc_summary.reference_af_column to identify the same population."
        )
    if harmonisation.eaf_replacement_file is not None:
        raise ValueError(
            "Signed-LD AF is incompatible with modules.harmonisation.eaf_replacement_file. "
            "Use the computed study-donor AF for the harmonisation handoff."
        )
    build = module.genome_build.value
    chromosomes = configuration.modules.formatting.chromosomes
    vcf_config = harmonisation.vcf_processing.model_dump()
    if af.reference_vcf is None:
        column, source = comparison.column, comparison.source
        paths = {
            chromosome: contained_resource_path(
                resource_root, harmonisation.resource_layout.comparison_af.format(
                    build=build, source=source, chromosome=chromosome,
                ),
                label="comparison AF VCF", root_label="PostGWAS resource directory",
            )
            for chromosome in chromosomes
        }
    else:
        label = "--imputation-af-reference (modules.imputation.allele_frequency.reference_vcf)"
        if not af.reference_vcf.name.endswith(".vcf.gz"):
            raise ValueError(f"Invalid argument {label}: provide a bgzip-compressed, indexed .vcf.gz file.")
        path = require_nonempty_file(af.reference_vcf, label)
        column, source = af.reference_info_tag, path.name
        named_populations = {item.value for item in type(module.population)}
        if column in named_populations and column != population:
            raise ValueError(
                f"Invalid argument --imputation-af-info-tag: INFO/{column} "
                f"does not match the selected --population {population}."
            )
        paths = dict.fromkeys(chromosomes, path)
    vcf_config["external_frequency_columns"] = [f"INFO/{column}"]
    resource_maps = {
        chromosome: {"default_comparison_af_file": str(path)} for chromosome, path in paths.items()
    }
    validation = validate_harmonisation_resource_maps(
        resource_maps,
        grch_version=build, bcftools=bcftools, vcf_config=vcf_config,
        default_eaf_colmap={}, external_eaf_colmap={}, external_info_colmap={},
        policies=load_policies(harmonisation.policies), require_default_eaf=False,
        resource_keys=("default_comparison_af_file",), validate_frequency_semantics=False,
        summarise_resources=False,
    )
    if set(validation["chromosomes"]) != set(paths):
        raise ValueError("Signed-LD AF requires a validated comparison reference for every selected chromosome.")
    identities = preflight_resource_identities(validation)
    if af.reference_vcf is not None:
        build_key = vcf_config["genome_build_header"].removeprefix("##").split("=", 1)[0]
        header = read_vcf_header(path, bcftools, error_type=ValueError)
        declared_build = declared_vcf_metadata_values(header, [build_key]).get(build_key)
        if declared_build is not None and declared_build != build:
            raise ValueError(f"Invalid argument {label}: the VCF declares {declared_build}, expected {build}.")
        dependencies = resource_preflight_file_paths(resource_maps, include_alternate_indexes=True)
        validated_paths = {identity.path for identity in identities}
        identities += capture_preflight_file_identities(
            (dependency for dependency in dependencies if dependency.resolve() not in validated_paths),
            label="Imputation AF reference index",
        )
    reference = SignedFrequencyReference(
        paths=paths, column=column, population=population,
        maximum_difference=af.resolve_maximum_difference(
            qc.rules.maximum_af_difference,
        ),
        bcftools=bcftools, source=source, genome_build=build,
        handoff_file=module.allele_frequency.signed_ld_handoff_file,
        handoff_af_column=module.allele_frequency.signed_ld_handoff_af_column,
    )
    return reference, identities


def _validate_imputation_resources(configuration) -> PredLDPipelineResources:
    """Validate exact PRED-LD files and downstream harmonisation executables."""
    module = configuration.modules.imputation
    _require_imputation_arguments(configuration)
    harmonisation = configuration.modules.harmonisation
    policies = load_policies(harmonisation.policies)
    build = module.genome_build.value
    target_build = harmonisation.vcf_processing.target_builds[build]
    if build not in published_output_builds(policies, build, target_build):
        raise ValueError(
            "Invalid argument --output-builds. Post-imputation harmonisation "
            "must publish the pipeline input build %s." % build
        )
    resource_root = Path(configuration.resources.root).expanduser().resolve()
    if not resource_root.is_dir():
        raise ValueError(
            "PostGWAS resource directory does not exist or is not a directory: %s"
            % resource_root
        )
    pred_ld = module.engines.pred_ld
    safe_thread_count(
        configuration.execution.threads,
        pred_ld.memory_gb_per_worker,
        available_ram_gb=configuration.execution.memory_gb,
        enforce_memory_budget=True,
        reporter=None,
    )
    reference_directory, reference_files = validate_pred_ld_reference(
        module.ld_reference_directory,
        population=module.population.value,
        chromosomes=configuration.modules.formatting.chromosomes,
        mode=pred_ld.mode,
        subdirectory_template=pred_ld.reference_subdirectory_template,
        file_template=pred_ld.reference_file_template,
        file_kinds=pred_ld.reference_file_kinds,
    )
    script = pred_ld_script_path()
    executables = require_binaries(
        harmonisation_executable_requirements(configuration),
        plugins=(configuration.modules.harmonisation.vcf_processing.liftover_plugin,)
        if requires_liftover(policies, build) else (),
    )
    support_files = [script, script.with_name("pred_ld.py"), script.with_name("pred_ld_functions.py")]
    support_files.extend(
        Path(value).expanduser().resolve()
        for value in executables.values()
        if Path(value).expanduser().is_file()
    )
    signed_reference, signed_identities = _validate_signed_frequency_reference(
        configuration, resource_root, executables["bcftools"],
    )
    return PredLDPipelineResources(
        configuration=configuration,
        reference_directory=reference_directory,
        reference_files=reference_files,
        pred_ld_script=script,
        harmonisation_executables=executables,
        resource_root=resource_root,
        file_identities=signed_identities + capture_preflight_file_identities(
            (*reference_files, *support_files),
            label="PRED-LD resource",
        ),
        signed_frequency_reference=signed_reference,
        support_files=tuple(support_files),
        explicit_af_inputs=(
            tuple(identity.path for identity in signed_identities)
            if module.allele_frequency.reference_vcf is not None else ()
        ),
    )


def preflight_imputation_pipeline(
    args,
    *,
    preflight_evidence=None,
) -> PipelinePreflightEvidence:
    """Validate the entry VCF and imputation resources before formatting."""
    entry_vcf = require_pipeline_input_vcf(preflight_evidence)
    configuration = resolve_imputation_configuration(args)
    module = configuration.modules.imputation
    _require_imputation_arguments(configuration)
    observed_build = str(entry_vcf["harmonised"]["genome_build"])
    configured_build = module.genome_build.value
    if configured_build != observed_build:
        raise ValueError(
            "The harmonised GWAS-VCF declares genome build %s, but the PRED-LD "
            "reference is declared as %s. Summary-statistic positions and the "
            "LD reference must use the same build."
            % (observed_build, configured_build)
        )
    resources = _validate_imputation_resources(configuration)
    identifier_type = _configure_imputation_variant_identifiers(args, configuration, resources)
    _register_imputation_preflight_summary(resources, identifier_type)
    return pipeline_preflight_evidence(
        "imputation",
        preflight_evidence,
        resources=resources,
        checkpoint_inputs=resources.explicit_af_inputs,
        deferred_checks=(
            "Validate the formatter-created per-chromosome PRED-LD tables.",
            "Validate imputed outputs and their exact input-dependent "
            "harmonisation reference maps before post-imputation workers start.",
        ),
    )


def _configure_imputation_variant_identifiers(args, configuration, resources):
    """Bind the PRED-LD formatter target to the convention used by its panel."""
    module = configuration.modules.imputation
    formatting = configuration.modules.formatting
    pred_ld = module.engines.pred_ld
    population = module.population.value
    panel = resources.reference_directory / pred_ld.reference_subdirectory_template.format(
        mode=pred_ld.mode, population=population,
    )
    conventions = {}
    for chromosome in formatting.chromosomes:
        file = panel / pred_ld.reference_file_template.format(
            population=population, chromosome=chromosome, kind="info_annotation",
        )
        conventions[chromosome] = inspect_top_ld_identifier_type(
            file, chromosome, formatting.variant_identifiers,
            pred_ld.reference_identifier_sample_rows,
        )
    if len(set(conventions.values())) != 1:
        details = ", ".join(
            "chr%s=%s" % item for item in conventions.items()
        )
        raise ValueError(
            "PRED-LD chromosome annotations use different identifier "
            "conventions (%s). Supply a panel with one convention." % details
        )
    identifier_type = next(iter(conventions.values()))
    configure_required_variant_identifier_type(
        args, formatting, consumer="PRED-LD TOP-LD reference",
        formatter_target="pred_ld", required_type=identifier_type,
        respect_global=False,
    )
    return identifier_type


def _register_imputation_preflight_summary(resources, identifier_type):
    configuration = resources.configuration
    module = configuration.modules.imputation
    count = len(configuration.modules.formatting.chromosomes)
    chromosome_label = "chromosome" if count == 1 else "chromosomes"
    comparisons = tuple(dict.fromkeys(resources.signed_frequency_reference.paths.values()))
    register_file_validation_bundle(
        (*resources.reference_files, *comparisons, *resources.support_files),
        "PRED-LD chromosome reference bundle",
        (
            ("info", "validation_scope",
             f"{module.genome_build.value} / {module.population.value} · {count} {chromosome_label}"),
            ("success", "pred_ld_preflight_resources",
             f"TOP-LD: {len(resources.reference_files)} files checked (sampled IDs: {identifier_type})"
             f" · AF references: {len(comparisons)} indexed VCFs checked · Required tools found"),
        ),
        covered_checks=(
            "configured header columns", "at least one data record", "sampled identifier convention",
            "command invocation", "harmonisation.vcf_index", "harmonisation.vcf_header",
        ),
        covered_metric_keys=("columns", "identifier_type", "sampled_rows", "command", "purpose"),
        availability_paths=resources.support_files,
    )


def _imputation_pipeline_execution_configuration(args, resources):
    """Retain preflight settings while applying generated input and stage paths."""
    module = resources.configuration.modules.imputation.model_copy(update={
        "input_directory": Path(args.pred_ld_input_directory).expanduser().resolve(),
    })
    run = resources.configuration.run.model_copy(update={
        "output_directory": Path(args.output_directory).expanduser().resolve(),
    })
    modules = resources.configuration.modules.model_copy(update={
        "imputation": module,
    })
    return resources.configuration.model_copy(
        update={"run": run, "modules": modules},
        deep=True,
    )


def _restore_argument(args, name: str, existed: bool, value) -> None:
    if existed:
        setattr(args, name, value)
    elif hasattr(args, name):
        delattr(args, name)


def run_imputation(
    args, *, pipeline_resources: PredLDPipelineResources,
    formatter_result: Mapping[str, Any] | None = None, input_vcf_records: int | None = None,
):
    """Impute the pipeline-formatted inputs and re-harmonise the result."""
    resources = pipeline_resources
    configuration = _imputation_pipeline_execution_configuration(args, resources)
    require_unchanged_preflight_files(
        resources.file_identities,
        label="PRED-LD resource",
    )

    module = configuration.modules.imputation
    pred_ld = module.engines.pred_ld
    dataset_id = configuration.run.dataset_id
    output_directory = Path(configuration.run.output_directory).expanduser().resolve()
    input_directory = Path(module.input_directory).expanduser().resolve()
    if not input_directory.is_dir():
        raise ValueError(
            "PRED-LD input directory does not exist: %s" % input_directory
        )
    run_pred_ld_parallel(
        predld_input_dir=str(input_directory),
        pred_ld_ref=str(resources.reference_directory),
        output_folder=str(output_directory),
        output_prefix=dataset_id,
        chromosomes=configuration.modules.formatting.chromosomes,
        r2threshold=pred_ld.minimum_r2,
        maf=pred_ld.minimum_maf,
        population=module.population.value,
        ref=pred_ld.mode,
        threads=configuration.execution.threads,
        memory_gb=configuration.execution.memory_gb,
        pred_ld_script=resources.pred_ld_script,
        python_executable=resources.harmonisation_executables["python"],
        memory_gb_per_worker=pred_ld.memory_gb_per_worker,
        free_memory_threshold_gb=pred_ld.free_memory_threshold_gb,
        free_memory_threshold_fraction=(
            pred_ld.free_memory_threshold_fraction
        ),
        memory_poll_seconds=pred_ld.memory_poll_seconds,
        worker_poll_seconds=pred_ld.worker_poll_seconds,
        large_chromosomes=pred_ld.large_chromosomes,
        preferred_chromosome_order=pred_ld.preferred_chromosome_order,
    )
    imputed_dataset_id = dataset_id + pred_ld.imputed_dataset_suffix
    with elapsed_progress(
        "Consolidate PRED-LD chromosome results",
        "PRED-LD results ready for re-harmonisation",
    ):
        combined, correlations, sample_sheet_path = process_pred_ld_results_all_parallel(
            folder_path=str(output_directory),
            output_path=str(output_directory),
            output_prefix=dataset_id,
            harmonised_dataset_id=imputed_dataset_id,
            corr_method=pred_ld.correlation_method,
            overlap_comparison=pred_ld.overlap_comparison,
            threads=configuration.execution.threads,
            signed_frequency_reference=resources.signed_frequency_reference,
            af_method=module.allele_frequency.method,
            sample_count_method=module.sample_counts.method,
            info_score_method=module.info_score.method,
            palindromic_action=module.palindromic_action,
            palindromic_maf_cutoff=module.palindromic_maf_cutoff,
        )

    harmonised_output = (
        output_directory.parent / module.post_harmonisation_directory
    ).resolve()
    harmonisation_run = configuration.run.model_copy(update={
        "dataset_id": imputed_dataset_id,
        "output_directory": harmonised_output,
    })
    harmonisation_configuration = configuration.model_copy(
        update={"run": harmonisation_run}, deep=True,
    )
    saved = {
        name: (hasattr(args, name), getattr(args, name, None))
        for name in ("sample_sheet", "dataset_id", "output_directory")
    }
    try:
        args.sample_sheet = sample_sheet_path
        args.dataset_id = imputed_dataset_id
        args.output_directory = str(harmonised_output)
        harmonisation_results = run_harmonisation(
            args,
            configuration=harmonisation_configuration,
            resolved_executables=resources.harmonisation_executables,
        )
    finally:
        for name, (existed, value) in saved.items():
            _restore_argument(args, name, existed, value)

    outputs = harmonisation_results.get(imputed_dataset_id)
    if not isinstance(outputs, dict):
        raise RuntimeError(
            "Post-imputation harmonisation did not return results for dataset %r"
            % imputed_dataset_id
        )
    with Path(sample_sheet_path).open(encoding="utf-8", newline="") as stream:
        sample = next(csv.DictReader(stream))
    files = pred_ld_report_sources(output_directory, dataset_id)
    if getattr(args, "vcf", None):
        files["Input GWAS-VCF"] = Path(args.vcf)
    files["PRED-LD input summary statistics"] = input_directory
    files["Re-harmonisation handoff"] = Path(sample["input_file"])
    files["Generated sample sheet"] = Path(sample_sheet_path)
    signed_reference = resources.signed_frequency_reference
    if module.allele_frequency.reference_vcf is not None:
        files["Imputation AF reference VCF"] = next(iter(signed_reference.paths.values()))
    with elapsed_progress("Prepare imputation run report", "Imputation HTML and CSV reports ready"):
        reports = write_imputation_run_report(
            output_directory=output_directory,
            basename=module.report_basename,
            dataset_id=dataset_id,
            input_build=module.genome_build.value,
            target_builds=tuple(
                build for build in configuration.modules.harmonisation.vcf_processing.target_builds
                if build in outputs
            ),
            combined=combined,
            correlations=correlations,
            outputs=outputs,
            files=files,
            case_control=sample["trait_type"] == "case_control",
            settings={
                "Engine": module.engine, "Reference mode": pred_ld.mode,
                "LD reference": str(resources.reference_directory),
                "AF reference": signed_reference.source,
                "AF INFO tag": signed_reference.column,
                "Population": signed_reference.population,
                "Maximum AF difference": signed_reference.maximum_difference,
                "AF difference report breakpoints": module.allele_frequency.report_difference_breakpoints,
                "Minimum LD r²": pred_ld.minimum_r2, "Minimum reference MAF": pred_ld.minimum_maf,
                "AF method": module.allele_frequency.method,
                "Sample count method": module.sample_counts.method,
                "INFO method": module.info_score.method,
                "Correlation method": pred_ld.correlation_method,
                "Overlap minimum observed AF": pred_ld.overlap_comparison.minimum_observed_af,
                "Overlap maximum palindromic MAF": pred_ld.overlap_comparison.maximum_palindromic_maf,
            },
            formatter_result=formatter_result,
            input_vcf_records=input_vcf_records,
        )
    outputs.update(reports)
    return outputs


__all__ = [
    "PredLDPipelineResources",
    "preflight_imputation_pipeline",
    "resolve_imputation_configuration",
    "run_imputation",
]
