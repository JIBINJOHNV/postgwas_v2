#!/usr/bin/env python3
"""
PostGWAS — Pipeline CLI (v52, Error Deduplication Fix)

Changes:
• FIX: Groups missing arguments to prevent duplicate error messages.
  (e.g., reports '--vcf' once, listing all modules that need it).
"""

import argparse
from collections.abc import Collection
from pathlib import Path
import sys
import time

from rich.console import Console
from rich.table import Table

from postgwas.cli.compute import get_compute_parser, resolve_compute_args
from postgwas.config import load_configuration
from postgwas.config.cli_overrides import get_dotted, variant_qc_policy_override_paths
from postgwas.config.models.modules.single_cell import (
    SINGLE_CELL_TOOLS,
    single_cell_pipeline_dependencies,
)
from postgwas.core.errors import (
    ConfigurationError,
    MissingRequiredArgumentsError,
    ModuleExecutionError,
    PipelinePlanningError,
)
from postgwas.core.input_validation import (
    InputValidationSession,
    current_validation_session,
    record_file_validation,
    validation_scope,
)
from postgwas.core.required_arguments import (
    RequiredArgument,
    require_resolved_arguments,
)
from postgwas.core.paths import resolve_executable
from postgwas.core.validation_reporting import FileValidationDisplay, file_validation_display
from postgwas.core.preflight import (
    PipelinePreflightEvidence,
    capture_preflight_file_identities,
)
from postgwas.core.ui import (
    AlignedRichHelpFormatter,
    format_cli_examples,
    mark_cli_required_help,
    print_screen_block,
    print_screen_message,
    StageProgress,
)
from postgwas.core.ui.progress import format_elapsed_time, write_screen_log_block
from postgwas.core.ui.screen import (
    SUMMARY_CARD_LABEL_WIDTH,
    screen_field,
    screen_line,
)
from postgwas.pipeline import gene_annotation
from postgwas.pipeline.planner import (
    build_pipeline_plan,
    resolve_pipeline_dependency_overrides,
)
from postgwas.pipeline.registry import (
    PIPELINE_REQUIRED_OPTIONS,
    REGISTRY,
    locus_reference_options,
    resolve_reference,
)
from postgwas.pipeline.validation_reporting import (
    save_pipeline_validation_report,
    validation_report_path,
)

# Initialize Rich Console Globally
console = Console()
_FILTER_VCF_CONFIG_PATH = "modules.filtering.inputs.vcf"


def _print_error(label, error):
    """Use the same literal error rendering as every direct command."""
    print_screen_message(
        "error", "%s %s" % (label.removeprefix("❌ "), error), console=console,
    )


def _resolve_pipeline_genome_build(args, modules, configuration):
    """Resolve one build for every selected module sharing --genome-build."""
    if hasattr(args, "genome_build"):
        return
    configured = {}
    for module_name in modules:
        path = REGISTRY.get(module_name).genome_build_config_path
        if path is None:
            continue
        value = get_dotted(configuration, path)
        value = getattr(value, "value", value)
        if value is not None:
            configured[path] = value
    distinct = set(configured.values())
    if len(distinct) > 1:
        details = ", ".join(
            "%s=%s" % item for item in sorted(configured.items())
        )
        raise ConfigurationError(
            "Selected pipeline modules configure incompatible genome builds: "
            "%s. Set the listed canonical module keys to one build or provide "
            "--genome-build BUILD to override them for this pipeline." % details
        )
    if distinct:
        args.genome_build = distinct.pop()


def _require_pipeline_arguments(
    args,
    modules,
    configuration,
    *,
    explicitly_requested_modules=(),
    architecture_mixer=False,
):
    """Validate resolved pipeline requirements through the shared contract."""
    checked_modules = list(modules)
    if (
        "formatter" not in explicitly_requested_modules
        and "formatter" in checked_modules
    ):
        checked_modules.remove("formatter")

    requirements = []
    shared_annotation = gene_annotation.TARGETS.intersection(explicitly_requested_modules)
    generated_options = gene_annotation.GENERATED_DESTINATIONS if shared_annotation else ()
    if shared_annotation:
        requirements.append(gene_annotation.requirement(args, configuration))
    shared_backend_options = set()
    if "gene_set_association" in explicitly_requested_modules:
        from postgwas.modules.gene_set_association.cli import REQUIRED

        requirements.extend(
            RequiredArgument(
                option.flag, option.config_path, get_dotted(configuration, option.config_path),
            )
            for option in REQUIRED if option.dest not in generated_options
        )
        shared_backend_options = {
            "magma_ld_reference", "gcta_reference_prefix", "gene_location_file",
            "genome_build", "gcta_reference_population",
        }
    locus_options = ()
    if "locus_analysis" in checked_modules:
        methods = getattr(args, "clumping_methods", configuration.modules.locus_analysis.methods)
        locus_options = locus_reference_options(methods)
    seen = set()
    for module_name in checked_modules:
        options = REGISTRY.get(module_name).required_options
        if module_name == "locus_analysis":
            options += locus_options
        for option in options:
            if option.dest in shared_backend_options or option.dest in generated_options:
                continue
            config_path = option.config_path
            if option.dest == "vcf" and "sumstat_filter" in checked_modules:
                config_path = _FILTER_VCF_CONFIG_PATH
            identity = (option.flag, config_path)
            if identity in seen:
                continue
            seen.add(identity)
            value = getattr(args, option.dest, None)
            if not value and config_path is not None:
                value = get_dotted(configuration, config_path)
            requirements.append(RequiredArgument(
                option.flag,
                config_path,
                value,
            ))
    if "single_cell" in checked_modules:
        from postgwas.modules.single_cell.service import single_cell_required_arguments

        requirements.extend(single_cell_required_arguments(
            configuration, pipeline=True, args=args,
        ))
    if architecture_mixer:
        from postgwas.modules.mixer.service import mixer_pipeline_required_arguments

        for item in mixer_pipeline_required_arguments(
            configuration.modules.mixer, analysis="univariate",
        ):
            dest = item.option[2:].replace("-", "_")
            requirements.append(RequiredArgument(
                item.option, item.configuration_path, getattr(args, dest, item.value),
            ))
    if getattr(args, "gcta_gene_methods", ()) and not shared_annotation:
        path = "modules.gcta_gene.gene_annotation.file"
        requirements.append(RequiredArgument(
            "--gene-list", path,
            getattr(args, "gene_list", None) or get_dotted(configuration, path),
        ))
    require_resolved_arguments(requirements)


def _validate_pipeline_entry_vcf(args, configuration):
    """Validate the common pipeline VCF before module reference resources."""
    from postgwas.core.vcf import (
        FormattingError,
        validate_harmonised_indexed_vcf,
    )

    module = configuration.modules.formatting
    bcftools = resolve_executable(
        configuration.resources.executables.bcftools,
        "bcftools executable",
        error_type=FormattingError,
    )
    dataset_id = (
        getattr(args, "dataset_id", None) or configuration.run.dataset_id
    )
    evidence = validate_harmonised_indexed_vcf(
        args.vcf,
        dataset_id,
        bcftools,
        module,
    )
    evidence["bcftools_identity"] = capture_preflight_file_identities(
        (bcftools,),
        error_type=FormattingError,
        label="bcftools executable",
    )
    indexed = evidence["indexed"]
    record_file_validation(
        indexed.vcf,
        "Input GWAS-VCF",
        checks=(
            "indexed VCF header",
            "required tag declarations",
            "exactly one sample column",
            "PostGWAS provenance",
        ),
        metrics={
            "variants_from_index": indexed.variant_count,
            "declared_genome_build": indexed.genome_build,
            "sample_count": 1,
            "sample": indexed.sample,
            "vcf_header_contigs": list(indexed.contigs),
        },
        message=(
            "Record-level values are checked by the relevant downstream "
            "readers, not by this header/index check."
        ),
    )
    for index_path, _, _ in indexed.index_identities:
        record_file_validation(index_path, "VCF index", checks=("index available for VCF record counting",))
    return evidence


class PipelinePreflightError(RuntimeError):
    """All independent failed module preflights and the successful evidence."""

    def __init__(self, failures, evidence):
        self.failures = tuple(failures)
        self.evidence = dict(evidence)
        super().__init__("Pipeline input validation failed:\n" + "\n".join(
            "- %s: %s" % (name, error) for name, error in self.failures
        ))


def _run_pipeline_preflights(args, modules, *, initial_evidence=None):
    """Check every selected module, aggregating independent input failures."""
    evidence = dict(initial_evidence or {})
    failures = []
    for module_name in dict.fromkeys(modules):
        preflight = REGISTRY.get(module_name).preflight
        if preflight is None:
            continue
        with validation_scope(module_name):
            try:
                # A failed resource check must not publish partially inferred CLI settings.
                module_args = argparse.Namespace(**vars(args))
                validated = resolve_reference(preflight)(
                    module_args,
                    preflight_evidence=evidence,
                )
                if not isinstance(validated, PipelinePreflightEvidence):
                    raise RuntimeError(
                        "Pipeline preflight for %s did not return the shared "
                        "PipelinePreflightEvidence contract" % module_name
                    )
                if validated.module != module_name:
                    raise RuntimeError(
                        "Pipeline preflight registered for %s returned evidence for %s"
                        % (module_name, validated.module)
                    )
                if current_validation_session() is not None:
                    from postgwas.pipeline.resource_validation import record_pipeline_resource_validation

                    record_pipeline_resource_validation(module_name, validated)
                vars(args).update(vars(module_args))
                evidence[module_name] = validated
                for check in validated.deferred_checks:
                    record_file_validation(None, "Generated-input validation", status="deferred", message=check)
            except (ConfigurationError, OSError, RuntimeError, ValueError) as exc:
                failures.append((module_name, exc))
                record_file_validation(None, "Module preflight", status="failed", message=str(exc))
    if failures:
        raise PipelinePreflightError(failures, evidence)
    return evidence


def _prepare_and_execute_pipeline(args, plan, configuration):
    """Keep startup evidence alive through consumers without checkpointing it."""
    # Required-value validation already accepts canonical YAML. Publish those
    # common values before the audit and runners consume the CLI namespace.
    for option in PIPELINE_REQUIRED_OPTIONS:
        if option.config_path and getattr(args, option.dest, None) is None:
            setattr(args, option.dest, get_dotted(configuration, option.config_path))
    report_path = validation_report_path(args, configuration)
    modules = plan.active_modules
    evidence = {}
    with InputValidationSession() as session:
        display = FileValidationDisplay(session, configuration)
        progress = StageProgress(
            "Pipeline input validation", enabled=True,
            outcome_label_width=configuration.logging.terminal_label_width,
        )
        error = None
        try:
            # One active operation: no invented within-file completion percentage.
            with progress.step(1, 1, "Validate pipeline inputs and reference resources"):
                with session.scope("pipeline"):
                    if gene_annotation.TARGETS.intersection(plan.requested_modules):
                        gene_annotation.prepare_annotation(args, configuration, plan)
                        settings = configuration.pipeline.gene_annotation
                        pipeline = configuration.pipeline.model_copy(update={
                            "gene_annotation": settings.model_copy(update={"file": Path(args.gene_annotation)}),
                        })
                        configuration = configuration.model_copy(update={"pipeline": pipeline})
                    try:
                        entry = _validate_pipeline_entry_vcf(args, configuration)
                    except (ConfigurationError, OSError, RuntimeError, ValueError) as exc:
                        record_file_validation(getattr(args, "vcf", None), "Input GWAS-VCF", status="failed", message=str(exc))
                        for name in modules:
                            with session.scope(name):
                                record_file_validation(None, "Module preflight", status="blocked", message="Entry GWAS-VCF validation failed.")
                        raise
                evidence = {"input_vcf": entry, "current_vcf": entry}
                evidence = _run_pipeline_preflights(args, modules, initial_evidence=evidence)
                save_pipeline_validation_report(session, evidence, modules, report_path)
        except BaseException as exc:
            error = exc
            if isinstance(exc, PipelinePreflightError):
                evidence = exc.evidence
            elif isinstance(exc, (ConfigurationError, OSError, RuntimeError, ValueError)):
                raise PipelinePreflightError((("pipeline", exc),), evidence) from exc
            raise
        finally:
            progress.close()
            try:
                if error is not None:
                    save_pipeline_validation_report(session, evidence, modules, report_path, error=error)
                display.flush(report_path=report_path)
            except Exception as report_error:
                if error is None:
                    raise
                _print_error("Validation audit could not be saved:", report_error)
        _print_pipeline_preflight_summary(entry, evidence, modules)

        def finalize_validation():
            display.flush()
            save_pipeline_validation_report(
                session, evidence, modules, report_path, phase="pipeline_execution",
            )

        try:
            resolve_compute_args(args)
            with file_validation_display(session, configuration, display=display):
                return execute_pipeline(
                    args, plan, configuration, preflight_evidence=evidence,
                    finalize_validation=finalize_validation,
                )
        except BaseException as exc:
            record_file_validation(None, "Pipeline execution", status="failed", message=str(exc))
            display.flush()
            try:
                save_pipeline_validation_report(
                    session, evidence, modules, report_path,
                    error=exc, phase="pipeline_execution",
                )
            except Exception as report_error:
                _print_error("Final validation audit could not be saved:", report_error)
            raise


def _print_pipeline_preflight_summary(input_vcf_evidence, evidence, modules):
    """Show one concise readiness card after ordered pipeline preflight."""
    validated = [
        evidence[name]
        for name in dict.fromkeys(modules)
        if isinstance(evidence.get(name), PipelinePreflightEvidence)
    ]

    def has_resources(item):
        resources = item.resources
        if resources is None:
            return False
        if isinstance(resources, Collection):
            return len(resources) > 0
        return True

    resource_preflights = sum(has_resources(item) for item in validated)
    deferred_checks = sum(len(item.deferred_checks) for item in validated)
    details = "\n".join((
        "",
        screen_line("analysis", "Pipeline readiness", indent=2),
        screen_field(
            "success", "Stage preflights",
            "%d/%d passed" % (len(validated), len(tuple(dict.fromkeys(modules)))),
            indent=6, label_width=SUMMARY_CARD_LABEL_WIDTH,
        ),
        screen_field(
            "success", "External-resource checks",
            "%d resource-dependent stages passed" % resource_preflights,
            indent=6, label_width=SUMMARY_CARD_LABEL_WIDTH,
        ),
        screen_field(
            "decision", "Generated-input checks",
            "%d deferred to their consuming stages" % deferred_checks,
            indent=6, label_width=SUMMARY_CARD_LABEL_WIDTH,
        ),
        "",
    ))
    if not write_screen_log_block(details):
        print_screen_block(details)

# =====================================================================
# IMPORT ORCHESTRATOR
# =====================================================================
from postgwas.pipeline.executor import execute_pipeline

# =====================================================================
# CUSTOM PARSER
# =====================================================================

class HelpOnErrorArgumentParser(argparse.ArgumentParser):
    def error(self, message):
        raise ValueError(message)


def _add_pipeline_selection_arguments(container, *, show_modules=True):
    """Add the canonical workflow selectors to a parser or argument group."""
    container.add_argument(
        "--modules",
        nargs="*",
        choices=REGISTRY.names(),
        metavar="MODULE",
        help=(
            "One or more final analyses to run, for example finemap magma pops."
            if show_modules else argparse.SUPPRESS
        ),
    )
    container.add_argument(
        "--apply-filter",
        action="store_true",
        help="Run quality-control filtering before downstream analyses.",
    )
    container.add_argument(
        "--apply-imputation",
        action="store_true",
        help="Impute missing summary statistics before downstream analyses.",
    )
    container.add_argument(
        "--apply-visualization",
        action="store_true",
        help="Add the visualization stage.",
    )


def print_full_pipeline_help(modules, parser, *, error=False):
    if error:
        print_screen_message(
            "error", "The pipeline cannot start yet.\n"
            "Add the missing values shown above, then run the command again.",
            console=console,
        )
    selection_only = getattr(
        parser, "_postgwas_pipeline_selection_only", False,
    )
    if selection_only:
        console.print("[bold cyan]Choose the fine-mapping workflow[/bold cyan]\n")
    else:
        console.print("[bold cyan]Steps that will run[/bold cyan]\n")
    description_overrides = getattr(
        parser, "_postgwas_pipeline_step_descriptions", {},
    )
    name_overrides = getattr(parser, "_postgwas_pipeline_step_names", {})
    if not selection_only:
        for idx, m in enumerate(modules, 1):
            if m in REGISTRY.names(include_internal=True):
                console.print(
                    f" {idx}) [cyan]{name_overrides.get(m, m)}[/cyan]"
                )
                description = description_overrides.get(
                    m, REGISTRY.get(m).description,
                )
                console.print(f"      • {description}")
            print("")
    heading = (
        "Workflow selection options"
        if selection_only
        else "Options for these steps"
    )
    console.print("[bold cyan]%s[/bold cyan]\n" % heading)
    parser.print_help()

# =====================================================================
# MAIN
# =====================================================================

def main():
    started = time.monotonic()

    # 1. Minimal Parse
    mini = argparse.ArgumentParser(
        prog="postgwas pipeline",
        add_help=False,
        allow_abbrev=False,
        formatter_class=AlignedRichHelpFormatter,
        parents=[get_compute_parser()],
    )
    _add_pipeline_selection_arguments(mini)
    mini.add_argument(
        "--tools",
        nargs="+",
        choices=SINGLE_CELL_TOOLS,
        metavar="TOOL",
        help="Single-cell integration tools used when selecting single_cell.",
    )
    mini.add_argument(
        "--run-config",
        metavar="PATH",
        help="YAML file containing pipeline and module settings.",
    )
    mini.add_argument(
        "-h", "--help", action="store_true",
        help="Show this help message and exit.",
    )

    a1, _ = mini.parse_known_args()

    # General help lists available targets before a workflow is selected.
    if not a1.modules:
        if not a1.help:
            try:
                require_resolved_arguments((
                    RequiredArgument("--modules", None, a1.modules or None),
                ))
            except MissingRequiredArgumentsError as exc:
                _print_error("Missing Required Arguments:", exc)
                sys.exit(2)
        console.print("\nChoose the final analysis you want PostGWAS to run.\n")
        t = Table(title="PostGWAS Pipeline — Available Modules", header_style="bold cyan", show_lines=True)
        t.add_column("Module", style="magenta", no_wrap=True)
        t.add_column("Description", style="white")
        for name in REGISTRY.names():
            spec = REGISTRY.get(name)
            status = "" if spec.pipeline_enabled else " [unavailable in pipeline]"
            t.add_row(name, spec.description + status)
        console.print(t)
        console.print()
        console.print(
            format_cli_examples(
                (
                    "Inspect every option required for a fine-mapping workflow:",
                    "postgwas pipeline",
                    (
                        "--modules finemap",
                        "--methods standard",
                        "--finemap-method susie",
                        "--help",
                    ),
                ),
                (
                    "Export a complete reusable fine-mapping configuration:",
                    "postgwas config export",
                    (
                        "--pipeline finemap",
                        "--style full",
                        "--output finemap_pipeline.yaml",
                    ),
                ),
            )
        )
        console.print("\n[bold cyan]Shared pipeline options[/bold cyan]\n")
        mark_cli_required_help(mini, ("modules",))
        mini.print_help()
        sys.exit(0)

    # 3. Validate targets and build the execution plan exactly once.
    raw_modules = list(a1.modules or [])
    try:
        configuration = load_configuration(a1.run_config)
        dependency_overrides = resolve_pipeline_dependency_overrides(
            tuple(sys.argv[1:]), configuration,
        )
        if "single_cell" in raw_modules:
            tools = a1.tools or configuration.modules.single_cell.tools
            dependency_overrides["single_cell"] = (
                single_cell_pipeline_dependencies(tools)
            )
        plan = build_pipeline_plan(
            raw_modules,
            apply_filter=a1.apply_filter,
            apply_imputation=a1.apply_imputation,
            apply_visualization=a1.apply_visualization,
            dependency_overrides=dependency_overrides or None,
        )
    except (ConfigurationError, PipelinePlanningError) as exc:
        _print_error("Pipeline Planning Error:", exc)
        sys.exit(2)

    pathway_group = "gene_set_association" in plan.requested_modules
    if pathway_group:
        from postgwas.modules.gene_set_association import cli as pathway_cli

        pathway_methods = pathway_cli.resolve_methods(tuple(sys.argv[1:]), configuration)
    scoring_methods = dependency_overrides.get("gene_scoring", ())
    effector_methods = dependency_overrides.get("effector_genes", ())
    association_methods = ()
    if "gene_association" in plan.requested_modules:
        from postgwas.modules.gene_association.cli import resolve_methods

        association_methods = resolve_methods(tuple(sys.argv[1:]), configuration)
    association_gcta = tuple(method for method in association_methods if method != "magma")
    trait_architecture_selected = "trait_architecture" in plan.requested_modules
    architecture_mixer = trait_architecture_selected and "mixer" in (
        dependency_overrides.get("trait_architecture", ())
    )
    execution_modules = list(plan.steps)
    parser_modules = list(plan.active_modules)

    filtering_selected = "sumstat_filter" in execution_modules
    paired_defaults = None
    if filtering_selected and "qc_summary" in execution_modules:
        filtering = configuration.modules.filtering
        qc = configuration.modules.qc_summary
        paired_defaults = {
            field: (getattr(filtering, field), getattr(qc.rules, field))
            for field in variant_qc_policy_override_paths().values()
            if field != "maximum_af_difference"
        }
        paired_defaults.update(
            reference_af_column=(filtering.reference_population_tag, qc.reference_af_column),
            maximum_af_difference=(filtering.frequency_difference_max, qc.rules.maximum_af_difference),
        )

    # 4. Build Full Parser
    parent_parsers = []
    pipeline_supplied_destinations = set()
    seen = set()
    for m in parser_modules:
        pipeline_supplied_destinations.update(
            REGISTRY.get(m).pipeline_supplied_options
        )
        for reference in REGISTRY.get(m).parser_factories:
            if reference not in seen:
                factory = resolve_reference(reference)
                if m in {"sumstat_filter", "post_imputation_filter", "qc_summary"} and reference in {
                    "postgwas.cli.common:get_common_sumstat_filter_parser",
                    "postgwas.cli.common:sumstat_summary_arg_parser",
                }:
                    parent = factory(configuration=configuration, paired_defaults=paired_defaults)
                elif reference.endswith(":get_locus_analysis_parser"):
                    parent = factory(
                        configuration=configuration, filtering_selected=filtering_selected,
                    )
                elif reference.endswith(":get_gene_property_pipeline_parser"):
                    parent = factory(
                        configuration=configuration,
                        method_option=(
                            "--method" if plan.requested_modules == ("gene_property",)
                            else "--gene-property-method"
                        ),
                    )
                elif pathway_group and m == "gene_set_association":
                    parent = factory(configuration)
                elif pathway_group and m in {"magma", "gcta_gene"} and reference.endswith(
                    (":get_gcta_gene_parser", ":get_magma_parser")
                ):
                    parent = pathway_cli.backend_parser(
                        factory(method_option=None) if m == "gcta_gene" else factory(),
                        pathway_methods,
                    )
                elif m in {"trait_architecture", "gene_association", "gene_scoring", "effector_genes"}:
                    parent = factory(configuration=configuration)
                elif association_gcta and m == "gcta_gene" and reference.endswith(
                    ":get_gcta_gene_parser"
                ):
                    parent = factory(
                        method_option=None,
                        gene_overlap_option=(
                            "--gcta-minimum-gene-id-overlap" if "magma" in parser_modules
                            else "--minimum-gene-id-overlap"
                        ),
                    )
                elif trait_architecture_selected and m == "gcta_gene" and reference.endswith(
                    ":get_gcta_gene_parser"
                ):
                    parent = factory(method_option="--gcta-gene-method")
                elif scoring_methods and reference.endswith(":get_pops_pipeline_parser"):
                    parent = factory(scoring_group=True)
                elif (trait_architecture_selected or association_methods or scoring_methods or effector_methods) and reference.endswith(
                    ":get_common_pops_parser"
                ):
                    parent = factory(method_option="--pops-regression-model" if scoring_methods or effector_methods else "--pops-method")
                elif architecture_mixer and m == "mixer" and reference.endswith(
                    ":get_mixer_parser"
                ):
                    parent = factory(univariate_only=True)
                else:
                    parent = factory()
                # argparse copies each parent's group-level handler when
                # composing parsers. Apply the pipeline's shared-option
                # resolution to those groups as well as the outer parser.
                for group in parent._action_groups:
                    group.conflict_handler = "resolve"
                parent_parsers.append(parent)
                seen.add(reference)

    if "imputation" in parser_modules:
        from postgwas.modules.harmonisation.cli import get_reharmonisation_parser

        reserved_options = {
            option
            for parent in parent_parsers
            for action in parent._actions
            for option in action.option_strings
        }
        parent_parsers.append(get_reharmonisation_parser(
            configuration=configuration, reserved_options=reserved_options,
        ))

    if "locus_analysis" in parser_modules and "annot_ldblock" not in parser_modules:
        from postgwas.cli.common import get_annot_ldblock_parser
        from postgwas.modules.locus_analysis.cli import resolve_locus_methods

        if "region" in resolve_locus_methods(tuple(sys.argv[1:]), configuration):
            parent_parsers.append(get_annot_ldblock_parser(required=False))

    custom_usage = "postgwas pipeline [options] --modules " + " ".join(
        plan.requested_modules
    )
    selected_modules = " ".join(plan.requested_modules)
    workflow_examples = []
    if len(plan.requested_modules) == 1:
        example_factory = REGISTRY.get(
            plan.requested_modules[0]
        ).pipeline_example_factory
        if example_factory:
            workflow_examples.extend(resolve_reference(example_factory)())
    if association_methods and set(plan.requested_modules) <= {"gene_association", "gene_property"}:
        from postgwas.modules.gene_association.cli import get_pipeline_examples

        workflow_examples.extend(get_pipeline_examples(
            association_methods, gene_properties="gene_property" in plan.requested_modules,
        ))
    if trait_architecture_selected and len(plan.requested_modules) == 1:
        from postgwas.modules.trait_architecture.cli import get_pipeline_examples

        workflow_examples.extend(get_pipeline_examples(plan.steps))
    if set(plan.requested_modules) <= {"qc_summary", "sumstat_filter"}:
        workflow_examples.append((
            "Apply the multiallelic site policy:",
            "postgwas pipeline",
            (
                f"--modules {selected_modules}",
                "--vcf STUDY_GRCh37_merged.vcf.gz",
                "--dataset-id STUDY",
                "--output-directory results",
                "--remove-multiallelic any",
            ),
        ))
    if not workflow_examples:
        workflow_examples.append(
            (
                "Run this configured workflow:",
                "postgwas pipeline",
                (
                    "--modules %s" % selected_modules,
                    "--vcf study.vcf.gz",
                    "--dataset-id STUDY",
                    "--output-directory results",
                    "--run-config analysis_pipeline.yaml",
                ),
            )
        )
    parser = HelpOnErrorArgumentParser(
        prog="postgwas pipeline",
        formatter_class=AlignedRichHelpFormatter,
        parents=parent_parsers,
        conflict_handler='resolve',
        usage=custom_usage,
        epilog=None,
        allow_abbrev=not association_methods,
    )
    shared_annotation = gene_annotation.TARGETS.intersection(plan.requested_modules)
    if shared_annotation:
        gene_annotation.add_option(parser)
        pipeline_supplied_destinations.update(gene_annotation.GENERATED_DESTINATIONS)
    parser._postgwas_help_arguments = tuple(sys.argv[1:])
    if trait_architecture_selected:
        parser._postgwas_pipeline_step_names = {"heritability": "LDSC"}
        if architecture_mixer:
            parser._postgwas_pipeline_step_names["mixer"] = "Univariate MiXeR"
            parser._postgwas_pipeline_step_descriptions = {
                "mixer": "Estimate SNP heritability, polygenicity, and discoverability.",
            }

    if len(plan.requested_modules) == 1:
        customizer = REGISTRY.get(
            plan.requested_modules[0]
        ).single_target_help_customizer
        if customizer:
            try:
                resolve_reference(customizer)(parser)
            except ConfigurationError as exc:
                _print_error(
                    "❌ Configuration Error:", exc,
                )
                sys.exit(2)

    workflow_examples = list(getattr(
        parser,
        "_postgwas_pipeline_examples",
        workflow_examples,
    ))
    workflow_examples.append(
        (
            "Export a complete configuration for these analyses:",
            "postgwas config export",
            (
                "--pipeline %s" % selected_modules,
                "--style full",
                "--output analysis_pipeline.yaml",
            ),
        )
    )
    parser.epilog = format_cli_examples(
        *workflow_examples,
        notes=(
            "The exported configuration includes required preceding modules in execution order.",
        ),
        title="Workflow examples",
    )

    run_config_action = next(
        (action for action in parser._actions if action.dest == "run_config"),
        None,
    )
    if run_config_action is None:
        configuration_group = parser.add_argument_group("Configuration")
        configuration_group.add_argument(
            "--run-config",
            default=argparse.SUPPRESS,
            metavar="PATH",
            help=(
                "YAML file containing settings and reference resources for every "
                "selected module."
            ),
        )
    # -------------------------------------------------------------
    # Context-Sensitive Arguments
    # -------------------------------------------------------------

    if "formatter" not in raw_modules:
        pipeline_supplied_destinations.add("format")
    automatic_imputation_ids = False
    if "imputation" in parser_modules and "formatter" not in raw_modules:
        from postgwas.modules.formatting.contracts import required_formats

        automatic_imputation_ids = required_formats(
            configuration.modules.formatting, parser_modules,
        ) == ["pred_ld"]
        if automatic_imputation_ids:
            pipeline_supplied_destinations.add("variant_id_type")
    ldsc_only = (
        set(execution_modules).difference({"trait_architecture"}) == {"formatter", "heritability"}
        and "formatter" not in plan.requested_modules
    )
    help_hidden_destinations = set(pipeline_supplied_destinations)
    if ldsc_only:
        # HapMap3 requires rsIDs. Neither active stage uses the shared compute
        # controls for scheduling or randomization.
        help_hidden_destinations.update(("variant_id_type", "threads", "memory_gb", "seed"))
    for action in parser._actions:
        if action.dest in pipeline_supplied_destinations:
            action.required = False
        if action.dest in help_hidden_destinations:
            action.help = argparse.SUPPRESS

    mark_cli_required_help(
        parser,
        (
            option.dest
            for module_name in parser_modules
            for option in REGISTRY.get(module_name).required_options
        ),
    )
    if shared_annotation:
        mark_cli_required_help(parser, ("gene_annotation",))
    if "locus_analysis" in parser_modules:
        from postgwas.modules.locus_analysis.cli import resolve_locus_methods

        methods = resolve_locus_methods(tuple(sys.argv[1:]), configuration)
        mark_cli_required_help(parser, (option.dest for option in locus_reference_options(methods)))

    if "single_cell" in parser_modules:
        from postgwas.modules.single_cell.service import single_cell_required_arguments

        mark_cli_required_help(parser, (
            item.option[2:].replace("-", "_")
            for item in single_cell_required_arguments(
                configuration, pipeline=True, args=a1,
            )
        ))

    if architecture_mixer:
        from postgwas.modules.mixer.service import mixer_pipeline_required_arguments

        mark_cli_required_help(parser, (
            item.option[2:].replace("-", "_")
            for item in mixer_pipeline_required_arguments(
                configuration.modules.mixer, analysis="univariate",
            )
        ))

    if pathway_group:
        mark_cli_required_help(parser, (option.dest for option in pathway_cli.REQUIRED))
    if association_gcta:
        mark_cli_required_help(parser, ("gene_list",))

    # Re-add CLI Flags
    workflow = parser.add_argument_group("Choose analyses")
    _add_pipeline_selection_arguments(
        workflow, show_modules=plan.requested_modules != ("locus_analysis",),
    )
    mark_cli_required_help(parser, ("modules",))

    selection_only = getattr(
        parser, "_postgwas_pipeline_selection_only", False,
    )
    selection_visible = getattr(
        parser, "_postgwas_pipeline_selection_visible_destinations", None,
    )
    if selection_only and selection_visible is not None:
        for action in parser._actions:
            if action.dest not in selection_visible:
                action.required = False
                action.help = argparse.SUPPRESS
    selection_error = getattr(
        parser, "_postgwas_pipeline_selection_error", None,
    )
    if selection_only and not a1.help:
        if selection_error:
            _print_error(
                "❌ Fine-mapping workflow selection error:",
                selection_error,
            )
        else:
            print_screen_message(
                "warning", "Fine-mapping workflow selection is required.\n"
                "Choose both methods below, or provide them through --run-config.",
                console=console,
            )
        print_full_pipeline_help(execution_modules, parser)
        console.print("\n[dim]No analysis was started.[/dim]\n")
        sys.exit(2)

    if a1.help:
        if selection_error:
            _print_error(
                "❌ Fine-mapping workflow selection error:",
                selection_error,
            )
        print_full_pipeline_help(execution_modules, parser)
        sys.exit(2 if selection_error else 0)

    # 5. Parse & Validate
    try:
        args = parser.parse_args()
        if association_gcta:
            args.gcta_gene_methods = association_gcta
            args.gcta_gene_method = association_gcta[0]
        if architecture_mixer:
            args.analysis = "univariate"
        if automatic_imputation_ids and getattr(args, "variant_id_type", None) is not None:
            parser.error("Remove --variant-id-type. Imputation detects variant IDs from TOP-LD.")
    except ValueError as e:
        _print_error("❌ Argument Parsing Error:", e)
        print_full_pipeline_help(execution_modules, parser, error=True)
        sys.exit(2)

    try:
        resolved_configuration = configuration
        if pathway_group:
            resolved_configuration = pathway_cli.configure(
                args, configuration, pathway_methods,
            )
        if association_methods:
            group = configuration.modules.gene_association.model_copy(
                update={"methods": list(association_methods)},
            )
            args._gene_association_reporting = group
            args._gene_association_report_configuration = configuration
            modules = configuration.modules.model_copy(update={"gene_association": group})
            resolved_configuration = configuration.model_copy(update={"modules": modules})
        if trait_architecture_selected and hasattr(args, "trait_architecture_methods"):
            from postgwas.modules.trait_architecture.cli import resolve_methods

            resolved_configuration = load_configuration(
                getattr(args, "run_config", None),
                cli_overrides={
                    "modules.trait_architecture.methods": list(
                        resolve_methods(tuple(sys.argv[1:]), configuration)
                    )
                },
            )
        if architecture_mixer and not resolved_configuration.modules.mixer.reporting.enabled:
            raise ConfigurationError(
                "Set modules.mixer.reporting.enabled: true to include MiXeR "
                "in the Trait Architecture HTML report."
            )
        if scoring_methods:
            from postgwas.modules.gene_scoring.cli import configure

            resolved_configuration = configure(args, scoring_methods, resolved_configuration)
        _resolve_pipeline_genome_build(
            args, parser_modules, resolved_configuration,
        )
        if effector_methods:
            from postgwas.modules.effector_genes.cli import configure

            resolved_configuration = configure(args, effector_methods, resolved_configuration)
    except ConfigurationError as exc:
        _print_error("❌ Configuration Error:", exc)
        sys.exit(2)
    if filtering_selected and getattr(args, "vcf", None) is None:
        args.vcf = get_dotted(resolved_configuration, _FILTER_VCF_CONFIG_PATH)
    run_defaults = resolved_configuration.run
    if not hasattr(args, "resume"):
        args.resume = run_defaults.resume
    if not hasattr(args, "overwrite"):
        args.overwrite = run_defaults.overwrite

    try:
        _require_pipeline_arguments(
            args,
            parser_modules,
            resolved_configuration,
            explicitly_requested_modules=raw_modules,
            architecture_mixer=architecture_mixer,
        )
    except MissingRequiredArgumentsError as exc:
        _print_error(
            "❌ Missing Required Arguments:", exc,
        )
        print_full_pipeline_help(execution_modules, parser, error=True)
        sys.exit(2)

    args._pipeline_requested_modules = plan.requested_modules
    args.modules = parser_modules
    # 6. Execute
    try:
        _prepare_and_execute_pipeline(args, plan, resolved_configuration)

    except PipelinePreflightError as exc:
        _print_error("❌ Pipeline preflight failed:", exc)
        sys.exit(2)

    # ✅ CASE 1: Clean Stop (sys.exit from within the pipeline)
    except SystemExit as e:
        # Just exit with the same code.
        # Do NOT print help. This handles your "Empty File" stop cleanly.
        sys.exit(e.code)
    except KeyboardInterrupt:
        print_screen_message("error", "Pipeline interrupted by user.", console=console)
        sys.exit(130)

    # ✅ CASE 2: Known Configuration/Usage Errors
    except ModuleExecutionError as e:
        _print_error("Pipeline failed:", e)
        sys.exit(1)
    except (ValueError, OSError, AttributeError, TypeError) as e:
        err_msg = str(e).lower()

        # Only print the Help Menu if the user is missing a tool or argument
        if "required" in err_msg or "executable not found" in err_msg:
             _print_error("❌ Configuration Error:", e)
             print_full_pipeline_help(execution_modules, parser)
             sys.exit(2)

        # For other Python errors (bugs), just print the error, no help menu spam
        _print_error("❌ Pipeline Failed:", e)
        sys.exit(1)

    # ✅ CASE 3: Unknown Crashes
    except Exception as e:
        _print_error("❌ Critical Unexpected Error:", e)
        sys.exit(1)

    elapsed = format_elapsed_time(time.monotonic() - started)
    if tuple(plan.requested_modules) == ("locus_analysis",):
        print_screen_message("success", f"Pipeline complete · total runtime {elapsed}", console=console)
    else:
        print_screen_block(screen_field(
            "info", "Total runtime", elapsed,
            indent=6, label_width=SUMMARY_CARD_LABEL_WIDTH,
        ), console=console)
        print_screen_message("success", "Pipeline complete.", console=console)

if __name__ == "__main__":
    main()
