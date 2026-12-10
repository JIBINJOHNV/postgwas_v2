"""Standalone command-line boundary for GWAS harmonisation."""

from __future__ import annotations

import argparse
import csv
import gc
import io
import json
import math
import os
import re
import shutil
import sys
import traceback
from contextlib import redirect_stderr
from pathlib import Path
from typing import Any

from postgwas.config import (
    load_configuration,
    load_run_configuration_for_module,
    write_resolved_configuration,
)
from postgwas.config.cli_overrides import explicit_overrides
from postgwas.cli.compute import add_compute_arguments
from postgwas.core.direct_execution import establish_checkpoint_input_baseline
from postgwas.core.errors import ConfigurationError, StartupFailure
from postgwas.core.input_validation import record_file_validation
from postgwas.core.paths import configured_output_path, require_nonempty_file, validate_filename_component
from postgwas.core.required_arguments import RequiredArgument, require_resolved_arguments
from postgwas.core.screen_logging import screen_recording_active
from postgwas.modules.harmonisation.sample_sheet import (
    HarmonisationSampleSheetRow,
    load_harmonisation_sample_sheet,
    to_harmonisation_input,
)
from postgwas.modules.harmonisation.resource_paths import validate_external_resource_spec, matching_external_resource_files
from postgwas.modules.harmonisation.resource_preflight import ResourcePreflightError, resource_preflight_file_paths
from postgwas.modules.harmonisation.policies import (
    KEY_ORDER, POLICIES, consequence_annotation_enabled, load_policies,
    published_output_builds, requires_liftover,
)
from postgwas.modules.harmonisation.allele_frequency import StudyAlleleFrequencyError
from postgwas.modules.harmonisation.errors import SummaryStatisticsReadError
from postgwas.modules.harmonisation.qc_reporting import (
    effect_scale_description,
    get_strand_orientation_summary,
)
from postgwas.modules.harmonisation.html_report import (
    write_dataset_report as write_dataset_html_report,
    write_run_report as write_run_html_report,
)
from postgwas.modules.harmonisation.run_report_evidence import summary_field_text
from postgwas.core.pipeline_logging import write_log_record as _append_run_log
from postgwas.modules.harmonisation.service import (
    ConfigError,
    PipelineError,
    run_harmonisation_pipeline,
    preflight_configured_reference_scope,
    build_resource_map,
)
from postgwas.modules.harmonisation.concordance.errors import (
    ConcordanceValidationError,
)
from postgwas.core.ui import (
    AlignedRichHelpFormatter,
    format_cli_default,
    format_cli_examples,
    help_with_choices,
    help_with_default,
    screen_field,
    screen_line,
)
from postgwas.modules.harmonisation.scheduling import WorkerResourcesExhausted
from postgwas.modules.harmonisation.vcf_processing import MissingExecutableError, require_binaries
from postgwas.modules.harmonisation.shared.variant_columns import (
    allowed_coordinate_chromosomes,
    excluded_chromosome_labels,
    retained_chromosome_scope,
)


_RESOLVED_RESOURCE_PATHS = (
    "root",
    "executables.bash",
    "executables.bcftools",
    "executables.python",
    "executables.tabix",
    "executables.pigz",
)

_PREPARATION_TITLE = "Preparing PostGWAS harmonisation"
_PREPARATION_STAGE = "Validating configuration and required resources"

_RUN_SUMMARY_FIELDS = (
    # Dataset identity and terminal state.
    "dataset_id",
    "input_file",
    "status",
    "failure_reason",
    "failure_stage",
    "dataset_log",
    # Dataset step 3: initial input validation.
    "input_variants",
    "input_ready_variants",
    "input_ready_snps",
    "input_ready_indels_or_other_variants",
    "excluded_chromosome_variants",
    "excluded_indel_variants",
    "excluded_region_variants",
    "excluded_palindromic_variants",
    "parsed_variants",
    # Dataset step 5: genome-build inference.
    "genome_build",
    "liftover_status",
    "liftover_swap_policy",
    "liftover_swapped",
    "liftover_reference_added",
    "liftover_swap_excluded",
    "liftover_rejected",
    "genome_build_detected",
    "genome_build_source",
    # Dataset steps 6-7: study-wide statistical and strand decisions.
    "effect_type",
    "effect_type_detected",
    "effect_type_source",
    "effect_type_automatically_detected",
    "effect_scale",
    "p_value_type",
    "p_value_type_detected",
    "p_value_type_source",
    "p_value_type_automatically_detected",
    "frequency_type",
    "frequency_type_source",
    "strand_consensus",
    # Chromosome processing: combined orientation evidence.
    "strand_status",
    "strand_metadata_complete",
    "strand_reference_panel",
    "strand_reference_population",
    "strand_reference_file_count",
    "strand_reference_files",
    "strand_chromosomes_expected",
    "strand_chromosomes_completed",
    "strand_chromosomes_summarized",
    "strand_variants_evaluated",
    "strand_matched",
    "strand_forward",
    "strand_forward_swapped",
    "strand_reverse_complement",
    "strand_reverse_complement_swapped",
    "strand_reference_unmatched_detected",
    "strand_reference_unmatched_retained",
    "strand_reference_unmatched",
    "strand_palindromic_frequency_conflict",
    "strand_palindromic_conflicts_retained_consensus",
    "strand_palindromic_conflicts_forwarded",
    "strand_palindromic_conflicts_detected",
    "strand_palindromic_orientation_unavailable",
    "strand_palindromic_frequency_discordant",
    "strand_palindromic_ambiguous",
    "strand_reference_ambiguous",
    "strand_reference_ambiguous_forwarded",
    "strand_multiallelic_effect_orientation_unsupported",
    "strand_native_multiallelic_eaf_swap_unsupported",
    "strand_removed_total",
    "strand_accounting_balanced",
    # Chromosome processing and GWAS-to-VCF export.
    "pre_vcf_invalid_effect_statistic_removals",
    "rejected_variants",
    "unprocessed_failed_chromosome_variants",
    "row_accounting_balanced",
    "row_accounting_complete",
    "harmonised_variants",
    # Post-merge step 2: population-frequency similarity.
    "closest_population",
    "comparison_af_panel",
    "comparison_af_population",
    # Post-merge step 4: VCF metrics and QC assessment.
    "final_vcf_variants",
    "final_vcf_snps",
    "final_vcf_indels_or_other_variants",
    "qc_active_rule_count",
    "qc_passed_variants",
    "qc_passed_snps",
    "qc_failed_snps",
    "qc_passed_snp_percent",
    "qc_failed_snp_percent",
    "af_comparable_variants",
    "af_concordant_variants",
    "af_concordance_percent",
    "af_mismatched_variants",
    "af_mismatch_percent",
    "study_af_missing",
    "reference_af_missing",
    "af_difference_cutoff",
    "qc_passed_missing_or_invalid_neff",
    "qc_passed_missing_imputation_score",
    "neff_reference_quantile",
    "neff_reference_value",
    "neff_minimum_fraction_of_reference",
    "neff_minimum_threshold",
    "raw_low_neff_variants",
    "raw_low_neff_percent",
    "qc_passed_low_neff_variants",
    "qc_passed_low_neff_percent",
    "qc_passed_neff_upper_outliers",
    "manifest",
    "screen_report",
    "html_report",
)


POLICY_CLI_GROUPS = {
    "strand": "Strand alignment and allele-frequency checks",
    "eaf": "Effect-allele frequency handling",
    "info": "Imputation quality",
}
POLICY_CLI_NAMES = {
    "eaf.degenerate": "eaf-degenerate-action",
    "info.on_missing": "info-missing-action",
    "info.out_of_range": "info-out-of-range-action",
}
CLI_POLICIES = {
    POLICY_CLI_NAMES.get(policy.key, policy.key.replace(".", "-").replace("_", "-")): policy
    for policy in (
        POLICIES[f"{group}.{key}"]
        for group in POLICY_CLI_GROUPS
        for key in KEY_ORDER[group]
    )
    if policy.cli_help
}
STRAND_CLI_POLICIES = tuple(
    policy for policy in CLI_POLICIES.values() if policy.group == "strand"
)


CLI_OVERRIDE_PATHS = {
    **{
        name.replace("-", "_"): f"modules.harmonisation.policies.{policy.key}"
        for name, policy in CLI_POLICIES.items()
    },
    "orientation_af_source": "modules.harmonisation.default_eaf.source",
    "orientation_af_column": "modules.harmonisation.default_eaf.column",
    "resource_directory": "resources.root",
    "output_directory": "run.output_directory",
    "comparison_af_source": "modules.harmonisation.comparison_af.source",
    "comparison_af_column": "modules.harmonisation.comparison_af.column",
    "eaf_replacement_file": "modules.harmonisation.eaf_replacement_file",
    "eaf_replacement_column": "modules.harmonisation.eaf_replacement_column",
    "threads": "execution.threads",
    "memory_gb": "execution.memory_gb",
    "seed": "execution.random_seed",
    "validate": "modules.harmonisation.concordance_validation.enabled",
    "fixed_info": "modules.harmonisation.fixed_info.value",
    "exclude_chr_x": "modules.harmonisation.policies.chromosome.exclude_x",
    "consequence_annotation_enabled": "modules.harmonisation.policies.vcf.consequence_annotation_enabled",
    "output_builds": "modules.harmonisation.policies.vcf.output_builds",
    "liftover_enabled": "modules.harmonisation.policies.vcf.liftover_enabled",
    "liftover_swap": "modules.harmonisation.policies.vcf.liftover_swap",
    "remove_indels": "modules.harmonisation.policies.allele.remove_indels",
    "remove_mhc": "modules.harmonisation.policies.chromosome.remove_mhc",
    "mhc_chrom": "modules.harmonisation.policies.chromosome.mhc_chromosome",
    "mhc_start": "modules.harmonisation.policies.chromosome.mhc_start",
    "mhc_end": "modules.harmonisation.policies.chromosome.mhc_end",
    "remove_palindromic": "modules.harmonisation.policies.allele.remove_palindromic",
    "palindromic_maf_min": "modules.harmonisation.policies.allele.palindromic_maf_min",
    "zero_p_action": "modules.harmonisation.policies.pvalue.zero_action",
    "raw_p_output_action": "modules.harmonisation.policies.pvalue.raw_p_output_action",
    "raw_p_floor": "modules.harmonisation.policies.pvalue.raw_p_floor",
    "z_p_tolerance_log10": (
        "modules.harmonisation.policies.validation.z_pval_tolerance_log10"
    ),
    "zero_p_min_agreement_percent": (
        "modules.harmonisation.policies.validation.study_z_p_recovery_agreement_fraction"
    ),
    "keep_gwas2vcf_intermediate": (
        "modules.harmonisation.policies.vcf.keep_gwas2vcf_intermediate"
    ),
}


class RunSummaryError(PipelineError):
    """The required multi-dataset harmonisation summary could not be written."""


class HtmlReportError(RunSummaryError):
    """A required harmonisation HTML report could not be written."""


class ScreenReportError(PipelineError):
    """A required per-dataset screen transcript could not be written."""


class ReportInputCollisionError(ConfigurationError):
    """Reporting cannot safely write, including its failure-finalization paths."""


_ANSI_ESCAPE = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]")


def _dataset_output_paths(
    config,
    rows: list[HarmonisationSampleSheetRow],
    *,
    output_key: str,
    error_type: type[PipelineError],
    extra_dataset_ids=(),
) -> dict[str, Path]:
    """Resolve one configured dataset-root output for every selected row."""
    output_root = Path(config.run.output_directory).expanduser().resolve()
    layout = config.modules.harmonisation.output_layout.root
    paths = {}
    for dataset_id in dict.fromkeys([row.dataset_id for row in rows] + list(extra_dataset_ids)):
        validate_filename_component(dataset_id, "dataset_id", error_type=ConfigurationError)
        dataset_root = configured_output_path(
            output_root,
            layout["dataset_directory"],
            error_type=error_type,
            dataset_id=dataset_id,
        )
        paths[dataset_id] = configured_output_path(
            dataset_root,
            layout[output_key],
            error_type=error_type,
            dataset_id=dataset_id,
        )
    return paths


def _screen_report_paths(
    config,
    rows: list[HarmonisationSampleSheetRow], *, extra_dataset_ids=(),
) -> dict[str, Path]:
    """Resolve the configured screen-report path for every selected dataset."""
    return _dataset_output_paths(
        config, rows, output_key="screen_report", error_type=ScreenReportError, extra_dataset_ids=extra_dataset_ids,
    )


def _html_report_paths(
    config,
    rows: list[HarmonisationSampleSheetRow], *, extra_dataset_ids=(),
) -> tuple[dict[str, Path], Path]:
    """Resolve the per-dataset and combined HTML-report paths."""
    dataset_paths = _dataset_output_paths(
        config, rows, output_key="html_report", error_type=HtmlReportError, extra_dataset_ids=extra_dataset_ids,
    )
    output_root = Path(config.run.output_directory).expanduser().resolve()
    metadata = _runtime_path(config, output_root, "top_metadata_directory")
    run_path = _runtime_path(config, metadata, "run_html_report")
    return dataset_paths, run_path


def _html_report_context(
    config,
    row: HarmonisationSampleSheetRow,
    *,
    sample_sheet: str | Path | None = None,
) -> dict[str, Any]:
    """Reuse resolved inputs for presentation, including before analysis starts.

    The reports use this context without changing the engine manifest,
    resolved policies or input mappings.
    """
    harmonisation = config.modules.harmonisation
    return {
        "input_mapping": row.model_dump(mode="json"),
        "sample_sheet_warnings": list(row.normalisation_warnings),
        "sample_sheet": str(sample_sheet) if sample_sheet is not None else None,
        "concordance_requested": harmonisation.concordance_validation.enabled,
        "configuration": {
            "harmonisation": harmonisation.model_dump(mode="json"),
            "qc_summary": config.modules.qc_summary.model_dump(mode="json"),
        },
        "resource_directory": (
            str(config.resources.root) if config.resources.root is not None else None
        ),
        "output_directory": str(config.run.output_directory),
    }


class _DatasetScreenRouter:
    """Copy stdout to one required report per dataset and optionally the terminal."""

    def __init__(self, paths: dict[str, Path], *, display: bool):
        self.paths = dict(paths)
        self.display = bool(display)
        self._terminal = None
        self._active_dataset: str | None = None
        self._active_handle = None

    def __enter__(self):
        self._terminal = sys.stdout
        try:
            for path in self.paths.values():
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("", encoding="utf-8")
        except OSError as exc:
            raise ScreenReportError(
                "Cannot initialize the required harmonisation screen report %s: %s"
                % (path, exc)
            ) from exc
        sys.stdout = self
        return self

    def __exit__(self, exc_type, exc, traceback_value):
        sys.stdout = self._terminal
        self._close_active()
        return False

    @property
    def encoding(self):
        return getattr(self._terminal, "encoding", "utf-8")

    def isatty(self) -> bool:
        return bool(
            self.display
            and self._terminal is not None
            and getattr(self._terminal, "isatty", lambda: False)()
        )

    def fileno(self):
        if self._terminal is None:
            raise OSError("screen report router is not active")
        return self._terminal.fileno()

    def _close_active(self) -> None:
        if self._active_handle is not None:
            try:
                self._active_handle.close()
            finally:
                self._active_handle = None

    def select(self, dataset_id: str | None) -> None:
        """Route subsequent dataset output to one report, or shared output to all."""
        if dataset_id == self._active_dataset:
            return
        self._close_active()
        self._active_dataset = dataset_id
        if dataset_id is None:
            return
        try:
            path = self.paths[dataset_id]
        except KeyError as exc:
            raise ScreenReportError(
                "No screen-report path was resolved for dataset %s." % dataset_id
            ) from exc
        try:
            self._active_handle = path.open("a", encoding="utf-8")
        except OSError as exc:
            raise ScreenReportError(
                "Cannot append to the required harmonisation screen report %s: %s"
                % (path, exc)
            ) from exc

    def report_path(self, dataset_id: str) -> Path:
        try:
            return self.paths[dataset_id]
        except KeyError as exc:
            raise ScreenReportError(
                "No screen-report path was resolved for dataset %s." % dataset_id
            ) from exc

    @staticmethod
    def _report_text(text: str) -> str:
        """Keep terminal colour controls out of the persistent plain-text report."""
        return _ANSI_ESCAPE.sub("", text)

    def _append_shared(self, text: str) -> None:
        for path in self.paths.values():
            try:
                with path.open("a", encoding="utf-8") as handle:
                    handle.write(text)
                    handle.flush()
            except OSError as exc:
                raise ScreenReportError(
                    "Cannot append to the required harmonisation screen report "
                    "%s: %s" % (path, exc)
                ) from exc

    def write(self, value) -> int:
        text = str(value)
        report_text = self._report_text(text)
        try:
            if self._active_dataset is None:
                self._append_shared(report_text)
            elif self._active_handle is None:
                raise ScreenReportError(
                    "The screen report for dataset %s is not open."
                    % self._active_dataset
                )
            else:
                self._active_handle.write(report_text)
                self._active_handle.flush()
        except OSError as exc:
            path = self.report_path(self._active_dataset)
            raise ScreenReportError(
                "Cannot write the required harmonisation screen report %s: %s"
                % (path, exc)
            ) from exc
        if (
            self._terminal is not None
            and (self.display or screen_recording_active())
        ):
            self._terminal.write(text)
        return len(text)

    def flush(self) -> None:
        try:
            if self._active_handle is not None:
                self._active_handle.flush()
        except OSError as exc:
            path = self.report_path(self._active_dataset)
            raise ScreenReportError(
                "Cannot flush the required harmonisation screen report %s: %s"
                % (path, exc)
            ) from exc
        if (
            self._terminal is not None
            and (self.display or screen_recording_active())
        ):
            self._terminal.flush()


def _percentage_as_fraction(value: str) -> float:
    try:
        percentage = float(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("Enter a percentage greater than 0 and at most 100.") from exc
    if not 0 < percentage <= 100:
        raise argparse.ArgumentTypeError("Enter a percentage greater than 0 and at most 100.")
    fraction = percentage / 100
    if not fraction:
        raise argparse.ArgumentTypeError("The percentage is too small to represent.")
    return fraction


def _unit_interval_float(value: str) -> float:
    """Argparse type for a finite score in the closed unit interval."""
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise argparse.ArgumentTypeError("must be a number between 0 and 1") from exc
    if not math.isfinite(number) or not 0 <= number <= 1:
        raise argparse.ArgumentTypeError("must be between 0 and 1 inclusive")
    return number


_REHARMONISATION_DEST_PREFIX = "reharmonisation_"
_STANDALONE_HARMONISATION_OVERRIDES = {
    "fixed_info", "eaf_replacement_file", "eaf_replacement_column",
}


def reharmonisation_override_paths():
    """Map the shared CLI destinations through the standalone YAML bindings."""
    return {
        _REHARMONISATION_DEST_PREFIX + destination: path
        for destination, path in CLI_OVERRIDE_PATHS.items()
        if path.startswith("modules.harmonisation.")
        and destination not in _STANDALONE_HARMONISATION_OVERRIDES
    }


def get_reharmonisation_parser(*, configuration=None, reserved_options=()):
    """Expose harmonisation options that apply to imputation's generated input."""
    parser = argparse.ArgumentParser(add_help=False)
    _add_harmonisation_options(
        parser, configuration or load_configuration(),
        reharmonisation=True, reserved_options=reserved_options,
    )
    return parser


def get_harmonisation_parser(add_help: bool = False) -> argparse.ArgumentParser:
    """Build a parser whose defaults are displayed but never owned by argparse."""
    defaults = load_configuration()
    parser = argparse.ArgumentParser(
        add_help=add_help,
        formatter_class=AlignedRichHelpFormatter,
    )
    files = parser.add_argument_group("Inputs and dataset selection")
    files.add_argument(
        "--sample-sheet",
        default=argparse.SUPPRESS,
        metavar="PATH",
        help=(
            "REQUIRED. GWAS files and column names (CSV/TSV). "
            "See examples/configs/harmonisation for templates."
        ),
    )
    files.add_argument(
        "--dataset-id",
        default=argparse.SUPPRESS,
        metavar="ID",
        help=(
            "Process only this dataset_id from the sample sheet. Without this option, "
            "all rows are processed."
        ),
    )
    files.add_argument(
        "--run-config",
        default=argparse.SUPPRESS,
        metavar="PATH",
        help=(
            "Optional YAML file with settings for this run. Command-line values "
            "override values in this file."
        ),
    )
    files.add_argument(
        "--resource-directory",
        default=argparse.SUPPRESS,
        metavar="PATH",
        help=(
            "Folder containing the PostGWAS reference data. REQUIRED unless "
            "resources.root is set in --run-config."
        ),
    )
    files.add_argument(
        "--output-directory",
        default=argparse.SUPPRESS,
        metavar="PATH",
        help=help_with_default(
            "Folder where results, logs, and the resolved configuration will be saved",
            defaults.run.output_directory,
        ),
    )
    _add_harmonisation_options(parser, defaults)
    return parser


def _add_harmonisation_options(
    parser, configuration, *, reharmonisation=False, reserved_options=(),
):
    harmonisation = configuration.modules.harmonisation
    policy_defaults = load_policies(harmonisation.policies)
    zero_p_policy = POLICIES["pvalue.zero_action"]
    raw_p_output_policy = POLICIES["pvalue.raw_p_output_action"]
    minimum_zero_p_agreement = policy_defaults.get(
        "validation.study_z_p_recovery_agreement_fraction"
    )

    def spelling(option):
        return "--harmonisation-" + option[2:] if option in reserved_options else option

    def add(group, option, **settings):
        if reharmonisation:
            destination = settings.get("dest", option[2:].replace("-", "_"))
            if destination in _STANDALONE_HARMONISATION_OVERRIDES:
                return
            settings["dest"] = _REHARMONISATION_DEST_PREFIX + destination
            settings["help"] = re.sub(
                r"--[\w-]+", lambda match: spelling(match[0]), settings["help"],
            )
            option = spelling(option)
        group.add_argument(option, **settings)

    scope = parser.add_argument_group("Variant scope")
    if reharmonisation:
        scope.description = (
            "Apply these policies when re-harmonising the combined observed and imputed statistics."
        )
    add(
        scope, "--exclude-chr-x",
        action="store_true",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Exclude chromosome X variants from the analysis",
            policy_defaults.get("chromosome.exclude_x"),
        ),
    )
    add(
        scope, "--remove-indels",
        action="store_true",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Remove insertion and deletion variants",
            policy_defaults.get("allele.remove_indels"),
        ),
    )
    add(
        scope, "--remove-palindromic",
        action="store_true",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Remove palindromic SNPs if their allele frequency is missing or their "
            "MAF is at or above the cutoff",
            policy_defaults.get("allele.remove_palindromic"),
        ),
    )
    add(
        scope, "--palindromic-maf-min",
        type=float,
        metavar="FLOAT",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Set the minor allele frequency cutoff (0 to 0.50). "
            "Use 0 to remove all palindromic SNPs",
            policy_defaults.get("allele.palindromic_maf_min"),
        ),
    )
    add(
        scope, "--remove-mhc",
        action="store_true",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Remove variants in the configured interval using input-build coordinates",
            policy_defaults.get("chromosome.remove_mhc"),
        ),
    )
    for option, key, kind, metavar, description in (
        ("--mhc-chrom", "mhc_chromosome", str, "CHROM", "Set the chromosome for --remove-mhc"),
        ("--mhc-start", "mhc_start", int, "POSITION", "Set the one-based inclusive start for --remove-mhc"),
        ("--mhc-end", "mhc_end", int, "POSITION", "Set the one-based inclusive end for --remove-mhc"),
    ):
        add(
            scope, option, type=kind, metavar=metavar, default=argparse.SUPPRESS,
            help=help_with_default(description, policy_defaults.get(f"chromosome.{key}")),
        )
    if not reharmonisation:
        add_compute_arguments(parser, group_title="Run controls")
    frequency = parser.add_argument_group("Allele-frequency reference panels")
    for role, reference, file_type, description in (
        ("orientation", harmonisation.default_eaf, "TSV table",
         "Reference frequency table used for allele orientation and study EAF/MAF validation. "
         "It does not fill missing study frequencies."),
        ("comparison", harmonisation.comparison_af, "VCF",
         "Reference VCF used for population-frequency annotation and comparison. "
         "Selected independently of the orientation reference; it does not fill missing study frequencies."),
    ):
        add(
            frequency, "--%s-af-source" % role,
            default=argparse.SUPPRESS,
            metavar="SOURCE",
            choices=tuple(reference.available_sources),
            help=(
                "%s\nOptions: %s.\n"
                "The resource directory must contain one %s per chromosome:\n%s\n%s."
                % (
                    description, ", ".join(reference.available_sources), file_type,
                    "\n".join("  %s: %s" % (source, reference.resource_examples[source])
                              for source in reference.available_sources),
                    format_cli_default(reference.source),
                )
            ),
        )
        add(
            frequency, "--%s-af-column" % role,
            default=argparse.SUPPRESS,
            metavar="COLUMN",
            help=help_with_default(
                "Population ALT-frequency column in the %s reference, such as EUR, AFR, or EAS" % role,
                reference.column,
            ),
        )
    policy_groups = {
        group: parser.add_argument_group(title) for group, title in POLICY_CLI_GROUPS.items()
    }
    for name, policy in CLI_POLICIES.items():
        kwargs = (
            {"choices": policy.validator.members, "metavar": "VALUE"}
            if policy.type == "enum" else {"type": float, "metavar": "FLOAT"}
        )
        default = policy_defaults.get(policy.key)
        help_text = f"{policy.cli_help}\n{format_cli_default(default)}"
        if policy.key == "strand.mode":
            help_text = help_with_choices(
                help_with_default(policy.cli_help, default),
                policy.validator.members,
                descriptions={
                    "auto": "Infer strand by matching informative SNPs to the reference file.",
                    "reference_aligned": "Declare that the study already uses the reference strand.",
                },
            )
        add(
            policy_groups[policy.group], "--" + name,
            default=argparse.SUPPRESS,
            help=help_text,
            **kwargs,
        )
    add(
        policy_groups["eaf"], "--eaf-replacement-file",
        default=argparse.SUPPRESS,
        metavar="PATH",
        help=help_with_default(
            "Optional ALT-frequency table used when the orientation reference supports "
            "a MAF interpretation for the selected study or external frequency. Accepts "
            "{build} and {chromosome}; supply --eaf-replacement-column together. "
            "The replacement must pass its own frequency checks",
            harmonisation.eaf_replacement_file,
        ),
    )
    add(
        policy_groups["eaf"], "--eaf-replacement-column",
        default=argparse.SUPPRESS,
        metavar="COLUMN",
        help=help_with_default(
            "ALT-frequency column in --eaf-replacement-file. Both replacement "
            "options must be supplied together; the replacement is never used "
            "as comparison evidence",
            harmonisation.eaf_replacement_column,
        ),
    )
    add(
        policy_groups["info"], "--fixed-info",
        type=_unit_interval_float,
        default=argparse.SUPPRESS,
        metavar="VALUE",
        help=(
            "Assign one INFO value (0 to 1) to all variants only when neither an "
            "internal INFO column nor an external INFO file is supplied. Internal "
            "INFO takes priority over external INFO."
        ),
    )
    statistics = parser.add_argument_group("P-value recovery and output")
    add(
        statistics, "--zero-p-action",
        choices=zero_p_policy.validator.members,
        default=argparse.SUPPRESS,
        metavar="ACTION",
        help=help_with_choices(
            help_with_default(
                "Handle reported P = 0. The zero-P floor is set by YAML pvalue.clip_low "
                f"(currently {policy_defaults.get('pvalue.clip_low')})",
                policy_defaults.get("pvalue.zero_action"),
            ),
            zero_p_policy.validator.members,
            descriptions={
                "recover": "If agreement passes, estimate two-sided P from Z or beta and SE, then apply the zero-P floor.",
                "reject": "Remove the variant.",
                "force-cap": "Assign the zero-P floor without checking agreement.",
            },
        ),
    )
    add(
        statistics, "--z-p-tolerance-log10",
        type=float,
        default=argparse.SUPPRESS,
        metavar="LP",
        help=help_with_default(
            "Set the maximum absolute -log10(P) difference between reported and "
            "Z-based P for recovery and Z/P QC. A difference of 1 means tenfold in P",
            policy_defaults.get("validation.z_pval_tolerance_log10"),
        ),
    )
    add(
        statistics, "--zero-p-min-agreement-percent",
        type=_percentage_as_fraction,
        default=argparse.SUPPRESS,
        metavar="PERCENT",
        help=help_with_default(
            "Set the agreement required for recovery (>0 to 100%%) study-wide "
            "and in the relevant strong-signal band. Count all valid positive P "
            "rows in the denominator, even without usable Z",
            f"{minimum_zero_p_agreement * 100:g}%%",
        ),
    )
    add(
        statistics, "--raw-p-output-action",
        choices=raw_p_output_policy.validator.members,
        metavar="ACTION",
        default=argparse.SUPPRESS,
        help=help_with_choices(
            help_with_default(
                "Write positive P in the raw-P compatibility table. GWAS-VCF uses harmonised values",
                policy_defaults.get("pvalue.raw_p_output_action"),
            ),
            raw_p_output_policy.validator.members,
            descriptions={
                "floor": "Raise values below --raw-p-floor to that minimum.",
                "preserve": "Keep canonical decimal values.",
            },
        ),
    )
    add(
        statistics, "--raw-p-floor",
        type=float,
        metavar="P",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Set the raw-P table minimum in floor mode. Use 0 < P < 1 "
            "with P/2 in the normal Float64 range",
            policy_defaults.get("pvalue.raw_p_floor"),
        ),
    )
    liftover = parser.add_argument_group("Liftover")
    add(
        liftover, "--liftover-swap", choices=POLICIES["vcf.liftover_swap"].validator.members, default=argparse.SUPPRESS,
        help=help_with_default(
            "Keep or exclude successfully lifted records with swapped or added reference alleles",
            policy_defaults.get("vcf.liftover_swap"),
        ),
    )
    add(
        liftover, "--no-liftover", dest="liftover_enabled", action="store_false", default=argparse.SUPPRESS,
        help=help_with_default(
            "Write only the input-build VCF. Skip conversion to the other genome build",
            "liftover enabled" if policy_defaults.get("vcf.liftover_enabled") else "liftover disabled",
        ),
    )
    validation = parser.add_argument_group("Outputs and validation")
    add(
        validation, "--no-consequence-annotation", dest="consequence_annotation_enabled",
        action="store_false", default=argparse.SUPPRESS,
        help=help_with_default(
            "Skip functional consequence annotation and omit INFO/BCSQ",
            "consequence annotation enabled" if consequence_annotation_enabled(policy_defaults)
            else "consequence annotation disabled",
        ),
    )
    add(
        validation, "--output-builds", metavar="BUILD",
        choices=POLICIES["vcf.output_builds"].validator.members,
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Select which genome build to publish as an indexed GWAS-VCF. "
            "Publishing both builds requires liftover",
            policy_defaults.get("vcf.output_builds"),
        ),
    )
    add(
        validation, "--validate",
        action="store_true",
        default=argparse.SUPPRESS,
        help=(
            "After harmonisation, compare each input dataset with its automatically "
            "selected same-build merged VCF. Report concordance findings without "
            "changing the harmonisation outcome.\n"
            f"{format_cli_default(harmonisation.concordance_validation.enabled)}"
        ),
    )
    add(
        validation, "--keep_gwas2vcf_intermediate",
        action="store_true",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Keep the merged raw GWAS-to-VCF adapter VCF and its index after "
            "successful final validation. Without this option, that intermediate "
            "is deleted; the final GRCh37 and GRCh38 VCFs are always retained",
            policy_defaults.get("vcf.keep_gwas2vcf_intermediate"),
        ),
    )
    return parser




def _eaf_replacement_input_files(config) -> dict[str, Path]:
    """Resolve declared replacement dependencies without reading table contents."""
    specification = config.modules.harmonisation.eaf_replacement_file
    if specification is None:
        return {}
    try:
        files = validate_external_resource_spec(
            Path(specification).expanduser(),
            excluded_chromosomes=excluded_chromosome_labels(
                load_policies(config.modules.harmonisation.policies)
            ),
        )
    except (OSError, ValueError) as exc:
        raise ConfigurationError(
            "Invalid argument --eaf-replacement-file "
            "(modules.harmonisation.eaf_replacement_file): %s" % exc
        ) from exc
    return {str(path): path for path in files}


def _load_harmonisation_configuration(args):
    """Resolve canonical YAML and explicit overrides before paired validation."""
    config = load_run_configuration_for_module(
        "harmonisation", getattr(args, "run_config", None),
        module_overrides=explicit_overrides(args, CLI_OVERRIDE_PATHS),
    )
    policies = load_policies(config.modules.harmonisation.policies)
    if getattr(args, "output_builds", None) == "both" and not policies.get("vcf.liftover_enabled"):
        raise ConfigurationError("Invalid argument --output-builds both. Publishing both builds requires liftover.")
    return config


def resolve_harmonisation_configuration(arguments):
    """Share effective CLI/YAML settings with display and direct checkpoints."""
    # Discovery is exploratory: the real CLI owns parse diagnostics inside the
    # screen recorder, including errors under --hide-screen.
    diagnostics = io.StringIO()
    try:
        with redirect_stderr(diagnostics):
            args = get_harmonisation_parser().parse_args(arguments)
    except SystemExit as exc:
        raise ConfigurationError(diagnostics.getvalue().strip()) from exc
    return _load_harmonisation_configuration(args)


def harmonisation_checkpoint_inputs(arguments, configuration) -> dict[str, Path] | int:
    """Discover configured resource files and selected sample-sheet sources."""
    if not arguments or "--help" in arguments or "-h" in arguments:
        return {}
    args = get_harmonisation_parser().parse_args(arguments)
    rows = []
    issues = []
    if hasattr(args, "sample_sheet") and Path(args.sample_sheet).is_file():
        try:
            rows = _load_selected_sample_sheet(args, issues)
        except ConfigurationError as exc:
            if hasattr(args, "dataset_id"):
                _assert_safe_reporting(
                    configuration, (), issues,
                    source_files=(args.sample_sheet, getattr(args, "run_config", None)),
                )
                return _report_configuration_error(args, configuration, exc)
    try:
        inputs = _eaf_replacement_input_files(configuration)
        if hasattr(args, "sample_sheet"):
            sources = _declared_reporting_sources(
                configuration, rows, (), (), checkpoint_inventory=True,
            )
            inputs.update({
                str(path): path for path in sources
                if path.is_file() and path.stat().st_size > 0
            })
        return inputs
    except ConfigurationError as exc:
        _append_run_log(
            _top_run_log(configuration, configuration.run.output_directory),
            "ERROR", str(exc),
        )
        raise


def _module_policy_block(config) -> dict[str, Any]:
    # Canonical execution settings already include explicit CLI overrides.
    # Exported module templates retain null library-call budgets, which must
    # not replace the resolved run budgets. Normalise dotted/nested policies
    # through their shared loader before applying these execution settings.
    policies = load_policies(
        config.modules.harmonisation.policies,
        base={"logging.level": config.logging.file_level},
    )
    return policies.with_overrides({
        "execution": {
            "total_cpu_budget": config.execution.threads,
            "memory_budget_gb": config.execution.memory_gb,
        },
    }).nested_dict()


def harmonisation_executable_requirements(config) -> dict[str, str]:
    """Return the configured binaries required by harmonisation execution."""
    executables = config.resources.executables
    return {
        "bash": executables.bash,
        "bcftools": executables.bcftools,
        "python": executables.python,
        "tabix": executables.tabix,
    }


def _resolve_harmonisation_executables(config) -> dict[str, str]:
    return require_binaries(
        harmonisation_executable_requirements(config),
        plugins=(config.modules.harmonisation.vcf_processing.liftover_plugin,)
        if load_policies(config.modules.harmonisation.policies).get("vcf.liftover_enabled")
        else (),
    )


def _require_harmonisation_inputs(args, configuration) -> None:
    require_resolved_arguments((
        RequiredArgument("--sample-sheet", None, getattr(args, "sample_sheet", None)),
        RequiredArgument("--resource-directory", "resources.root", configuration.resources.root),
    ))


def validate_harmonisation_startup(arguments, configuration) -> dict[str, str] | int:
    """Check entry inputs and resolve the actual commands before checkpointing."""
    args = get_harmonisation_parser().parse_args(arguments)
    source_files = (getattr(args, "sample_sheet", None), getattr(args, "run_config", None))
    problems = []
    try:
        _require_harmonisation_inputs(args, configuration)
    except ConfigurationError as exc:
        problems.append(str(exc))
    if source_files[0]:
        try:
            require_nonempty_file(source_files[0], "--sample-sheet", error_type=ConfigurationError)
        except ConfigurationError as exc:
            problems.insert(0, "Sample sheet %s. %s" % (Path(source_files[0]).name, exc))
    if problems:
        _assert_safe_reporting(configuration, (), source_files=source_files)
        error = ConfigurationError("\n".join(problems))
        return _report_configuration_error(args, configuration, error, label="Startup validation")
    try:
        return _resolve_harmonisation_executables(configuration)
    except MissingExecutableError as exc:
        error = ConfigurationError(
            "%s. Active Conda prefix: %s. BCFTOOLS_PLUGINS: %s. "
            "Activate the PostGWAS environment with the required tools, or check the "
            "paths in resources.executables in your run configuration. "
            "To verify the plugin, run bcftools plugin -l in the analysis environment."
            % (str(exc).rstrip("."), os.environ.get("CONDA_PREFIX") or "unset",
               os.environ.get("BCFTOOLS_PLUGINS") or "unset")
        )
        # Only the sheet is read here, to protect its declared inputs from log writes.
        issues = []
        try:
            rows = load_harmonisation_sample_sheet(args.sample_sheet, issues=issues, validate_files=False)
        except ConfigurationError:
            rows = []
        _assert_safe_reporting(configuration, rows, issues, source_files=source_files)
        return _report_configuration_error(args, configuration, error, label="Startup dependency")


def _engine_defaults(config, resolved_executables=None) -> dict[str, Any]:
    """Build the engine configuration from the resolved run config."""
    harmonisation = config.modules.harmonisation
    mapping = harmonisation.external_eaf_mapping

    def reference_mapping(value) -> dict[str, str]:
        return {
            "chr": value.chromosome,
            "pos": value.position,
            "a1": value.effect_allele,
            "a2": value.other_allele,
            "delimiter": value.delimiter,
        }

    policy_block = _module_policy_block(config)
    return {
        "executables": dict(
            resolved_executables
            if resolved_executables is not None
            else harmonisation_executable_requirements(config)
        ),
        "executables_prevalidated": resolved_executables is not None,
        "compression_executable": config.resources.executables.pigz,
        "default_eaf_reference_source": harmonisation.default_eaf.source,
        "default_eaf_reference_column": harmonisation.default_eaf.column,
        "eaf_replacement_file": harmonisation.eaf_replacement_file,
        "eaf_replacement_column": harmonisation.eaf_replacement_column,
        "default_comparison_af_file": harmonisation.comparison_af.source,
        "default_comparison_af_column": harmonisation.comparison_af.column,
        "default_dbsnp": harmonisation.reference.dbsnp_source,
        "default_eaf_colmap": reference_mapping(
            harmonisation.default_eaf_mapping
        ),
        "external_eaf_colmap": reference_mapping(mapping),
        "external_info_colmap": reference_mapping(
            harmonisation.external_info_mapping
        ),
        "build_check_colmap": reference_mapping(
            harmonisation.build_check_mapping
        ),
        "resource_layout": harmonisation.resource_layout.model_dump(),
        "output_layout": dict(harmonisation.output_layout.root),
        "gwas2vcf_input": harmonisation.gwas2vcf_input.model_dump(),
        "vcf_processing": harmonisation.vcf_processing.model_dump(),
        "qc_summary": config.modules.qc_summary.model_dump(mode="json"),
        "population_frequency_qc": harmonisation.population_frequency_qc.model_dump(),
        "external_reference_staging": (
            harmonisation.external_reference_staging.model_dump()
        ),
        # Resolved global presentation settings are passed through to the
        # engine; this is not a second user-configurable default.
        "terminal_progress": {
            "enabled": config.logging.show_progress,
            "outcome_label_width": config.logging.terminal_label_width,
        },
        "policies": policy_block,
    }


def _write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    temporary.replace(path)


def _initial_run_summary_record(
    row: HarmonisationSampleSheetRow | None = None, *, dataset_id=None, input_file=None,
) -> dict[str, Any]:
    """Create one row before analysis so every selected dataset is represented."""
    record = {field: None for field in _RUN_SUMMARY_FIELDS}
    record.update({
        "dataset_id": row.dataset_id if row is not None else dataset_id,
        "input_file": str(row.input_file) if row is not None else input_file,
        "status": "NOT_RUN",
    })
    return record


def _read_summary_manifest(path: Path, *, required: bool) -> dict[str, Any]:
    """Read one dataset manifest for run-level reporting."""
    if not path.is_file():
        if required:
            raise RunSummaryError(
                "Dataset completed without its required run manifest: %s" % path
            )
        return {}
    try:
        document = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        if required:
            raise RunSummaryError(
                "Cannot read the completed dataset manifest %s: %s" % (path, exc)
            ) from exc
        return {}
    if not isinstance(document, dict):
        if required:
            raise RunSummaryError(
                "Dataset run manifest must contain a JSON object: %s" % path
            )
        return {}
    return document


def _single_line(value: Any) -> str | None:
    """Keep failure details readable as one CSV cell and one terminal line."""
    if value is None:
        return None
    text = " ".join(str(value).split())
    return text or None


def _percentage_value(numerator: Any, denominator: Any) -> float | None:
    """Return a numeric percentage while preserving unavailable denominators."""
    if numerator is None or denominator is None:
        return None
    try:
        denominator_value = float(denominator)
        if denominator_value <= 0:
            return None
        return 100.0 * float(numerator) / denominator_value
    except (TypeError, ValueError, ZeroDivisionError):
        return None


def _automatically_detected(source: Any) -> bool | None:
    """Expose detector provenance explicitly without altering its raw label."""
    if source is None:
        return None
    return str(source).strip().lower() == "detector"


def _read_qc_assessment_report(
    manifest_path: Path,
    manifest: dict[str, Any],
    *,
    required: bool,
) -> dict[str, Any]:
    """Load the persisted QC metrics without rereading the merged VCF."""
    summary = manifest.get("qc_assessment") or {}
    report_value = (summary.get("reports") or {}).get("json")
    if not report_value:
        if required:
            raise RunSummaryError(
                "Completed dataset manifest does not identify its required QC "
                "assessment JSON: %s" % manifest_path
            )
        return {}
    report_path = Path(report_value).expanduser()
    if not report_path.is_absolute():
        report_path = manifest_path.parent / report_path
    report_path = report_path.resolve()
    if not report_path.is_file():
        if required:
            raise RunSummaryError(
                "Completed dataset is missing its required QC assessment JSON: %s"
                % report_path
            )
        return {}
    try:
        document = json.loads(report_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise RunSummaryError(
            "Cannot read the QC assessment JSON %s: %s" % (report_path, exc)
        ) from exc
    if not isinstance(document, dict):
        raise RunSummaryError(
            "QC assessment JSON must contain an object: %s" % report_path
        )
    return document


def _qc_run_summary_fields(
    pre_vcf: dict[str, Any],
    assessment: dict[str, Any],
) -> dict[str, Any]:
    """Flatten already-calculated final-QC evidence into CSV-ready values."""
    raw = assessment.get("raw") or {}
    passed = assessment.get("qc_passed") or {}
    total_snps = raw.get("num_snps")
    passed_snps = passed.get("num_snps")
    comparable = raw.get("af_comparable")
    mismatched = raw.get("af_difference_above_cutoff")

    def nonnegative_difference(total: Any, subset: Any) -> int | None:
        if total is None or subset is None:
            return None
        try:
            difference = int(total) - int(subset)
        except (TypeError, ValueError):
            return None
        return difference if difference >= 0 else None

    failed_snps = nonnegative_difference(total_snps, passed_snps)
    concordant = nonnegative_difference(comparable, mismatched)
    return {
        "final_vcf_snps": total_snps,
        "final_vcf_indels_or_other_variants": raw.get("num_non_snps"),
        "qc_active_rule_count": assessment.get("active_rule_count"),
        "qc_passed_snps": passed_snps,
        "qc_failed_snps": failed_snps,
        "qc_passed_snp_percent": _percentage_value(passed_snps, total_snps),
        "qc_failed_snp_percent": _percentage_value(failed_snps, total_snps),
        "af_comparable_variants": comparable,
        "af_concordant_variants": concordant,
        "af_concordance_percent": _percentage_value(concordant, comparable),
        "af_mismatched_variants": mismatched,
        "af_mismatch_percent": _percentage_value(mismatched, comparable),
        "study_af_missing": raw.get("study_af_missing"),
        "reference_af_missing": raw.get("external_af_missing"),
        "af_difference_cutoff": assessment.get("af_difference_cutoff"),
        "pre_vcf_invalid_effect_statistic_removals": pre_vcf.get(
            "total_variant_with_invalid_beta_se"
        ),
        "qc_passed_missing_or_invalid_neff": passed.get(
            "effective_sample_size_missing_or_invalid"
        ),
        "qc_passed_missing_imputation_score": passed.get("format_si_missing"),
        "neff_reference_quantile": assessment.get(
            "sample_size_reference_quantile"
        ),
        "neff_reference_value": raw.get(
            "effective_sample_size_reference_quantile_value"
        ),
        "neff_minimum_fraction_of_reference": assessment.get(
            "sample_size_minimum_fraction_of_reference"
        ),
        "neff_minimum_threshold": raw.get(
            "effective_sample_size_minimum_threshold"
        ),
        "raw_low_neff_variants": raw.get(
            "effective_sample_size_below_minimum_threshold"
        ),
        "raw_low_neff_percent": _percentage_value(
            raw.get("effective_sample_size_below_minimum_threshold"),
            raw.get("effective_sample_size_available"),
        ),
        "qc_passed_low_neff_variants": passed.get(
            "effective_sample_size_below_minimum_threshold"
        ),
        "qc_passed_low_neff_percent": _percentage_value(
            passed.get("effective_sample_size_below_minimum_threshold"),
            passed.get("effective_sample_size_available"),
        ),
        "qc_passed_neff_upper_outliers": passed.get(
            "effective_sample_size_above_outlier_threshold"
        ),
    }


def _run_summary_record(
    row: HarmonisationSampleSheetRow,
    *,
    status: str,
    manifest_path: Path,
    manifest: dict[str, Any],
    strand_reference_panel: str,
    strand_reference_population: str,
    comparison_af_panel: str,
    comparison_af_population: str,
    failure: Any = None,
    report_context: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Flatten already-calculated dataset and chromosome evidence into one row."""
    record = _initial_run_summary_record(row)
    dataset = manifest.get("dataset") or {}
    build = dataset.get("genome_build") or {}
    decisions = dataset.get("study_decisions") or {}
    strand = get_strand_orientation_summary(dataset)
    population = manifest.get("population_frequency_qc") or {}
    pre_vcf = manifest.get("pre_vcf_summary") or {}
    assessment_summary = manifest.get("qc_assessment") or {}
    assessment = _read_qc_assessment_report(
        manifest_path,
        manifest,
        required=str(status).upper() in {"OK", "PARTIAL", "CONCORDANCE_FAILED"},
    )
    if report_context is not None:
        # Preserve the already-loaded rule and diagnostic evidence for the HTML
        # view; do not reopen the QC JSON or reread any scientific data.
        report_context["qc_assessment"] = assessment
    reconciliation = dataset.get("reconciliation") or {}
    inferred_build = build.get("inferred_build")
    forced_build = build.get("forced") is True
    manifest_failure = manifest.get("failure") or {}
    failure_reason = failure
    if failure_reason is None and isinstance(manifest_failure, dict):
        failure_reason = manifest_failure.get("message")
    failed_chromosomes = manifest.get("failed_chromosomes") or dataset.get("failed")
    if failure_reason is None and str(status).upper() == "PARTIAL" and failed_chromosomes:
        failure_reason = "Failed chromosomes: %s." % ", ".join(map(str, failed_chromosomes))

    liftover = manifest.get("liftover") or {}
    record.update({
        "status": str(status).upper(),
        "liftover_status": liftover.get("status"),
        "liftover_swap_policy": liftover.get("swap_policy"),
        **{
            f"liftover_{key}": liftover.get(key)
            for key in ("swapped", "reference_added", "swap_excluded", "rejected")
        },
        "failure_reason": _single_line(failure_reason),
        "genome_build": inferred_build,
        "genome_build_detected": None if forced_build else inferred_build,
        "genome_build_source": (
            "policy" if forced_build else "low_coverage_fallback"
            if build.get("acceptance_path") == "low_coverage_fallback"
            else "detector" if inferred_build else None
        ),
        "effect_type": decisions.get("effect_type"),
        "effect_type_detected": decisions.get("effect_type_detected"),
        "effect_type_source": decisions.get("effect_type_source"),
        "effect_type_automatically_detected": _automatically_detected(
            decisions.get("effect_type_source")
        ),
        "effect_scale": effect_scale_description(decisions.get("effect_type")),
        "p_value_type": decisions.get("pvalue_type"),
        "p_value_type_detected": decisions.get("pvalue_type_detected"),
        "p_value_type_source": decisions.get("pvalue_type_source"),
        "p_value_type_automatically_detected": _automatically_detected(
            decisions.get("pvalue_type_source")
        ),
        "frequency_type": decisions.get("frequency_type"),
        "frequency_type_source": decisions.get("eaf_is_maf_source"),
        "strand_consensus": decisions.get("strand") or strand.get("study_consensus"),
        "strand_status": strand.get("status"),
        "strand_metadata_complete": strand.get("metadata_complete"),
        "strand_reference_panel": strand_reference_panel,
        "strand_reference_population": (
            strand.get("reference_population") or strand_reference_population
        ),
        "strand_reference_file_count": strand.get("reference_file_count"),
        "strand_reference_files": json.dumps(
            strand.get("reference_files") or [], separators=(",", ":"),
        ),
        "strand_chromosomes_expected": strand.get("chromosomes_expected"),
        "strand_chromosomes_completed": strand.get("chromosomes_completed"),
        "strand_chromosomes_summarized": strand.get("chromosomes_summarized"),
        "strand_variants_evaluated": strand.get("variants_evaluated"),
        "strand_matched": strand.get("variants_matched"),
        "strand_forward": strand.get("forward"),
        "strand_forward_swapped": strand.get("forward_swapped"),
        "strand_reverse_complement": strand.get("reverse_complement"),
        "strand_reverse_complement_swapped": strand.get(
            "reverse_complement_swapped"
        ),
        "strand_reference_unmatched_detected": strand.get(
            "reference_unmatched_detected"
        ),
        "strand_reference_unmatched_retained": strand.get(
            "reference_unmatched_retained"
        ),
        "strand_reference_unmatched": strand.get("reference_unmatched"),
        "strand_palindromic_frequency_conflict": strand.get(
            "palindromic_frequency_conflict"
        ),
        "strand_palindromic_conflicts_detected": strand.get("palindromic_conflicts_detected"),
        "strand_palindromic_conflicts_forwarded": strand.get("palindromic_conflicts_forwarded"),
        "strand_palindromic_conflicts_retained_consensus": strand.get("palindromic_conflicts_retained_consensus"),
        "strand_palindromic_orientation_unavailable": strand.get(
            "palindromic_orientation_unavailable"
        ),
        "strand_palindromic_frequency_discordant": strand.get(
            "palindromic_frequency_discordant"
        ),
        "strand_palindromic_ambiguous": strand.get("palindromic_ambiguous"),
        "strand_reference_ambiguous": strand.get("reference_ambiguous"),
        "strand_reference_ambiguous_forwarded": strand.get("reference_ambiguous_forwarded"),
        "strand_multiallelic_effect_orientation_unsupported": strand.get("multiallelic_effect_orientation_unsupported"),
        "strand_native_multiallelic_eaf_swap_unsupported": strand.get("native_multiallelic_eaf_swap_unsupported"),
        "strand_removed_total": strand.get("removed_total"),
        "strand_accounting_balanced": strand.get("accounting_balanced"),
        "closest_population": population.get("closest_population"),
        "comparison_af_panel": comparison_af_panel,
        "comparison_af_population": comparison_af_population,
        "input_variants": (
            pre_vcf.get("total_variant_infile")
            if pre_vcf.get("total_variant_infile") is not None
            else build.get("input_variants")
        ),
        "input_ready_variants": (
            pre_vcf.get("total_variant_remaining_for_harmonisation")
            if pre_vcf.get("total_variant_remaining_for_harmonisation")
            is not None
            else build.get("input_variants")
        ),
        "input_ready_snps": pre_vcf.get("total_variant_ready_snps"),
        "input_ready_indels_or_other_variants": pre_vcf.get(
            "total_variant_ready_indels_or_other"
        ),
        "excluded_chromosome_variants": pre_vcf.get(
            "total_variant_removed_excluded_chromosomes"
        ),
        "excluded_indel_variants": pre_vcf.get("total_variant_removed_excluded_indels"),
        "excluded_region_variants": pre_vcf.get("total_variant_removed_excluded_region"),
        "excluded_palindromic_variants": pre_vcf.get("total_variant_removed_palindromic_by_user"),
        "parsed_variants": reconciliation.get("rows_read"),
        "rejected_variants": reconciliation.get("rejected"),
        "unprocessed_failed_chromosome_variants": reconciliation.get(
            "unprocessed_failed_chromosome_rows"
        ),
        "row_accounting_balanced": reconciliation.get("balanced"),
        "row_accounting_complete": reconciliation.get("complete"),
        "harmonised_variants": (
            pre_vcf.get("total_variant_passed_chromosome_harmonisation")
            if pre_vcf.get("total_variant_passed_chromosome_harmonisation")
            is not None
            else reconciliation.get("rows_exported")
        ),
        "final_vcf_variants": assessment_summary.get("raw_variants"),
        "qc_passed_variants": assessment_summary.get("qc_passed_variants"),
        "manifest": str(manifest_path) if manifest_path.is_file() else None,
    })
    record.update(_qc_run_summary_fields(pre_vcf, assessment))
    return record


def _write_run_summary(
    path: Path,
    records: list[dict[str, Any]],
    evidence: dict[str, dict[str, str]],
) -> None:
    """Write one row per dataset with the same evidence as the HTML report."""
    fields = (*_RUN_SUMMARY_FIELDS, *dict.fromkeys(
        field for details in evidence.values() for field in details
    ))
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=fields)
    writer.writeheader()
    for record in records:
        summary = {field: summary_field_text(record.get(field)) for field in _RUN_SUMMARY_FIELDS}
        writer.writerow({
            **evidence.get(record["dataset_id"], {}),
            **summary,
        })
    try:
        _write_text(path, stream.getvalue())
    except OSError as exc:
        raise RunSummaryError(
            "Cannot write the required harmonisation run summary %s: %s"
            % (path, exc)
        ) from exc


def _write_html_reports(
    *,
    run_path: Path,
    records: dict[str, dict[str, Any]],
    manifests: dict[str, dict[str, Any]],
    dataset_paths: dict[str, Path],
    changed_dataset: str | None = None,
    csv_path: Path | None = None,
) -> None:
    """Write the run report pair and dataset HTML from the same saved evidence."""
    dataset_ids = (
        [changed_dataset]
        if changed_dataset is not None
        else list(records)
    )
    for dataset_id in dataset_ids:
        try:
            write_dataset_html_report(
                dataset_paths[dataset_id],
                records[dataset_id],
                manifests.get(dataset_id) or {},
            )
        except (KeyError, OSError, TypeError, ValueError) as exc:
            path = dataset_paths.get(dataset_id, dataset_id)
            raise HtmlReportError(
                "Cannot write the required dataset harmonisation HTML report "
                "%s: %s" % (path, exc)
            ) from exc
    csv_evidence = {} if csv_path is not None else None
    try:
        write_run_html_report(
            run_path,
            list(records.values()),
            manifests,
            summary_fields=_RUN_SUMMARY_FIELDS,
            csv_evidence=csv_evidence,
        )
    except (OSError, TypeError, ValueError) as exc:
        raise HtmlReportError(
            "Cannot write the required combined harmonisation HTML report %s: %s"
            % (run_path, exc)
        ) from exc
    if csv_path is not None and csv_evidence is not None:
        _write_run_summary(csv_path, list(records.values()), csv_evidence)


def _run_summary_block(
    path: Path,
    html_path: Path,
    records: list[dict[str, Any]],
) -> str:
    """Show final report locations and dataset-status composition."""
    successful = sum(
        str(record.get("status") or "").upper() == "OK" for record in records
    )
    partial = sum(
        str(record.get("status") or "").upper() == "PARTIAL"
        for record in records
    )
    unfinished = sum(
        str(record.get("status") or "").upper() in {"NOT_RUN", "RUNNING"}
        for record in records
    )
    failed = sum(
        str(record.get("status") or "").upper()
        not in {"OK", "PARTIAL", "NOT_RUN", "RUNNING"}
        for record in records
    )
    lines = [
        screen_line("decision", "Harmonisation run summary", indent=4),
        screen_field(
            "count", "Datasets",
            "%d total · %d OK · %d partial · %d failed · %d not finished"
            % (len(records), successful, partial, failed, unfinished),
            indent=8, label_width=18,
        ),
        screen_field(
            "info", "CSV", path,
            indent=8, label_width=18,
        ),
        screen_field(
            "info", "HTML", html_path,
            indent=8, label_width=18,
        ),
    ]
    for record in records:
        status = str(record.get("status") or "NOT_RUN").upper()
        if status == "OK":
            continue
        lines.append(screen_field(
            "warning" if status in {"PARTIAL", "NOT_RUN", "RUNNING"} else "error",
            str(record.get("dataset_id") or "Dataset"), status,
            indent=8, label_width=18,
        ))
        for label, key in (("Stage", "failure_stage"), ("Reason", "failure_reason"), ("Log", "dataset_log")):
            if record.get(key):
                lines.append(screen_field(
                    "info", label, record[key], indent=12, label_width=14,
                ))
    return "\n".join(lines)


def _write_preflight_failure_run_summary(
    config,
    rows: list[HarmonisationSampleSheetRow],
    failure: Any,
    *,
    sample_sheet: str | Path | None = None,
) -> Path:
    """Represent every selected dataset when command preflight stops the run."""
    _assert_safe_reporting(config, rows, source_files=(sample_sheet,))
    output_root = Path(config.run.output_directory).expanduser().resolve()
    report_paths = _screen_report_paths(config, rows)
    html_paths, run_html_path = _html_report_paths(config, rows)
    top_metadata = _runtime_path(
        config, output_root, "top_metadata_directory",
    )
    path = _runtime_path(config, top_metadata, "run_summary_file")
    records = []
    for row in rows:
        record = _initial_run_summary_record(row)
        record.update({
            "status": "PREFLIGHT_FAILED",
            "failure_reason": _single_line(failure),
            "failure_stage": "initial preflight",
            "screen_report": str(report_paths[row.dataset_id]),
            "html_report": str(html_paths[row.dataset_id]),
        })
        records.append(record)
        report = "\n".join([
            screen_line("run", _PREPARATION_TITLE, indent=4),
            screen_field(
                "info", "Dataset", row.dataset_id,
                indent=8, label_width=20,
            ),
            screen_field(
                "error", "Preflight failed", failure,
                indent=8, label_width=20,
            ),
        ]) + "\n"
        try:
            _write_text(report_paths[row.dataset_id], report)
        except OSError as exc:
            raise ScreenReportError(
                "Cannot write the required harmonisation screen report %s: %s"
                % (report_paths[row.dataset_id], exc)
            ) from exc
    record_map = {record["dataset_id"]: record for record in records}
    _write_html_reports(
        run_path=run_html_path,
        csv_path=path,
        records=record_map,
        manifests={
            row.dataset_id: {
                "report_context": _html_report_context(
                    config, row, sample_sheet=sample_sheet,
                ),
            }
            for row in rows
        },
        dataset_paths=html_paths,
    )
    return path


def _runtime_path(config, root, setting: str, **values) -> Path:
    pattern = getattr(config.modules.harmonisation.runtime, setting)
    return configured_output_path(root, pattern, **values)


def _top_run_log(config, root) -> Path:
    metadata = _runtime_path(config, root, "top_metadata_directory")
    return configured_output_path(metadata, config.logging.filename)


def _expanded_source_paths(sources, *, exclusions=()):
    """Collect literal sources and existing members of their path templates."""
    expanded = set()
    for value in sources:
        if not value:
            continue
        declared = Path(value).expanduser()
        expanded.add(declared.resolve())
        try:
            expanded.update(matching_external_resource_files(
                declared, include_empty=True, excluded_chromosomes=exclusions,
            ))
        except ValueError:
            pass  # Invalid syntax retains its original preflight diagnostic.
    return expanded


def _study_source_paths(rows, *, exclusions=()):
    return _expanded_source_paths(
        (value for row in rows for value in (
            row.input_file, row.external_eaf_file, row.external_info_file,
        )),
        exclusions=exclusions,
    )


def _declared_reporting_sources(
    config, rows, issues, source_files, *, checkpoint_inventory=False,
):
    """Collect declared sources and existing template members without reading data."""
    policies = load_policies(config.modules.harmonisation.policies)
    exclusions = excluded_chromosome_labels(policies) if checkpoint_inventory else ()
    expanded = _study_source_paths(rows, exclusions=exclusions)
    expanded.update(_expanded_source_paths([
        *source_files, config.modules.harmonisation.eaf_replacement_file,
        *(value for issue in issues for value in issue.get("source_paths", [issue.get("input_file")])),
    ], exclusions=exclusions))
    if config.resources.root is not None:
        defaults = _engine_defaults(config)
        resource_maps = {}
        scope = config.modules.harmonisation.resource_preflight
        chromosomes = scope.chromosomes
        if checkpoint_inventory:
            # The build and observed chromosomes are resolved later from the
            # study. Include configured candidates beyond the structural scope.
            chromosomes = retained_chromosome_scope(
                dict.fromkeys([
                    *chromosomes,
                    *allowed_coordinate_chromosomes(
                        policies, drop_mt=bool(policies.get("chromosome.drop_mt")),
                    ),
                ]),
                policies,
            )
        for build in defaults["vcf_processing"]["target_builds"]:
            expanded.add(configured_output_path(config.resources.root, defaults["resource_layout"]["build_check"], build=build))
            for chromosome in chromosomes:
                resource_maps[(build, chromosome)] = build_resource_map(
                    chromosome=chromosome, grch_version=build,
                    target_build=defaults["vcf_processing"]["target_builds"][build],
                    resource_folder=config.resources.root, resource_layout=defaults["resource_layout"],
                    default_eaf_reference_source=defaults["default_eaf_reference_source"],
                    default_comparison_af_file=defaults["default_comparison_af_file"], dbsnp=defaults["default_dbsnp"],
                    default_eaf_reference_column=defaults["default_eaf_reference_column"],
                    default_comparison_af_column=defaults["default_comparison_af_column"],
                    user_eaf_file=None, user_eaf_column=None, user_info_file=None, user_info_column=None,
                    validate_files=False,
                    liftover_enabled=requires_liftover(policies, build),
                    annotation_enabled=consequence_annotation_enabled(policies),
                )
        expanded.update(resource_preflight_file_paths(
            resource_maps, include_alternate_indexes=checkpoint_inventory,
        ))
    return {path.resolve() for path in expanded}


def _assert_safe_reporting(config, rows, issues=(), *, source_files=()):
    """Refuse input/report aliases before any report writer can mutate a source."""
    sources = _declared_reporting_sources(config, rows, issues, source_files)
    safe_ids = []
    for issue in issues:
        try:
            safe_ids.append(validate_filename_component(issue.get("dataset_id") or "", "dataset_id"))
        except ValueError:
            pass  # Unsafe IDs are reported by the existing global identity gate.
    root = Path(config.run.output_directory).expanduser().resolve()
    metadata = _runtime_path(config, root, "top_metadata_directory")
    destinations = [_runtime_path(config, metadata, key) for key in
        ("resolved_config_file", "preflight_report_file", "run_summary_file", "run_html_report")]
    destinations.append(_top_run_log(config, root))
    destinations.append(configured_output_path(root, config.logging.screen_log_file))
    destinations.extend(_screen_report_paths(config, rows, extra_dataset_ids=safe_ids).values())
    html_paths, _ = _html_report_paths(config, rows, extra_dataset_ids=safe_ids)
    destinations.extend(html_paths.values())
    destinations.extend(_dataset_output_paths(
        config, rows, output_key="raw_p_output", error_type=ReportInputCollisionError,
    ).values())
    for dataset_id in dict.fromkeys([row.dataset_id for row in rows] + safe_ids):
        metadata = _runtime_path(config, root, "metadata_directory", dataset_id=dataset_id)
        destinations.extend(_runtime_path(config, metadata, key) for key in
            ("resolved_config_file", "sample_sheet_row_file", "command_file", "supplied_config_file"))
        destinations.append(configured_output_path(metadata, config.logging.filename))
    source_identities = set()
    for path in sources:
        if path.is_file():
            metadata = path.stat()
            source_identities.add((metadata.st_dev, metadata.st_ino))
    for path in destinations:
        collision = path.resolve() in sources
        if not collision and path.is_file():
            metadata = path.stat()
            collision = (metadata.st_dev, metadata.st_ino) in source_identities
        if collision:
            raise ReportInputCollisionError("Required reporting destination would overwrite a declared scientific input: %s" % path)


def _fixed_info_cli_value(args, config) -> float | None:
    """Return the explicit fallback while rejecting run-config activation."""
    if hasattr(args, "fixed_info"):
        return float(args.fixed_info)
    if config.modules.harmonisation.fixed_info.value is not None:
        raise ConfigurationError(
            "fixed_info.value cannot be set in a run configuration. Supply "
            "the explicit command-line option --fixed-info VALUE instead."
        )
    return None


def _sample_sheet_display(sample_sheet: str | Path | None) -> str | Path:
    """Resolve a CLI sheet path while labelling validated direct API input."""
    if sample_sheet is None:
        return "Direct API input — no sample-sheet path"
    return Path(sample_sheet).expanduser().resolve()


def _preparation_block(
    *,
    sample_sheet: str | Path | None,
    dataset_count: int,
    resource_directory: str | Path,
    output_directory: str | Path,
) -> str:
    """Render the run-level context before per-dataset output begins."""
    sample_sheet_display = _sample_sheet_display(sample_sheet)
    return "\n".join([
        screen_line("run", _PREPARATION_TITLE, indent=4),
        screen_field(
            "info", "Sample sheet", sample_sheet_display,
            indent=8, label_width=20,
        ),
        screen_field(
            "count", "Datasets selected", dataset_count,
            indent=8, label_width=20,
        ),
        screen_field(
            "info", "Resource directory", resource_directory,
            indent=8, label_width=20,
        ),
        screen_field(
            "info", "Output directory", output_directory,
            indent=8, label_width=20,
        ),
        screen_field(
            "info", "Current stage", _PREPARATION_STAGE,
            indent=8, label_width=20,
        ),
    ])


def _dataset_start_block(
    *,
    dataset_index: int,
    dataset_count: int,
    dataset_id: str,
    input_file: str | Path,
) -> str:
    """Render the identity and progress position of the next dataset."""
    return "\n".join([
        screen_line(
            "run",
            "Starting dataset %d of %d — %s"
            % (dataset_index, dataset_count, dataset_id),
            indent=4,
        ),
        screen_field(
            "info", "Summary statistics", input_file,
            indent=8, label_width=20,
        ),
    ])


def _write_run_metadata(config, args, row: HarmonisationSampleSheetRow) -> Path:
    root = Path(config.run.output_directory).expanduser().resolve()
    metadata = _runtime_path(
        config, root, "metadata_directory", dataset_id=row.dataset_id,
    )
    metadata.mkdir(parents=True, exist_ok=True)
    write_resolved_configuration(
        config,
        _runtime_path(config, metadata, "resolved_config_file"),
        modules=("harmonisation", "qc_summary"),
        resource_paths=_RESOLVED_RESOURCE_PATHS,
    )
    _write_text(
        _runtime_path(config, metadata, "sample_sheet_row_file"),
        json.dumps(row.model_dump(mode="json"), indent=2, sort_keys=True) + "\n",
    )
    _write_text(
        _runtime_path(config, metadata, "command_file"),
        " ".join(sys.argv) + "\n",
    )
    if hasattr(args, "run_config"):
        shutil.copyfile(
            args.run_config,
            _runtime_path(config, metadata, "supplied_config_file"),
        )
    return metadata


def _run_validated_rows(
    args,
    config,
    rows: list[HarmonisationSampleSheetRow],
    resolved_executables=None,
    screen_router: _DatasetScreenRouter | None = None,
    preflight_failures=None,
):
    preflight_failures = preflight_failures or {}
    if screen_router is None:
        _assert_safe_reporting(config, rows, preflight_failures.values(),
            source_files=(getattr(args, "sample_sheet", None), getattr(args, "run_config", None)))
        report_paths = _screen_report_paths(config, rows, extra_dataset_ids=preflight_failures)
        with _DatasetScreenRouter(
            report_paths,
            display=config.logging.show_screen,
        ) as managed_router:
            return _run_validated_rows(
                args,
                config,
                rows,
                resolved_executables=resolved_executables,
                screen_router=managed_router, preflight_failures=preflight_failures,
            )

    fixed_info_from_cli = _fixed_info_cli_value(args, config)
    resource_root = config.resources.root
    if resource_root is None:
        raise ConfigurationError(
            "resources.root is required; supply --resource-directory or resources.root in --run-config"
        )
    resource_root = Path(resource_root).expanduser().resolve()
    if not resource_root.is_dir():
        raise ConfigurationError("Resource directory does not exist or is not a directory: %s" % resource_root)
    output_root = Path(config.run.output_directory).expanduser().resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    top_log = _top_run_log(config, output_root)
    sample_sheet = getattr(args, "sample_sheet", None)
    sample_sheet_display = _sample_sheet_display(sample_sheet)
    preparation = _preparation_block(
        sample_sheet=sample_sheet,
        dataset_count=len({row.dataset_id for row in rows} | set(preflight_failures)),
        resource_directory=resource_root,
        output_directory=output_root,
    )
    print("\n" + preparation)
    _append_run_log(
        top_log,
        "INFO",
        "%s: sample_sheet=%s; datasets_selected=%d; "
        "resource_directory=%s; output_directory=%s; current_stage=%s."
        % (
            _PREPARATION_TITLE,
            sample_sheet_display,
            len(rows),
            resource_root,
            output_root,
            _PREPARATION_STAGE.lower(),
        ),
    )
    top_metadata = _runtime_path(
        config, output_root, "top_metadata_directory",
    )
    run_summary_path = _runtime_path(
        config, top_metadata, "run_summary_file",
    )
    html_report_paths, run_html_report_path = _html_report_paths(config, rows, extra_dataset_ids=preflight_failures)
    run_summary_records = {}
    run_summary_manifests: dict[str, dict[str, Any]] = {}
    for row in rows:
        record = _initial_run_summary_record(row)
        record["dataset_log"] = str(_runtime_path(
            config, output_root, "metadata_directory", dataset_id=row.dataset_id,
        ) / config.logging.filename)
        record["screen_report"] = str(screen_router.report_path(row.dataset_id))
        record["html_report"] = str(html_report_paths[row.dataset_id])
        run_summary_records[row.dataset_id] = record
        run_summary_manifests[row.dataset_id] = {
            "report_context": _html_report_context(
                config, row, sample_sheet=sample_sheet,
            ),
        }
    for dataset_id, issue in preflight_failures.items():
        record = run_summary_records.get(dataset_id) or _initial_run_summary_record(
            dataset_id=dataset_id, input_file=issue.get("input_file"))
        record.update(status="PREFLIGHT_FAILED", failure_stage="initial preflight",
            failure_reason=issue["problem"], screen_report=str(screen_router.report_path(dataset_id)),
            html_report=str(html_report_paths[dataset_id]))
        run_summary_records[dataset_id] = record
        run_summary_manifests.setdefault(dataset_id, {"report_context": {
            "input_mapping": {"dataset_id": dataset_id, "input_file": issue.get("input_file")}}})
        run_summary_manifests[dataset_id]["failure"] = {"stage": "initial preflight", "message": issue["problem"]}
        screen_router.select(dataset_id)
        print(screen_field("error", "Sample stopped", "%s: %s; continuing with remaining samples" %
            (dataset_id, issue["problem"]), indent=4))
    order = {row.dataset_id: row._row_number or index for index, row in enumerate(rows, 1)}
    order.update({key: value["row"] for key, value in preflight_failures.items() if value.get("row") is not None})
    run_summary_records = dict(sorted(run_summary_records.items(), key=lambda item: order.get(item[0], len(order))))
    screen_router.select(None)
    _write_html_reports(
        run_path=run_html_report_path,
        csv_path=run_summary_path,
        records=run_summary_records,
        manifests=run_summary_manifests,
        dataset_paths=html_report_paths,
    )

    defaults = _engine_defaults(config, resolved_executables=resolved_executables)
    exclusions = excluded_chromosome_labels(load_policies(defaults["policies"]))
    results: dict[str, Any] = {}
    # Keep IDs only: an exception's traceback would retain failed study frames.
    failures: list[str] = list(preflight_failures)
    dataset_count = len(run_summary_records)
    strand_reference = config.modules.harmonisation.default_eaf
    comparison_reference = config.modules.harmonisation.comparison_af

    def record_dataset(
        row: HarmonisationSampleSheetRow,
        status: str,
        manifest_path: Path,
        *,
        manifest: dict[str, Any] | None = None,
        failure: Any = None,
        failure_stage: str | None = None,
    ) -> None:
        """Persist one dataset state while retaining all other selected rows."""
        manifest_document = (
            manifest
            if manifest is not None
            else _read_summary_manifest(manifest_path, required=False)
        )
        report_context = run_summary_manifests[row.dataset_id]["report_context"]
        record = _run_summary_record(
            row,
            status=status,
            manifest_path=manifest_path,
            manifest=manifest_document,
            strand_reference_panel=strand_reference.source,
            strand_reference_population=strand_reference.column,
            comparison_af_panel=comparison_reference.source,
            comparison_af_population=comparison_reference.column,
            failure=failure,
            report_context=report_context,
        )
        record["screen_report"] = str(screen_router.report_path(row.dataset_id))
        record["html_report"] = str(html_report_paths[row.dataset_id])
        record["dataset_log"] = run_summary_records[row.dataset_id]["dataset_log"]
        if status != "OK":
            record["failure_stage"] = (
                (manifest_document.get("failure") or {}).get("stage") or failure_stage
            )
        run_summary_records[row.dataset_id] = record
        run_summary_manifests[row.dataset_id] = {
            **manifest_document,
            "report_context": report_context,
        }
        _write_html_reports(
            run_path=run_html_report_path,
            csv_path=run_summary_path,
            records=run_summary_records,
            manifests=run_summary_manifests,
            dataset_paths=html_report_paths,
            changed_dataset=row.dataset_id,
        )

    dataset_positions = {dataset_id: index for index, dataset_id in enumerate(run_summary_records, 1)}
    for row in rows:
        if row.dataset_id in preflight_failures:
            continue
        dataset_index = dataset_positions[row.dataset_id]
        # Collect after the previous handler has released its exception.
        gc.collect()
        screen_router.select(row.dataset_id)
        run_summary_records[row.dataset_id]["status"] = "RUNNING"
        _write_html_reports(
            run_path=run_html_report_path,
            csv_path=run_summary_path,
            records=run_summary_records,
            manifests=run_summary_manifests,
            dataset_paths=html_report_paths,
            changed_dataset=row.dataset_id,
        )
        dataset_start = _dataset_start_block(
            dataset_index=dataset_index,
            dataset_count=dataset_count,
            dataset_id=row.dataset_id,
            input_file=row.input_file,
        )
        print("\n" + dataset_start)
        start_log_message = (
            "Starting dataset %d of %d: dataset_id=%s; input_file=%s."
            % (dataset_index, dataset_count, row.dataset_id, row.input_file)
        )
        _append_run_log(top_log, "INFO", start_log_message)
        dataset_log = Path(run_summary_records[row.dataset_id]["dataset_log"])
        dataset_output = configured_output_path(
            output_root,
            defaults["output_layout"]["dataset_directory"],
            error_type=RunSummaryError,
            dataset_id=row.dataset_id,
        )
        manifest_path = configured_output_path(
            dataset_output,
            defaults["output_layout"]["run_manifest"],
            error_type=RunSummaryError,
            dataset_id=row.dataset_id,
        )
        active_manifest_path = manifest_path
        active_stage = "dataset input checksum"
        try:
            establish_checkpoint_input_baseline(
                paths=tuple(_study_source_paths([row], exclusions=exclusions)),
            )
            active_stage = "dataset setup"
            _write_run_metadata(config, args, row)
            for warning in row.normalisation_warnings:
                _append_run_log(dataset_log, "WARNING", warning)
                print(screen_field(
                    "warning", "Sample-sheet value", warning,
                    indent=4, label_width=20,
                ))
            engine_input = to_harmonisation_input(
                row,
                resource_directory=resource_root,
                output_directory=output_root,
                output_layout=defaults["output_layout"],
                fixed_info=fixed_info_from_cli,
                fixed_info_column=config.modules.harmonisation.fixed_info.column,
            )
            if engine_input.get("eaffile") or engine_input.get("infofile"):
                active_stage = "external reference preflight"
                preflight_configured_reference_scope(
                    defaults, resource_root,
                    config.modules.harmonisation.resource_preflight,
                    sample_columns=engine_input,
                )
            if (
                fixed_info_from_cli is not None
                and engine_input["info_source"] != "fixed_cli"
            ):
                _append_run_log(
                    dataset_log,
                    "INFO",
                    "--fixed-info %g was not used for dataset %s because %s has "
                    "priority."
                    % (
                        fixed_info_from_cli,
                        row.dataset_id,
                        engine_input["info_source_detail"],
                    ),
                )
            elif engine_input["info_source"] == "fixed_cli":
                message = (
                    "Dataset %s assigns INFO=%g to every variant from the explicit "
                    "--fixed-info option. This is a user-assigned constant, not a "
                    "variant-level measured imputation-quality score."
                    % (row.dataset_id, fixed_info_from_cli)
                )
                _append_run_log(dataset_log, "WARNING", message)
                print(screen_field(
                    "warning", "Fixed INFO", message,
                    indent=4, label_width=20,
                ))
        except KeyboardInterrupt:
            record_dataset(
                row, "INTERRUPTED", manifest_path,
                failure="Run interrupted by the user during dataset setup.",
                manifest={}, failure_stage=active_stage,
            )
            _append_run_log(
                top_log,
                "WARNING",
                "Run interrupted by the user while preparing dataset %s."
                % row.dataset_id,
            )
            raise
        except (RunSummaryError, ScreenReportError):
            raise
        except Exception as exc:
            record_dataset(
                row, "FAILED", manifest_path, failure=exc,
                manifest={}, failure_stage=active_stage,
            )
            _append_run_log(
                dataset_log,
                "ERROR",
                "Dataset setup failed: %s: %s"
                % (type(exc).__name__, exc),
            )
            _append_run_log(
                top_log,
                "ERROR",
                "Dataset %s failed before analysis; see %s."
                % (row.dataset_id, dataset_log),
            )
            failures.append(row.dataset_id)
            continue
        _append_run_log(dataset_log, "INFO", start_log_message)
        attempts = config.execution.retries + 1
        for attempt in range(1, attempts + 1):
            if attempt > 1:
                gc.collect()
            prepared_run = None
            try:
                # Keep the existing input/reference/work identity contract, but
                # finish this dataset before another study is read or prepared.
                active_stage = "dataset preparation"
                prepared_run = run_harmonisation_pipeline(
                    sample_column_dict=engine_input,
                    default_cfg=defaults,
                    threads=config.execution.threads,
                    preparation_only=True,
                )
                if config.modules.harmonisation.concordance_validation.enabled:
                    input_build = prepared_run.genome_build
                    target_build = defaults["vcf_processing"]["target_builds"][input_build]
                    if input_build not in published_output_builds(
                        load_policies(config.modules.harmonisation.policies),
                        input_build, target_build,
                    ):
                        raise ConfigurationError("--validate requires publication of the input genome build.")
                active_stage = "harmonisation pipeline"
                result = run_harmonisation_pipeline(
                    sample_column_dict=engine_input,
                    default_cfg=defaults,
                    threads=config.execution.threads,
                    prepared=prepared_run,
                )
                validation_manifest = result.get("manifest") or str(manifest_path)
                reported_manifest = Path(validation_manifest).expanduser().resolve()
                active_manifest_path = reported_manifest
                manifest_document = _read_summary_manifest(
                    reported_manifest, required=True,
                )
                if config.modules.harmonisation.concordance_validation.enabled:
                    active_stage = "concordance validation"
                    from postgwas.modules.harmonisation.concordance.service import run_concordance_validation

                    dataset_context = manifest_document.get("dataset") or {}
                    build_context = dataset_context.get("genome_build") or {}
                    input_build = build_context.get("inferred_build")
                    supported_builds = set(
                        defaults["vcf_processing"]["target_builds"]
                    )
                    if input_build not in supported_builds:
                        raise ConcordanceValidationError(
                            "Harmonisation result did not record a resolved input genome build."
                        )
                    validation = run_concordance_validation(
                        row=row,
                        vcf_path=result[input_build],
                        output_root=output_root,
                        settings=config.modules.harmonisation.concordance_validation,
                        policies=load_policies(config.modules.harmonisation.policies),
                        threads=config.execution.threads,
                        memory_gb=config.execution.memory_gb,
                        bcftools=config.resources.executables.bcftools,
                        output_layout=defaults["output_layout"],
                        vcf_config=defaults["vcf_processing"],
                        file_log_level=config.logging.file_level,
                        screen_log_level=config.logging.console_level,
                        run_manifest=validation_manifest,
                        external_eaf_mapping=config.modules.harmonisation.external_eaf_mapping,
                        report_only=True,
                    )
                    result["concordance_validation"] = validation
                    mismatch_count = validation.get("summary", {}).get("value_mismatch_variants", 0)
                    if mismatch_count:
                        message = (
                            f"Concordance identified {mismatch_count:,} variant(s) with mismatches "
                            f"for {row.dataset_id}. Review {validation['reports']['summary']}."
                        )
                        _append_run_log(dataset_log, "WARNING", message)
                        _append_run_log(top_log, "WARNING", message)
                    manifest_document = _read_summary_manifest(
                        reported_manifest, required=True,
                    )
                dataset_status = str(
                    result.get("status")
                    or manifest_document.get("status")
                    or "OK"
                ).upper()
                if dataset_status not in {"OK", "PARTIAL"}:
                    raise PipelineError(
                        "Dataset %s returned unsupported terminal status %r; "
                        "expected OK or PARTIAL."
                        % (row.dataset_id, dataset_status)
                    )
                record_dataset(
                    row,
                    dataset_status,
                    reported_manifest,
                    manifest=manifest_document,
                    failure_stage="harmonisation pipeline" if dataset_status == "PARTIAL" else None,
                )
                result["screen_report"] = str(
                    screen_router.report_path(row.dataset_id)
                )
                result["html_report"] = str(html_report_paths[row.dataset_id])
                results[row.dataset_id] = result
                if dataset_status == "OK":
                    _append_run_log(
                        dataset_log, "INFO", "Dataset completed successfully.",
                    )
                    _append_run_log(
                        top_log,
                        "INFO",
                        "Dataset %s completed successfully." % row.dataset_id,
                    )
                    print(screen_line(
                        "success", "Dataset %s completed" % row.dataset_id,
                        indent=4,
                    ))
                else:
                    _append_run_log(
                        dataset_log,
                        "WARNING",
                        "Dataset completed with status %s." % dataset_status,
                    )
                    _append_run_log(
                        top_log,
                        "WARNING",
                        "Dataset %s completed with status %s."
                        % (row.dataset_id, dataset_status),
                    )
                    print(screen_line(
                        "warning",
                        "Dataset %s completed with status %s"
                        % (row.dataset_id, dataset_status),
                        indent=4,
                    ))
                break
            except ScreenReportError:
                raise
            except RunSummaryError as exc:
                try:
                    record_dataset(
                        row, "FAILED", active_manifest_path, failure=exc,
                        failure_stage=active_stage,
                    )
                except RunSummaryError as update_exc:
                    _append_run_log(
                        top_log,
                        "ERROR",
                        "The dataset failure also could not be saved to the required "
                        "run reports: %s" % update_exc,
                    )
                _append_run_log(
                    dataset_log, "ERROR", "Required reporting failure: %s" % exc,
                )
                _append_run_log(
                    top_log, "ERROR", "Required reporting failure: %s" % exc,
                )
                raise
            except KeyboardInterrupt:
                try:
                    record_dataset(
                        row, "INTERRUPTED", active_manifest_path,
                        failure="Run interrupted by the user.",
                        failure_stage=active_stage,
                    )
                except RunSummaryError as summary_exc:
                    _append_run_log(
                        top_log, "ERROR",
                        "Run interruption was recorded, but the run summary could "
                        "not be updated: %s" % summary_exc,
                    )
                _append_run_log(dataset_log, "WARNING", "Dataset interrupted by the user.")
                _append_run_log(
                    top_log,
                    "WARNING",
                    "Run interrupted by the user while processing dataset %s."
                    % row.dataset_id,
                )
                raise
            except (StudyAlleleFrequencyError, SummaryStatisticsReadError) as exc:
                record_dataset(
                    row, "FAILED", active_manifest_path, failure=exc,
                    failure_stage=active_stage,
                )
                failure_kind, screen_label = (
                    ("input file reading", "Input file read")
                    if isinstance(exc, SummaryStatisticsReadError)
                    else ("study AF validation", "Study AF preflight")
                )
                message = "Dataset %s failed %s without retry: %s" % (row.dataset_id, failure_kind, exc)
                _append_run_log(dataset_log, "ERROR", message)
                _append_run_log(top_log, "ERROR", message)
                print(screen_field("error", screen_label, str(exc), indent=4))
                failures.append(row.dataset_id)
                break
            except ConfigError as exc:
                record_dataset(
                    row, "FAILED", active_manifest_path, failure=exc,
                    failure_stage=active_stage,
                )
                _append_run_log(dataset_log, "ERROR", "Configuration failure: %s" % exc)
                _append_run_log(
                    top_log,
                    "ERROR",
                    "Dataset %s failed configuration validation; see %s."
                    % (row.dataset_id, dataset_log),
                )
                print(screen_field("error", "Input validation", str(exc), indent=4))
                failures.append(row.dataset_id)
                break
            except ConcordanceValidationError as exc:
                record_dataset(
                    row, "CONCORDANCE_FAILED", active_manifest_path, failure=exc,
                    failure_stage=active_stage,
                )
                _append_run_log(
                    dataset_log,
                    "ERROR",
                    "Concordance validation failed after harmonisation: %s" % exc,
                )
                _append_run_log(
                    top_log,
                    "ERROR",
                    "Dataset %s harmonised but failed concordance validation; see %s."
                    % (row.dataset_id, dataset_log),
                )
                failures.append(row.dataset_id)
                break
            except (MemoryError, WorkerResourcesExhausted) as exc:
                label = "Memory exhaustion" if isinstance(exc, MemoryError) else "Worker resource failure"
                message = "Dataset %s stopped after %s: %s" % (row.dataset_id, label.lower(), exc)
                record_dataset(row, "FAILED", active_manifest_path, failure=message, failure_stage=active_stage)
                _append_run_log(dataset_log, "ERROR", message)
                _append_run_log(top_log, "ERROR", message)
                print(screen_field("error", label, message, indent=4))
                failures.append(row.dataset_id)
                break
            except Exception as exc:
                if active_stage == "dataset preparation":
                    record_dataset(row, "FAILED", active_manifest_path, failure=exc, failure_stage=active_stage)
                    message = "Dataset %s preparation failed without retry; continuing with remaining samples: %s" % (row.dataset_id, exc)
                    _append_run_log(dataset_log, "ERROR", "Dataset failed permanently.\n%s\n%s" % (message, traceback.format_exc()))
                    _append_run_log(top_log, "ERROR", message)
                    print(screen_field("error", "Sample stopped", message, indent=4))
                    failures.append(row.dataset_id)
                    break
                _append_run_log(
                    dataset_log,
                    "ERROR",
                    "Attempt %d/%d failed: %s: %s"
                    % (attempt, attempts, type(exc).__name__, exc),
                )
                if attempt == attempts:
                    record_dataset(
                        row, "FAILED", active_manifest_path, failure=exc,
                        failure_stage=active_stage,
                    )
                    _append_run_log(
                        dataset_log,
                        "ERROR",
                        "Dataset failed permanently.\n%s" % traceback.format_exc(),
                    )
                    _append_run_log(
                        top_log,
                        "ERROR",
                        "Dataset %s failed after %d attempt(s); see %s."
                        % (row.dataset_id, attempts, dataset_log),
                    )
                    failures.append(row.dataset_id)
            finally:
                # Never retain a previous study's partitions/reference frames
                # through a success, failure, interruption or retry boundary.
                prepared_run = None
    gc.collect()
    screen_router.select(None)
    summary_block = _run_summary_block(
        run_summary_path,
        run_html_report_path,
        list(run_summary_records.values()),
    )
    print("\n" + summary_block)
    _append_run_log(
        top_log,
        "INFO",
        "Harmonisation run summary: %s" % run_summary_path,
    )
    _append_run_log(
        top_log,
        "INFO",
        "Harmonisation HTML run report: %s" % run_html_report_path,
    )
    ok_count = sum(
        str(record.get("status") or "").upper() == "OK"
        for record in run_summary_records.values()
    )
    partial_count = sum(
        str(record.get("status") or "").upper() == "PARTIAL"
        for record in run_summary_records.values()
    )
    if failures and not results:
        _append_run_log(
            top_log,
            "ERROR",
            "Run failed: all %d dataset(s) failed." % len(failures),
        )
        raise PipelineError("All harmonisation datasets failed; see %s" % top_log)
    if failures:
        _append_run_log(
            top_log,
            "ERROR",
            "Run finished with %d OK, %d partial, and %d failed dataset(s)."
            % (ok_count, partial_count, len(failures)),
        )
        print(screen_field(
            "warning", "Datasets failed", "%d; see %s" % (len(failures), top_log),
            indent=4, label_width=18,
        ))
        if partial_count:
            print(screen_field(
                "warning", "Datasets partial", partial_count,
                indent=4, label_width=18,
            ))
    elif partial_count:
        _append_run_log(
            top_log,
            "ERROR",
            "Run finished with %d OK and %d partial dataset(s)."
            % (ok_count, partial_count),
        )
        print(screen_field(
            "warning", "Datasets partial", partial_count,
            indent=4, label_width=18,
        ))
    else:
        _append_run_log(
            top_log,
            "INFO",
            "Dataset processing finished successfully: %d dataset(s)." % ok_count,
        )
    if failures or partial_count:
        print(screen_line(
            "warning", "Harmonisation finished — %d OK, %d partial, %d failed"
            % (ok_count, partial_count, len(failures)), indent=4,
        ))
        raise PipelineError(
            "Harmonisation finished with %d failed and %d partial dataset(s); "
            "the batch is incomplete. See %s"
            % (len(failures), partial_count, top_log)
        )
    else:
        print(screen_line(
            "success", "Harmonisation datasets finished — %d OK" % len(results),
            indent=4,
        ))
    return results


class HarmonisationPreflightError(ConfigurationError, RuntimeError):
    """Aggregated input/configuration failures, including unavailable tools."""


def _preflight_rows(args, config, rows, issues, resolved_executables, *, unavailable_tools=None):
    """Validate declarations and shared resources without reading study variants."""
    _assert_safe_reporting(config, rows, issues,
        source_files=(getattr(args, "sample_sheet", None), getattr(args, "run_config", None)))
    output_root = Path(config.run.output_directory).expanduser().resolve()
    metadata = _runtime_path(config, output_root, "top_metadata_directory")
    report_path = _runtime_path(config, metadata, "preflight_report_file")
    top_log = _top_run_log(config, output_root)
    write_resolved_configuration(
        config, _runtime_path(config, metadata, "resolved_config_file"),
        modules=("harmonisation", "qc_summary"), resource_paths=_RESOLVED_RESOURCE_PATHS,
    )
    defaults = _engine_defaults(config, resolved_executables=resolved_executables)
    records = list(issues)
    try:
        _eaf_replacement_input_files(config)
    except ConfigurationError as exc:
        records.append({"row": None, "dataset_id": "", "input_file": "", "stage": "configuration", "status": "failed", "problem": str(exc)})
    engine_inputs = {}
    try:
        fixed_info = _fixed_info_cli_value(args, config)
    except ConfigurationError as exc:
        fixed_info = None
        records.append({"row": None, "dataset_id": "", "input_file": "", "stage": "configuration", "status": "failed", "problem": str(exc)})
    if unavailable_tools:
        records.append({"row": None, "dataset_id": "", "input_file": "", "stage": "executables", "status": "failed", "problem": unavailable_tools})
    # Resolve every row's declarations before any study variants are read. Its
    # input table and active external values are checked when that dataset runs.
    for row in rows:
        try:
            engine_inputs[row.dataset_id] = to_harmonisation_input(
                row, resource_directory=config.resources.root,
                output_directory=output_root, output_layout=defaults["output_layout"],
                fixed_info=fixed_info, fixed_info_column=config.modules.harmonisation.fixed_info.column,
            )
        except Exception as exc:
            records.append({
                "row": row._row_number, "dataset_id": row.dataset_id, "input_file": str(row.input_file),
                "stage": "configuration", "status": "failed", "problem": str(exc),
            })
    reference_blocked = bool(unavailable_tools)
    if not unavailable_tools:
        scope = config.modules.harmonisation.resource_preflight
        try:
            preflight_configured_reference_scope(defaults, config.resources.root, scope)
        except Exception as exc:
            reference_blocked = True
            problem = str(exc)
            brief = problem
            if isinstance(exc, ResourcePreflightError) and exc.issues:
                first = exc.issues[0]
                brief = "%s. %s. File %s. See the preflight report for all %d reference problems." % (
                    first["resource"], first["problem"], first["path"], len(exc.issues),
                )
            records.append({
                "row": None, "dataset_id": "", "input_file": str(config.resources.root),
                "stage": "expected references", "status": "failed", "problem": problem, "brief": brief,
            })
        inventory_message = "Builds: %s; chromosomes: %s. %s" % (
            ", ".join(scope.builds), ", ".join(scope.chromosomes),
            "Failed; details will be included in the preflight report." if reference_blocked
            else "Configured reference structures passed; no study build was inferred.",
        )
        _append_run_log(top_log, "ERROR" if reference_blocked else "INFO", inventory_message)
        if not reference_blocked:
            print(screen_field("success", "Expected references", inventory_message, indent=4))
    for row in rows:
        if row.dataset_id not in engine_inputs:
            continue
        record = {
            "row": row._row_number, "dataset_id": row.dataset_id,
            "input_file": str(row.input_file), "stage": "sample sheet and resolved configuration",
            "status": "passed", "problem": "",
        }
        if reference_blocked:
            record.update(status="blocked", problem="Declarations checked; dataset execution is blocked by the executable/reference preflight failures.")
        records.append(record)
        record_file_validation(
            row.input_file, "Harmonisation dataset preflight",
            checks=("sample sheet and resolved configuration",),
            status=record["status"], message=record["problem"],
            metrics={"dataset_id": row.dataset_id, "sample_sheet_row": row._row_number},
        )
        for warning in row.normalisation_warnings:
            records.append({**record, "stage": "sample sheet", "status": "warning", "problem": warning})
    ownership = {"dataset_id": {}, "input_file": {}}
    declarations = [{"row": row._row_number, "dataset_id": row.dataset_id, "input_file": str(row.input_file)} for row in rows]
    declarations.extend(item for item in records if item.get("row") is not None)
    for declaration in declarations:
        for key, values in ownership.items():
            value = declaration.get(key)
            if value:
                identity = str(value).casefold() if key == "dataset_id" else str(value)
                values.setdefault(identity, set()).add(declaration["row"])
    if any(len(owners) > 1 for values in ownership.values() for owners in values.values()):
        records.append({"row": None, "dataset_id": "", "input_file": "", "stage": "sample identities",
            "status": "failed", "problem": "Duplicate dataset or input identities prevent safe sample-specific output ownership"})
    for item in tuple(records):
        if item.get("status") == "failed" and item.get("row") is not None:
            try:
                validate_filename_component(item.get("dataset_id") or "", "dataset_id")
            except ValueError as exc:
                records.append({"row": None, "dataset_id": "", "input_file": "", "stage": "sample identities",
                    "status": "failed", "problem": str(exc)})
    failures = [item for item in records if item["status"] == "failed"]
    failed_rows = {item["row"] for item in failures if item["row"] is not None}
    checked_rows = {item["row"] for item in records if item["row"] is not None}
    blocked_rows = {item["row"] for item in records if item["status"] == "blocked"}
    summary = "Rows checked: %d; passed: %d; failed: %d; blocked: %d; warnings: %d; global errors: %d. Report: %s" % (
        len(checked_rows), len(checked_rows - failed_rows - blocked_rows), len(failed_rows), len(blocked_rows),
        sum(item["status"] == "warning" for item in records), sum(item["row"] is None for item in failures), report_path,
    )
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=("row", "dataset_id", "input_file", "stage", "status", "problem"))
    writer.writeheader()
    writer.writerows({field: item.get(field, "") for field in writer.fieldnames} for item in records)
    _write_text(report_path, buffer.getvalue())
    _append_run_log(top_log, "ERROR" if failures else "INFO", summary)
    global_failures = [item for item in failures if item["row"] is None]
    failed_ids = {item["dataset_id"] for item in failures}
    eligible_ids = engine_inputs.keys() - failed_ids
    startup_blocked = bool(global_failures or (failures and not eligible_ids))
    if not startup_blocked:
        print(screen_field("error" if failures else "success", "Initial preflight", summary, indent=4))
    if failures:
        for item in records:
            if item["status"] == "failed":
                _append_run_log(top_log, "ERROR", "Row %s, dataset %s: %s" % (
                    item["row"], item["dataset_id"], item["problem"],
                ))
                if not startup_blocked and item["stage"] == "sample sheet":
                    print(screen_field(
                        "error", "Sample sheet", item["problem"], indent=4,
                    ))
        if not startup_blocked:
            isolated = {}
            for item in failures:
                identifier = item["dataset_id"]
                if identifier not in isolated:
                    isolated[identifier] = dict(item)
                else:
                    isolated[identifier]["problem"] += "; " + item["problem"]
            return isolated
        causes = global_failures or failures[:1]
        startup_problems = "\n".join(item.get("brief", item["problem"]) for item in causes)
        raise HarmonisationPreflightError(
            "%s\nHarmonisation preflight found %d error(s). No chromosome analysis was started. "
            "Full details: %s"
            % (startup_problems, len(failures), report_path)
        )


def _load_selected_sample_sheet(args, issues):
    rows = load_harmonisation_sample_sheet(
        args.sample_sheet, issues=issues, validate_files=False,
    )
    if not hasattr(args, "dataset_id"):
        return rows
    rows = [row for row in rows if row.dataset_id == args.dataset_id]
    if not rows and not any(issue["dataset_id"] == args.dataset_id for issue in issues):
        raise ConfigurationError(
            "dataset_id %r is not present in sample sheet %s. "
            "Use an exact dataset_id from the sheet as --dataset-id."
            % (args.dataset_id, args.sample_sheet)
        )
    return rows


def run_harmonisation(
    args,
    *,
    configuration=None,
    resolved_executables=None,
):
    config = configuration or _load_harmonisation_configuration(args)
    _require_harmonisation_inputs(args, config)
    preflight_log = _top_run_log(config, config.run.output_directory)
    rows: list[HarmonisationSampleSheetRow] = []
    issues = []
    try:
        rows = _load_selected_sample_sheet(args, issues)
        unavailable_tools = None
        if resolved_executables is None:
            try:
                resolved_executables = _resolve_harmonisation_executables(config)
            except Exception as exc:
                unavailable_tools = str(exc)
        preflight_failures = _preflight_rows(
            args, config, rows, issues, resolved_executables, unavailable_tools=unavailable_tools,
        )
        try:
            policy = load_policies(config.modules.harmonisation.policies)
            study_sources = _study_source_paths(rows, exclusions=excluded_chromosome_labels(policy))
            shared_sources = _declared_reporting_sources(
                config, (), (), (), checkpoint_inventory=True,
            )
            establish_checkpoint_input_baseline(defer=tuple(study_sources - shared_sources))
        except RuntimeError as exc:
            raise HarmonisationPreflightError("%s No dataset analysis was started." % exc) from exc
    except ReportInputCollisionError:
        raise  # Even failure-report destinations are unsafe; preserve sources.
    except Exception as exc:
        _assert_safe_reporting(config, rows, issues,
            source_files=(getattr(args, "sample_sheet", None), getattr(args, "run_config", None)))
        _append_run_log(preflight_log, "ERROR", "Harmonisation preflight failed: %s" % exc)
        if rows:
            try:
                summary_path = _write_preflight_failure_run_summary(config, rows, exc, sample_sheet=args.sample_sheet)
                _append_run_log(preflight_log, "INFO", "Preflight-failure dataset summary: %s" % summary_path)
            except (RunSummaryError, ScreenReportError) as summary_exc:
                _append_run_log(preflight_log, "ERROR", "Cannot save preflight failure reports: %s" % summary_exc)
        if isinstance(exc, ConfigurationError) and not isinstance(exc, HarmonisationPreflightError):
            raise HarmonisationPreflightError(str(exc)) from exc
        raise
    return _run_validated_rows(
        args, config, rows, resolved_executables=resolved_executables, preflight_failures=preflight_failures,
    )


def _report_configuration_error(args, configuration, error, *, label="Configuration"):
    try:
        fallback = configuration or load_configuration()
        output = Path(getattr(args, "output_directory", fallback.run.output_directory))
        _append_run_log(
            _top_run_log(fallback, output),
            "ERROR",
            "%s error: %s" % (label, error),
        )
    except Exception:
        pass
    print(screen_field(
        "error", label, error,
        indent=4, label_width=18,
    ), file=sys.stderr)
    return 2


def main(*, configuration=None, resolved_executables=None) -> int:
    parser = argparse.ArgumentParser(
        prog="postgwas harmonisation",
        usage="postgwas harmonisation --sample-sheet PATH [options]",
        description=(
            "Prepare one or more GWAS summary-statistics files for PostGWAS. "
            "The command checks the sample sheet, harmonises alleles and genome "
            "coordinates, and writes analysis-ready GWAS-VCF files."
        ),
        epilog=format_cli_examples(
            (
                "Harmonise every dataset in a sample sheet:",
                "postgwas harmonisation",
                (
                    "--sample-sheet studies.csv",
                    "--resource-directory resources",
                    "--output-directory results",
                ),
            ),
            (
                "Exclude chromosome X before quality checks:",
                "postgwas harmonisation",
                (
                    "--sample-sheet studies.csv",
                    "--resource-directory resources",
                    "--output-directory results",
                    "--exclude-chr-x",
                ),
            ),
            (
                "Exclude indels before chromosome processing:",
                "postgwas harmonisation",
                (
                    "--sample-sheet studies.csv",
                    "--resource-directory resources",
                    "--output-directory results",
                    "--remove-indels",
                ),
            ),
            (
                "Exclude palindromic SNPs with MAF of at least 0.42:",
                "postgwas harmonisation",
                (
                    "--sample-sheet studies.csv",
                    "--resource-directory resources",
                    "--output-directory results",
                    "--remove-palindromic",
                    "--palindromic-maf-min 0.42",
                ),
            ),
            (
                "Exclude a custom interval before chromosome processing:",
                "postgwas harmonisation",
                (
                    "--sample-sheet studies.csv",
                    "--resource-directory resources",
                    "--output-directory results",
                    "--remove-mhc",
                    "--mhc-chrom 8",
                    "--mhc-start 7000000",
                    "--mhc-end 12000000",
                ),
            ),
            (
                "Publish only GRCh38 without consequence annotation:",
                "postgwas harmonisation",
                (
                    "--sample-sheet studies.csv",
                    "--resource-directory resources",
                    "--output-directory results",
                    "--output-builds GRCh38",
                    "--no-consequence-annotation",
                ),
            ),
            (
                "Write only the input-build VCF:",
                "postgwas harmonisation",
                (
                    "--sample-sheet studies.csv",
                    "--resource-directory resources",
                    "--output-directory results",
                    "--no-liftover",
                ),
            ),
            (
                "Harmonise one selected dataset and validate its merged VCF:",
                "postgwas harmonisation",
                (
                    "--sample-sheet studies.csv",
                    "--dataset-id STUDY",
                    "--resource-directory resources",
                    "--output-directory results",
                    "--validate",
                ),
            ),
            (
                "Select orientation and comparison frequency references independently:",
                "postgwas harmonisation",
                (
                    "--sample-sheet studies.csv",
                    "--resource-directory resources",
                    "--output-directory results",
                    "--orientation-af-source ALFA",
                    "--orientation-af-column EUR",
                    "--comparison-af-source ALFA",
                    "--comparison-af-column EUR",
                ),
            ),
            (
                "Supply a replacement ALT-frequency table for an input that may be MAF:",
                "postgwas harmonisation",
                (
                    "--sample-sheet studies.csv",
                    "--resource-directory resources",
                    "--output-directory results",
                    "--eaf-replacement-file 'panel_{build}_{chromosome}.tsv.gz'",
                    "--eaf-replacement-column EUR",
                ),
            ),
            (
                "Export a reusable harmonisation configuration:",
                "postgwas config export",
                (
                    "--module harmonisation",
                    "--scope common",
                    "--style full",
                    "--output harmonisation.yaml",
                ),
            ),
            notes=(
                "Sample-sheet templates are available in examples/configs/harmonisation/.",
            ),
        ),
        parents=[get_harmonisation_parser()],
        formatter_class=AlignedRichHelpFormatter,
    )
    if len(sys.argv) == 1:
        parser.print_help()
        return 0
    args = parser.parse_args()
    try:
        configuration = configuration or _load_harmonisation_configuration(args)
        run_harmonisation(args, configuration=configuration, resolved_executables=resolved_executables)
    except KeyboardInterrupt:
        try:
            fallback = configuration or load_configuration()
            output = Path(getattr(args, "output_directory", fallback.run.output_directory))
            interruption_log = _top_run_log(fallback, output)
            _append_run_log(
                interruption_log,
                "WARNING",
                "Harmonisation interrupted by the user; the run did not complete.",
            )
        except Exception:
            interruption_log = None
        suffix = "; see %s" % interruption_log if interruption_log else ""
        print(screen_field(
            "warning", "Interrupted", "harmonisation stopped%s" % suffix,
            indent=4, label_width=18,
        ), file=sys.stderr)
        return 130
    except HarmonisationPreflightError as exc:
        return StartupFailure(_report_configuration_error(args, configuration, exc, label="Startup validation"))
    except (ConfigurationError, ConfigError) as exc:
        return _report_configuration_error(args, configuration, exc)
    except Exception as exc:
        try:
            fallback = configuration or load_configuration()
            output = Path(getattr(args, "output_directory", fallback.run.output_directory))
            failure_log = _top_run_log(fallback, output)
            _append_run_log(
                failure_log,
                "ERROR",
                "Harmonisation failed: %s: %s\n%s"
                % (type(exc).__name__, exc, traceback.format_exc()),
            )
        except Exception:
            failure_log = None
        suffix = (
            "; see %s" % failure_log
            if failure_log and str(failure_log) not in str(exc)
            else ""
        )
        print(screen_field(
            "error", "Harmonisation", "%s%s" % (exc, suffix),
            indent=4, label_width=18,
        ), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
