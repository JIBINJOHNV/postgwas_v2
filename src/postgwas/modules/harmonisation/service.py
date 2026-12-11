"""PostGWAS — harmonisation orchestration.

This module owns the two loops the pipeline is built from:

* ``run_harmonisation_pipeline``  — one dataset, eight dataset-level steps and
  then everything after the per-chromosome merge.
* ``harmonise_chromosomes``       — the per-chromosome fan-out, with retry
  rounds, and ``process_one_chromosome`` — the sixteen steps a single
  chromosome goes through inside a worker process.

Three rules shape the code, all from plan v3:

1. **Nothing in library code calls ``sys.exit``.**  ``SystemExit`` derives from
   ``BaseException``, so ``except Exception`` in ``cli.py`` cannot see it and a
   single bad dataset used to kill an entire multi-dataset batch.  Everything
   that used to exit now raises :class:`ConfigError` (a bad configuration) or
   :class:`PipelineError` (a run that could not be completed), and ``cli.py``
   decides what the process exit status should be.

2. **Workers never write to stdout.**  Each chromosome worker buffers its
   screen text in its own :class:`~postgwas.core.pipeline_logging.PipelineLogger`
   and returns it; the parent prints one complete block per chromosome from its
   single-threaded ``as_completed`` loop, so interleaving is structurally
   impossible.  This is why ``print_lock`` and ``safe_print`` are gone: under
   ``ProcessPoolExecutor(spawn)`` every process gets its **own** copy of a
   ``threading.Lock``, so the old "process-safe print" serialised nothing at all.

3. **Every number is a policy.**  The resolved policy set is loaded from the
   canonical YAML and written to the dataset log and run manifest before
   anything runs.
"""

import os
import sys
import json
import time
import argparse
import platform
import traceback
import shutil
from collections import deque
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, Any, Optional, List, Tuple
from concurrent.futures import Future, TimeoutError as FutureTimeout, as_completed
from multiprocessing import get_context
from tempfile import TemporaryDirectory

import polars as pl
import pandas as pd


# ----------------------------------------------------------------------
# PostGWAS imports
# ----------------------------------------------------------------------
from postgwas.core.execution.runtime import safe_thread_count, validate_path
from postgwas.modules.harmonisation.scheduling import (
    WorkerResourceFailure, WorkerResourcesExhausted, chromosome_resource_queue, is_worker_resource_failure,
    large_chromosome_jobs, plan_chromosome_schedule,
)
from postgwas.core.polars_runtime import (
    POLARS_THREAD_ENVIRONMENT_VARIABLE as _POLARS_THREAD_ENVIRONMENT_VARIABLE,
    bounded_polars_executor as _bounded_chromosome_executor,
    initialise_polars_worker as _initialise_chromosome_worker,
)

from postgwas.modules.harmonisation.policies import (
    load_policies,
    consequence_annotation_enabled,
    published_output_builds,
    requires_liftover,
    default_policies,
    PolicyError,
)
from postgwas.core.pipeline_logging import (
    PipelineLogger,
    print_chromosome_summary,
)
from postgwas.core.ui import MeasuredProgress, StageProgress
from postgwas.core.ui.progress import elapsed_progress, print_screen_block, print_screen_message
from postgwas.core.ui.screen import screen_field, screen_line
from postgwas.core.paths import configured_output_path, validate_filename_component
from postgwas.core.variant_qc import single_base_variant
from postgwas.modules.harmonisation.vcf_finalisation import finalise_vcf_headers
from postgwas.modules.harmonisation.study_z_p_qc import STUDY_Z_P_SECTION
from postgwas.core.io.artifacts import publish_artifact_set
from postgwas.core.io.reports import write_json_report
from postgwas.modules.harmonisation.rejects import (
    RejectCollector,
    RejectOutputError,
    concat_reject_files,
    reconcile,
    resolved_reject_output_path,
    REASONS,
)
from postgwas.modules.harmonisation.summary_statistics_io import (
    DEFERRED_DUPLICATE_COLUMN,
    finalise_field_completeness_report,
    read_summary_statistics,
    inspect_summary_statistics_file,
    write_field_completeness_report,
)
from postgwas.modules.harmonisation.resource_paths import resolve_resource_file
from postgwas.modules.harmonisation.external_reference_staging import (
    ExternalReferenceStagingError,
    stage_shared_external_reference_files,
    validate_external_reference_staging_paths,
)
from postgwas.modules.harmonisation.input_validation import (
    validate_config,
    validate_header,
    validate_content,
    format_problems,
    ConfigError,
)
from postgwas.modules.harmonisation.chromosome_partition import write_chromosome_partitions
from postgwas.modules.harmonisation.sample_annotations import attach_sample_annotations
from postgwas.modules.harmonisation.genome_build import infer_genome_build
from postgwas.modules.harmonisation.strand import resolve_strand_consensus
from postgwas.modules.harmonisation.study_properties import (
    finalise_eaf_decision_from_chromosomes,
    resolve_study_properties,
    resolve_attached_study_frequency,
    selected_eaf_replacement,
    StudyPropertyError,
)
from postgwas.modules.harmonisation.allele_frequency import (
    harmonise_allele_frequency,
    same_frequency_reference_source,
    validate_study_allele_frequency,
    validate_replacement_allele_frequency,
    StudyAlleleFrequencyError,
)
from postgwas.modules.harmonisation.study_reporting import (
    render_study_decisions,
    render_zero_p_recovery,
    StudyDecisionReporter,
)
from postgwas.modules.harmonisation.report_steps import zero_p_recovery_evidence
from postgwas.modules.harmonisation.pvalue_stage_counts import (
    assemble_stage_counts, render_stage_counts, significance_thresholds,
)
from postgwas.modules.harmonisation.sample_size import (
    harmonise_sample_sizes,
    prepare_missing_sample_sizes,
)
from postgwas.modules.harmonisation.effect_type import harmonise_effect_estimates
from postgwas.modules.harmonisation.effect_from_z import (
    XChromosomeZOnlyReconstructionError,
    derive_effect_and_standard_error_from_z,
    enforce_x_chromosome_z_only_policy,
)
from postgwas.modules.harmonisation.z_score import derive_z_score_from_effect_and_standard_error
from postgwas.modules.harmonisation.p_values import (
    harmonise_p_values,
    raw_zero_token_counts,
)
from postgwas.modules.harmonisation.standard_error import (
    derive_standard_error_from_effect_and_p_value,
)
from postgwas.modules.harmonisation.effect_validation import (
    validate_effect_statistics,
    final_completeness_check,
)
from postgwas.modules.harmonisation.imputation_quality import (
    harmonise_imputation_quality,
    resolve_dataset_info_score_type,
)
from postgwas.modules.harmonisation.variant_identifiers import harmonise_variant_identifiers
from postgwas.modules.harmonisation.vcf_processing import (
    annotate_and_liftover_vcf,
    concat_vcfs_by_build,
    require_binaries,
)
from postgwas.modules.harmonisation.vcf_provenance import (
    build_harmonisation_vcf_provenance,
)
from postgwas.modules.harmonisation.population_frequency import (
    PopulationFrequencyQCError,
    run_population_frequency_qc,
)
from postgwas.modules.harmonisation.gwas2vcf_export import (
    export_gwas2vcf_input,
)
from postgwas.modules.harmonisation.gwas2vcf_runner import run_gwas2vcf
from postgwas.modules.harmonisation.cleanup import (
    finalise_harmonisation_outputs,
    remove_merged_gwas2vcf_intermediate,
    remove_partial_chromosome_outputs,
)
from postgwas.modules.harmonisation.resource_preflight import (
    ResourcePreflightError,
    recheck_preflighted_resource_map,
    resource_preflight_file_paths,
    preflight_resource_identities,
    validate_harmonisation_resource_maps,
    register_resource_summaries,
)
from postgwas.modules.harmonisation.qc_results import qc_results_to_dataframe
from postgwas.core.completion import configuration_digest
from postgwas.modules.harmonisation.shared.runtime import prepared_work_fingerprint
from postgwas.core.input_validation import (
    capture_preflight_file_identities, require_unchanged_preflight_files,
    current_validation_recorder,
)
from postgwas.core.values import chromosome_sort_key, optional_text

from postgwas.config.models.modules.qc_summary import QCSummaryConfig
from postgwas.modules.qc_summary.service import run_qc_assessment
from postgwas.modules.harmonisation.qc_reporting import (
    STRAND_ORIENTATION_SUMMARY_KEY,
    compact_harmonisation_lines,
    harmonisation_qc_summary_lines,
    harmonisation_qc_takeaway_lines,
    summarise_strand_orientation,
)
from postgwas.modules.harmonisation.shared.variant_columns import (
    retained_chromosome_scope,
)


# ===============================================================
# Typed exceptions  (plan Part 7 prerequisite)
# ===============================================================

class PipelineError(RuntimeError):
    """A run could not be completed.

    Raised instead of ``sys.exit()`` from anywhere inside the pipeline, so that
    ``except Exception`` in ``cli.py`` sees it and the remaining datasets in a
    batch still run.  Derived from ``RuntimeError`` so that any caller which
    already catches ``RuntimeError`` keeps working.

    ``results``     whatever QC was collected before the failure, so the caller
                    can still write the QC summary for a partial run.
    ``chromosomes`` the chromosomes that did not complete.
    ``status``      ``FAILED`` (nothing usable) or ``PARTIAL`` (some
                    chromosomes completed).
    """

    def __init__(self, message, results=None, chromosomes=None, status="FAILED"):
        # type: (str, Optional[Dict[str, Any]], Optional[List[str]], str) -> None
        super(PipelineError, self).__init__(message)
        self.results = results
        self.chromosomes = list(chromosomes or [])
        self.status = status


#: Re-exported so ``cli.py`` can import both typed exceptions from one place.
__all__ = [
    "ConfigError",
    "PipelineError",
    "run_harmonisation_pipeline",
    "harmonise_chromosomes",
    "process_one_chromosome",
    "build_resource_map",
    "preflight_harmonisation_resources",
]


# ===============================================================
# Small helpers
# ===============================================================

#: The sixteen per-chromosome steps. Coordinates are already harmonised before
#: the validated dataset is split, so workers do not repeat that dataset step.
CHR_STEP_TOTAL = 16

#: The eight dataset-level steps of plan Part 1.
DATASET_STEP_TOTAL = 8

#: The five post-merge steps: merge, population AF QC, cleanup, QC assessment,
#: and final reports.
POST_MERGE_STEP_TOTAL = 5


class _HarmonisationProgress:
    """Route validated harmonisation boundaries through shared progress UI.

    Dataset and post-merge steps have independent numbering, while chromosome
    work is parallel and retryable. Keeping those as three shared progress
    objects prevents a reset from 8/8 to 1/5 and lets only the parent process
    update the measured chromosome count.
    """

    def __init__(self, *, enabled, outcome_label_width, console=None):
        self.enabled = bool(enabled)
        self.outcome_label_width = int(outcome_label_width)
        self.console = console
        self.dataset_stages = StageProgress(
            "Harmonisation dataset stages",
            enabled=self.enabled,
            outcome_label_width=self.outcome_label_width,
            console=self.console,
        )
        self._chromosome_progress = None
        self._chromosomes = ()
        self._completed_chromosomes = set()
        self._chromosome_phase_finished = False
        self._post_merge_stages = None

    def start_chromosomes(self, chromosomes):
        ordered = tuple(str(value) for value in chromosomes)
        if not ordered:
            raise ValueError("Chromosome progress requires at least one chromosome")
        if len(ordered) != len(set(ordered)):
            raise ValueError("Chromosome progress received duplicate chromosomes")
        if self._chromosome_progress is not None:
            raise RuntimeError("Chromosome progress has already started")
        self._chromosomes = ordered
        self._chromosome_progress = MeasuredProgress(
            "Harmonisation chromosome progress",
            enabled=self.enabled,
            console=self.console,
        )
        self._chromosome_progress.start(
            "Complete chromosome harmonisation",
            total=len(ordered),
        )

    def record_chromosome_result(self, chromosome, status, attempt):
        if self._chromosome_progress is None:
            return
        chromosome = str(chromosome)
        if chromosome not in self._chromosomes:
            raise ValueError(
                "Chromosome progress received an unexpected chromosome: %s"
                % chromosome
            )
        if str(status).lower() == "ok":
            self._completed_chromosomes.add(chromosome)
            title = "Chromosome %s completed on attempt %d" % (
                chromosome,
                int(attempt),
            )
        else:
            title = "Chromosome %s failed on attempt %d" % (
                chromosome,
                int(attempt),
            )
            self._chromosome_progress.set_phase(title)
            return
        self._chromosome_progress.update(
            len(self._completed_chromosomes),
            total=len(self._chromosomes),
            title=title,
        )

    def finish_chromosomes(self, failed=()):
        if (
            self._chromosome_progress is None
            or self._chromosome_phase_finished
        ):
            return
        failed = tuple(str(value) for value in failed)
        if failed:
            self._chromosome_progress.fail(
                title="%d chromosome%s incomplete: %s"
                % (
                    len(failed),
                    "" if len(failed) == 1 else "s",
                    ", ".join(failed),
                )
            )
        else:
            total = len(self._chromosomes)
            if len(self._completed_chromosomes) != total:
                raise RuntimeError(
                    "Chromosome progress cannot complete: %d of %d validated "
                    "chromosomes returned success"
                    % (len(self._completed_chromosomes), total)
                )
            self._chromosome_progress.complete(
                total,
                total=total,
                title="All chromosome outputs and required counts validated",
            )
        self._chromosome_phase_finished = True

    def fail_active_chromosomes(self):
        if (
            self._chromosome_progress is None
            or self._chromosome_phase_finished
        ):
            return
        self._chromosome_progress.fail(
            title="Chromosome harmonisation stopped before validation completed"
        )
        self._chromosome_phase_finished = True

    def start_post_merge(self):
        if self._post_merge_stages is not None:
            raise RuntimeError("Post-merge progress has already started")
        self._post_merge_stages = StageProgress(
            "Harmonisation post-merge stages",
            enabled=self.enabled,
            outcome_label_width=self.outcome_label_width,
            console=self.console,
        )
        return self._post_merge_stages

    def close(self):
        self.dataset_stages.close()
        if self._chromosome_progress is not None:
            self._chromosome_progress.close()
        if self._post_merge_stages is not None:
            self._post_merge_stages.close()


@dataclass(frozen=True)
class _DatasetPreparation:
    """Validated, partitioned dataset state needed by chromosome fan-out.

    The full Polars frame deliberately is not part of this result.  Once the
    helper returns, the parent process can release that genome-wide frame
    before chromosome workers are spawned.
    """

    sample_columns: Dict[str, Any]
    chromosome_files: Dict[str, str]
    resource_maps: Dict[str, Dict[str, Any]]
    genome_build: str
    genome_build_info: Dict[str, Any]
    study_decisions: Dict[str, Any]
    dataset_study_decisions: Dict[str, Any]
    missing_sample_size_plan: Dict[str, Any]
    resource_preflight: Dict[str, Any]
    field_completeness: Dict[str, Any]
    field_completeness_path: Path
    input_variants: int
    rows_read: int
    removed_invalid_coordinates: int
    removed_unsupported_chromosomes: int
    removed_non_standard_alleles: int
    removed_duplicates: int
    removed_missing_values: int
    ready_variants: int
    ready_snps: int
    ready_indels_or_other: int
    partition_rows: Dict[str, int]
    removed_excluded_chromosomes: int = 0
    removed_excluded_indels: int = 0
    removed_excluded_region: int = 0


@dataclass(frozen=True)
class PreparedHarmonisation:
    """Invocation-local preparation, never a durable or user-set skip flag."""

    dataset: _DatasetPreparation
    contract: str
    identities: tuple
    work_fingerprints: tuple = ()

    def validate(self, sample_columns, defaults):
        if self.contract != configuration_digest([sample_columns, defaults]):
            raise PipelineError("Harmonisation configuration changed after preflight; rerun validation.")
        try:
            require_unchanged_preflight_files(self.identities, error_type=PipelineError)
        except PipelineError as exc:
            current = capture_preflight_file_identities((item.path for item in self.identities), error_type=PipelineError)
            changes = [str(before.path)
                       for before, after in zip(self.identities, current) if before != after]
            raise PipelineError("%s\n%s" % (exc, "\n".join(changes))) from exc
        for expected in self.work_fingerprints:
            if prepared_work_fingerprint(expected["path"], error_type=PipelineError) != expected:
                raise PipelineError("Prepared harmonisation work file changed after preflight: %s" % expected["path"])


@dataclass(frozen=True)
class _PostMergeOutcome:
    """Validated outputs from the five post-merge stages."""

    primary_outputs: Dict[str, str]
    assessment: Dict[str, Any]
    population_frequency: Dict[str, Any]
    concatenated_vcfs: Dict[str, Any]
    pre_vcf_summary: Dict[str, Any]
    status: str
    combined_log: Optional[str]


def _announce(logger, message, marker="", indent=0):
    # type: (Any, Any, str, int) -> None
    """A dataset-level message: recorded in the dataset log AND shown on screen.

    Only the parent process calls this.  Chromosome workers buffer their text
    and the parent prints it as one block, so nothing can interleave.
    """
    if logger is not None:
        try:
            logger.log(marker, message, indent=indent)
        except Exception:
            pass
    sys.stdout.write("%s\n" % (message,))
    sys.stdout.flush()


def _display_file_reference(path):
    """Use an established file identity without registering or reading a source."""
    display = getattr(current_validation_recorder(), "display", None)
    if display is not None:
        try:
            return display.file_reference(str(path))
        except ValueError:
            pass
    return path


def _publish_zero_p_recovery(logger, decisions, summaries, attempts, policies):
    """Emit one shared summary before logging the structured audit."""
    evidence = zero_p_recovery_evidence(decisions, summaries, attempts)
    if evidence is None:
        return None
    block = render_zero_p_recovery(evidence, policies)
    logger.log("OBSERVED", block.lstrip("\n"), level=logger.level, screen=False, wrap=False)
    _announce(None, block)
    # Band and source comparisons already have their own structured study record.
    audit = {key: value for key, value in evidence.items() if key != "agreement"}
    logger.log(
        "OBSERVED", "zero_p_recovery_summary " + json.dumps(audit, allow_nan=False),
        level=logger.level, screen=False, wrap=False,
    )
    return audit


def _study_decisions_block(study_decisions, **context):
    """Present existing study evidence through the shared detailed renderer."""
    if getattr(current_validation_recorder(), "display", None) is not None:
        context["build_reference_files"] = {
            build: _display_file_reference(path)
            for build, path in (context.get("build_reference_files") or {}).items()
        }
        context["resource_maps"] = {
            chromosome: {**resources, "default_eaf_file": _display_file_reference(resources["default_eaf_file"])}
            if resources.get("default_eaf_file") else resources
            for chromosome, resources in (context.get("resource_maps") or {}).items()
        }
        replacement = (study_decisions or {}).get("eaf_replacement")
        if replacement and replacement.get("file"):
            study_decisions = {**study_decisions, "eaf_replacement": {
                **replacement, "file": _display_file_reference(replacement["file"]),
            }}
    return render_study_decisions(study_decisions, **context)


def _report_study_failure(logger, error, study_decisions, *, reporter=None, **context):
    """Retain and present only the evidence available at the failing boundary."""
    decisions = getattr(error, "study_decisions", None) or study_decisions
    error.study_decisions = dict(decisions)
    error.genome_build_info = context.get("genome_build_info")
    if reporter is not None:
        reporter.fail(decisions, error, **context)
    else:
        _announce(logger, "\n" + _study_decisions_block(
            {**decisions, "report_failure": str(error)}, **context,
        ))


@contextmanager
def _report_preparation_errors(logger, evidence):
    """Present one failure using the latest already-measured preparation state."""
    try:
        yield
    except Exception as error:
        _report_study_failure(logger, error, **evidence())
        raise


def _record_info_score_decision(decision, *destinations):
    """Preserve a measured INFO decision even if a later preparation step fails."""
    for destination in destinations:
        destination.update(info_score_type=decision["resolved_type"],
            info_score_type_source=decision["decision_source"],
            info_score_type_evidence=dict(decision))


def _population_frequency_block(result):
    """Show population diagnostics that are distinct from the final AF outcome."""
    lines = [screen_line("genetic", "Population-frequency diagnostics", indent=4)]
    if result.get("raw_merged_vcf"):
        lines.append(screen_field(
            "info", "Raw merged VCF", result["raw_merged_vcf"],
            indent=8, label_width=24, path_value=True,
        ))
    if result.get("status") == "inconclusive" and result.get("decision_reason"):
        lines.append(screen_field(
            "info", "Ranking inconclusive", result["decision_reason"], indent=8, label_width=24,
        ))
    vcf_fields = result.get("vcf_fields") or {}
    for field, metrics in (result.get("fields") or {}).items():
        missing = metrics.get("missing")
        fraction = metrics.get("missing_fraction")
        value = (
            "%s (%.2f%%)" % (_count(missing), 100.0 * float(fraction))
            if fraction is not None else _count(missing)
        )
        lines.append(screen_field(
            "warning" if missing else "success",
            "Missing %s" % str(vcf_fields.get(field, field)).lstrip("%"),
            value,
            indent=8,
            label_width=24,
        ))
    for population, metrics in (result.get("populations") or {}).items():
        difference = metrics.get("mean_absolute_difference")
        inverted_difference = metrics.get("inverted_mean_absolute_difference")
        value = (
            "mean |AF difference|=%s; after 1-AF=%s"
            % (
                "unavailable" if difference is None else "%.6f" % difference,
                (
                    "unavailable"
                    if inverted_difference is None
                    else "%.6f" % inverted_difference
                ),
            )
        )
        if result.get("status") == "inconclusive":
            correlation = metrics.get("pearson_correlation")
            value = (
                f"Pearson r={'unavailable' if correlation is None else f'{correlation:.4f}'}, "
                f"shared records={_count(metrics.get('comparable_variants'))}, "
                f"usable AF pairs={_count(metrics.get('usable_frequency_pairs'))}, {value}"
            )
        lines.append(screen_field(
            "analysis", population, value, indent=8, label_width=24,
        ))
    for check in result.get("external_file_checks") or []:
        check_status = check.get("status")
        filename = check.get("filename")
        indicated = check.get("indicated_population")
        source = str(check.get("source") or "external")
        source_label = source[:1].upper() + source[1:]
        if check_status == "match":
            check_value = "%s indicates %s and matches the best-ranked population" % (
                filename, indicated,
            )
        elif check_status == "mismatch":
            check_value = "%s indicates %s and differs from the best-ranked population" % (
                filename, indicated,
            )
        elif check_status == "ambiguous":
            check_value = "%s has multiple population tokens after normalization" % (
                filename,
            )
        elif check_status == "not_compared":
            check_value = "%s not compared because the result is inconclusive" % (
                filename,
            )
        else:
            check_value = "%s has no configured population token after normalization" % (
                filename,
            )
        lines.append(screen_field(
            "success" if check_status == "match" else
            "warning" if check_status in {"mismatch", "ambiguous"} else "info",
            "%s filename" % source_label, check_value,
            indent=8, label_width=24,
        ))
    if result.get("report"):
        lines.append(screen_field(
            "info", "QC report", result["report"], indent=8, label_width=24,
        ))
    return "\n".join(lines) if len(lines) > 1 else ""


def _validated_column_mapping_block(sample_columns, study_decisions, width=104):
    """Show every validated sample-sheet field using its public field name."""
    def display_value(key):
        value = sample_columns.get(key)
        if optional_text(value) is None:
            return "Not provided — will not be used"
        if str(value).strip().lower() == "auto":
            return "auto — not explicitly provided"
        return str(value)

    groups = (
        ("Dataset", "info", (
            ("dataset_id", "gwas_outputname"),
            ("input_file", "sumstat_file"),
            ("trait_type", "trait_type"),
            ("delimiter", "delimiter"),
        )),
        ("Variant columns", "genetic", (
            ("chromosome_column", "chr_col"),
            ("position_column", "pos_col"),
            ("chromosome_position_column", "chr_pos_col"),
            ("variant_id_column", "snp_id_col"),
            ("effect_allele_column", "ea_col"),
            ("other_allele_column", "oa_col"),
            ("effect_allele_frequency_column", "eaf_col"),
        )),
        ("Association columns", "analysis", (
            ("effect_column", "beta_or_col"),
            ("effect_type", "declared_effect_type"),
            ("standard_error_column", "se_col"),
            ("z_score_column", "imp_z_col"),
            ("p_value_column", "pval_col"),
            ("p_value_type", "declared_pvalue_type"),
        )),
        ("Sample size", "count", (
            ("control_count_column", "ncontrol_col"),
            ("case_count_column", "ncase_col"),
            ("control_count", "ncontrol"),
            ("case_count", "ncase"),
        )),
        ("Quality and external sources", "analysis", (
            ("resolved_info_source", "info_source_detail"),
            ("imputation_info_column", "imp_info_col"),
            ("external_info_file", "infofile"),
            ("external_info_column", "infocolumn"),
            ("fixed_info", "fixed_info"),
            ("external_eaf_file", "eaffile"),
            ("external_eaf_column", "eafcolumn"),
        )),
    )

    lines = [screen_line("analysis", "Validated sample-sheet values", indent=4)]
    label_width = max(len(label) for _, _, entries in groups for label, _ in entries)
    for heading, kind, entries in groups:
        lines.extend(["", screen_line(kind, heading, indent=8)])
        for label, key in entries:
            value = display_value(key)
            lines.extend(screen_field(
                "info", label, value,
                width=max(60, int(width)), indent=10, label_width=label_width,
            ).splitlines())
    return "\n".join(lines)


def _count(value):
    # type: (Any) -> str
    try:
        return "{:,}".format(int(value))
    except (TypeError, ValueError):
        return str(value)


def _field_completeness_block(report, *, validation_summary=None, sample_columns=None):
    """Keep original missingness separate from later numeric conversion counts."""
    labels = {
        "chr": "Chromosome", "pos": "Position", "ea": "Effect allele",
        "oa": "Other allele", "pval": "P-value", "beta": "Effect estimate",
        "zscore": "Z score", "se": "Standard error", "eaf": "Allele frequency",
        "info": "Imputation score", "snp": "Variant ID", "n": "Sample count",
        "ncase": "Case count", "ncontrol": "Control count",
    }

    def counted(count, total):
        if not total:
            return "%s / %s (percentage unavailable)" % (_count(count), _count(total))
        percentage = 100.0 * count / total
        percent_text = "<0.01" if 0 < percentage < 0.01 else "%.2f" % percentage
        return "%s / %s (%s%%)" % (_count(count), _count(total), percent_text)

    def detail(label, value):
        return screen_field("info", label, value, indent=12, label_width=22).splitlines()

    consolidated = validation_summary is not None
    lines = [screen_line("analysis", "Input validation" if consolidated else
                         "Input completeness and numeric conversion", indent=4)]
    for label, key in (("Dataset", "gwas_outputname"), ("Input file", "sumstat_file"),
                       ("Trait type", "trait_type"), ("Delimiter", "delimiter")):
        value = (sample_columns or {}).get(key)
        if optional_text(value) is not None:
            lines.append(screen_field("info", label,
                _display_file_reference(value) if key == "sumstat_file" else value,
                indent=8, label_width=22))
    lines.extend([
        screen_field("count", "Variants assessed", _count(report.get("input_rows")), indent=8, label_width=22),
        screen_field(
            "info", "Count timing",
            "Missing: analysis-scope rows after explicit chromosome exclusion and missing-token parsing. Numeric conversion: "
            "rows remaining after initial missing-field and coordinate filtering.",
            indent=8, label_width=22,
        ),
    ])
    for field in report.get("fields") or []:
        name = field.get("field")
        missing = field.get("post_parse_missing")
        column = field.get("input_column")
        conversion = (report.get("numeric_conversion_by_column") or {}).get(column) or {}
        source = column or "Not supplied"
        if field.get("source_kind") == "configured_column_absent":
            source = field["source_label"]
        elif not column and name not in {"beta", "zscore", "se"}:
            values = field.get("source_values") or {}
            if values:
                source = "; ".join(str(_display_file_reference(value))
                    if key in {"eaffile", "infofile"} else str(value)
                    for key, value in values.items())
        lines.append("")
        lines.extend(screen_field(
            "warning" if missing or conversion.get("invalid") or field.get("source_kind") == "configured_column_absent"
            else "success" if column else "analysis",
            labels.get(name, str(name)), source, indent=8, label_width=22,
        ).splitlines())
        if missing is not None:
            lines.extend(detail("Missing in input", counted(missing, field.get("input_rows"))))
        if conversion.get("status") == "assessed":
            text = counted(conversion["invalid"], conversion["non_missing"]) + " of non-missing values assessed"
            if conversion["invalid"]:
                text += "; could not become numbers; set to missing (not automatically removed here)"
            lines.extend(detail("Invalid numeric", text))
            if "rounded" in conversion:
                lines.extend(detail(
                    "Rounded sample counts",
                    counted(conversion["rounded"], conversion["non_missing"])
                    + "; fractional_count_action = "
                    + str(conversion["fractional_count_action"]),
                ))
        elif conversion.get("status") == "compound_values_deferred":
            lines.extend(detail("Numeric conversion", "Contains multi-value cells; handled by the INFO-specific parser"))
        elif name == "pos":
            lines.extend(detail("Numeric conversion", "Handled during coordinate validation; not counted in scalar conversion"))
        action = None
        if name == "snp" and (missing or not column):
            action = "Generate chromosome_position_other_effect IDs for affected variants retained at the ID-processing step"
        elif not column and name == "zscore":
            action = "Calculate from harmonised BETA and SE when valid inputs are available"
        elif not column and name in {"beta", "se"}:
            action = field.get("lifecycle_note")
        elif name == "info" and missing:
            mode = report.get("info_missing_action")
            action = {"keep": "Keep variants with missing INFO", "reject": "Remove variants with missing INFO", "fail": "Stop if INFO remains missing"}.get(mode, "Missing INFO action: %s" % mode)
        if action:
            lines.extend(detail("Planned action", action))
    for group in report.get("read_alternative_groups") or []:
        missing = group.get("post_parse_missing_all")
        value = (
            "unavailable because no member maps to a study column"
            if missing is None else
            "%s variants missing all of: %s"
            % (
                counted(missing, group.get("input_rows")),
                ", ".join(labels.get(key, key) for key in group.get("fields") or []),
            )
        )
        lines.extend(screen_field(
            "warning" if missing else "analysis",
            "Input alternatives",
            value,
            indent=8, label_width=24,
        ).splitlines())
    if consolidated:
        lines.extend(["", _input_validation_summary_block(**validation_summary, include_heading=False)])
    else:
        lines.extend(screen_field(
            "loss" if report.get("rows_removed_at_read_mandatory_gate") else "success",
            "Initial removals",
            "%s variants removed for missing required inputs" % _count(report.get("rows_removed_at_read_mandatory_gate")),
            indent=8, label_width=24,
        ).splitlines())
    multiallelic = report.get("multiallelic") or {}
    if any(counts["sites"] for counts in multiallelic.get("by_type", {}).values()):
        lines.extend(["", screen_line("analysis", "Reported multiallelic sites", indent=4)])
        lines.append(screen_field("info", "Filter mode", multiallelic["mode"], indent=8, label_width=24))
        for kind, counts in multiallelic["by_type"].items():
            lines.append(screen_field(
                "count", kind, f'{_count(counts["sites"])} sites / {_count(counts["removed_rows"])} rows removed',
                indent=8, label_width=24,
            ))
    lines.extend(screen_field(
        "info", "Further checks",
        "Present values and successful numeric conversion do not confirm valid ranges "
        "or statistical consistency; these are checked separately.",
        indent=8, label_width=22,
    ).splitlines())
    return "\n".join(lines)


def _final_field_completeness_block(report):
    """Render post-recovery completeness with its configured count semantics."""
    final = report.get("final_check") or {}
    lines = [
        screen_line("analysis", "Final field completeness", indent=4),
        screen_field(
            "info", "Assessment",
            "after recovery; %s" % final.get("measurement"),
            indent=8, label_width=24,
        ),
        screen_field(
            "info", "Chromosome coverage",
            "%s assessed / %s expected; unassessed %s"
            % (
                _count(len(final.get("completed_chromosomes") or [])),
                _count(len(final.get("expected_chromosomes") or [])),
                ",".join(final.get("unassessed_chromosomes") or []) or "none",
            ),
            indent=8, label_width=24,
        ),
        screen_field(
            "count", "Assessed rows entering",
            (
                "unavailable" if final.get("rows_entering_gate") is None
                else _count(final.get("rows_entering_gate"))
            ),
            indent=8, label_width=24,
        ),
        screen_field(
            "success", "Assessed rows retained",
            (
                "unavailable" if final.get("rows_retained_after_gate") is None
                else _count(final.get("rows_retained_after_gate"))
            ),
            indent=8, label_width=24,
        ),
    ]
    final_fields = sorted(
        (
            field for field in report.get("fields") or []
            if field.get("final_required")
        ),
        key=lambda field: int(field["final_order"]),
    )
    for field in final_fields:
        missing = field.get("final_missing")
        lines.extend(screen_field(
            "warning" if missing is None else "loss" if missing else "success",
            str(field.get("field")),
            "%s attributed missing; action %s; status %s"
            % (
                "unavailable" if missing is None else _count(missing),
                field.get("final_action"),
                field.get("final_status"),
            ),
            indent=8, label_width=24,
        ).splitlines())
    if report.get("report_path"):
        lines.extend(screen_field(
            "info", "QC table", report["report_path"],
            indent=8, label_width=24,
        ).splitlines())
    return "\n".join(lines)


def _ready_variant_type_counts(df, sample_column_dict):
    # type: (pl.DataFrame, Dict[str, Any]) -> Dict[str, int]
    """Count SNPs versus indels/other among input-QC-retained study rows.

    A SNP requires two single-base DNA alleles. Every retained row outside that
    definition is reported as indel/other so the two categories always reconcile
    exactly to ``Ready for harmonisation``.
    """
    ea_col = optional_text(sample_column_dict.get("ea_col"))
    oa_col = optional_text(sample_column_dict.get("oa_col"))
    missing = [
        column
        for column in (ea_col, oa_col)
        if column is None or column not in df.columns
    ]
    if missing:
        raise PipelineError(
            "Cannot classify input variant types because the validated effect- "
            "and other-allele columns are unavailable: %s."
            % ", ".join(str(column) for column in missing)
        )
    snps = int(df.select(single_base_variant(pl.col(ea_col), pl.col(oa_col)).sum()).item() or 0)
    return {
        "snps": snps,
        "indels_or_other_variants": int(df.height) - snps,
    }


def _input_validation_summary_block(
    *,
    input_variants,
    variants_read,
    missing_required,
    invalid_coordinates,
    unsupported_chromosomes,
    non_standard_alleles,
    duplicate_variants,
    ready_variants,
    ready_snps,
    ready_indels_or_other,
    excluded_chromosomes=0,
    excluded_indels=0,
    excluded_multiallelic=0,
    excluded_region=0,
    include_heading=True,
):
    """Render input-QC accounting and its ready-row variant-type breakdown."""
    return "\n".join(([screen_line("count", "Input validation summary", indent=4)]
                       if include_heading else []) + [
        screen_field(
            "count", "Input variants", _count(input_variants),
            indent=8, label_width=30,
        ),
        screen_field(
            "count", "Variants read", _count(variants_read),
            indent=8, label_width=30,
        ),
        screen_field(
            "loss", "User-excluded chromosomes", _count(excluded_chromosomes),
            indent=8, label_width=30,
        ),
        screen_field(
            "loss", "Missing read-stage mandatory values", _count(missing_required),
            indent=8, label_width=30,
        ),
        screen_field(
            "loss", "Invalid coordinates", _count(invalid_coordinates),
            indent=8, label_width=30,
        ),
        screen_field(
            "loss", "Unsupported chromosomes", _count(unsupported_chromosomes),
            indent=8, label_width=30,
        ),
        screen_field(
            "loss", "Non-standard alleles", _count(non_standard_alleles),
            indent=8, label_width=30,
        ),
        screen_field(
            "loss", "User-excluded region", _count(excluded_region),
            indent=8, label_width=30,
        ),
        screen_field(
            "loss", "User-excluded indels", _count(excluded_indels),
            indent=8, label_width=30,
        ),
        screen_field(
            "loss", "User-excluded multiallelic rows", _count(excluded_multiallelic),
            indent=8, label_width=30,
        ),
        screen_field(
            "loss", "Duplicate variants", _count(duplicate_variants),
            indent=8, label_width=30,
        ),
        screen_field(
            "success", "Ready for harmonisation", _count(ready_variants),
            indent=8, label_width=30,
        ),
        screen_field(
            "genetic", "Ready SNPs", _count(ready_snps),
            indent=8, label_width=30,
        ),
        screen_field(
            "genetic", "Ready indels / other variants",
            _count(ready_indels_or_other),
            indent=8, label_width=30,
        ),
    ])


def _deep_merge_policy_block(base, override):
    # type: (Dict[str, Any], Dict[str, Any]) -> Dict[str, Any]
    """Merge one policy block over another, group by group."""
    merged = dict(base)
    for group, entries in (override or {}).items():
        if isinstance(entries, dict) and isinstance(merged.get(group), dict):
            inner = dict(merged[group])
            inner.update(entries)
            merged[group] = inner
        else:
            merged[group] = entries
    return merged


def _resolve_policies(default_cfg_obj, sample_column_dict):
    # type: (Dict[str, Any], Dict[str, Any]) -> Any
    """Build the one :class:`Policies` object for this dataset.

    The defaults YAML may carry a ``policies:`` block; a single config row may
    override individual keys through its own ``policies`` cell (a dict, or a
    JSON object as text). Explicit scientific declarations in the sample sheet
    have final precedence. ``load_policies`` reports **every** problem at once,
    which is turned into a :class:`ConfigError`.
    """
    block = {}  # type: Dict[str, Any]
    required_override = {}  # type: Dict[str, Any]

    if isinstance(default_cfg_obj, dict):
        yaml_required = default_cfg_obj.get("required_inputs")
        if isinstance(yaml_required, dict):
            required_override.update(yaml_required)
        candidate = default_cfg_obj.get("policies")
        if isinstance(candidate, dict):
            block = _deep_merge_policy_block(block, candidate)
        elif optional_text(candidate) is not None:
            raise ConfigError(
                [],
                message=(
                    "The 'policies:' entry in the defaults YAML must be a block of "
                    "settings, not %r." % (candidate,)
                ),
            )

    try:
        policies = load_policies(block)
    except PolicyError as exc:
        raise ConfigError(
            [],
            message=(
                "The policy block in the defaults YAML has %d problem(s):\n\n%s"
                % (len(exc.problems), exc)
            ),
        ) from exc

    declared_trait = optional_text((sample_column_dict or {}).get("trait_type"))
    trait_policy = {
        "case_control": "binary",
        "binary": "binary",
        "quantitative": "quantitative",
    }.get(str(declared_trait).lower() if declared_trait is not None else "")
    if trait_policy is None and declared_trait is not None and str(declared_trait).lower() != "auto":
        raise ConfigError(
            [],
            message=(
                "The dataset trait_type must be 'auto', 'case_control' (or 'binary') "
                "or 'quantitative'; received %r." % declared_trait
            ),
        )

    override = (sample_column_dict or {}).get("policies")
    if isinstance(override, str):
        text = override.strip()
        if optional_text(text) is not None:
            try:
                override = json.loads(text)
            except ValueError as exc:
                raise ConfigError(
                    [],
                    message=(
                        "The 'policies' column for this dataset is not valid JSON: %s\n"
                        "Value was: %s" % (exc, text)
                    ),
                ) from exc
        else:
            override = None
    if isinstance(override, dict) and override:
        try:
            policies = policies.with_overrides(override)
        except PolicyError as exc:
            raise ConfigError(
                [],
                message=(
                    "The per-dataset policy overrides have %d problem(s):\n\n%s"
                    % (len(exc.problems), exc)
                ),
            ) from exc
    declarations = {}  # type: Dict[str, Any]
    for sample_key, policy_key in (
        ("declared_effect_type", "effect.type"),
        ("declared_pvalue_type", "pvalue.type"),
        ("delimiter", "input.delimiter"),
    ):
        declared = optional_text((sample_column_dict or {}).get(sample_key))
        if declared is not None and str(declared).strip().lower() != "auto":
            declarations[policy_key] = str(declared).strip().lower()
    if trait_policy is not None:
        declarations["sample_size.trait_type"] = trait_policy
    if declarations:
        try:
            policies = policies.with_overrides(declarations)
        except PolicyError as exc:
            raise ConfigError(
                [],
                message=(
                    "The declared sample-sheet values have %d problem(s):\n\n%s"
                    % (len(exc.problems), exc)
                ),
            ) from exc
    if required_override:
        policies = policies.with_required_inputs(required_override)
    return policies


#: Keys the defaults YAML supplies that the validation stages look for in the
#: dataset config. What a dataset must supply is declared in the registry's
#: ``required_inputs:`` block. These defaults describe the comparison-frequency
#: and dbSNP resources only; study EAF and INFO must still come from the dataset.
_DEFAULTS_KEYS_FOR_VALIDATION = (
    "default_comparison_af_file",
    "default_comparison_af_column",
    "default_dbsnp",
)


def _validation_view(sample_column_dict, default_cfg_obj):
    # type: (Dict[str, Any], Dict[str, Any]) -> Dict[str, Any]
    """The dataset config as the validation stages need to see it.

    A copy, not the real dict: the merged keys are only for the three
    validation stages, and must not leak into the dictionary every harmonisation
    step receives.  A per-dataset value always wins over the defaults file.
    """
    view = dict(sample_column_dict or {})
    for key in _DEFAULTS_KEYS_FOR_VALIDATION:
        if key in view and optional_text(view.get(key)) is not None:
            continue
        if isinstance(default_cfg_obj, dict) and key in default_cfg_obj:
            view[key] = default_cfg_obj[key]
    return view


def _log_resolved_policies(logger, policies):
    # type: (Any, Any) -> None
    """Summarise resolution; the manifest stores the complete policy set."""
    if logger is None or policies is None:
        return
    changed = policies.changed_from_default()
    logger.record(
        "OBSERVED", "configuration_resolved",
        parameters=len(policies.keys()), overrides=len(changed),
    )
    for key in sorted(changed):
        was, now = changed[key]
        logger.record("PARAM", key, value=now, canonical_default=was)


def _write_run_manifest(path, manifest):
    # type: (Any, Dict[str, Any]) -> str
    return str(write_json_report(manifest, path))


def _finalise_failed_run_manifest(
    manifest_path, manifest, error, started_at, logger, status="FAILED",
):
    # type: (Any, Optional[Dict[str, Any]], BaseException, float, Any, str) -> bool
    """Persist a terminal manifest state without hiding the original failure.

    ``PARTIAL`` and ``FAILED`` states already assigned by chromosome processing
    remain meaningful. Any later failure after an apparent ``OK`` result is a
    dataset failure, while an explicit interruption always becomes
    ``INTERRUPTED``. Returning ``False`` tells tests and callers that provenance
    could not be persisted; the original exception is deliberately not raised
    or replaced here.
    """
    if manifest is None:
        return False

    requested_status = str(status).upper()
    current_status = str(manifest.get("status") or "").upper()
    if requested_status == "FAILED" and current_status in ("FAILED", "PARTIAL"):
        terminal_status = current_status
    else:
        terminal_status = requested_status

    message = str(error).strip()
    if not message:
        message = (
            "Run interrupted by the user."
            if terminal_status == "INTERRUPTED"
            else "The exception did not provide an error message."
        )
    manifest["status"] = terminal_status
    manifest["failure"] = {
        "exception_type": type(error).__name__,
        "message": message,
    }
    manifest["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    manifest["elapsed_seconds"] = round(time.time() - started_at, 2)
    decisions = getattr(error, "study_decisions", None)
    if decisions is not None:
        manifest.setdefault("dataset", {})["study_decisions"] = decisions
    build_evidence = getattr(error, "genome_build_info", None)
    if build_evidence is not None:
        manifest.setdefault("dataset", {})["genome_build"] = build_evidence

    try:
        _write_run_manifest(manifest_path, manifest)
    except Exception as manifest_error:
        try:
            logger.error(
                "The dataset failed with %s: %s. PostGWAS also could not update "
                "the run manifest %s: %s: %s. The original exception will be "
                "preserved."
                % (
                    type(error).__name__, message, manifest_path,
                    type(manifest_error).__name__, manifest_error,
                )
            )
        except Exception:
            pass
        return False

    try:
        logger.error(
            "Dataset terminated with %s: %s. Run manifest status=%s."
            % (type(error).__name__, message, terminal_status)
        )
    except Exception:
        pass
    return True


def _resolved_harmonisation_outputs(
    outdir, sample_id, input_build, output_layout, vcf_config, *, liftover_enabled=True, policies=None,
):
    """Validate the required merged VCFs for the selected output builds."""
    output_dir = Path(outdir)
    if policies is None:
        policies = default_policies().with_overrides({"vcf.liftover_enabled": liftover_enabled})
    builds = published_output_builds(policies, input_build, vcf_config["target_builds"][input_build])
    paths = {
        build: configured_output_path(
            output_dir, output_layout["merged_build_vcf"],
            dataset_id=sample_id, build=build,
        )
        for build in builds
    }
    paths["gwas2vcf"] = configured_output_path(
        output_dir, output_layout["merged_raw_vcf"],
        dataset_id=sample_id, build=input_build,
    )
    missing = [
        "%s=%s" % (name, path)
        for name, path in paths.items()
        if not path.is_file() or path.stat().st_size == 0
    ]
    if missing:
        raise PipelineError(
            "Harmonisation finished its analysis but cannot validate all required "
            "merged VCF outputs. Missing or empty: %s" % "; ".join(missing)
        )
    return {name: str(path) for name, path in paths.items()}


def _combined_dataset_status(chromosome_status, merge_status):
    """Combine chromosome and required-merge completeness into one status."""
    chromosome_status = str(chromosome_status).upper()
    merge_status = str(merge_status).upper()
    if chromosome_status not in ("OK", "PARTIAL", "FAILED"):
        raise PipelineError(
            "Unknown chromosome-processing dataset status: %r" % chromosome_status
        )
    if merge_status not in ("OK", "PARTIAL"):
        raise PipelineError("Unknown required-merge status: %r" % merge_status)
    if chromosome_status == "FAILED":
        return "FAILED"
    if chromosome_status == "PARTIAL" or merge_status == "PARTIAL":
        return "PARTIAL"
    return "OK"


def _write_reject_reason_table(path, counts_by_source, delimiter, logger=None):
    # type: (Any, Dict[str, Dict[Tuple[str, str], int]], Any, Any) -> Tuple[str, Dict[str, int]]
    """Summarise observed rejection step and reason pairs by source."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    sources = sorted(counts_by_source, key=lambda name: (name != "input", chromosome_sort_key(name)))
    pairs = sorted({pair for counts in counts_by_source.values() for pair in counts})

    lines = [delimiter.join(["step", "reject_reason"] + sources + ["total", "description"])]
    column_totals = dict((name, 0) for name in sources)
    reason_totals = dict.fromkeys(REASONS, 0)
    grand_total = 0
    for step, reason in pairs:
        row_total = 0
        cells = []
        for name in sources:
            value = int(counts_by_source[name].get((step, reason), 0))
            cells.append(str(value))
            row_total += value
            column_totals[name] += value
        grand_total += row_total
        reason_totals[reason] += row_total
        lines.append(
            delimiter.join(
                [step, reason]
                + cells
                + [str(row_total), REASONS[reason]]
            )
        )
    lines.append(
        delimiter.join(
            ["", "TOTAL"]
            + [str(column_totals[name]) for name in sources]
            + [str(grand_total), "every variant removed by a recorded rule"]
        )
    )
    with path.open("w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")
    if logger is not None:
        logger.info(
            "Rejected-variant reasons written to %s (%s variants across %d source%s)."
            % (path, _count(grand_total), len(sources), "" if len(sources) == 1 else "s")
        )
    return str(path), reason_totals


def _required_row_count(value, label):
    # type: (Any, str) -> int
    """Require an internal row count; never coerce missing evidence to zero."""
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise PipelineError(
            "Dataset row reconciliation requires %s to be a non-negative "
            "integer; found %r." % (label, value)
        )
    return value


def _reconcile_dataset_rows(
    *,
    parsed_rows,
    ready_rows,
    partition_rows,
    completed,
    failed,
    chromosome_summaries,
    reject_rows_by_source,
    combined_reject_rows,
    logger=None,
):
    """Hard-assert every parsed row reaches one scientifically honest bucket.

    A row may be exported, rejected by a registered scientific/QC rule, or
    left unprocessed because its chromosome failed. Failed-chromosome
    survivors are deliberately not relabelled as rejects: no variant-level
    rule rejected them.
    """
    parsed_rows = _required_row_count(parsed_rows, "parsed_rows")
    ready_rows = _required_row_count(ready_rows, "ready_rows")
    combined_reject_rows = _required_row_count(
        combined_reject_rows, "combined_reject_rows",
    )
    partitions = {
        str(chromosome): _required_row_count(
            count, "partition_rows[%s]" % chromosome,
        )
        for chromosome, count in dict(partition_rows).items()
    }
    completed = [str(chromosome) for chromosome in completed]
    failed = [str(chromosome) for chromosome in failed]
    if len(completed) != len(set(completed)) or len(failed) != len(set(failed)):
        raise PipelineError(
            "Dataset row reconciliation received duplicate completed or failed "
            "chromosome identifiers."
        )
    if set(completed) & set(failed):
        raise PipelineError(
            "Dataset row reconciliation received chromosomes marked both "
            "completed and failed: %s."
            % ", ".join(sorted(set(completed) & set(failed)))
        )
    status_chromosomes = set(completed) | set(failed)
    if status_chromosomes != set(partitions):
        raise PipelineError(
            "Dataset row reconciliation requires completed and failed "
            "chromosomes to cover exactly the validated partitions. "
            "Partitions=%s; completed=%s; failed=%s."
            % (
                ", ".join(sorted(partitions, key=chromosome_sort_key)),
                ", ".join(completed),
                ", ".join(failed),
            )
        )

    rejected_by_source = {
        str(source): _required_row_count(
            count, "reject_rows_by_source[%s]" % source,
        )
        for source, count in dict(reject_rows_by_source).items()
    }
    expected_reject_sources = {"input"} | set(partitions)
    if set(rejected_by_source) != expected_reject_sources:
        raise PipelineError(
            "Dataset row reconciliation requires reject counts for input and "
            "every chromosome. Expected=%s; observed=%s."
            % (
                ", ".join(sorted(expected_reject_sources)),
                ", ".join(sorted(rejected_by_source)),
            )
        )
    if sum(rejected_by_source.values()) != combined_reject_rows:
        raise PipelineError(
            "Combined rejected-variant output contains %d row(s), but its "
            "validated source shards contain %d."
            % (combined_reject_rows, sum(rejected_by_source.values()))
        )

    dataset_stage_rejected = rejected_by_source["input"]
    if dataset_stage_rejected + ready_rows != parsed_rows:
        raise PipelineError(
            "End-to-end row reconciliation failed before chromosome work: "
            "%d parsed row(s) != %d input-stage reject(s) + %d ready row(s)."
            % (parsed_rows, dataset_stage_rejected, ready_rows)
        )
    partition_total = sum(partitions.values())
    if partition_total != ready_rows:
        raise PipelineError(
            "End-to-end row reconciliation failed at chromosome partitioning: "
            "%d ready row(s) != %d validated partition row(s)."
            % (ready_rows, partition_total)
        )

    exported_by_chromosome = {}
    for chromosome in completed:
        summary = chromosome_summaries.get(chromosome)
        if not isinstance(summary, dict):
            raise PipelineError(
                "Completed chromosome %s has no row-accounting summary."
                % chromosome
            )
        rows_in = _required_row_count(
            summary.get("rows_in"),
            "chromosome_summaries[%s].rows_in" % chromosome,
        )
        rows_out = _required_row_count(
            summary.get("rows_out"),
            "chromosome_summaries[%s].rows_out" % chromosome,
        )
        summary_rejected = _required_row_count(
            summary.get("rejected"),
            "chromosome_summaries[%s].rejected" % chromosome,
        )
        source_rejected = rejected_by_source[chromosome]
        if rows_in != partitions[chromosome]:
            raise PipelineError(
                "Completed chromosome %s reports %d input row(s), but its "
                "validated partition contains %d."
                % (chromosome, rows_in, partitions[chromosome])
            )
        if summary_rejected != source_rejected:
            raise PipelineError(
                "Completed chromosome %s reports %d rejected row(s), but its "
                "validated rejection shard contains %d."
                % (chromosome, summary_rejected, source_rejected)
            )
        if rows_out + source_rejected != rows_in:
            raise PipelineError(
                "Completed chromosome %s does not reconcile: %d input row(s) "
                "!= %d rejected + %d exported."
                % (chromosome, rows_in, source_rejected, rows_out)
            )
        exported_by_chromosome[chromosome] = rows_out

    unprocessed_by_chromosome = {}
    for chromosome in failed:
        source_rejected = rejected_by_source[chromosome]
        partition_count = partitions[chromosome]
        if source_rejected > partition_count:
            raise PipelineError(
                "Failed chromosome %s has %d recorded reject(s) for only %d "
                "partition row(s)."
                % (chromosome, source_rejected, partition_count)
            )
        summary = chromosome_summaries.get(chromosome)
        if isinstance(summary, dict) and summary.get("rejected") is not None:
            summary_rejected = _required_row_count(
                summary.get("rejected"),
                "chromosome_summaries[%s].rejected" % chromosome,
            )
            if summary_rejected != source_rejected:
                raise PipelineError(
                    "Failed chromosome %s reports %d rejected row(s), but its "
                    "validated current-attempt rejection shard contains %d."
                    % (chromosome, summary_rejected, source_rejected)
                )
        unprocessed_by_chromosome[chromosome] = (
            partition_count - source_rejected
        )

    rows_exported = sum(exported_by_chromosome.values())
    chromosome_stage_rejected = sum(
        rejected_by_source[chromosome] for chromosome in partitions
    )
    rejected_total = dataset_stage_rejected + chromosome_stage_rejected
    unprocessed_total = sum(unprocessed_by_chromosome.values())
    accounted_rows = rows_exported + rejected_total + unprocessed_total
    if accounted_rows != parsed_rows:
        raise PipelineError(
            "End-to-end dataset row reconciliation failed: %d parsed row(s) "
            "!= %d rejected + %d exported + %d unprocessed because a "
            "chromosome failed."
            % (
                parsed_rows,
                rejected_total,
                rows_exported,
                unprocessed_total,
            )
        )
    if not failed and unprocessed_total:
        raise PipelineError(
            "Dataset row reconciliation found %d unprocessed row(s) although "
            "every chromosome completed." % unprocessed_total
        )

    result = {
        "scope": "end_to_end_parsed_rows",
        "chromosomes": sorted(partitions, key=chromosome_sort_key),
        "completed_chromosomes": completed,
        "failed_chromosomes": failed,
        "rows_read": parsed_rows,
        "dataset_stage_rejected": dataset_stage_rejected,
        "rows_ready_for_chromosomes": ready_rows,
        "partition_rows_by_chromosome": dict(partitions),
        "chromosome_stage_rejected": chromosome_stage_rejected,
        "rejected": rejected_total,
        "rows_exported_by_chromosome": exported_by_chromosome,
        "rows_exported": rows_exported,
        "unprocessed_rows_by_chromosome": unprocessed_by_chromosome,
        "unprocessed_failed_chromosome_rows": unprocessed_total,
        "accounted_rows": accounted_rows,
        "balanced": True,
        "complete": not failed,
    }
    if logger is not None:
        logger.info(
            "End-to-end row accounting balanced: %s parsed = %s rejected + "
            "%s exported + %s unprocessed because a chromosome failed."
            % (
                _count(parsed_rows),
                _count(rejected_total),
                _count(rows_exported),
                _count(unprocessed_total),
            )
        )
    return result


def _log_tail(path, max_lines=400):
    # type: (Any, int) -> str
    """The end of a chromosome log, for the parent to print when a worker died.

    The log file is the source of truth; a worker that was killed outright
    returns nothing at all, but its log is complete up to the moment it died
    because every record is flushed as it is written.
    """
    if isinstance(max_lines, bool) or not isinstance(max_lines, int) or max_lines < 1:
        raise ValueError("max_lines must be a positive integer")
    lines = deque(maxlen=max_lines)
    total_lines = 0
    try:
        with open(str(path), "r", encoding="utf-8", errors="replace") as handle:
            for record in handle:
                # Preserve str.splitlines() separators as well as CR/LF.
                for line in record.splitlines():
                    lines.append(line)
                    total_lines += 1
    except (IOError, OSError) as exc:
        return "(the log file %s could not be read: %s)" % (path, exc)
    if not lines:
        return "(the log file %s is empty: the worker died before its first record)" % (path,)
    text = "\n".join(lines)
    if total_lines > max_lines:
        text = "(... %d earlier lines are in %s ...)\n%s" % (
            total_lines - max_lines, path, text,
        )
    return text


def _record_chromosome_exception(
    logger, chromosome, attempt, exc, *, resource_failure=False,
):
    # type: (Any, str, int, BaseException, bool) -> Dict[str, str]
    """Preserve an unhandled worker traceback without duplicating step logs."""
    error = "%s: %s" % (type(exc).__name__, exc)
    trace = traceback.format_exc().rstrip()
    suffix = (
        " The scheduler will drain the current pool before considering a lower-concurrency retry."
        if resource_failure else ""
    )
    logger.error(
        "Chromosome %s did not complete on attempt %d. %s%s"
        % (chromosome, attempt, error, suffix)
    )

    # logger.step() already writes the full traceback for failures raised from
    # a numbered step. Orchestration between steps has no such wrapper, so its
    # traceback must be written here.
    steps = logger.summary().get("steps") or []
    if not steps or steps[-1].get("status") != "failed":
        logger.log(
            "", "For developers - traceback:",
            indent=1, level="ERROR", screen=False,
        )
        for line in trace.split("\n"):
            logger.log(
                "", line, indent=2, level="ERROR", wrap=False, screen=False,
            )
    return {"error": error, "traceback": trace}


def _derive_parallelism(policies, requested_workers, n_chromosomes, logger=None):
    # type: (Any, int, int, Any) -> Tuple[int, int]
    """How many workers, and how many threads each may use.

    ``execution.threads_per_chromosome`` is the per-process ceiling shared by
    Polars and bcftools. When ``execution.total_cpu_budget`` is set, that
    per-worker allocation is preserved and worker count becomes
    ``budget // threads``. Only a budget smaller than one worker's requested
    allocation reduces the per-worker value. The independently resolved memory
    budget can reduce worker count further.
    """
    requested_threads = max(
        1, int(policies.get("execution.threads_per_chromosome"))
    )
    workers_requested = max(
        1,
        min(
            int(requested_workers or 1),
            max(1, int(n_chromosomes or 1)),
        ),
    )
    workers = workers_requested
    threads = requested_threads
    cpu_budget_value = policies.get("execution.total_cpu_budget")
    memory_budget_value = policies.get("execution.memory_budget_gb")
    memory_per_worker = float(
        policies.get("execution.memory_gb_per_chromosome")
    )

    cpu_budget = None
    if cpu_budget_value not in (None, ""):
        cpu_budget = max(1, int(cpu_budget_value))
        threads = min(requested_threads, cpu_budget)
        workers = min(workers, max(1, cpu_budget // threads))

    memory_budget = None
    memory_worker_limit = None
    if memory_budget_value not in (None, ""):
        memory_budget = float(memory_budget_value)
        memory_worker_limit = safe_thread_count(
            workers,
            memory_per_worker,
            available_ram_gb=memory_budget,
            reporter=None,
        )
        workers = min(workers, memory_worker_limit)

    if logger is not None:
        logger.decide(
            "How much chromosome parallelism to use",
            {
                "workers requested": workers_requested,
                "threads per chromosome requested": requested_threads,
                "total CPU budget": cpu_budget,
                "memory budget GB": memory_budget,
                "memory reservation GB per chromosome": memory_per_worker,
                "memory-limited workers": memory_worker_limit,
                "Polars worker variable": _POLARS_THREAD_ENVIRONMENT_VARIABLE,
            },
            "%d worker%s x %d thread%s = at most %d CPU thread%s; "
            "each worker reserves %.1f GB"
            % (
                workers,
                "" if workers == 1 else "s",
                threads,
                "" if threads == 1 else "s",
                workers * threads,
                "" if workers * threads == 1 else "s",
                memory_per_worker,
            ),
        )
    return workers, threads


# ===============================================================
# 1️⃣ Resource Map Builder
# ===============================================================

def build_resource_map(
    chromosome: str,
    grch_version: str,
    target_build: str,
    resource_folder: str,
    user_eaf_file: str,
    default_eaf_reference_source: str,
    default_comparison_af_file: str,
    resource_layout: Dict[str, str],
    user_info_file: Optional[str],
    dbsnp: str,
    user_eaf_column: Optional[str],
    default_eaf_reference_column: Optional[str],
    default_comparison_af_column: Optional[str],
    user_info_column: Optional[str],
    require_default_eaf: bool = False,
    validate_files: bool = True,
    liftover_enabled: bool = True,
    annotation_enabled: bool = True,
) -> Dict[str, Any]:
    """Construct one chromosome's resource map.

    Direct callers retain the historical existence checks. Dataset preflight
    disables that narrow check because its aggregated validator performs the
    same file checks plus indexes, schemas, and cross-file contig validation.
    """
    fields = {
        "build": grch_version,
        "target_build": target_build,
        "source_build": grch_version,
        "chromosome": chromosome,
    }

    def configured_path(name: str, **overrides: str) -> str:
        template = resource_layout.get(name)
        if not template:
            raise PipelineError(
                "The harmonisation resource_layout.%s setting is missing." % name
            )
        values = dict(fields)
        values.update(overrides)
        try:
            relative = Path(template.format(**values))
        except (KeyError, ValueError) as exc:
            raise PipelineError(
                "Invalid resource_layout.%s template %r: %s"
                % (name, template, exc)
            ) from exc
        if relative.is_absolute() or ".." in relative.parts:
            raise PipelineError(
                "resource_layout.%s must stay below the resource directory: %s"
                % (name, relative)
            )
        return str(Path(resource_folder) / relative)

    user_eaf_path = resolve_resource_file(
        input_file=user_eaf_file,
        grch_version=grch_version,
        chromosome=chromosome,
        must_exist=validate_files,
    )
    default_eaf_path = configured_path(
        "default_eaf", source=default_eaf_reference_source,
    )
    default_comparison_af_path = configured_path(
        "comparison_af", source=default_comparison_af_file,
    )
    user_info_path = resolve_resource_file(
        input_file=user_info_file,
        grch_version=grch_version,
        chromosome=chromosome,
        must_exist=validate_files,
    )
    # --- Core genome references ---
    genome_fasta_path = configured_path("fasta")
    dbsnp_path = configured_path("dbsnp", source=dbsnp)
    annot_path = configured_path("annotation") if annotation_enabled else None
    target_fasta = configured_path("fasta", build=target_build) if liftover_enabled else None
    chain_file = configured_path("chain") if liftover_enabled else None
    # --- Validate core default files exist & are non-empty ---
    required_resource_paths = [
        default_comparison_af_path,
        dbsnp_path,
        genome_fasta_path,
    ]
    if annotation_enabled:
        required_resource_paths.append(annot_path)
    if liftover_enabled:
        required_resource_paths.extend((target_fasta, chain_file))
    if require_default_eaf:
        required_resource_paths.insert(0, default_eaf_path)
    if validate_files:
        file_validator = validate_path(
            must_exist=True,
            must_be_file=True,
            must_not_be_empty=True,
        )
        errors = []
        for path in required_resource_paths:
            try:
                file_validator(path)
            except argparse.ArgumentTypeError as e:
                errors.append(f"❌ File invalid: {path}\n   → {e}")
        if errors:
            raise PipelineError(
                "\n❌ One or more default files are invalid:\n" + "\n".join(errors)
            )
    return {
        # EAF
        "user_eaf_file": user_eaf_path,
        "default_eaf_file": default_eaf_path,
        "default_comparison_af_file": default_comparison_af_path,
        "user_eaf_column": user_eaf_column,
        "default_eaf_reference_column": default_eaf_reference_column,
        "default_comparison_af_column": default_comparison_af_column,
        "user_info_file": user_info_path,
        "user_info_column": user_info_column,
        # Genome, dbSNP, chain
        "genome_fasta_file": genome_fasta_path,
        "dbsnp_file": dbsnp_path,
        "annot_path": annot_path,
        "target_fasta": target_fasta,
        "chain_file": chain_file,
    }


def preflight_harmonisation_resources(
    chromosomes,
    *,
    grch_version,
    target_build,
    resource_folder,
    user_eaf_file,
    default_eaf_reference_source,
    default_comparison_af_file,
    resource_layout,
    user_info_file,
    dbsnp,
    user_eaf_column,
    default_eaf_reference_column,
    default_comparison_af_column,
    user_info_column,
    default_eaf_colmap,
    external_eaf_colmap,
    external_info_colmap,
    executables,
    vcf_config,
    policies,
    require_default_eaf,
    logger=None,
    resource_keys=None,
    validate_frequency_semantics=True,
):
    """Resolve and validate every resource before chromosome workers start."""
    resource_maps = {}
    issues = []
    for chromosome in retained_chromosome_scope(chromosomes, policies):
        try:
            resource_maps[str(chromosome)] = build_resource_map(
                chromosome=str(chromosome),
                grch_version=grch_version,
                target_build=target_build,
                resource_folder=resource_folder,
                user_eaf_file=user_eaf_file,
                default_eaf_reference_source=default_eaf_reference_source,
                default_comparison_af_file=default_comparison_af_file,
                resource_layout=resource_layout,
                user_info_file=user_info_file,
                user_eaf_column=user_eaf_column,
                default_eaf_reference_column=default_eaf_reference_column,
                default_comparison_af_column=default_comparison_af_column,
                user_info_column=user_info_column,
                dbsnp=dbsnp,
                require_default_eaf=require_default_eaf,
                validate_files=False,
                liftover_enabled=requires_liftover(policies, grch_version),
                annotation_enabled=consequence_annotation_enabled(policies),
            )
        except (OSError, ValueError, PipelineError) as exc:
            issues.append({
                "resource": "resource path resolution",
                "path": str(resource_folder),
                "problem": "%s: %s" % (type(exc).__name__, exc),
                "chromosomes": [str(chromosome)],
            })

    if resource_maps:
        try:
            summary = validate_harmonisation_resource_maps(
                resource_maps,
                grch_version=grch_version,
                bcftools=executables["bcftools"],
                vcf_config=vcf_config,
                default_eaf_colmap=default_eaf_colmap,
                external_eaf_colmap=external_eaf_colmap,
                external_info_colmap=external_info_colmap,
                policies=policies,
                require_default_eaf=require_default_eaf,
                logger=logger,
                resource_keys=resource_keys,
                validate_frequency_semantics=validate_frequency_semantics,
                resource_patterns={
                    "default_eaf_file": resource_layout["default_eaf"].replace("{source}", str(default_eaf_reference_source)),
                    "default_comparison_af_file": resource_layout["comparison_af"].replace("{source}", str(default_comparison_af_file)),
                    "dbsnp_file": resource_layout["dbsnp"].replace("{source}", str(dbsnp)),
                    "genome_fasta_file": resource_layout["fasta"],
                    "target_fasta": resource_layout["fasta"],
                    "annot_path": resource_layout["annotation"],
                    "chain_file": resource_layout["chain"],
                    "user_eaf_file": user_eaf_file,
                    "user_info_file": user_info_file,
                },
            )
        except ResourcePreflightError as exc:
            issues.extend(exc.issues)
            summary = None
    else:
        summary = None

    if issues:
        raise ResourcePreflightError(issues)
    return resource_maps, summary


def preflight_configured_reference_scope(defaults, resource_folder, scope, *, sample_columns=None):
    """Check configured build/chromosome paths without reading study variants.

    Common references are checked once. A supplied sample mapping checks only
    its active external EAF/INFO sources, using the same structural validators.
    Frequency semantics remain part of subsequent dataset preparation.
    """
    external = sample_columns or {}
    policies = load_policies(defaults["policies"])
    chromosomes = retained_chromosome_scope(scope.chromosomes, policies)
    if not chromosomes:
        return
    issues = []
    for build in scope.builds:
        try:
            preflight_harmonisation_resources(
                chromosomes, grch_version=build,
                target_build=defaults["vcf_processing"]["target_builds"][build],
                resource_folder=resource_folder,
                user_eaf_file=external.get("eaffile"),
                user_eaf_column=external.get("eafcolumn"),
                user_info_file=external.get("infofile"),
                user_info_column=external.get("infocolumn"),
                default_eaf_reference_source=defaults["default_eaf_reference_source"],
                default_eaf_reference_column=defaults["default_eaf_reference_column"],
                default_comparison_af_file=defaults["default_comparison_af_file"],
                default_comparison_af_column=defaults["default_comparison_af_column"],
                dbsnp=defaults["default_dbsnp"], resource_layout=defaults["resource_layout"],
                default_eaf_colmap=defaults["default_eaf_colmap"],
                external_eaf_colmap=defaults["external_eaf_colmap"],
                external_info_colmap=defaults["external_info_colmap"],
                executables=defaults["executables"], vcf_config=defaults["vcf_processing"],
                policies=policies, require_default_eaf=True,
                resource_keys=None if sample_columns is None else (),
                validate_frequency_semantics=False,
            )
        except ResourcePreflightError as exc:
            issues.extend({**item, "resource": "%s %s" % (build, item["resource"])} for item in exc.issues)
    if issues:
        raise ResourcePreflightError(issues)


def _activate_eaf_replacement_resources(
    resource_maps, study_decisions, *, grch_version, default_eaf_colmap,
    external_eaf_colmap, executables, vcf_config, policies, logger=None,
):
    """Resolve a selected replacement after the default-panel decision.

    The existing external-reference worker role supplies staging and memory
    accounting. Identical default references instead reuse their prepared AF;
    they must not be read and staged again merely to supply replacement values.
    """
    if study_decisions.get("eaf_selected_source") != "replacement_reference":
        return resource_maps, None
    if (
        study_decisions.get("eaf_input_interpretation") != "maf"
        or study_decisions.get("eaf_reference_validation", {}).get("status")
        != "replacement_selected"
    ):
        raise PipelineError("EAF replacement requires a supported initial MAF decision.")
    replacement = dict(study_decisions.get("eaf_replacement") or {})
    specification = optional_text(replacement.get("file"))
    column = optional_text(replacement.get("column"))
    if specification is None or column is None:
        raise PipelineError("Selected EAF replacement is missing its file or frequency column.")

    selected = {str(chromosome): dict(resources) for chromosome, resources in resource_maps.items()}
    resolved_files, declared_files, replacement_maps, reused = {}, {}, {}, []
    for chromosome, resources in selected.items():
        try:
            path = resolve_resource_file(
                str(Path(specification).expanduser()), grch_version,
                chromosome, must_exist=False,
            )
        except ValueError as exc:
            raise PipelineError("Invalid EAF replacement path: %s" % exc) from exc
        # Preserve the formatted pathname separately: resolving it alone loses
        # the alias whose target must remain unchanged through AF adoption.
        declared_files[chromosome] = str(Path(path).absolute())
        path = str(Path(path).resolve())
        resolved_files[chromosome] = path
        identical = same_frequency_reference_source(
            path, column, external_eaf_colmap,
            resources.get("default_eaf_file"),
            resources.get("default_eaf_reference_column"), default_eaf_colmap,
        )
        if identical:
            reused.append(chromosome)
        resources["user_eaf_file"] = None if identical else path
        resources["user_eaf_column"] = None if identical else column
        replacement_maps[chromosome] = {
            "user_eaf_file": resources["user_eaf_file"],
            "user_eaf_column": resources["user_eaf_column"],
        }

    if reused and len(reused) < len(selected):
        # A shared file needed by other chromosomes is projected once for the
        # existing staging group. Reused chromosomes still consume prepared AF,
        # not this projection; staging must not see a partly absent shared role.
        for chromosome in reused:
            selected[chromosome]["user_eaf_file"] = resolved_files[chromosome]
            selected[chromosome]["user_eaf_column"] = column
            replacement_maps[chromosome] = {
                "user_eaf_file": resolved_files[chromosome], "user_eaf_column": column,
            }

    register_resource_summaries(
        {chromosome: {"user_eaf_file": path, "user_eaf_column": column} for chromosome, path in resolved_files.items()},
        ("user_eaf_file",), patterns={"user_eaf_file": specification},
        roles={"user_eaf_file": "replacement allele-frequency table"})
    # Only new source structure is checked here. In particular, this declared
    # ALT-frequency source never becomes MAF/EAF comparison evidence.
    summary = validate_harmonisation_resource_maps(
        replacement_maps, grch_version=grch_version,
        bcftools=executables["bcftools"], vcf_config=vcf_config,
        default_eaf_colmap=default_eaf_colmap,
        external_eaf_colmap=external_eaf_colmap,
        external_info_colmap={}, policies=policies, require_default_eaf=False,
        resource_keys=(), validate_frequency_semantics=False, logger=logger,
        summarise_resources=False,
    )
    summary["reused_default_chromosomes"] = sorted(reused, key=chromosome_sort_key)
    replacement["resolved_files"] = resolved_files
    replacement["declared_files"] = declared_files
    study_decisions["eaf_replacement"] = replacement
    if logger is not None:
        logger.info(
            "EAF replacement selected after default-reference MAF confirmation: "
            "%s; frequency column %r; reusing the default reference on %d of %d chromosomes."
            % (specification, column, len(reused), len(selected))
        )
    return selected, summary


# ===============================================================
# 2️⃣ Per-Chromosome Harmonization Pipeline  (16 steps)
# ===============================================================

class _ChromosomeFilteredOut(Exception):
    """Finish worker accounting without creating an empty adapter input."""


def _finalize_chromosome_rejects(rejects, status, qc_dict):
    # type: (RejectCollector, str, Dict[str, Any]) -> str
    """Flush required provenance without replacing an earlier analysis error."""
    try:
        rejects.flush()
    except Exception as exc:
        message = "%s: %s" % (type(exc).__name__, exc)
        qc_dict["reject_output_error"] = message
        if status == "ok":
            qc_dict["error"] = message
        status = "failed"
    finally:
        qc_dict.setdefault("rejects", rejects.summary())
    return status


def process_one_chromosome(
    chromosome: str,
    chr_file: str,
    sample_column_dict: Dict[str, Any],
    resource_folder: str,
    grch_version: str,
    user_eaf_file: str,
    default_eaf_reference_source: str,
    default_comparison_af_file: str,
    resource_layout: Dict[str, str],
    output_layout: Dict[str, str],
    gwas2vcf_input: Dict[str, Any],
    executables: Dict[str, str],
    vcf_config: Dict[str, Any],
    gwas2vcf_main_script_path: str,
    user_info_file: Optional[str],
    user_eaf_column: Optional[str],
    default_eaf_reference_column: Optional[str],
    default_comparison_af_column: Optional[str],
    user_info_column: Optional[str],
    dbsnp: str,
    output_dir: str,
    threads: int,
    external_eaf_colmap,
    default_eaf_colmap,
    external_info_colmap,
    policies,
    study_decisions,
    missing_sample_size_plan,
    attempt: int,
    prevalidated_resource_map=None,
) -> Tuple[str, Dict[str, Any], str, str]:
    """Run the sixteen harmonisation steps for one chromosome, in a worker.

    ``chr_file`` must come from this pipeline's dataset-level validated split.
    Raw, independently supplied chromosome files are outside this function's
    contract and are never routed here by the CLI or pipeline.

    Returns ``(chromosome, qc_dict, screen_text, status)``.

    ``screen_text`` is captured in a ``finally`` and returned on both paths, so
    a chromosome that fails at step 9 still hands the parent everything it
    logged.  ``status`` is ``'ok'`` or ``'failed'``. Ordinary failures are
    returned to the retry controller; ``MemoryError`` is deliberately raised
    so that repeating the chromosome under unchanged memory pressure is
    impossible. The worker never writes to stdout: the parent prints blocks.
    """
    sample_id = sample_column_dict["gwas_outputname"]
    output_dir_path = Path(output_dir)
    output_dir_path.mkdir(parents=True, exist_ok=True)
    log_dir = configured_output_path(
        output_dir_path, output_layout["logs_directory"], error_type=PipelineError,
    )
    log_dir.mkdir(parents=True, exist_ok=True)

    pol = policies if policies is not None else default_policies()

    # The log is opened in append mode so every attempt for this chromosome
    # ends up in one file.  Only an explicit policy turns that off.
    if attempt > 1 and not bool(pol.get("logging.append_across_retries")):
        try:
            configured_output_path(
                output_dir_path,
                output_layout["chromosome_log"],
                error_type=PipelineError,
                dataset_id=sample_id,
                chromosome=chromosome,
            ).unlink()
        except (OSError, FileNotFoundError):
            pass

    logger = PipelineLogger(
        sample_id=sample_id,
        scope=str(chromosome),
        log_dir=str(log_dir),
        policies=pol,
        level=None,
        screen_level=None,
        log_path=str(configured_output_path(
            output_dir_path,
            output_layout["chromosome_log"],
            error_type=PipelineError,
            dataset_id=sample_id,
            chromosome=chromosome,
        )),
    )

    qc_dict = {}  # type: Dict[str, Any]
    rejects = None
    reconciliation = None  # type: Optional[Dict[str, Any]]
    rows_read = 0
    status = "failed"
    screen_text = ""
    gwas2vcf_exit_code = None

    try:
        logger.blank()
        logger.info(
            "Chromosome %s of %s, attempt %d. Working directory %s."
            % (chromosome, sample_id, attempt, output_dir_path)
        )

        # --------------------------------------------------------------
        # 01  load_chromosome
        # --------------------------------------------------------------
        with logger.step(
            1, CHR_STEP_TOTAL, "Load the chromosome file", "polars.read_parquet"
        ) as ctx:
            df = pl.read_parquet(chr_file)
            rows_read = df.height
            ctx.info(
                "Read %s variants and %d columns from %s."
                % (_count(df.height), df.width, chr_file)
            )
            ctx.set_rows(df.height, removed=0)

        if bool(pol.get("rejects.enabled")):
            reject_dir = configured_output_path(
                output_dir_path,
                output_layout["rejected_directory"],
                error_type=PipelineError,
            )
            reject_dir.mkdir(parents=True, exist_ok=True)
            rejects = RejectCollector(
                source_snapshot=str(configured_output_path(
                    output_dir_path,
                    output_layout["chromosome_source_snapshot"],
                    error_type=PipelineError,
                    dataset_id=sample_id,
                    chromosome=chromosome,
                )),
                logger=logger,
                out_path=str(configured_output_path(
                    output_dir_path,
                    output_layout["chromosome_reject"],
                    error_type=PipelineError,
                    dataset_id=sample_id,
                    chromosome=chromosome,
                )),
                delimiter=gwas2vcf_input["delimiter"],
                compress=bool(pol.get("rejects.compress")),
            )
        else:
            logger.warn(
                "rejects.enabled is false, so removed variants are counted in the log "
                "but not written to a file, and the reconciliation check cannot run."
            )

        # --------------------------------------------------------------
        # 02  build_resource_map
        # --------------------------------------------------------------
        with logger.step(
            2, CHR_STEP_TOTAL, "Reference resources", "main.build_resource_map",
            rows_in=df.height,
        ) as ctx:
            require_default_eaf = True
            if prevalidated_resource_map is None:
                res = build_resource_map(
                    chromosome=chromosome,
                    grch_version=grch_version,
                    target_build=vcf_config["target_builds"][grch_version],
                    resource_folder=resource_folder,
                    user_eaf_file=user_eaf_file,
                    default_eaf_reference_source=default_eaf_reference_source,
                    default_comparison_af_file=default_comparison_af_file,
                    resource_layout=resource_layout,
                    user_info_file=user_info_file,
                    user_eaf_column=user_eaf_column,
                    default_eaf_reference_column=default_eaf_reference_column,
                    default_comparison_af_column=default_comparison_af_column,
                    user_info_column=user_info_column,
                    dbsnp=dbsnp,
                    require_default_eaf=require_default_eaf,
                    liftover_enabled=requires_liftover(pol, grch_version),
                    annotation_enabled=consequence_annotation_enabled(pol),
                )
                resource_source = "resolved in chromosome worker"
            else:
                res = dict(prevalidated_resource_map)
                recheck_preflighted_resource_map(
                    chromosome,
                    res,
                    require_default_eaf=require_default_eaf,
                    liftover_enabled=requires_liftover(pol, grch_version),
                    annotation_enabled=consequence_annotation_enabled(pol),
                )
                resource_source = "dataset preflight; availability rechecked"
            ctx.info(
                "Resources from %s. Default EAF %s, comparison AF %s, "
                "dbSNP %s, FASTA %s."
                % (resource_source, res["default_eaf_file"],
                   res["default_comparison_af_file"], res["dbsnp_file"],
                   res["genome_fasta_file"])
            )
            ctx.extra["resource_source"] = resource_source
            ctx.info(
                "Target FASTA %s, annotation %s, chain %s."
                % (res["target_fasta"], res["annot_path"], res["chain_file"])
            )
            ctx.extra["resources"] = dict(res)
            ctx.set_rows(df.height, removed=0)

        # --------------------------------------------------------------
        # 03  effect_type
        #     Normalize OR and any raw OR-scale SE before allele swapping.
        #     On log-odds units a swap negates beta and leaves SE unchanged.
        # --------------------------------------------------------------
        effect_col = optional_text(sample_column_dict.get("beta_or_col"))
        if effect_col is not None and effect_col in df.columns:
            df, or_qc, sample_column_dict = harmonise_effect_estimates(
                chromosome=chromosome,
                df=df,
                sample_column_dict=sample_column_dict,
                logger=logger,
                policies=pol,
                rejects=rejects,
                decision=study_decisions,
                step_number=3,
                step_total=CHR_STEP_TOTAL,
            )
        else:
            with logger.step(
                3, CHR_STEP_TOTAL, "Effect type (beta or odds ratio)",
                "effect_type.harmonise_effect_estimates",
                rows_in=df.height,
            ) as ctx:
                ctx.skip(
                    "No input effect column is present. The effect-from-Z step "
                    "will create a beta directly, so no OR conversion is needed."
                )
                ctx.set_rows(df.height, removed=0)
            or_qc = {
                "initial_variants": df.height,
                "status": "skipped_no_input_effect_column",
                "effect_type": "beta",
                "effect_decision_source": "derived_from_z",
                "final_total": df.height,
            }

        orientation_decisions = dict(study_decisions or {})
        if sample_column_dict.get("harmonised_effect_type") == "beta":
            orientation_decisions["input_effect_type"] = orientation_decisions.get(
                "effect_type"
            )
            orientation_decisions["effect_type"] = "beta"

        # --------------------------------------------------------------
        # 04  eaf_harmonisation and reference allele orientation
        # --------------------------------------------------------------
        df, eaf_qc, sample_column_dict = harmonise_allele_frequency(
            chromosome=chromosome,
            df=df,
            sample_column_dict=sample_column_dict,
            output_layout=output_layout,
            output_delimiter=gwas2vcf_input["delimiter"],
            eaffile=res["user_eaf_file"],
            external_eaf_colmap=external_eaf_colmap,
            default_eaf_file=res["default_eaf_file"],
            defer_reference_to_converter=True,
            default_eaf_column=res["default_eaf_reference_column"],
            default_eaf_colmap=default_eaf_colmap,
            policies=pol,
            logger=logger,
            rejects=rejects,
            step_number=4,
            step_total=CHR_STEP_TOTAL,
            study_decision=orientation_decisions,
        )

        if df.is_empty() and eaf_qc["palindromic_removed_by_user"]:
            if rejects is not None:
                reconciliation = reconcile(
                    rows_read, 0, rejects, logger=logger, label="chromosome %s" % chromosome,
                )
            raise _ChromosomeFilteredOut

        # --------------------------------------------------------------
        # 05  sample_size
        # --------------------------------------------------------------
        df, size_qc, sample_column_dict = harmonise_sample_sizes(
            chromosome=chromosome,
            df=df,
            sample_column_dict=sample_column_dict,
            logger=logger,
            policies=pol,
            rejects=rejects,
            missing_plan=missing_sample_size_plan,
            step_number=5,
            step_total=CHR_STEP_TOTAL,
        )

        # --------------------------------------------------------------
        # 06  beta_se_from_z
        #     The effect mapping now always points to log-odds beta.
        # --------------------------------------------------------------
        with logger.step(
            6, CHR_STEP_TOTAL, "Effect size and standard error from Z",
            "effect_from_z.derive_effect_and_standard_error_from_z",
            rows_in=df.height,
        ) as ctx:
            df, beta_qc, sample_column_dict = derive_effect_and_standard_error_from_z(
                chromosome=chromosome,
                df=df,
                sample_column_dict=sample_column_dict,
                logger=logger,
                policies=pol,
                rejects=rejects,
            )
            ctx.set_rows(df.height)

        # --------------------------------------------------------------
        # 07  pvalue_detection
        # --------------------------------------------------------------
        df, pval_qc, sample_column_dict = harmonise_p_values(
            chromosome=chromosome,
            df=df,
            sample_column_dict=sample_column_dict,
            logger=logger,
            policies=pol,
            rejects=rejects,
            decision=study_decisions,
            step_number=7,
            step_total=CHR_STEP_TOTAL,
        )

        # --------------------------------------------------------------
        # 08  se_from_beta_pval
        # --------------------------------------------------------------
        with logger.step(
            8, CHR_STEP_TOTAL, "Standard error from effect size and p-value",
            "standard_error.derive_standard_error_from_effect_and_p_value",
            rows_in=df.height,
        ) as ctx:
            df, se_qc, sample_column_dict = derive_standard_error_from_effect_and_p_value(
                chromosome=chromosome,
                df=df,
                sample_column_dict=sample_column_dict,
                logger=logger,
                policies=pol,
                rejects=rejects,
            )
            ctx.set_rows(df.height)

        # --------------------------------------------------------------
        # 09  z_from_beta_se
        # --------------------------------------------------------------
        with logger.step(
            9, CHR_STEP_TOTAL, "Z score from effect size and standard error",
            "z_score.derive_z_score_from_effect_and_standard_error",
            rows_in=df.height,
        ) as ctx:
            df, z_qc, sample_column_dict = derive_z_score_from_effect_and_standard_error(
                chromosome=chromosome,
                df=df,
                sample_column_dict=sample_column_dict,
                logger=logger,
                policies=pol,
            )
            ctx.set_rows(df.height)

        # --------------------------------------------------------------
        # 10  effect_statistics_validation
        # --------------------------------------------------------------
        recovered_column = z_qc.pop("z_recovered_column", None)
        df, effect_validation_qc, sample_column_dict = validate_effect_statistics(
            chromosome,
            df,
            sample_column_dict,
            policies=pol,
            logger=logger,
            rejects=rejects,
            z_recovered_column=recovered_column,
            step_number=10,
            step_total=CHR_STEP_TOTAL,
        )

        if recovered_column is not None:
            df = df.drop(recovered_column)

        # --------------------------------------------------------------
        # 11  info_harmonisation
        # --------------------------------------------------------------
        df, info_qc, sample_column_dict = harmonise_imputation_quality(
            chromosome=chromosome,
            df=df,
            sample_column_dict=sample_column_dict,
            info_file=res["user_info_file"],
            info_column=res["user_info_column"],
            external_info_colmap=external_info_colmap,
            logger=logger,
            policies=pol,
            rejects=rejects,
            step_number=11,
            step_total=CHR_STEP_TOTAL,
        )

        # --------------------------------------------------------------
        # 12  snp_column
        # --------------------------------------------------------------
        df, sample_column_dict = harmonise_variant_identifiers(
            chromosome=chromosome,
            df=df,
            sample_column_dict=sample_column_dict,
            logger=logger,
            policies=pol,
            rejects=rejects,
            step_number=12,
            step_total=CHR_STEP_TOTAL,
        )

        # --------------------------------------------------------------
        # 13  final_completeness_check
        # --------------------------------------------------------------
        df, final_check_qc, sample_column_dict = final_completeness_check(
            chromosome,
            df,
            sample_column_dict,
            policies=pol,
            logger=logger,
            rejects=rejects,
            step_number=13,
            step_total=CHR_STEP_TOTAL,
        )

        # --------------------------------------------------------------
        # Reconciliation — a hard assertion (plan Part 4).
        # If rows read minus rows rejected does not equal the rows about to be
        # exported, a variant leaked or was counted twice.  Stop.
        # --------------------------------------------------------------
        if rejects is not None:
            reconciliation = reconcile(
                rows_read, df.height, rejects,
                logger=logger, label="chromosome %s" % chromosome,
            )

        # --------------------------------------------------------------
        # 14  export_sumstat
        # --------------------------------------------------------------
        with logger.step(
            14, CHR_STEP_TOTAL, "Export the harmonised summary statistics",
            "gwas2vcf_export.export_gwas2vcf_input",
            rows_in=df.height,
        ) as ctx:
            adapter_pvalue_counts = {}
            export_gwas2vcf_input(
                df=df,
                sample_column_dict=sample_column_dict,
                output_dir=str(output_dir_path),
                gwas_outputname=sample_column_dict["gwas_outputname"],
                chromosome=chromosome,
                genome_build=grch_version,
                layout=output_layout,
                input_config=gwas2vcf_input,
                logger=logger,
                significance_thresholds=significance_thresholds(pol),
                pvalue_stage_evidence=adapter_pvalue_counts,
            )
            if adapter_pvalue_counts:
                ctx.extra["pvalue_counts"] = adapter_pvalue_counts
            exported_snvs = _ready_variant_type_counts(df, sample_column_dict)["snps"]
            ctx.extra["snv_rows"] = exported_snvs
            ctx.set_rows(df.height, removed=0)

        # --------------------------------------------------------------
        # 15  gwas_to_vcf
        # --------------------------------------------------------------
        with logger.step(
            15, CHR_STEP_TOTAL, "Convert to VCF", "gwas2vcf_runner.run_gwas2vcf",
            rows_in=df.height,
        ) as ctx:
            _gwas2vcf_command, gwas2vcf_exit_code = run_gwas2vcf(
                gwas_outputname=sample_column_dict["gwas_outputname"],
                chromosome=chromosome,
                grch_version=grch_version,
                output_folder=str(output_dir_path),
                fasta=res["genome_fasta_file"],
                main_script_path=gwas2vcf_main_script_path,
                output_layout=output_layout,
                python_bin=executables["python"],
                bcftools_bin=executables["bcftools"],
                expected_variants=df.height,
                logger=logger,
            )
            ctx.extra["gwas2vcf_exit_code"] = gwas2vcf_exit_code
            ctx.set_rows(df.height, removed=0)

        # --------------------------------------------------------------
        # 16  bcftools_annotate_liftover
        # --------------------------------------------------------------
        with logger.step(
            16, CHR_STEP_TOTAL, "Annotate and lift over",
            "vcf_processing.annotate_and_liftover_vcf",
            rows_in=df.height,
            policy_keys=[
                "vcf.liftover_enabled", "vcf.liftover_swap",
                "vcf.liftover_warn_fraction",
                "vcf.liftover_critical_fraction",
                "vcf.liftover_fail_fraction",
                "vcf.variant_drop_warn_fraction",
                "vcf.sort_memory_mb_per_thread",
            ],
        ) as ctx:
            target_vcf = annotate_and_liftover_vcf(
                output_dir=str(output_dir_path),
                gwas_outputname=sample_column_dict["gwas_outputname"],
                chromosome=chromosome,
                external_eaf_file=res["default_comparison_af_file"],
                default_dbsnp_file=res["dbsnp_file"],
                genome_fasta_file=res["genome_fasta_file"],
                target_genome_fasta_file=res["target_fasta"],
                gff_file=res["annot_path"],
                chain_file=res["chain_file"],
                grch_version=grch_version,
                threads=threads,
                policies=pol,
                output_layout=output_layout,
                executables=executables,
                vcf_config=vcf_config,
                logger=logger,
                qc_info=ctx.extra.setdefault("liftover_accounting", {}),
            )
            ctx.extra["target_vcf"] = target_vcf
            ctx.set_rows(df.height, removed=0)

        qc_dict = {
            "eaf_qc": eaf_qc,
            "sample_size_qc": size_qc,
            "effect_from_z_qc": beta_qc,
            "beta_or_oddsratio_qc": or_qc,
            "pval_detection_and_conversion_qc": pval_qc,
            "se_from_beta_pvalue_qc": se_qc,
            "z_from_beta_se_qc": z_qc,
            "effect_statistics_validation_qc": effect_validation_qc,
            "info_qc": info_qc,
            "final_completeness_qc": final_check_qc,
            "gwas2vcf_exit_code": gwas2vcf_exit_code,
            "adapter_input_snv_rows": exported_snvs,
            "liftover": {f"liftover_{key}": value for key, value in ctx.extra["liftover_accounting"].items()},
            "adapter_pvalue_counts": adapter_pvalue_counts or None,
        }
        status = "ok"
        logger.info("Chromosome %s completed all %d steps." % (chromosome, CHR_STEP_TOTAL))

    except _ChromosomeFilteredOut:
        qc_dict = {"eaf_qc": eaf_qc, "filtered_out_by_palindromic_policy": True}
        status = "ok"
        logger.info(
            "No variants remain on chromosome %s after palindromic filtering. "
            "Steps 05–16 are skipped for this chromosome." % chromosome
        )
    except KeyboardInterrupt:
        raise
    except Exception as exc:
        status = "failed"
        resource_failure = is_worker_resource_failure(exc)
        qc_dict = _record_chromosome_exception(
            logger, chromosome, attempt, exc, resource_failure=resource_failure,
        )
        if resource_failure:
            if not isinstance(exc, MemoryError):
                raise WorkerResourceFailure(str(exc)) from exc
            raise
    finally:
        # Flushed from a finally: a chromosome that failed at step 9 still has
        # steps 1-8 of its rejected variants on disk.
        if rejects is not None:
            status = _finalize_chromosome_rejects(rejects, status, qc_dict)

        logger.log_recorded_checks()
        summary = logger.summary()
        summary["stage_qc"] = dict(qc_dict)
        if reconciliation:
            summary.update(reconciliation)
        else:
            summary["rows_in"] = rows_read
            if rejects is not None:
                summary["rejected"] = rejects.total()
                summary["reject_counts"] = rejects.counts()
        summary["attempt"] = attempt
        summary["status"] = status
        qc_dict["__block_summary__"] = summary

        # Captured on both paths, so the parent can print the block even when
        # the chromosome failed.
        screen_text = logger.screen_text()
        logger.close()

    return chromosome, qc_dict, screen_text, status


# ===============================================================
#  MULTIPROCESSING VERSION — Python 3.8 / Docker SAFE
# ===============================================================

def _memory_retry_worker_cap(workers, round_no, retry_limit, clean_before_retry):
    """A resource retry must reduce concurrency and safely clean failed outputs."""
    if workers <= 1 or round_no > retry_limit or not clean_before_retry:
        return None
    return max(1, workers // 2)


def _run_one_round(
    pending,
    chr_file_by_chrom,
    resource_maps,
    round_no,
    attempts,
    worker_kwargs,
    max_workers,
    sample_id,
    output_dir,
    output_layout,
    screen_order,
    logger,
    progress=None,
    schedule=None,
    memory_drain_timeout=None,
    exclusive_chromosomes=(),
    chromosome_workloads=None,
):
    """Run one pass over `pending`, printing exactly one block per chromosome.

    The ``as_completed`` loop is single-threaded and is the only place that
    writes to stdout, which is what makes interleaving impossible.
    """
    results = {}   # type: Dict[str, Dict[str, Any]]
    blocks = []    # type: List[Tuple[Any, Dict[str, Any]]]
    mp_ctx = get_context("spawn")
    workers = max(1, min(int(max_workers), len(pending)))

    def emit_block(chromosome, payload):
        args = dict(
            chromosome=chromosome,
            sample_id=sample_id,
            attempt=payload["attempt"],
            status=payload["status_label"],
            elapsed=payload.get("elapsed"),
            screen_text=payload.get("screen_text", ""),
            summary=payload.get("summary"),
        )
        if screen_order == "sorted":
            blocks.append((chromosome, args))
        else:
            print_chromosome_summary(**args)

    stop_admission = False
    drain_deadline = None
    drain_timed_out = False
    started = {}   # type: Dict[str, float]
    try:
        with _bounded_chromosome_executor(
            workers,
            worker_kwargs["threads"],
            mp_ctx,
        ) as executor:
            future_to_chr = {}
            queue = chromosome_resource_queue(
                {chrom: schedule["estimated_memory_gb_by_chromosome"][chrom] for chrom in pending}
                if schedule else {chrom: 1.0 for chrom in pending},
                schedule["worker_memory_budget_gb"] if schedule else float(workers),
                workers,
                exclusive_chromosomes,
                workloads=chromosome_workloads,
                mix_sizes=schedule is not None,
            )

            def submit_chromosome(chrom):
                nonlocal stop_admission
                chromosome_args = dict(worker_kwargs)
                chromosome_args.update(
                    chromosome=chrom,
                    chr_file=chr_file_by_chrom[chrom],
                    sample_column_dict=dict(worker_kwargs["sample_column_dict"]),
                    attempt=attempts.get(chrom, 0) + 1,
                    prevalidated_resource_map=dict(resource_maps[chrom]),
                )
                try:
                    future = executor.submit(
                        process_one_chromosome,
                        **chromosome_args,
                    )
                except Exception as exc:
                    if not is_worker_resource_failure(exc):
                        raise
                    stop_admission = True
                    future = Future()
                    future.set_exception(exc)
                future_to_chr[future] = chrom
                started[chrom] = time.time()

            while future_to_chr or (queue.pending and not stop_admission):
                ready_result = any(future.done() for future in future_to_chr)
                while not ready_result and not stop_admission and (chrom := queue.admit()) is not None:
                    submit_chromosome(chrom)
                    if schedule and logger is not None:
                        logger.info(
                            "Chromosome scheduling: started %s; active %s; "
                            "%d/%d workers; %d CPU threads; estimated worker "
                            "memory %.2f/%.2f GB."
                            % (chrom, ", ".join(queue.active), len(queue.active), workers,
                               len(queue.active) * worker_kwargs["threads"],
                               queue.reserved, queue.budget)
                        )
                try:
                    if drain_deadline is None:
                        future = next(iter(as_completed(future_to_chr)))
                    else:
                        future = next(iter(as_completed(
                            future_to_chr, timeout=max(0, drain_deadline - time.monotonic()),
                        )))
                except FutureTimeout:
                    drain_deadline = None
                    drain_timed_out = True
                    if logger is not None:
                        logger.warn("Still waiting for submitted chromosome jobs. Recovery will begin "
                                    "after the current pool exits.")
                    continue
                chrom = future_to_chr.pop(future)
                queue.complete(chrom)
                attempt = attempts.get(chrom, 0) + 1
                elapsed = time.time() - started.get(chrom, time.time())
                try:
                    chrom_res, qc, screen_text, status = future.result()
                except Exception as exc:
                    resource_failure = is_worker_resource_failure(exc)
                    memory_failure = isinstance(exc, MemoryError)
                    if resource_failure:
                        stop_admission = True
                        if memory_drain_timeout is not None and drain_deadline is None and not drain_timed_out:
                            drain_deadline = time.monotonic() + memory_drain_timeout
                        if logger is not None:
                            logger.error(
                                f"Chromosome {chrom} hit a worker resource failure: {exc}. "
                                "Waiting for submitted chromosomes to finish before reducing the worker cap."
                            )
                    results[chrom] = {
                        "status": "failed",
                        "resource_exhausted": resource_failure,
                        "memory_exhausted": memory_failure,
                        "qc": {"error": "%s: %s" % (type(exc).__name__, exc)},
                        "summary": None,
                    }
                    emit_block(chrom, {
                        "attempt": attempt,
                        "status_label": "OUT OF MEMORY" if memory_failure else "FAILED",
                        "elapsed": elapsed,
                        "screen_text": _log_tail(
                            configured_output_path(
                                output_dir,
                                output_layout["chromosome_log"],
                                dataset_id=sample_id,
                                chromosome=chrom,
                            )
                        ),
                        "summary": None,
                    })
                    if progress is not None:
                        progress.record_chromosome_result(
                            chrom, "failed", attempt,
                        )
                    continue

                summary = qc.pop("__block_summary__", None)
                results[chrom_res] = {
                    "status": status,
                    "qc": qc,
                    "summary": summary,
                }
                emit_block(chrom_res, {
                    "attempt": attempt,
                    "status_label": "OK" if status == "ok" else "FAILED",
                    "elapsed": elapsed,
                    "screen_text": screen_text,
                    "summary": summary,
                })
                if progress is not None:
                    progress.record_chromosome_result(
                        chrom_res, status, attempt,
                    )
    finally:
        if screen_order == "sorted" and blocks:
            for _chrom, args in sorted(blocks, key=lambda item: chromosome_sort_key(item[0])):
                print_chromosome_summary(**args)

    # A chromosome whose future never came back at all (a pool torn down
    # mid-round) must not silently look successful.
    for chrom in pending:
        if chrom not in started:
            results[chrom] = {"status": "failed", "attempted": False}
            continue
        if chrom not in results:
            results[chrom] = {
                "status": "failed",
                "qc": {"error": "the worker never returned a result"},
                "summary": None,
            }
            if logger is not None:
                logger.error(
                    "Chromosome %s produced no result at all in round %d."
                    % (chrom, round_no)
                )
            if progress is not None:
                progress.record_chromosome_result(
                    chrom, "failed", attempts.get(chrom, 0) + 1,
                )
    return results


def _prepare_dataset_for_chromosome_processing(
    *,
    sumstat_file,
    sample_column_dict,
    output_dir_path,
    resource_folder,
    default_eaf_reference_source,
    default_comparison_af_file,
    dbsnp,
    resource_layout,
    output_layout,
    gwas2vcf_input,
    executables,
    vcf_config,
    user_eaf_file,
    user_eaf_column,
    user_info_file,
    user_info_column,
    default_eaf_reference_column,
    default_comparison_af_column,
    build_reference_files,
    build_check_colmap,
    default_eaf_colmap,
    external_eaf_colmap,
    external_info_colmap,
    external_reference_staging,
    policies,
    logger,
    input_line_count,
    eaf_replacement_file=None,
    eaf_replacement_column=None,
    prepared_matches_dir=None,
):
    # type: (...) -> _DatasetPreparation
    """Run dataset steps 03-08 and return only chromosome-worker inputs.

    Scientific order is invariant: read, content validation, chromosome-X
    reconstruction safety, build inference, strand consensus, study-property
    resolution, exact resource preflight, conditional study AF concordance,
    and chromosome partitioning. The
    genome-wide frame is intentionally kept local and is released when this
    function returns.
    """
    sample_id = sample_column_dict["gwas_outputname"]
    reporter = StudyDecisionReporter(lambda text: _announce(logger, "\n" + text),
        render=_study_decisions_block)
    def report_failure(*args, **context):
        return _report_study_failure(*args, reporter=reporter, **context)

    # ------------------------------------------------------------------
    # 03/08  read_summary_statistics — the expensive read
    # ------------------------------------------------------------------
    input_pvalue_evidence = {}
    with logger.step(
        3, DATASET_STEP_TOTAL, "Read the summary statistics",
        "summary_statistics_io.read_summary_statistics",
        policy_keys=[
            "input.delimiter", "input.null_values", "input.strip_double_hash_lines",
            "columns.mandatory",
            "chromosome.allowed", "chromosome.exclude_x", "allele.pattern",
            "allele.remove_indels",
            "allele.remove_multiallelic",
            "chromosome.remove_mhc", "chromosome.mhc_chromosome",
            "chromosome.mhc_start", "chromosome.mhc_end",
            "info.multi_value_delimiter",
            "info.multi_value_aggregation",
            "info.multi_value_output_column",
            "info.multi_value_invalid_token_action",
            "sample_size.fractional_count_action",
            "duplicates.key", "duplicates.consistency_fields",
            "duplicates.quality_fields", "duplicates.selection_order",
            "duplicates.conflicting_action",
        ],
    ) as ctx:
        (
            df,
            source_snapshot,
            file_cvariant_count,
            polars_rows,
            sample_column_dict,
            removed_coords,
            removed_unsupported_chromosomes,
            non_standard_allele_count,
            removed_duplicates_count,
            removed_missing_count,
            field_completeness,
        ) = read_summary_statistics(
            sumstat_file=sumstat_file,
            output_dir=str(output_dir_path),
            sample_column_dict=sample_column_dict,
            output_layout=output_layout,
            table_delimiter=gwas2vcf_input["delimiter"],
            policies=policies,
            logger=logger,
            input_line_count=input_line_count,
            pvalue_stage_evidence=input_pvalue_evidence,
            pvalue_detail_paths={
                scale: configured_output_path(
                    output_dir_path, output_layout["pvalue_variant_evidence"],
                    dataset_id=sample_id, stage=f"input-{scale}",
                ) for scale in ("raw", "neglog10")
            },
        )
        ctx.set_rows(df.height)
        ctx.rows_in = polars_rows
        removed_excluded_indels = field_completeness["excluded_indel_rows"]
        ctx.extra["excluded_indel_rows"] = removed_excluded_indels
        ctx.extra["multiallelic"] = field_completeness.get("multiallelic", {})
        ctx.extra["excluded_multiallelic_rows"] = field_completeness.get("excluded_multiallelic_rows", 0)
        removed_excluded_region = field_completeness["excluded_region_rows"]
        ctx.extra["excluded_region_rows"] = removed_excluded_region
        input_snvs = _ready_variant_type_counts(source_snapshot, sample_column_dict)["snps"]
        field_completeness["original_input_snv_rows"] = input_snvs
        ctx.extra["original_input_snv_rows"] = input_snvs

    removed_excluded_chromosomes = int(
        (field_completeness.get("chromosome_exclusion") or {}).get("excluded_rows", 0)
    )
    field_completeness_path = configured_output_path(
        output_dir_path,
        output_layout["field_completeness"],
        error_type=PipelineError,
        dataset_id=sample_id,
    )
    write_field_completeness_report(
        field_completeness_path,
        field_completeness,
        delimiter=gwas2vcf_input["delimiter"],
    )
    logger.info(
        "Initial field-completeness QC written to %s."
        % field_completeness_path
    )
    ready_variant_types = _ready_variant_type_counts(df, sample_column_dict)
    _announce(
        logger,
        "\n" + _field_completeness_block(
            field_completeness,
            sample_columns=sample_column_dict,
            validation_summary=dict(
                input_variants=file_cvariant_count,
                variants_read=polars_rows,
                excluded_chromosomes=removed_excluded_chromosomes,
                excluded_indels=removed_excluded_indels,
                excluded_multiallelic=field_completeness.get("excluded_multiallelic_rows", 0),
                excluded_region=removed_excluded_region,
                missing_required=removed_missing_count,
                invalid_coordinates=removed_coords,
                unsupported_chromosomes=removed_unsupported_chromosomes,
                non_standard_alleles=non_standard_allele_count,
                duplicate_variants=removed_duplicates_count,
                ready_variants=df.height,
                ready_snps=ready_variant_types["snps"],
                ready_indels_or_other=ready_variant_types["indels_or_other_variants"],
            ),
        ),
    )

    # ------------------------------------------------------------------
    # 04/08  validate_content
    # ------------------------------------------------------------------
    with logger.step(
        4, DATASET_STEP_TOTAL, "Check the data behind the configuration",
        "validator.validate_content", rows_in=df.height,
        policy_keys=[
            "sample_size.missing_action",
            "sample_size.max_missing_fraction",
        ],
    ) as ctx:
        missing_sample_size_plan = prepare_missing_sample_sizes(
            df,
            sample_column_dict,
            policies=policies,
            ctx=ctx,
            scope="dataset '%s'" % sample_id,
        )
        ok, problems = validate_content(
            sample_column_dict, df, policies=policies, logger=logger,
        )
        if not ok:
            report = format_problems(
                problems,
                title="Content check for %s" % sample_id,
                columns_present=list(df.columns),
                source_name=Path(str(sumstat_file)).name,
                footer="Fix the config and re-run.",
            )
            ctx.failure_hint = (
                "The configuration names columns that the parsed data cannot support."
            )
            raise ConfigError(problems, message=report)
        ctx.info("Every configured column holds usable data.")
        ctx.extra["missing_sample_size"] = dict(missing_sample_size_plan)
        ctx.set_rows(df.height, removed=0)

    observed_chromosomes = sorted(
        (
            str(value)
            for value in df.get_column(sample_column_dict["chr_col"])
            .drop_nulls()
            .unique()
            .to_list()
        ),
        key=chromosome_sort_key,
    )
    if not observed_chromosomes:
        raise PipelineError(
            "No chromosomes remain after dataset-level validation; resource "
            "preflight and chromosome processing cannot start."
        )

    # Z-only effect reconstruction is a study-schema decision. Enforce the
    # chromosome-X policy immediately after parsed-content validation, before
    # build/strand analysis, resource preflight, partition I/O, or worker
    # launch. The same shared guard remains inside chromosome step 06 as a
    # defence for direct and alternative callers.
    logger.settings(["effect_from_z.x_chromosome_z_only_action"])
    x_z_only_policy = None
    try:
        if "X" in observed_chromosomes:
            x_z_only_policy = enforce_x_chromosome_z_only_policy(
                "X",
                df.columns,
                sample_column_dict,
                policies=policies,
                logger=logger,
                scope="Dataset '{}'".format(sample_id),
            )
    except XChromosomeZOnlyReconstructionError as exc:
        message = "%s No chromosome analysis was started." % exc
        logger.error(message)
        _announce(
            logger,
            "\n" + "\n".join([
                screen_line(
                    "error", "Chromosome-X effect reconstruction blocked",
                    indent=4,
                ),
                screen_field(
                    "error", "Reason", str(exc), indent=8, label_width=22,
                ),
                screen_field(
                    "error", "Chromosome analysis",
                    "not started; no chromosome-X BETA or SE was calculated",
                    indent=8, label_width=22,
                ),
            ]),
            marker="ERROR",
        )
        raise PipelineError(message) from exc

    if x_z_only_policy is not None and x_z_only_policy["applies"]:
        _announce(
            logger,
            "\n" + "\n".join([
                screen_line(
                    "warn", "Chromosome-X reconstruction override", indent=4,
                ),
                screen_field(
                    "warn", "Configured action",
                    x_z_only_policy["action"], indent=8, label_width=22,
                ),
                screen_field(
                    "warn", "Scientific meaning",
                    "autosomal 2*EAF*(1-EAF) variance is being assumed for X; "
                    "the reconstructed BETA and SE are assumption-dependent",
                    indent=8, label_width=22,
                ),
            ]),
            marker="WARNING",
        )

    # Preserve the independent evidence used before chromosome orientation.
    # Neither representation of a deferred group has yet been confirmed.
    study_evidence = df
    if DEFERRED_DUPLICATE_COLUMN in df.columns:
        study_evidence = df.filter(~pl.col(DEFERRED_DUPLICATE_COLUMN))
        logger.info(
            "Excluded %d deferred duplicate records from study-wide inference; "
            "they remain available for chromosome orientation."
            % (df.height - study_evidence.height)
        )
        if study_evidence.is_empty():
            error = PipelineError(
                "Study-wide inference has no independent variants: every remaining "
                "record is in a swapped-allele duplicate group. Supply an input "
                "with unambiguous records for study-wide inference."
            )
            report_failure(logger, error, {}, policies=policies)
            raise error

    # ------------------------------------------------------------------
    # 05/08  infer_genome_build
    # ------------------------------------------------------------------
    genome_build_info = infer_genome_build(
        study_evidence,
        build_reference_files,
        build_check_colmap,
        sample_column_dict,
        logger=logger,
        policies=policies,
        step_number=5,
        step_total=DATASET_STEP_TOTAL,
    )
    grch_version = genome_build_info["inferred_build"]
    if grch_version == "Ambiguous":
        error = PipelineError(
            "❌ Genome build inference failed (Ambiguous).\n"
            "   Reason: %s\n"
            "   Set 'build.mode' to one of the configured genome builds in YAML.\n"
            "   Aborting pipeline to avoid invalid gwas2vcf resource usage."
            % genome_build_info["ambiguous_reason"]
        )

        report_failure(
            logger, error, {}, genome_build_info=genome_build_info,
            build_reference_files=build_reference_files, policies=policies,
        )
        raise error

    published_output_builds(policies, grch_version, vcf_config["target_builds"][grch_version])

    reporter.publish({}, ("Genome build",), genome_build_info=genome_build_info,
        build_reference_files=build_reference_files, policies=policies)

    # ------------------------------------------------------------------
    # 06/08  strand_detection
    # ------------------------------------------------------------------
    with logger.step(
        6, DATASET_STEP_TOTAL, "Strand detection",
        "strand.resolve_strand_consensus", rows_in=df.height,
        policy_keys=[
            "strand.mode", "strand.consensus_threshold",
            "strand.min_informative_variants",
        ],
    ) as ctx:
        strand_decision = resolve_strand_consensus(
            genome_build_info, grch_version, policies=policies,
        )
        ctx.decide(
            "Study strand consensus",
            {
                "forward non-palindromic matches": strand_decision["forward"],
                "reverse non-palindromic matches": strand_decision["reverse"],
                "ambiguous matches excluded": strand_decision["ambiguous"],
                "dominant fraction": strand_decision["dominant_fraction"],
            },
            "%s - %s" % (strand_decision["strand"], strand_decision["reason"]),
        )
        ctx.extra["strand_consensus"] = dict(strand_decision)
        ctx.set_rows(df.height, removed=0)

    reporter.publish(strand_decision, ("Strand consensus",), policies=policies)

    # ------------------------------------------------------------------
    # 07/08  resolve_study_properties
    # ------------------------------------------------------------------
    try:
        study_decisions = resolve_study_properties(
            study_evidence,
            sample_column_dict,
            policies=policies,
            logger=logger,
            step_number=7,
            step_total=DATASET_STEP_TOTAL,
            report_inference_warnings=False,
        )
    except StudyPropertyError as exc:
        decisions = {**(getattr(exc, "study_decisions", None) or {}), **strand_decision}
        exc.study_decisions = decisions
        report_failure(
            logger, exc, decisions, genome_build_info=genome_build_info,
            build_reference_files=build_reference_files, policies=policies,
        )
        raise
    info_column = optional_text(sample_column_dict.get("imp_info_col"))
    internal_info_evidence = (
        study_evidence.select(info_column)
        if sample_column_dict.get("info_source") == "internal" and info_column in study_evidence.columns
        else None
    )
    del study_evidence
    study_decisions.update(strand_decision)
    input_pvalue_counts = input_pvalue_evidence.get(study_decisions.get("pvalue_type"))
    if input_pvalue_counts is not None:
        study_decisions["input_pvalue_counts"] = input_pvalue_counts
    if study_decisions.get("pvalue_type") == "raw":
        study_decisions["input_zero_p_spellings"] = (
            input_pvalue_counts["zero_spellings"] if input_pvalue_counts is not None else
            raw_zero_token_counts(source_snapshot, sample_column_dict["pval_col"])
        )
    reporter.publish(study_decisions, ("Effect type", "Standard-error scale", "P-value type",
        STUDY_Z_P_SECTION, "BETA/Z direction for missing-SE recovery"), policies=policies)
    # Retain already-computed scalar evidence for manifest reconstruction.
    dataset_study_decisions = {
        # These optional fields were always present in the manifest contract.
        **dict.fromkeys((
            "effect_type_detected", "effect_type_matches_declaration",
            "se_scale_detected", "se_scale_matches_declaration",
            "pvalue_type_detected", "pvalue_type_matches_declaration",
        )),
        **study_decisions,
        "declaration_mismatches": list(study_decisions.get("declaration_mismatches") or []),
        "strand_consensus": dict(strand_decision),
    }
    if x_z_only_policy is not None:
        dataset_study_decisions["x_chromosome_z_only_policy"] = dict(
            x_z_only_policy
        )

    # The exact resources cannot be known at command preflight because both the
    # genome build and chromosomes present are data-derived. Validate all of
    # them before partition I/O or worker launch.
    try:
        resource_maps, resource_preflight = preflight_harmonisation_resources(
            observed_chromosomes,
            grch_version=grch_version,
            target_build=vcf_config["target_builds"][grch_version],
            resource_folder=resource_folder,
            user_eaf_file=user_eaf_file,
            default_eaf_reference_source=default_eaf_reference_source,
            default_comparison_af_file=default_comparison_af_file,
            resource_layout=resource_layout,
            user_info_file=user_info_file,
            dbsnp=dbsnp,
            user_eaf_column=user_eaf_column,
            default_eaf_reference_column=default_eaf_reference_column,
            default_comparison_af_column=default_comparison_af_column,
            user_info_column=user_info_column,
            default_eaf_colmap=default_eaf_colmap,
            external_eaf_colmap=external_eaf_colmap,
            external_info_colmap=external_info_colmap,
            executables=executables,
            vcf_config=vcf_config,
            policies=policies,
            require_default_eaf=True,
            validate_frequency_semantics=study_decisions.get("eaf_column") is not None,
            logger=logger,
        )
    except ResourcePreflightError as exc:
        message = (
            "%s\nNo chromosome analysis was started. Fix the listed resource "
            "files, indexes, schemas, or path templates and rerun."
            % exc
        )
        logger.error(message)
        failure_lines = [
            screen_line("error", "Resource preflight failed", indent=4),
            screen_field(
                "error", "Problems", _count(len(exc.issues)),
                indent=8, label_width=26,
            ),
        ]
        for issue in exc.issues:
            failure_lines.append(screen_field(
                "error",
                issue["resource"],
                "chromosome%s %s; %s; %s"
                % (
                    "" if len(issue["chromosomes"]) == 1 else "s",
                    ", ".join(issue["chromosomes"]),
                    issue["path"],
                    issue["problem"],
                ),
                indent=8,
                label_width=26,
            ))
        failure_lines.append(screen_field(
            "error", "Chromosome analysis",
            "not started; complete details are in %s" % logger.log_path,
            indent=8, label_width=26,
        ))
        _announce(logger, "\n" + "\n".join(failure_lines), marker="ERROR")
        error = ConfigError([], message=message)
        report_failure(
            logger, error, study_decisions, genome_build_info=genome_build_info,
            build_reference_files=build_reference_files, policies=policies,
        )
        raise error from exc

    logger.info(
        "Chromosome resource preflight passed: %s"
        % json.dumps(resource_preflight, sort_keys=True)
    )
    _announce(
        logger,
        "\n" + "\n".join([
            screen_line("genetic", "Resource preflight", indent=4),
            screen_field(
                "success", "Chromosomes covered",
                "%d (%s)" % (
                    len(observed_chromosomes),
                    ", ".join(observed_chromosomes),
                ),
                indent=8, label_width=24,
            ),
            screen_field(
                "success", "Resource files",
                "%d present, non-empty and readable"
                % resource_preflight["unique_resource_files_checked"],
                indent=8, label_width=24,
            ),
            screen_field(
                "success", "VCF resources",
                "%d readable indexes; %d frequency headers checked"
                % (
                    resource_preflight["indexed_vcfs_checked"],
                    resource_preflight["frequency_vcf_headers_checked"],
                ),
                indent=8, label_width=24,
            ),
            screen_field(
                "success", "FASTA indexes",
                "%d readable and compatible with study/chain chromosome labels"
                % resource_preflight["fasta_indexes_checked"],
                indent=8, label_width=24,
            ),
            screen_field(
                "success", "Reference schemas",
                "%d table header%s and %d GFF/chain file%s checked"
                % (
                    resource_preflight["table_headers_checked"],
                    "" if resource_preflight["table_headers_checked"] == 1 else "s",
                    resource_preflight["structured_text_files_checked"],
                    "" if resource_preflight["structured_text_files_checked"] == 1 else "s",
                ),
                indent=8, label_width=24,
            ),
        ]),
    )

    def stage_frequency_resources(current_maps, specification, frequency_column, *, info_file=None, info_column=None):
        return stage_shared_external_reference_files(
            current_maps, chromosomes=observed_chromosomes, dataset_id=sample_id,
            output_directory=output_dir_path, output_layout=output_layout,
            user_eaf_specification=specification, user_eaf_column=frequency_column,
            external_eaf_mapping=external_eaf_colmap,
            user_info_specification=info_file, user_info_column=info_column,
            external_info_mapping=external_info_colmap, settings=external_reference_staging,
            policies=policies, logger=logger,
        )

    input_staging = None
    if user_eaf_file is not None or sample_column_dict.get("info_source") == "external":
        try:
            original_paths = {
                str(path): Path(path).resolve()
                for resources in resource_maps.values()
                for key in ("user_eaf_file", "user_info_file", "default_eaf_file")
                if (path := resources.get(key))
            }
            original_identities = preflight_resource_identities(resource_preflight)
            require_unchanged_preflight_files(original_identities,
                error_type=PipelineError, label="Sample-sheet annotation inputs")
            known_paths = {identity.path for identity in original_identities}
            original_identities += capture_preflight_file_identities(
                (path for path in original_paths.values() if path not in known_paths),
                error_type=PipelineError, label="Sample-sheet annotation inputs",
            )
            annotation_maps, input_staging = stage_frequency_resources(
                resource_maps, user_eaf_file, user_eaf_column, info_file=user_info_file, info_column=user_info_column,
            )
            staged_identities = preflight_resource_identities({"file_identities": [
                identity for group in input_staging["resources"]
                for identity in group["partition_identities"].values()
            ]})
            def verify_annotation_sources():
                for path, original in original_paths.items():
                    if Path(path).resolve() != original:
                        raise PipelineError(f"Sample-sheet annotation input changed its target: {path}")
                require_unchanged_preflight_files((*original_identities, *staged_identities),
                    error_type=PipelineError, label="Sample-sheet annotation inputs")

            verify_annotation_sources()
            df, sample_column_dict, annotations = attach_sample_annotations(
                df, sample_column_dict, annotation_maps, eaf_mapping=external_eaf_colmap,
                info_mapping=external_info_colmap, policies=policies, logger=logger,
            )
            verify_annotation_sources()
            for role, evidence in annotations.items():
                evidence["chromosomes"] = {
                    chromosome: paths[f"user_{role}_file"] for chromosome, paths in resource_maps.items()
                }
                logger.info(f"Sample-sheet {role.upper()} merge: {json.dumps(evidence, sort_keys=True)}")
            study_decisions["sample_annotations"] = annotations
            dataset_study_decisions["sample_annotations"] = annotations
            independent = df.filter(~pl.col(DEFERRED_DUPLICATE_COLUMN)) if DEFERRED_DUPLICATE_COLUMN in df.columns else df
            if "eaf" in annotations:
                annotations["eaf"]["shared_orientation_reference"] = [
                    str(chromosome) for chromosome, paths in resource_maps.items()
                    if same_frequency_reference_source(
                        paths["user_eaf_file"], user_eaf_column, external_eaf_colmap,
                        paths["default_eaf_file"], paths["default_eaf_reference_column"], default_eaf_colmap,
                    )
                ]
                resolve_attached_study_frequency(independent, sample_column_dict, policies, logger, study_decisions)
                user_eaf_file = user_eaf_column = None
            if "info" in annotations:
                internal_info_evidence = independent.select(sample_column_dict["imp_info_col"])
                user_info_file = user_info_column = None
            del independent
        except (RuntimeError, ValueError, StudyPropertyError) as exc:
            error = PipelineError(f"Could not attach sample-sheet EAF/INFO: {exc}")
            report_failure(logger, error, study_decisions, genome_build_info=genome_build_info,
                           build_reference_files=build_reference_files, policies=policies)
            raise error from exc

    try:
        study_decisions, df = validate_study_allele_frequency(
            df, sample_column_dict, study_decisions, resource_maps,
            default_eaf_colmap, policies=policies, logger=logger,
            eaf_replacement_file=eaf_replacement_file,
            eaf_replacement_column=eaf_replacement_column,
            orientation_source=default_eaf_reference_source,
            prepared_matches_dir=prepared_matches_dir,
            progress=elapsed_progress,
            notify_retry=lambda message: print_screen_message("warning", message),
        )
    except StudyAlleleFrequencyError as exc:
        decisions = getattr(exc, "study_decisions", None) or study_decisions
        exc.study_decisions = decisions
        report_failure(
            logger, exc, decisions, genome_build_info=genome_build_info,
            build_reference_files=build_reference_files,
            policies=policies, resource_maps=resource_maps,
        )
        raise
    try:
        resource_maps, replacement_preflight = _activate_eaf_replacement_resources(
            resource_maps, study_decisions, grch_version=grch_version,
            default_eaf_colmap=default_eaf_colmap,
            external_eaf_colmap=external_eaf_colmap, executables=executables,
            vcf_config=vcf_config, policies=policies, logger=logger,
        )
    except (ResourcePreflightError, PipelineError) as exc:
        report_failure(
            logger, exc, study_decisions, genome_build_info=genome_build_info,
            build_reference_files=build_reference_files,
            policies=policies, resource_maps=resource_maps,
        )
        raise
    if replacement_preflight is not None:
        resource_preflight["eaf_replacement"] = replacement_preflight
        resource_preflight["file_identities"] = list({
            item["path"]: item
            for item in (
                *resource_preflight["file_identities"],
                *replacement_preflight["file_identities"],
            )
        }.values())
        resource_preflight["resources_by_chromosome"] = {
            chromosome: dict(resources)
            for chromosome, resources in resource_maps.items()
        }
        needs_external_source = any(
            resources.get("user_eaf_file") is not None
            for resources in resource_maps.values()
        )
        user_eaf_file = study_decisions["eaf_replacement"]["file"] if needs_external_source else None
        user_eaf_column = study_decisions["eaf_replacement"]["column"] if needs_external_source else None
    prepared_match_paths = study_decisions.pop("_prepared_match_paths", None)
    if study_decisions.get("eaf_selected_source") == "study_supplied":
        reporter.publish(study_decisions, ("Allele frequency",), policies=policies, resource_maps=resource_maps)
    else:
        reporter.pending("Frequency validation", "Pending external/replacement approval; chromosome workers have not started")
    reporter.pending("INFO validation", "Pending dataset-wide source check")
    dataset_study_decisions.update({
        key: value for key, value in study_decisions.items() if key.startswith("eaf_")
    })
    logger.info("Dataset AF decision: %s" % json.dumps(
        dataset_study_decisions["eaf_reference_validation"], sort_keys=True,
    ))
    # ------------------------------------------------------------------
    # 08/08  split by chromosome and stage shared user references
    # ------------------------------------------------------------------
    with _report_preparation_errors(logger, lambda: dict(
        reporter=reporter, study_decisions=study_decisions, genome_build_info=genome_build_info,
        build_reference_files=build_reference_files, policies=policies,
        resource_maps=resource_maps,
    )), logger.step(
        8, DATASET_STEP_TOTAL, "Prepare chromosome files and validate external sources",
        "chromosome_partition.write_chromosome_partitions + "
        "external_reference_staging.stage_shared_external_reference_files + "
        "imputation_quality.resolve_dataset_info_score_type",
        rows_in=df.height,
        policy_keys=[
            "input.chromosome_partition_compression",
            "info.score_type",
            "info.clip_min",
            "info.clip_max",
            "info.clip_tolerance",
            "info.mach_rsq_max",
            "info.auto_mach_rsq_fraction",
            "info.maximum_invalid_fraction",
        ],
    ) as ctx:
        # Validate all reference and study destinations before the first split
        # writer can replace a source or an existing partition. The staging
        # entry point repeats this cheap guard for direct library callers.
        try:
            validate_external_reference_staging_paths(
                resource_maps,
                chromosomes=observed_chromosomes,
                dataset_id=sample_id,
                output_directory=output_dir_path,
                output_layout=output_layout,
                user_eaf_specification=user_eaf_file,
                user_eaf_column=user_eaf_column,
                external_eaf_mapping=external_eaf_colmap,
                user_info_specification=user_info_file,
                user_info_column=user_info_column,
                external_info_mapping=external_info_colmap,
                settings=external_reference_staging,
            )
        except ExternalReferenceStagingError as exc:
            raise PipelineError(
                "%s No chromosome partitions or workers were created; fix the "
                "external-reference paths or output_layout and rerun." % exc
            ) from exc
        info_score_decision = None
        if sample_column_dict.get("info_source") in ("internal", "fixed_cli"):
            info_score_decision = resolve_dataset_info_score_type(
                df=internal_info_evidence if internal_info_evidence is not None else df,
                sample_column_dict=sample_column_dict,
                resource_maps=resource_maps,
                chromosomes=observed_chromosomes,
                external_info_column=user_info_column,
                external_info_colmap=external_info_colmap,
                external_reference_staging=external_reference_staging,
                policies=policies,
            )
            _record_info_score_decision(info_score_decision, study_decisions, dataset_study_decisions)
            reporter.publish(study_decisions, ("Imputation-quality score",), policies=policies)
        chromosome_partitions = write_chromosome_partitions(
            df,
            sample_gwas_dict=sample_column_dict,
            output_layout=output_layout,
            compression=str(
                policies.get("input.chromosome_partition_compression")
            ),
            prepared_match_paths=prepared_match_paths,
            source_snapshot=(
                source_snapshot if bool(policies.get("rejects.enabled")) else None
            ),
        )
        chr_file_by_chrom = chromosome_partitions.paths
        partition_rows = chromosome_partitions.rows
        ready_variants = df.height
        del source_snapshot, internal_info_evidence
        del df
        ctx.info(
            "Wrote %d typed Parquet chromosome work file%s: %s"
            % (
                len(chr_file_by_chrom),
                "" if len(chr_file_by_chrom) == 1 else "s",
                ", ".join(sorted(chr_file_by_chrom, key=chromosome_sort_key)),
            )
        )

        try:
            resource_maps, staging_summary = stage_frequency_resources(resource_maps, user_eaf_file, user_eaf_column)
        except ExternalReferenceStagingError as exc:
            raise PipelineError(f"Could not stage the replacement frequency source: {exc}") from exc
        resource_preflight["external_reference_staging"] = input_staging or staging_summary
        if input_staging and staging_summary["status"] == "staged":
            resource_preflight["replacement_external_reference_staging"] = staging_summary

        study_decisions = validate_replacement_allele_frequency(
            chromosome_partitions, sample_column_dict, study_decisions,
            resource_maps, external_eaf_colmap, policies=policies, logger=logger,
            staging_summary=staging_summary, progress=elapsed_progress,
            notify_progress=lambda message: logger.log("", message, level="INFO", screen=False),
        )
        reporter.publish(study_decisions, ("Allele frequency",), policies=policies, resource_maps=resource_maps)
        for key, value in study_decisions.items():
            if key.startswith("eaf_"):
                dataset_study_decisions[key] = value
                ctx.extra[key] = value
        source_staging = input_staging or staging_summary
        if source_staging["status"] == "staged":
            ctx.info(
                "Read %d shared whole-genome external reference file%s once "
                "and wrote projected partitions for %d chromosomes."
                % (
                    source_staging["source_files_read"],
                    "" if source_staging["source_files_read"] == 1 else "s",
                    len(observed_chromosomes),
                )
            )
        else:
            ctx.info(
                "External-reference staging was not needed; chromosome path "
                "templates and single-chromosome inputs remain unchanged."
            )
        if info_score_decision is None:
            info_score_decision = resolve_dataset_info_score_type(
                df=None,
                sample_column_dict=sample_column_dict,
                resource_maps=resource_maps,
                chromosomes=observed_chromosomes,
                external_info_column=user_info_column,
                external_info_colmap=external_info_colmap,
                external_reference_staging=external_reference_staging,
                policies=policies,
            )
            _record_info_score_decision(info_score_decision, study_decisions, dataset_study_decisions)
        reporter.publish(study_decisions, ("Imputation-quality score",), policies=policies)
        resolved_info_score_type = info_score_decision["resolved_type"]
        info_score_type_source = info_score_decision["decision_source"]
        sample_column_dict["resolved_info_score_type"] = resolved_info_score_type
        sample_column_dict["info_score_type_source"] = info_score_type_source
        ctx.decide(
            "Dataset-wide INFO score type",
            {
                "selected source": info_score_decision["source"],
                "finite numeric values": info_score_decision["finite_values"],
                "standard INFO range": info_score_decision[
                    "standard_range_values"
                ],
                "possible MaCH Rsq range": info_score_decision[
                    "mach_range_values"
                ],
                "MaCH-range fraction": info_score_decision[
                    "mach_range_fraction"
                ],
                "above MaCH maximum": info_score_decision[
                    "above_mach_maximum"
                ],
                "configured type": info_score_decision["configured_type"],
            },
            "%s (%s)" % (resolved_info_score_type, info_score_type_source),
        )
        if info_score_decision["mach_range_values"]:
            ctx.warn(
                "{:,} finite INFO-source values ({:.6%}) are above the "
                "standard-INFO tolerance {:g} and no higher than the configured "
                "MaCH Rsq maximum {:g}; the single dataset-wide decision is {}."
                .format(
                    info_score_decision["mach_range_values"],
                    info_score_decision["mach_range_fraction"],
                    info_score_decision["standard_info_maximum"],
                    info_score_decision["mach_rsq_maximum"],
                    resolved_info_score_type,
                )
            )
        if info_score_decision["unusable_values"]:
            ctx.warn(
                "{:,} rows in the selected INFO source were missing, non-numeric, "
                "NaN, or infinite and therefore did not enter the finite-value "
                "score-type denominator. Chromosome step 11 converts any matched "
                "unusable score to missing and applies info.on_missing."
                .format(info_score_decision["unusable_values"])
            )
        if info_score_decision["above_mach_maximum"]:
            ctx.warn(
                "{:,} finite INFO-source values ({:.6%}) exceed the configured "
                "MaCH Rsq maximum {:g}. Their fraction did not exceed "
                "info.maximum_invalid_fraction, so chromosome step 11 will "
                "apply info.out_of_range to those rows."
                .format(
                    info_score_decision["above_mach_maximum"],
                    info_score_decision["invalid_fraction"],
                    info_score_decision["mach_rsq_maximum"],
                )
            )
        ctx.extra["external_reference_staging"] = input_staging or staging_summary
        ctx.extra["info_score_type"] = dict(info_score_decision)
        all_chromosomes = sorted(chr_file_by_chrom, key=chromosome_sort_key)
        if not all_chromosomes:
            raise PipelineError(
                "No per-chromosome files found after splitting. "
                "Check that 'CHR' and 'POS' columns are correctly mapped."
            )
        if all_chromosomes != observed_chromosomes:
            raise PipelineError(
                "Chromosome partitioning produced a different chromosome set from "
                "resource preflight. Preflight=%s; partitions=%s. No chromosome "
                "worker was started."
                % (", ".join(observed_chromosomes), ", ".join(all_chromosomes))
            )

        ctx.set_rows(ready_variants, removed=0)

    prepared = _DatasetPreparation(
        sample_columns=sample_column_dict,
        chromosome_files=chr_file_by_chrom,
        resource_maps=resource_maps,
        genome_build=grch_version,
        genome_build_info=genome_build_info,
        study_decisions=study_decisions,
        dataset_study_decisions=dataset_study_decisions,
        missing_sample_size_plan=dict(missing_sample_size_plan),
        resource_preflight=resource_preflight,
        field_completeness=field_completeness,
        field_completeness_path=Path(field_completeness_path),
        input_variants=int(file_cvariant_count),
        rows_read=int(polars_rows),
        removed_invalid_coordinates=int(removed_coords),
        removed_unsupported_chromosomes=int(
            removed_unsupported_chromosomes
        ),
        removed_non_standard_alleles=int(non_standard_allele_count),
        removed_duplicates=int(removed_duplicates_count),
        removed_missing_values=int(removed_missing_count),
        ready_variants=int(ready_variants),
        ready_snps=int(ready_variant_types["snps"]),
        ready_indels_or_other=int(
            ready_variant_types["indels_or_other_variants"]
        ),
        partition_rows=dict(partition_rows),
        removed_excluded_chromosomes=removed_excluded_chromosomes,
        removed_excluded_indels=removed_excluded_indels,
        removed_excluded_region=removed_excluded_region,
    )

    return prepared


def harmonise_chromosomes(
    sumstat_file,
    sample_column_dict,
    output_dir,
    resource_folder,
    default_eaf_reference_source,
    default_comparison_af_file,
    dbsnp,
    resource_layout,
    output_layout,
    gwas2vcf_input,
    executables,
    vcf_config,
    max_workers,
    user_eaf_file,
    user_eaf_column,
    user_info_file,
    user_info_column,
    default_eaf_reference_column,
    default_comparison_af_column,
    gwas2vcf_main_script_path,
    build_reference_files,
    build_check_colmap,
    default_eaf_colmap,
    external_eaf_colmap,
    external_info_colmap,
    external_reference_staging,
    policies,
    logger,
    input_line_count=None,
    progress=None,
    preparation_only=False,
    prepared=None,
    eaf_replacement_file=None,
    eaf_replacement_column=None,
):
    """Dataset steps 03-08, then the per-chromosome fan-out with retry rounds.

    Returns ``(per_chr_qc, grch_version)`` exactly as before.  The dataset-level
    extras (status, reject files, study decisions, parallelism) are attached
    under the ``"__dataset__"`` key, which ``run_harmonisation_pipeline`` pops
    before the QC JSON is written.

    Raises :class:`PipelineError` when a chromosome cannot be completed and
    ``execution.fail_dataset_on_chr_error`` is true (the default).  Previously
    the errors were collected, printed, and the function returned normally, so
    the pipeline reported success on an incomplete genome.
    """
    pol = policies if policies is not None else default_policies()
    sample_id = sample_column_dict["gwas_outputname"]
    output_dir_path = Path(output_dir)
    output_dir_path.mkdir(parents=True, exist_ok=True)
    log_dir = configured_output_path(
        output_dir_path, output_layout["logs_directory"], error_type=PipelineError,
    )
    log_dir.mkdir(parents=True, exist_ok=True)

    # This function is normally called with the dataset logger already built by
    # run_harmonisation_pipeline; building one here keeps it usable on its own
    # rather than crashing on `None.step(...)`.
    if logger is None:
        logger = PipelineLogger(
            sample_id=sample_id,
            scope="dataset",
            log_dir=str(log_dir),
            policies=pol,
            level=None,
            screen_level=None,
        )

    _announce(
        logger,
        "\n" + "\n".join([
            screen_line("run", "Validating and preparing dataset inputs" if preparation_only else "Starting harmonisation and GWAS-to-VCF", indent=4),
            screen_field(
                "info", "Input file", sumstat_file,
                indent=8, label_width=18,
            ),
        ]),
    )

    per_chr_qc = {}  # type: Dict[str, Any]
    dataset_extra = {
        "status": "FAILED",
        "chromosomes": {},
        "reject_files": [],
    }  # type: Dict[str, Any]
    if prepared is None:
        output_dir_path.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=output_dir_path) as prepared_matches_dir:
            prepared = _prepare_dataset_for_chromosome_processing(
                sumstat_file=sumstat_file,
                sample_column_dict=sample_column_dict,
                output_dir_path=output_dir_path,
                resource_folder=resource_folder,
                default_eaf_reference_source=default_eaf_reference_source,
                default_comparison_af_file=default_comparison_af_file,
                dbsnp=dbsnp,
                resource_layout=resource_layout,
                output_layout=output_layout,
                gwas2vcf_input=gwas2vcf_input,
                executables=executables,
                vcf_config=vcf_config,
                user_eaf_file=user_eaf_file,
                user_eaf_column=user_eaf_column,
                user_info_file=user_info_file,
                user_info_column=user_info_column,
                default_eaf_reference_column=default_eaf_reference_column,
                default_comparison_af_column=default_comparison_af_column,
                build_reference_files=build_reference_files,
                build_check_colmap=build_check_colmap,
                default_eaf_colmap=default_eaf_colmap,
                external_eaf_colmap=external_eaf_colmap,
                external_info_colmap=external_info_colmap,
                external_reference_staging=external_reference_staging,
                policies=pol,
                logger=logger,
                input_line_count=input_line_count,
                eaf_replacement_file=eaf_replacement_file,
                eaf_replacement_column=eaf_replacement_column,
                prepared_matches_dir=prepared_matches_dir,
            )
    if preparation_only:
        return prepared
    sample_column_dict = prepared.sample_columns
    chr_file_by_chrom = prepared.chromosome_files
    resource_maps = prepared.resource_maps
    grch_version = prepared.genome_build
    genome_build_info = prepared.genome_build_info
    study_decisions = prepared.study_decisions
    missing_sample_size_plan = prepared.missing_sample_size_plan
    field_completeness = prepared.field_completeness
    field_completeness_path = prepared.field_completeness_path
    partition_rows = prepared.partition_rows
    all_chromosomes = sorted(chr_file_by_chrom, key=chromosome_sort_key)
    n_chr = len(all_chromosomes)
    if progress is not None:
        progress.start_chromosomes(all_chromosomes)

    dataset_extra["field_completeness"] = field_completeness
    dataset_extra["missing_sample_size"] = dict(missing_sample_size_plan)
    dataset_extra["study_decisions"] = dict(
        prepared.dataset_study_decisions
    )
    dataset_extra["resource_preflight"] = prepared.resource_preflight
    schedule = None
    if pol.get("execution.scheduling_mode") == "adaptive":
        try:
            schedule = plan_chromosome_schedule(
                pol, chr_file_by_chrom, partition_rows, resource_maps,
                requested_workers=max_workers, output_dir=output_dir_path,
                output_layout=output_layout, sample_id=sample_id,
            )
        except (ValueError, OSError) as exc:
            raise PipelineError("Cannot schedule chromosome processing: %s" % exc) from exc
        workers = schedule["workers"]
        threads_per_chromosome = schedule["threads_per_chromosome"]
        logger.decide(
            "Adaptive chromosome scheduling", schedule,
            "large/small admission within CPU and estimated memory budgets",
        )
    else:
        workers, threads_per_chromosome = _derive_parallelism(
            pol, max_workers, n_chr, logger=logger
        )
    exclusive_chromosomes = (
        schedule["large_chromosomes"] if schedule else
        sorted(large_chromosome_jobs(partition_rows, pol), key=str)
    )
    dataset_extra["parallelism"] = {
        "large_chromosomes": exclusive_chromosomes,
        "mode": pol.get("execution.scheduling_mode"),
        "workers": workers,
        "threads_per_chromosome": threads_per_chromosome,
        "polars_threads_per_worker": threads_per_chromosome,
        "requested_workers": max_workers,
        "total_cpu_budget": pol.get("execution.total_cpu_budget"),
        "memory_budget_gb": pol.get("execution.memory_budget_gb"),
        "memory_gb_per_chromosome": pol.get(
            "execution.memory_gb_per_chromosome"
        ),
        **(schedule or {}),
    }
    _announce(
        logger,
        "\n" + "\n".join([
            screen_line(
                "genetic", "Chromosome processing", indent=4,
            ),
            screen_field(
                "count", "Chromosomes", "%d (%s)" % (
                    n_chr, ", ".join(all_chromosomes),
                ), indent=8, label_width=20,
            ),
            screen_field(
                "count", "Parallel work",
                "up to %d at a time; %d Polars/bcftools thread%s each" % (
                    workers, threads_per_chromosome,
                    "" if threads_per_chromosome == 1 else "s",
                ), indent=8, label_width=20,
            ),
            screen_field(
                "count", "Memory scheduling",
                ("adaptive; %.2f GB for workers; %.2f GB parent/headroom; "
                 "large and small chromosomes mixed" % (
                     schedule["worker_memory_budget_gb"], schedule["memory_headroom_gb"],
                 )) if schedule else "fixed per-chromosome reservations",
                indent=8, label_width=20,
            ),
        ]),
    )

    # ------------------------------------------------------------------
    # Retry rounds (plan Part 7)
    # ------------------------------------------------------------------
    worker_kwargs = {
        "sample_column_dict": sample_column_dict,
        "resource_folder": resource_folder,
        "grch_version": grch_version,
        "user_eaf_file": user_eaf_file,
        "default_eaf_reference_source": default_eaf_reference_source,
        "default_comparison_af_file": default_comparison_af_file,
        "user_info_file": user_info_file,
        "user_eaf_column": user_eaf_column,
        "default_eaf_reference_column": default_eaf_reference_column,
        "default_comparison_af_column": default_comparison_af_column,
        "user_info_column": user_info_column,
        "dbsnp": dbsnp,
        "resource_layout": resource_layout,
        "output_layout": output_layout,
        "gwas2vcf_input": gwas2vcf_input,
        "executables": executables,
        "vcf_config": vcf_config,
        "output_dir": str(output_dir_path),
        "threads": threads_per_chromosome,
        "gwas2vcf_main_script_path": gwas2vcf_main_script_path,
        "external_eaf_colmap": external_eaf_colmap,
        "default_eaf_colmap": default_eaf_colmap,
        "external_info_colmap": external_info_colmap,
        "policies": pol,
        "study_decisions": study_decisions,
        "missing_sample_size_plan": missing_sample_size_plan,
    }

    max_retry_rounds = int(pol.get("execution.max_retry_rounds"))
    clean_before_retry = bool(pol.get("execution.clean_before_retry"))
    retry_requires_progress = bool(pol.get("execution.retry_requires_progress"))
    screen_order = str(pol.get("logging.screen_order"))

    pending = list(all_chromosomes)
    attempts = dict((chrom, 0) for chrom in all_chromosomes)
    statuses = dict((chrom, "not attempted") for chrom in all_chromosomes)
    summaries = {}  # type: Dict[str, Any]
    round_no = 0

    while pending:
        round_no += 1
        if round_no == 1:
            _announce(
                logger,
                "\n" + screen_line(
                    "run", "Round 1 — all %d chromosomes" % len(pending), indent=4,
                ),
            )
        else:
            _announce(
                logger,
                "\n" + screen_line(
                    "retry", "Retry round %d — %d chromosome%s (%s)" % (
                        round_no, len(pending),
                        "" if len(pending) == 1 else "s", ", ".join(pending),
                    ), indent=4,
                ),
            )
            if clean_before_retry:
                for chrom in (item for item in pending if attempts[item]):
                    removed = remove_partial_chromosome_outputs(
                        output_dir_path,
                        sample_id,
                        chrom,
                        output_layout,
                        logger=logger,
                    )
                    _announce(
                        logger,
                        screen_field(
                            "loss", "Retry cleanup",
                            "%d partial file%s removed for chromosome %s" % (
                                removed, "" if removed == 1 else "s", chrom,
                            ), indent=6, label_width=20,
                        ),
                    )
            else:
                _announce(
                    logger,
                    screen_field(
                        "warning", "Retry cleanup",
                        "disabled; partial VCFs from the previous round remain on disk",
                        indent=6, label_width=20,
                    ),
                    marker="WARNING",
                )

        round_results = _run_one_round(
            pending=pending,
            chr_file_by_chrom=chr_file_by_chrom,
            resource_maps=resource_maps,
            round_no=round_no,
            attempts=attempts,
            worker_kwargs=worker_kwargs,
            max_workers=workers,
            sample_id=sample_id,
            output_dir=output_dir_path,
            output_layout=output_layout,
            screen_order=screen_order,
            logger=logger,
            progress=progress,
            schedule=schedule,
            exclusive_chromosomes=exclusive_chromosomes,
            chromosome_workloads=partition_rows,
            memory_drain_timeout=float(pol.get("execution.memory_drain_timeout_seconds")),
        )

        round_workers = min(workers, len(pending))
        exhausted = [chrom for chrom, result in round_results.items() if result.get("resource_exhausted")]
        memory_exhausted = [chrom for chrom in exhausted if round_results[chrom].get("memory_exhausted")]
        for chrom, outcome in round_results.items():
            if outcome.get("attempted") is False:
                continue
            attempts[chrom] += 1
            per_chr_qc[chrom] = outcome.get("qc", {"error": "no result"})
            if outcome.get("summary") is not None:
                summaries[chrom] = outcome["summary"]
            statuses[chrom] = "ok" if outcome.get("status") == "ok" else "failed"

        succeeded = [c for c in pending if statuses[c] == "ok"]
        failed = [c for c in pending if statuses[c] != "ok"]

        for chrom in succeeded:
            if attempts[chrom] > 1:
                _announce(
                    logger,
                    screen_line(
                        "success", "Chromosome %s recovered on attempt %d" % (
                            chrom, attempts[chrom],
                        ), indent=6,
                    ),
                )

        if not failed:
            break
        if exhausted:
            reduced_workers = _memory_retry_worker_cap(
                round_workers, round_no, max_retry_rounds, clean_before_retry,
            )
            if reduced_workers is None:
                terminal_error = MemoryError if memory_exhausted else WorkerResourcesExhausted
                raise terminal_error(
                    "Chromosome(s) %s encountered worker resource failures with %d concurrent worker(s). "
                    "No further safe retry is available under the current retry and cleanup settings."
                    % (", ".join(exhausted), round_workers)
                )
            workers = reduced_workers
            dataset_extra["parallelism"].setdefault("memory_recovery", []).append({
                "round": round_no, "previous_worker_cap": round_workers,
                "next_worker_cap": workers, "chromosomes_with_memory_errors": memory_exhausted,
                "chromosomes_with_resource_errors": exhausted,
            })
            _announce(logger, screen_field(
                "warning", "Worker recovery",
                "Previous workers have exited. Reducing the chromosome worker cap from %d to %d."
                % (round_workers, workers), indent=4,
            ), marker="WARNING")
            pending = failed
            continue
        if round_no > max_retry_rounds:
            _announce(
                logger,
                screen_field(
                    "error", "Stopping",
                    "maximum retry rounds %d reached after round %d; %d chromosome%s failed: %s"
                    % (max_retry_rounds, round_no, len(failed),
                       "" if len(failed) == 1 else "s", ", ".join(failed)),
                    indent=4, label_width=16,
                ),
                marker="WARNING",
            )
            break
        if round_no > 1 and retry_requires_progress and not succeeded:
            _announce(
                logger,
                screen_field(
                    "error", "Stopping",
                    "retry round %d recovered nothing; another round would repeat the same failure"
                    % round_no,
                    indent=4, label_width=16,
                ),
                marker="WARNING",
            )
            break
        pending = failed

    completed = [c for c in all_chromosomes if statuses[c] == "ok"]
    failed = [c for c in all_chromosomes if statuses[c] != "ok"]

    zero_p_recovery = _publish_zero_p_recovery(logger, study_decisions, summaries, attempts, pol)
    if zero_p_recovery is not None:
        dataset_extra["zero_p_recovery"] = zero_p_recovery

    # ------------------------------------------------------------------
    # Rejected variants: one current, verified file per contributing stage ->
    # one dataset file. Row and reason counts are collected by the same bounded
    # stream that writes the combined provenance output.
    # ------------------------------------------------------------------
    if bool(pol.get("rejects.enabled")):
        provenance_failures = [
            chrom for chrom in all_chromosomes
            if (per_chr_qc.get(chrom) or {}).get("reject_output_error")
        ]
        if provenance_failures:
            raise PipelineError(
                "Required rejected-variant provenance could not be written for "
                "chromosome%s %s. The dataset cannot be finalised as successful "
                "or partial because removed variants would not be auditable."
                % (
                    "" if len(provenance_failures) == 1 else "s",
                    ", ".join(provenance_failures),
                ),
                results=per_chr_qc,
                chromosomes=provenance_failures,
                status="FAILED",
            )

        reject_paths = []  # type: List[str]
        reject_source_labels = {}  # type: Dict[str, str]
        input_reject = resolved_reject_output_path(
            configured_output_path(
                output_dir_path,
                output_layout["input_reject"],
                dataset_id=sample_id,
            ),
            pol.get("rejects.compress"),
        )
        if not Path(input_reject).is_file():
            raise PipelineError(
                "The required current input-stage rejected-variants file is "
                "missing at %s. "
                "The dataset cannot be finalised without rejection provenance."
                % input_reject,
                results=per_chr_qc,
                status="FAILED",
            )
        reject_paths.append(input_reject)
        reject_source_labels[input_reject] = "input"

        for chrom in all_chromosomes:
            reject_metadata = (
                (per_chr_qc.get(chrom) or {}).get("rejects") or {}
            )
            current_reject_flushed = reject_metadata.get("flushed") is True
            expected_reject = resolved_reject_output_path(
                configured_output_path(
                    output_dir_path,
                    output_layout["chromosome_reject"],
                    dataset_id=sample_id,
                    chromosome=chrom,
                ),
                pol.get("rejects.compress"),
            )
            if not current_reject_flushed:
                if chrom in completed:
                    raise PipelineError(
                        "Chromosome %s completed without confirmed current-attempt "
                        "rejection provenance. The dataset cannot be finalised."
                        % chrom,
                        results=per_chr_qc,
                        chromosomes=[chrom],
                        status="FAILED",
                    )
                if Path(expected_reject).exists():
                    logger.warn(
                        "Ignoring unconfirmed reject shard %s for failed "
                        "chromosome %s; it may belong to an earlier attempt."
                        % (expected_reject, chrom)
                    )
                continue
            reported_reject = reject_metadata.get("path")
            if (
                reported_reject is None
                or os.path.abspath(str(reported_reject))
                != os.path.abspath(expected_reject)
            ):
                raise PipelineError(
                    "Chromosome %s reported current rejection provenance at %r; "
                    "the configured current-attempt path is %s."
                    % (chrom, reported_reject, expected_reject),
                    results=per_chr_qc,
                    chromosomes=[chrom],
                    status="FAILED",
                )
            if not Path(expected_reject).is_file():
                raise PipelineError(
                    "Chromosome %s confirmed a flushed rejection shard, but "
                    "the file is missing at %s."
                    % (chrom, expected_reject),
                    results=per_chr_qc,
                    chromosomes=[chrom],
                    status="FAILED",
                )
            reject_paths.append(expected_reject)
            reject_source_labels[expected_reject] = chrom

        try:
            combined = concat_reject_files(
                reject_paths,
                str(configured_output_path(
                    output_dir_path,
                    output_layout["dataset_reject"],
                    dataset_id=sample_id,
                )),
                delimiter=gwas2vcf_input["delimiter"],
                batch_rows=pol.get("rejects.concat_batch_rows"),
                logger=logger,
                compress=True,
                remove_sources=True,
            )
        except RejectOutputError as exc:
            raise PipelineError(
                "%s The dataset cannot be finalised without complete rejection "
                "provenance." % exc,
                results=per_chr_qc,
                status="FAILED",
            ) from exc
        observed_source_paths = set(combined.get("rows_by_source") or {})
        if observed_source_paths != set(reject_source_labels):
            raise PipelineError(
                "Combined rejection provenance returned source counts for %s; "
                "expected %s."
                % (
                    ", ".join(sorted(observed_source_paths)),
                    ", ".join(sorted(reject_source_labels)),
                ),
                results=per_chr_qc,
                status="FAILED",
            )
        reject_rows_by_source = dict(
            (source, 0) for source in ["input"] + all_chromosomes
        )
        counts_by_source = dict(
            (source, {}) for source in ["input"] + all_chromosomes
        )  # type: Dict[str, Dict[Tuple[str, str], int]]
        combined_rows_by_path = combined.get("rows_by_source") or {}
        combined_reasons_by_path = (
            combined.get("reject_counts_by_step_and_reason_by_source") or {}
        )
        for path, source in reject_source_labels.items():
            reject_rows_by_source[source] = _required_row_count(
                combined_rows_by_path.get(path),
                "combined reject rows for %s" % source,
            )
            source_reasons = combined_reasons_by_path.get(path)
            if not isinstance(source_reasons, dict):
                raise PipelineError(
                    "Combined rejection provenance did not return reason "
                    "counts for %s (%s)." % (source, path),
                    results=per_chr_qc,
                    status="FAILED",
                )
            validated_reasons = {}
            for (step, reason), count in source_reasons.items():
                if reason not in REASONS:
                    raise PipelineError(
                        "Combined rejection provenance returned the "
                        "unregistered reason %r for %s (%s)."
                        % (reason, source, path),
                        results=per_chr_qc,
                        status="FAILED",
                    )
                validated_reasons[(step, reason)] = _required_row_count(
                    count,
                    "combined reject step %s and reason %s for %s" % (step, reason, source),
                )
            if sum(validated_reasons.values()) != reject_rows_by_source[source]:
                raise PipelineError(
                    "Combined rejection provenance reports %d row(s) for %s, "
                    "but its reason counts total %d."
                    % (
                        reject_rows_by_source[source],
                        source,
                        sum(validated_reasons.values()),
                    ),
                    results=per_chr_qc,
                    status="FAILED",
                )
            counts_by_source[source] = validated_reasons

        try:
            dataset_extra["reconciliation"] = _reconcile_dataset_rows(
                parsed_rows=prepared.rows_read,
                ready_rows=prepared.ready_variants,
                partition_rows=partition_rows,
                completed=completed,
                failed=failed,
                chromosome_summaries=summaries,
                reject_rows_by_source=reject_rows_by_source,
                combined_reject_rows=combined.get("rows"),
                logger=logger,
            )
        except PipelineError as exc:
            raise PipelineError(
                str(exc),
                results=per_chr_qc,
                chromosomes=failed,
                status="FAILED",
            ) from exc

        reject_reason_table, reject_counts = _write_reject_reason_table(
            configured_output_path(
                output_dir_path,
                output_layout["reject_summary"],
                dataset_id=sample_id,
            ),
            counts_by_source,
            gwas2vcf_input["delimiter"],
            logger=logger,
        )
        dataset_extra["reject_reason_table"] = reject_reason_table
        dataset_extra["reject_counts"] = reject_counts
        dataset_extra["reject_files"] = [combined.get("path")]
        dataset_extra["rejected_variants_file"] = combined.get("path")
        dataset_extra["rejected_variants_rows"] = combined.get("rows")
        dataset_extra["reject_source_files_removed"] = combined.get(
            "source_files_removed", []
        )
        dataset_extra["reject_source_files_retained"] = combined.get(
            "source_files_retained", []
        )
    else:
        logger.warn(
            "rejects.enabled is false, so no rejected-variants file and no "
            "reason-by-chromosome table were written for this dataset."
        )
        partition_total = sum(
            _required_row_count(
                count, "partition_rows[%s]" % chromosome,
            )
            for chromosome, count in partition_rows.items()
        )
        if partition_total != prepared.ready_variants:
            raise PipelineError(
                "Chromosome partitions contain %d row(s), but %d row(s) were "
                "ready for chromosome processing."
                % (partition_total, prepared.ready_variants),
                results=per_chr_qc,
                chromosomes=failed,
                status="FAILED",
            )
        dataset_extra["reconciliation"] = {
            "scope": "end_to_end_parsed_rows",
            "chromosomes": all_chromosomes,
            "completed_chromosomes": completed,
            "failed_chromosomes": failed,
            "rows_read": prepared.rows_read,
            "rows_ready_for_chromosomes": prepared.ready_variants,
            "partition_rows_by_chromosome": dict(partition_rows),
            "rejected": None,
            "rows_exported": None,
            "unprocessed_failed_chromosome_rows": None,
            "balanced": None,
            "complete": None,
            "note": (
                "rejects.enabled is false, so partition coverage was verified "
                "but the end-to-end terminal buckets cannot be proven"
            ),
        }

    per_chr_qc["total_variant_infile"] = prepared.input_variants
    per_chr_qc["total_variant_read"] = prepared.rows_read
    per_chr_qc["total_variant_removed_excluded_chromosomes"] = (
        prepared.removed_excluded_chromosomes
    )
    per_chr_qc["total_variant_removed_excluded_indels"] = prepared.removed_excluded_indels
    per_chr_qc["total_variant_removed_excluded_multiallelic"] = prepared.field_completeness.get("excluded_multiallelic_rows", 0)
    per_chr_qc["total_variant_removed_excluded_region"] = prepared.removed_excluded_region
    per_chr_qc["total_variant_removed_null_coords"] = (
        prepared.removed_invalid_coordinates
    )
    per_chr_qc["total_variant_removed_unsupported_chromosomes"] = (
        prepared.removed_unsupported_chromosomes
    )
    per_chr_qc["total_variant_removed_non_standard_alleles"] = (
        prepared.removed_non_standard_alleles
    )
    per_chr_qc["total_variant_remaining_for_harmonisation"] = (
        prepared.ready_variants
    )
    per_chr_qc["total_variant_ready_snps"] = prepared.ready_snps
    per_chr_qc["total_variant_ready_indels_or_other"] = (
        prepared.ready_indels_or_other
    )
    per_chr_qc["total_variant_removed_missing_values"] = (
        prepared.removed_missing_values
    )
    per_chr_qc["total_variant_removed_duplicates"] = prepared.removed_duplicates

    dataset_extra["chromosomes"] = dict(
        (chrom, {"status": statuses[chrom], "attempts": attempts[chrom]})
        for chrom in all_chromosomes
    )
    dataset_extra["completed"] = completed
    dataset_extra["completed_without_variants"] = [
        chromosome for chromosome in completed
        if per_chr_qc[chromosome].get("filtered_out_by_palindromic_policy")
    ]
    dataset_extra["failed"] = failed
    dataset_extra["rounds"] = round_no
    dataset_extra["genome_build"] = genome_build_info
    dataset_extra["chromosome_summaries"] = summaries
    dataset_extra[STRAND_ORIENTATION_SUMMARY_KEY] = summarise_strand_orientation(dataset_extra)
    field_completeness = finalise_field_completeness_report(
        field_completeness,
        summaries,
        completed,
        expected_chromosomes=all_chromosomes,
    )
    write_field_completeness_report(
        field_completeness_path,
        field_completeness,
        delimiter=gwas2vcf_input["delimiter"],
    )
    logger.info(
        "Final field-completeness QC written to %s."
        % field_completeness_path
    )
    dataset_extra["field_completeness"] = field_completeness
    _announce(logger, "\n" + _final_field_completeness_block(field_completeness))
    dataset_extra["study_decisions"] = finalise_eaf_decision_from_chromosomes(
        dataset_extra["study_decisions"], summaries, completed,
    )
    final_frequency = dataset_extra["study_decisions"]
    logger.info(
        "Final frequency type: %s (source=%s; chromosome reference decisions=%s)."
        % (
            final_frequency["frequency_type"],
            final_frequency["eaf_is_maf_source"],
            json.dumps(final_frequency["eaf_reference_decisions"], sort_keys=True),
        )
    )

    if not failed:
        dataset_extra["status"] = "OK"
    elif completed:
        dataset_extra["status"] = "PARTIAL"
    else:
        dataset_extra["status"] = "FAILED"
    per_chr_qc["__dataset__"] = dataset_extra

    if failed:
        if progress is not None:
            progress.finish_chromosomes(failed)
        chromosome_log_pattern = configured_output_path(
            output_dir_path,
            output_layout["chromosome_log"],
            dataset_id=sample_id,
            chromosome="{N}",
        )
        message = (
            "%d of %d chromosome%s could not be completed after %d round%s: %s\n"
            "Per-chromosome logs: %s"
            % (len(failed), n_chr, "" if n_chr == 1 else "s", round_no,
               "" if round_no == 1 else "s", ", ".join(failed),
               chromosome_log_pattern)
        )
        _announce(
            logger,
            "\n" + screen_field(
                "warning", "Incomplete dataset", message,
                indent=4, label_width=20,
            ),
            marker="WARNING",
        )
        if bool(pol.get("execution.fail_dataset_on_chr_error")):
            raise PipelineError(
                message
                + "\nexecution.fail_dataset_on_chr_error is true, so this dataset is "
                  "not reported as a success on an incomplete genome. Set it to false "
                  "to merge what did complete.",
                results=per_chr_qc,
                chromosomes=failed,
                status=dataset_extra["status"],
            )
        _announce(
            logger,
            screen_field(
                "warning", "Partial merge",
                "continuing with %d of %d chromosomes because fail-on-error is disabled"
                % (len(completed), n_chr),
                indent=4, label_width=20,
            ),
            marker="WARNING",
        )
    else:
        if progress is not None:
            progress.finish_chromosomes()
        _announce(
            logger,
            "\n" + screen_line(
                "success", "All %d chromosomes completed" % n_chr, indent=4,
            ),
        )

    return per_chr_qc, grch_version


# ===============================================================
#  High-level pipeline wrapper
# ===============================================================

def _save_qc_results(
    qc_results: Dict[str, Any],
    out_file: Path,
    *,
    allowed_chromosomes,
    delimiter: str,
    null_output: str,
):
    """Write chromosome-wise harmonisation metrics as a readable TSV."""
    out_file = Path(out_file)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    table = qc_results_to_dataframe(
        data=qc_results,
        allowed_chromosomes=allowed_chromosomes,
    )
    if table is None or table.empty:
        table = _fallback_qc_frame(qc_results)
    table.to_csv(
        out_file,
        sep=delimiter,
        index=False,
        na_rep=null_output,
        # Seventeen significant digits preserve round-trippable Float64 values
        # while rendering integer-valued counts as 10 rather than 10.0.
        float_format="%.17g",
    )
    return table


def _metric_total(frame, metric):
    # type: (Any, str) -> Optional[int]
    """Sum one QC metric across every chromosome column.

    Returns ``None`` when the metric is genuinely unavailable, so a caller can
    report "unavailable" instead of printing a fabricated zero or failing while
    rendering the final summary.
    """
    if frame is None:
        return None
    try:
        if getattr(frame, "empty", False):
            return None
        if "metric" not in frame.columns:
            return None
        rows = frame.loc[frame["metric"] == metric]
        if rows.empty:
            return None
        value_columns = [c for c in rows.columns if c not in ("section", "metric")]
        if not value_columns:
            return None
        total = (
            rows[value_columns]
            .apply(pd.to_numeric, errors="coerce")
            .sum(axis=1)
            .iloc[0]
        )
    except Exception:
        return None
    if pd.isna(total):
        return None
    return int(total)


def _fallback_qc_frame(qc_results):
    # type: (Dict[str, Any]) -> Any
    """The same schema as ``qc_results_to_dataframe`` produces.

    The old fallback built a one-row wide frame with no ``metric`` column, and
    the block that consumes it selects on ``metric`` — so that path was
    guaranteed to raise.  Producing the success path's schema means the
    consumer needs no special case.
    """
    metrics = [
        "total_variant_infile",
        "total_variant_read",
        "total_variant_removed_excluded_chromosomes",
        "total_variant_removed_excluded_indels",
        "total_variant_removed_excluded_multiallelic",
        "total_variant_removed_excluded_region",
        "total_variant_removed_null_coords",
        "total_variant_removed_unsupported_chromosomes",
        "total_variant_removed_non_standard_alleles",
        "total_variant_remaining_for_harmonisation",
        "total_variant_ready_snps",
        "total_variant_ready_indels_or_other",
        "total_variant_removed_missing_values",
        "total_variant_removed_duplicates",
    ]
    return pd.DataFrame(
        [
            {
                "section": "GLOBAL",
                "metric": name,
                "GLOBAL_VALUE": qc_results.get(name, pd.NA),
            }
            for name in metrics
        ]
    )


def _completed_adapter_row_expectations(dataset_extra):
    # type: (Dict[str, Any]) -> Dict[str, Optional[int]]
    """Return independently accounted export rows for completed chromosomes."""
    completed = [str(value) for value in dataset_extra.get("completed") or []]
    if not completed:
        raise PipelineError(
            "Cannot finalise GWAS-to-VCF summary audits: no completed "
            "chromosomes were recorded."
        )
    filtered_out = set(dataset_extra.get("completed_without_variants") or [])
    summaries = dataset_extra.get("chromosome_summaries") or {}
    expected = {}
    for chromosome in completed:
        if chromosome in filtered_out:
            continue
        summary = summaries.get(chromosome) or {}
        value = summary.get("rows_out")
        if value is None:
            expected[chromosome] = None
            continue
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            raise PipelineError(
                "Cannot finalise GWAS-to-VCF summary audits: chromosome %s has "
                "invalid independently accounted rows_out=%r."
                % (chromosome, value)
            )
        expected[chromosome] = value

    reconciled = (
        dataset_extra.get("reconciliation") or {}
    ).get("rows_exported")
    if reconciled is not None:
        if (
            isinstance(reconciled, bool)
            or not isinstance(reconciled, int)
            or reconciled < 0
        ):
            raise PipelineError(
                "Cannot finalise GWAS-to-VCF summary audits: dataset "
                "reconciliation has invalid rows_exported=%r." % reconciled
            )
        unavailable = [
            chromosome for chromosome, value in expected.items()
            if value is None
        ]
        if unavailable:
            raise PipelineError(
                "Cannot finalise GWAS-to-VCF summary audits: dataset "
                "reconciliation reports %d exported rows, but chromosome-level "
                "rows_out is unavailable for: %s."
                % (reconciled, ", ".join(unavailable))
            )
        chromosome_total = sum(expected.values())
        if chromosome_total != reconciled:
            raise PipelineError(
                "Cannot finalise GWAS-to-VCF summary audits: chromosome-level "
                "rows_out totals %d, but dataset reconciliation reports %d."
                % (chromosome_total, reconciled)
            )
    return expected


def _run_post_merge_stages(
    *,
    sample_column_dict,
    sample_id,
    grch_version,
    dataset_extra,
    qc_results,
    chromosome_qc_frame,
    default_eaf_reference_source,
    default_eaf_reference_column,
    default_comparison_af,
    comparison_cols,
    output_layout,
    gwas2vcf_input,
    vcf_config,
    policies,
    threads,
    executables,
    compression_executable,
    qc_configuration,
    population_frequency_config,
    bcftools_bin,
    manifest,
    manifest_path,
    logger,
):
    # type: (...) -> _PostMergeOutcome
    """Run the five post-merge stages without changing their order.

    ``manifest`` is intentionally updated after the same individual stages as
    before. If a later stage fails, the outer pipeline finalizer therefore
    retains exactly the same partial provenance and terminal status.
    """
    postgwas_qc_df2 = chromosome_qc_frame
    study_decisions = dataset_extra.get("study_decisions") or {}
    replacement_eaf = selected_eaf_replacement(study_decisions)
    applied_eaf_file = replacement_eaf["file"] if replacement_eaf else sample_column_dict.get("eaffile")
    expected_adapter_rows = _completed_adapter_row_expectations(dataset_extra)
    if not expected_adapter_rows:
        raise PipelineError(
            "No variants remain for VCF export after --remove-palindromic. "
            "Review the rejection report or rerun with a higher MAF cutoff."
        )
    vcf_provenance = build_harmonisation_vcf_provenance(
        sample=sample_column_dict,
        study_decisions=study_decisions,
        resource_preflight=dataset_extra.get("resource_preflight") or {},
        completed_chromosomes=list(expected_adapter_rows),
        policies=policies,
        resource_directory=sample_column_dict["resource_folder"],
        output_directory=sample_column_dict["output_folder"],
        run_manifest=str(manifest_path),
        vcf_config=vcf_config,
        z_recovered_rows=_metric_total(postgwas_qc_df2, "z_recovered_rows"),
    )
    manifest["vcf_provenance"] = vcf_provenance
    target_build = vcf_config["target_builds"][grch_version]
    output_builds = published_output_builds(policies, grch_version, target_build)
    liftover_enabled = requires_liftover(policies, grch_version)
    manifest["output_builds"] = list(output_builds)
    manifest["consequence_annotation_enabled"] = consequence_annotation_enabled(policies)
    logger.info("Publishing genome builds: %s." % ", ".join(output_builds))
    liftover = {"status": "skipped_by_request"}
    if liftover_enabled:
        liftover = {"status": "performed", "swap_policy": policies.get("vcf.liftover_swap")}
        for key in ("swapped", "reference_added", "swap_excluded", "rejected"):
            liftover[key] = _metric_total(postgwas_qc_df2, f"liftover_{key}")
    manifest["liftover"] = liftover
    logger.info("Liftover configuration and accounting: %s" % json.dumps(liftover))

    # =====================================================
    # POST MERGE 01/05 — concatenate the per-chromosome VCFs
    # =====================================================
    with logger.step(
        1, POST_MERGE_STEP_TOTAL, "Concatenate the per-chromosome VCFs",
        "vcf_processing.concat_vcfs_by_build",
        policy_keys=["chromosome.allowed_after_split", "vcf.concat_max_workers",
                     "vcf.concat_max_attempts", "vcf.on_merge_failure",
                     "vcf.min_valid_size_bytes"],
    ) as ctx:
        thresholds = significance_thresholds(policies)
        concated_vcf_files = concat_vcfs_by_build(
            output_dir=sample_column_dict["output_folder"],
            gwas_outputname=sample_id,
            grch_version=grch_version,
            expected_chromosomes=list(expected_adapter_rows),
            threads=threads,
            policies=policies,
            output_layout=output_layout,
            executables=executables,
            vcf_config=vcf_config,
            provenance=vcf_provenance,
            logger=logger,
            pvalue_thresholds=thresholds,
        )
        pvalue_counts = assemble_stage_counts(
            dataset_extra, concated_vcf_files,
            output_builds, thresholds,
        )
        concated_vcf_files.pop("pvalue_stage_counts", None)
        manifest["merged_vcfs"] = concated_vcf_files
        ctx.extra["merged_vcfs"] = concated_vcf_files
        manifest["pvalue_stage_counts"] = pvalue_counts
        ctx.extra["pvalue_stage_counts"] = pvalue_counts
        logger.log("OBSERVED", "pvalue_stage_counts " + json.dumps(pvalue_counts, allow_nan=False),
                   level=logger.level, screen=False, wrap=False)

    # =====================================================
    # POST MERGE 02/05 — population similarity on the raw input-build VCF
    # =====================================================
    with logger.step(
        2, POST_MERGE_STEP_TOTAL,
        "Compare study and reference-population frequencies",
        "population_frequency.run_population_frequency_qc",
    ) as ctx:
        input_build_vcf = concated_vcf_files.get(grch_version.lower())
        incomplete_input_build = grch_version in set(
            concated_vcf_files.get("required_merge_failures") or []
        )
        if not bool(population_frequency_config["enabled"]):
            population_frequency_result = {
                "status": "disabled",
                "closest_population": None,
                "warnings": [],
                "external_file_checks": [],
            }
            ctx.skip("Population-frequency similarity is disabled in configuration.")
        elif input_build_vcf is None or incomplete_input_build:
            population_frequency_result = {
                "status": "skipped_incomplete_input_build_vcf",
                "closest_population": None,
                "warnings": [],
                "external_file_checks": [],
                "decision_reason": (
                    "the required unfiltered input-build merged VCF is missing "
                    "or incomplete"
                ),
            }
            ctx.warn(population_frequency_result["decision_reason"])
        else:
            try:
                population_frequency_result = run_population_frequency_qc(
                    vcf_path=input_build_vcf,
                    output_directory=sample_column_dict["output_folder"],
                    dataset_id=sample_id,
                    genome_build=grch_version,
                    settings=population_frequency_config,
                    output_layout=output_layout,
                    table_delimiter=vcf_config["table_delimiter"],
                    table_null_values=vcf_config["table_null_values"],
                    temporary_table_suffix=vcf_config["temporary_table_suffix"],
                    io_buffer_bytes=vcf_config["io_buffer_bytes"],
                    bcftools_bin=bcftools_bin,
                    selected_population=comparison_cols,
                    external_files={
                        "Applied EAF file": applied_eaf_file,
                        "external INFO": sample_column_dict.get(
                            "provided_external_info_file"
                        ),
                    },
                    logger=logger,
                )
                if (
                    population_frequency_result.get("status")
                    == "frequency_inversion_suspected"
                ):
                    ctx.extra["population_frequency_qc"] = (
                        population_frequency_result
                    )
                    ctx.decide(
                        "Study frequency orientation",
                        population_frequency_result.get("decision_reason"),
                        "failed; the merged AF is not safe for downstream use",
                    )
                    raise PipelineError(
                        "Population-frequency QC detected a likely non-effect-allele "
                        "frequency column: %s. PostGWAS will not treat this run as "
                        "successful. Supply the correct effect-allele-frequency "
                        "column and rerun. Evidence was written to %s."
                        % (
                            population_frequency_result.get("decision_reason"),
                            population_frequency_result.get(
                                "report", "the population-frequency QC report"
                            ),
                        )
                    )
            except PopulationFrequencyQCError as exc:
                if population_frequency_config["on_error"] == "fail":
                    raise PipelineError(
                        "Population-frequency QC failed: %s" % exc
                    ) from exc
                population_frequency_result = {
                    "status": "failed_warning",
                    "closest_population": None,
                    "warnings": [],
                    "external_file_checks": [],
                    "decision_reason": str(exc),
                }
                ctx.warn(
                    "Population-frequency QC could not be completed: %s. "
                    "Processing will continue because on_error='warn'." % exc
                )
        ctx.extra["population_frequency_qc"] = population_frequency_result
        population_records = population_frequency_result.get("total_records")
        if population_records is not None:
            ctx.rows_in = population_records
            ctx.set_rows(population_records, removed=0)
    manifest["population_frequency_qc"] = population_frequency_result
    population_diagnostics = _population_frequency_block(population_frequency_result)
    if population_diagnostics:
        logger.log("OBSERVED", population_diagnostics, screen=False, wrap=False)
    for warning in population_frequency_result.get("warnings") or []:
        logger.warn(warning)

    # =====================================================
    # POST MERGE 03/05 — clean the per-chromosome intermediates
    # =====================================================
    with logger.step(
        3, POST_MERGE_STEP_TOTAL, "Merge the side files and clean up",
        "cleanup.finalise_harmonisation_outputs",
        policy_keys=["pvalue.raw_p_output_action", "pvalue.raw_p_floor"],
    ) as ctx:
        cleaned = finalise_harmonisation_outputs(
            output_dir=sample_column_dict["output_folder"],
            gwas_outputname=sample_id,
            output_layout=output_layout,
            summary_delimiter=gwas2vcf_input["delimiter"],
            expected_chromosomes=list(expected_adapter_rows),
            expected_rows_by_chromosome=expected_adapter_rows,
            threads=threads,
            compression_executable=compression_executable,
            policies=policies,
            logger=logger,
        )
        ctx.extra["cleaned"] = {
            "moved": len(cleaned.get("moved", [])),
            "removed": len(cleaned.get("removed", [])),
            "adapter_input_rows": cleaned.get("total_adapter_input_rows"),
        }
        raw_p_output = cleaned.get("raw_p_output")
        if raw_p_output:
            manifest["raw_p_output"] = raw_p_output
            ctx.extra["raw_p_output"] = raw_p_output
            logger.log(
                "OUTPUT", "raw_p_output " + json.dumps(raw_p_output, allow_nan=False),
                screen=False, wrap=False,
            )

    observed_adapter_rows = cleaned.get("adapter_input_rows_by_chromosome")
    total_variants_in_gwas2vcf_input = cleaned.get("total_adapter_input_rows")
    if not isinstance(observed_adapter_rows, dict):
        raise PipelineError(
            "Validated GWAS-to-VCF cleanup did not return per-chromosome "
            "adapter-input row counts; the final QC report cannot be trusted."
        )
    if set(observed_adapter_rows) != set(expected_adapter_rows):
        raise PipelineError(
            "Validated GWAS-to-VCF cleanup returned chromosome counts for %s; "
            "expected exactly %s."
            % (
                ", ".join(sorted(str(key) for key in observed_adapter_rows)),
                ", ".join(expected_adapter_rows),
            )
        )
    for chromosome, observed_rows in observed_adapter_rows.items():
        if (
            isinstance(observed_rows, bool)
            or not isinstance(observed_rows, int)
            or observed_rows < 0
        ):
            raise PipelineError(
                "Validated GWAS-to-VCF cleanup returned invalid adapter-input "
                "row count %r for chromosome %s; expected a non-negative "
                "integer." % (observed_rows, chromosome)
            )
    if (
        isinstance(total_variants_in_gwas2vcf_input, bool)
        or not isinstance(total_variants_in_gwas2vcf_input, int)
        or total_variants_in_gwas2vcf_input < 0
        or total_variants_in_gwas2vcf_input
        != sum(observed_adapter_rows.values())
    ):
        raise PipelineError(
            "Validated GWAS-to-VCF cleanup returned inconsistent total and "
            "per-chromosome adapter-input row counts."
        )
    for chromosome, expected_rows in expected_adapter_rows.items():
        observed_rows = observed_adapter_rows.get(chromosome)
        if expected_rows is not None and observed_rows != expected_rows:
            raise PipelineError(
                "GWAS-to-VCF adapter summary reports %r input rows for "
                "chromosome %s, but independent reconciliation reports %d."
                % (observed_rows, chromosome, expected_rows)
            )
    manifest["gwas2vcf_summary_audit"] = {
        "path": cleaned.get("summary"),
        "rows_by_chromosome": dict(observed_adapter_rows),
        "total_adapter_input_rows": total_variants_in_gwas2vcf_input,
    }

    outdir = Path(sample_column_dict["output_folder"])

    # =====================================================
    # Prepare the pre-VCF counts used by the combined QC report
    # =====================================================
    raw_vcf_path = concated_vcf_files[grch_version.lower()]

    missing_eaf_count = _metric_total(postgwas_qc_df2, "missing_eaf_count")
    invalid_beta_se_count = _metric_total(
        postgwas_qc_df2, "variants_removed_invalid_beta_se"
    )
    if missing_eaf_count is None:
        logger.warn(
            "The QC table has no 'missing_eaf_count' metric, so the number of "
            "variants with no frequency is reported as unavailable rather than "
            "as a fabricated zero."
        )
    if invalid_beta_se_count is None:
        logger.warn(
            "The QC table has no 'variants_removed_invalid_beta_se' metric, so "
            "that count is reported as unavailable."
        )

    dataset_reconciliation = dataset_extra.get("reconciliation") or {}
    orientation = dataset_extra.get(STRAND_ORIENTATION_SUMMARY_KEY) or {}
    pre_vcf_summary = {
        "total_variant_infile": qc_results.get("total_variant_infile"),
        "total_variant_read": qc_results.get("total_variant_read"),
        "total_variant_removed_excluded_chromosomes": qc_results.get(
            "total_variant_removed_excluded_chromosomes"
        ),
        "total_variant_removed_excluded_indels": qc_results.get("total_variant_removed_excluded_indels"),
        "total_variant_removed_excluded_multiallelic": qc_results.get("total_variant_removed_excluded_multiallelic"),
        "total_variant_removed_excluded_region": qc_results.get("total_variant_removed_excluded_region"),
        "total_variant_in_vcf_input": total_variants_in_gwas2vcf_input,
        "total_variant_removed_missing_values": qc_results.get(
            "total_variant_removed_missing_values"
        ),
        "total_variant_removed_duplicates": qc_results.get(
            "total_variant_removed_duplicates"
        ),
        "total_variant_removed_null_coords": qc_results.get(
            "total_variant_removed_null_coords"
        ),
        "total_variant_removed_unsupported_chromosomes": qc_results.get(
            "total_variant_removed_unsupported_chromosomes"
        ),
        "total_variant_removed_non_standard_alleles": qc_results.get(
            "total_variant_removed_non_standard_alleles"
        ),
        "total_variant_remaining_for_harmonisation": qc_results.get(
            "total_variant_remaining_for_harmonisation"
        ),
        "total_variant_ready_snps": qc_results.get(
            "total_variant_ready_snps"
        ),
        "total_variant_ready_indels_or_other": qc_results.get(
            "total_variant_ready_indels_or_other"
        ),
        "total_variant_removed_palindromic_by_user": _metric_total(
            postgwas_qc_df2, "palindromic_removed_by_user"
        ),
        "palindromic_user_filter_status": (
            "Enabled" if policies.get("allele.remove_palindromic")
            else "Disabled — keep all palindromic SNPs at this step"
        ),
        "palindromic_user_maf_cutoff": policies.get("allele.palindromic_maf_min"),
        "palindromic_af_discordance_action": policies.get("strand.palindromic_af_discordance_action"),
        "palindromic_conflicts_forwarded": orientation.get("palindromic_conflicts_forwarded")
        if orientation.get("complete_chromosome_coverage") else None,
        "palindromic_conflicts_retained_consensus": orientation.get("palindromic_conflicts_retained_consensus")
        if orientation.get("complete_chromosome_coverage") else None,
        **{
            metric: _metric_total(postgwas_qc_df2, metric)
            for metric in (
                "palindromic_at_user_filter", "palindromic_at_user_maf_cutoff",
                "palindromic_missing_eaf_at_user_filter",
                "strand_palindromic_af_discordant_removed", "strand_palindromic_af_discordant_retained",
            )
        },
        "total_variant_retained_by_palindromic_user_filter": _metric_total(
            postgwas_qc_df2, "palindromic_retained_by_user_filter"
        ),
        "total_variant_removed_palindromic_ambiguous": (
            dataset_extra.get("reject_counts") or {}
        ).get("palindromic_ambiguous"),
        "total_variant_removed_palindromic_frequency_conflict": (
            dataset_extra.get("reject_counts") or {}
        ).get("palindromic_frequency_conflict"),
        "total_variant_removed_palindromic_orientation_unavailable": (
            dataset_extra.get("reject_counts") or {}
        ).get("palindromic_orientation_unavailable"),
        "total_variant_removed_palindromic_frequency_discordant": (
            dataset_extra.get("reject_counts") or {}
        ).get("palindromic_frequency_discordant"),
        "total_variant_removed_reference_unmatched": (
            dataset_extra.get("reject_counts") or {}
        ).get("reference_unmatched"),
        "total_variant_removed_reference_ambiguous": (
            dataset_extra.get("reject_counts") or {}
        ).get("reference_ambiguous"),
        "total_variant_removed_chromosome_harmonisation": (
            dataset_reconciliation.get("chromosome_stage_rejected")
        ),
        "total_variant_passed_chromosome_harmonisation": (
            dataset_reconciliation.get("rows_exported")
        ),
        "total_variant_rejected_end_to_end": dataset_reconciliation.get(
            "rejected"
        ),
        "total_variant_unprocessed_failed_chromosomes": (
            dataset_reconciliation.get(
                "unprocessed_failed_chromosome_rows"
            )
        ),
        "total_variant_accounted_end_to_end": dataset_reconciliation.get(
            "accounted_rows"
        ),
        "row_accounting_balanced": dataset_reconciliation.get("balanced"),
        "row_accounting_complete": dataset_reconciliation.get("complete"),
        "total_variant_with_missing_eaf": missing_eaf_count,
        "total_variant_with_invalid_beta_se": invalid_beta_se_count,
    }
    manifest["pre_vcf_summary"] = pre_vcf_summary

    # =====================================================
    # POST MERGE 04/05 — one VCF extraction, VCF metrics and QC assessment
    # =====================================================
    with logger.step(
        4, POST_MERGE_STEP_TOTAL, "Assess raw VCF quality",
        "qc_summary.service.run_qc_assessment",
    ) as ctx:
        ctx.info(
            "Using schema-validated modules.qc_summary rules for the "
            "input-build merged VCF and reference-frequency tag INFO/%s; "
            "the QC build is inferred from the VCF header."
            % comparison_cols
        )
        qc_info_max = qc_configuration.rules.info_max
        if (
            (dataset_extra.get("study_decisions") or {}).get(
                "info_score_type"
            ) == "mach_rsq"
            and qc_info_max is not None
            and qc_info_max < float(policies.get("info.mach_rsq_max"))
        ):
            ctx.warn(
                "The resolved imputation-quality type is mach_rsq, whose "
                "harmonisation maximum is {:g}, while the independently "
                "configured modules.qc_summary.rules.info_max is {:g}. Values "
                "above the QC maximum remain in the delivered raw VCF but are "
                "flagged by the QC assessment."
                .format(
                    float(policies.get("info.mach_rsq_max")),
                    qc_info_max,
                )
            )
        assessment = run_qc_assessment(
            vcf_path=raw_vcf_path,
            output_directory=outdir,
            dataset_id=sample_id,
            external_af_name=comparison_cols,
            configuration=qc_configuration,
            bcftools_bin=bcftools_bin,
            genome_build_header=vcf_config["genome_build_header"],
            supported_genome_builds=tuple(vcf_config["target_builds"]),
            threads=threads,
            provenance_headers=dict(vcf_config["provenance"]["headers"]),
            reporting_pvalue_thresholds=pvalue_counts["thresholds"],
            reporting_qc_failure_path=configured_output_path(
                outdir, output_layout["final_vcf_qc_failures"], dataset_id=sample_id,
            ),
            reporting_pvalue_evidence_path=configured_output_path(
                outdir, output_layout["pvalue_variant_evidence"], dataset_id=sample_id, stage="qc-passed",
            ),
            logger=logger,
        )
        manifest["qc_genome_build"] = assessment["genome_build"]
        low_neff_summary = {
            "reference_quantile": assessment["sample_size_reference_quantile"],
            "reference_value": assessment["raw"][
                "effective_sample_size_reference_quantile_value"
            ],
            "minimum_fraction_of_reference": assessment[
                "sample_size_minimum_fraction_of_reference"
            ],
            "minimum_threshold": assessment["raw"][
                "effective_sample_size_minimum_threshold"
            ],
            "raw_below_threshold": assessment["raw"][
                "effective_sample_size_below_minimum_threshold"
            ],
            "raw_below_threshold_fraction": assessment["raw"][
                "effective_sample_size_below_minimum_threshold_fraction"
            ],
            "qc_passed_below_threshold": assessment["qc_passed"][
                "effective_sample_size_below_minimum_threshold"
            ],
            "qc_passed_below_threshold_fraction": assessment["qc_passed"][
                "effective_sample_size_below_minimum_threshold_fraction"
            ],
        }
        ctx.rows_in = assessment["raw"]["num_records"]
        ctx.set_rows(assessment["qc_passed"]["num_records"])
        ctx.extra["qc_assessment"] = {
            "raw_variants": assessment["raw"]["num_records"],
            "qc_passed_variants": assessment["qc_passed"]["num_records"],
            "excluded": assessment["excluded_total"],
            "low_neff": low_neff_summary,
            "reports": assessment["reports"],
        }
    manifest["qc_assessment"] = {
        "definition": assessment["definition"],
        "raw_variants": assessment["raw"]["num_records"],
        "qc_passed_variants": assessment["qc_passed"]["num_records"],
        "excluded": assessment["excluded_total"],
        "retained_fraction": assessment["retained_fraction"],
        "low_neff": low_neff_summary,
        "reports": assessment["reports"],
    }

    # =====================================================
    # POST MERGE 05/05 — final QC report, cleanup and logs
    # =====================================================
    keep_gwas2vcf_intermediate = bool(
        policies.get("vcf.keep_gwas2vcf_intermediate")
    )
    with logger.step(
        5, POST_MERGE_STEP_TOTAL, "Final QC report and logs",
        "service.run_harmonisation_pipeline",
        policy_keys=["vcf.keep_gwas2vcf_intermediate"],
    ) as ctx:
        ctx.info(
            "QC assessment reports: %s"
            % ", ".join(assessment["reports"].values())
        )
        ctx.info(
            "Raw GWAS-to-VCF intermediate policy after successful finalization: %s."
            % ("retain" if keep_gwas2vcf_intermediate else "delete")
        )

        logger.log(
            "OBSERVED", "\n".join(harmonisation_qc_summary_lines(pre_vcf_summary, assessment)),
            screen=False, wrap=False,
        )

        validated_outputs = _resolved_harmonisation_outputs(
            outdir, sample_id, grch_version, output_layout, vcf_config,
            policies=policies,
        )
        raw_gwas2vcf_intermediate = validated_outputs["gwas2vcf"]
        primary_outputs = dict(validated_outputs)
        if not keep_gwas2vcf_intermediate:
            primary_outputs.pop("gwas2vcf")

        status = _combined_dataset_status(
            dataset_extra.get("status", "OK"),
            concated_vcf_files.get("merge_status", "OK"),
        )
        manifest["status"] = status
        if status == "OK":
            export_counts = [
                dataset_extra["chromosome_summaries"][chromosome]["stage_qc"]["adapter_input_snv_rows"]
                for chromosome in expected_adapter_rows
            ]
            header_counts = finalise_vcf_headers(
                paths={build: path for build, path in primary_outputs.items()
                       if build in vcf_config["target_builds"]},
                dataset_id=sample_id,
                input_build=grch_version,
                input_rows=pre_vcf_summary["total_variant_infile"],
                input_snvs=dataset_extra["field_completeness"]["original_input_snv_rows"],
                adapter_rows=total_variants_in_gwas2vcf_input,
                adapter_snvs=sum(export_counts),
                assessment=assessment,
                population=population_frequency_result,
                panel=default_comparison_af,
                reference_population=comparison_cols,
                vcf_config=vcf_config,
                bcftools=bcftools_bin,
                threads=threads,
                logger=logger,
            )
            manifest["vcf_header_summary"] = header_counts
            ctx.extra["vcf_header_summary"] = header_counts
        removed_gwas2vcf_artifacts = []
        if status == "OK" and not keep_gwas2vcf_intermediate:
            removed_gwas2vcf_artifacts = remove_merged_gwas2vcf_intermediate(
                raw_gwas2vcf_intermediate,
                output_directory=outdir,
                logger=logger,
            )
        if status == "OK" and grch_version not in output_builds:
            manifest["removed_source_qc_vcf"] = remove_merged_gwas2vcf_intermediate(
                raw_vcf_path, output_directory=outdir, logger=logger,
                label="source-build QC VCF",
            )
            concated_vcf_files.pop(grch_version.lower())
        retained_gwas2vcf_intermediate = Path(
            raw_gwas2vcf_intermediate
        ).is_file()
        manifest["gwas2vcf_intermediate"] = {
            "path": raw_gwas2vcf_intermediate,
            "keep_requested": keep_gwas2vcf_intermediate,
            "retained": retained_gwas2vcf_intermediate,
            "removed_artifacts": removed_gwas2vcf_artifacts,
            "retention_reason": (
                "explicit_keep_policy"
                if keep_gwas2vcf_intermediate
                else "non_ok_dataset_retained_for_diagnosis"
                if status != "OK"
                else "successful_run_default_cleanup"
            ),
        }
        pvalue_block = render_stage_counts(sample_id, pvalue_counts)
        logger.log("OBSERVED", pvalue_block, level=logger.level, screen=False, wrap=False)
        logger.log(
            "OBSERVED", "\n".join(harmonisation_qc_takeaway_lines(
                pre_vcf_summary,
                assessment,
                genome_build_info=dataset_extra.get("genome_build") or {},
                study_decisions=dataset_extra.get("study_decisions") or {},
                population_frequency=population_frequency_result,
                dataset_summary=dataset_extra,
                merge_summary=concated_vcf_files,
                primary_outputs=primary_outputs,
                final_status=status,
                dataset_id=sample_id,
                reference_source=default_eaf_reference_source,
                reference_population=default_eaf_reference_column,
            )), screen=False, wrap=False,
        )
        compact_report = "\n".join(compact_harmonisation_lines(
            pre_vcf_summary, assessment, dataset_extra, manifest, primary_outputs,
        ))
        logger.log("OBSERVED", compact_report, screen=False, wrap=False)

    # The completed step writes its final STATUS/footer on context exit.
    combined_log = _write_combined_log(
        outdir, sample_id, dataset_extra.get("chromosomes") or {}, output_layout,
    )
    manifest["combined_log"] = combined_log
    print_screen_block("\n" + compact_report + "\n")

    return _PostMergeOutcome(
        primary_outputs=primary_outputs,
        assessment=assessment,
        population_frequency=population_frequency_result,
        concatenated_vcfs=concated_vcf_files,
        pre_vcf_summary=pre_vcf_summary,
        status=status,
        combined_log=combined_log,
    )


def validate_harmonisation_inputs(sample_columns, defaults, *, policies=None, logger=None):
    """Collect independent configuration, header and build-resource failures."""
    policies = policies or _resolve_policies(defaults, sample_columns)
    view = _validation_view(sample_columns, defaults)
    problems = []
    for operation in (
        lambda: validate_config(view, policies=policies, logger=logger,
            external_reference_delimiters={
                "eaffile": defaults["external_eaf_colmap"]["delimiter"],
                "infofile": defaults["external_info_colmap"]["delimiter"],
            }),
        lambda: validate_header(view, sample_columns.get("sumstat_file"), policies=policies, logger=logger),
    ):
        ok, found = operation()
        if not ok:
            problems.extend(found)
    build_files = {
        build: configured_output_path(
            sample_columns["resource_folder"], defaults["resource_layout"]["build_check"],
            error_type=PipelineError, build=build,
        ) for build in defaults["vcf_processing"]["target_builds"]
    }
    errors = []
    validator = validate_path(must_exist=True, must_be_file=True, must_not_be_empty=True)
    for path in [sample_columns["sumstat_file"], *build_files.values()]:
        try:
            validator(path)
        except argparse.ArgumentTypeError as exc:
            errors.append("File invalid: %s: %s" % (path, exc))
    if problems or errors:
        raise ConfigError(problems, message="\n".join([
            format_problems(problems, title="Input preflight for %s" % sample_columns["gwas_outputname"]),
            *errors,
        ]))
    return build_files


def run_harmonisation_pipeline(
    sample_column_dict: Dict[str, Any],
    default_cfg: Dict[str, Any],
    threads: int,
    *,
    preparation_only: bool = False,
    prepared: PreparedHarmonisation | None = None,
):
    """Full harmonisation + gwas2vcf + merge + cleanup pipeline for one dataset.

    The configuration and file header are checked together before the large
    input parse. ``preparation_only``
    returns invocation-local evidence and partitions; ``prepared`` reuses that
    evidence only with identical configuration and unchanged files. The CLI
    prepares and executes each dataset before reading the next. Nothing here
    calls ``sys.exit``; the CLI records failures at the dataset boundary.
    Once the run manifest has been created, every ordinary exception records a
    terminal ``FAILED`` or ``PARTIAL`` state before it is re-raised; a user
    interruption records ``INTERRUPTED``.
    """
    contract = configuration_digest([sample_column_dict, default_cfg])
    if prepared is not None:
        prepared.validate(sample_column_dict, default_cfg)
    started_at = time.time()

    # -----------------------------------------------------
    # Load DEFAULT config
    # -----------------------------------------------------
    try:
        default_cfg_obj = dict(default_cfg)
        if not default_cfg_obj:
            raise ValueError("engine configuration is empty")
    except Exception as e:
        raise ConfigError(
            [],
            message=(
                "Invalid harmonisation engine configuration '%s'.\n   Reason: %s"
                % (default_cfg, e)
            ),
        ) from e

    # Extract all defaults safely
    default_eaf_reference_source = default_cfg_obj[
        "default_eaf_reference_source"
    ]
    default_eaf_reference_column = default_cfg_obj[
        "default_eaf_reference_column"
    ]
    default_comparison_af = default_cfg_obj["default_comparison_af_file"]
    comparison_cols = default_cfg_obj["default_comparison_af_column"]
    dbsnp = default_cfg_obj["default_dbsnp"]
    external_eaf_colmap = default_cfg_obj["external_eaf_colmap"]
    default_eaf_colmap = default_cfg_obj["default_eaf_colmap"]
    external_info_colmap = default_cfg_obj["external_info_colmap"]
    build_check_colmap = default_cfg_obj["build_check_colmap"]
    resource_layout = default_cfg_obj["resource_layout"]
    output_layout = default_cfg_obj["output_layout"]
    gwas2vcf_input = default_cfg_obj["gwas2vcf_input"]
    executables = default_cfg_obj["executables"]
    compression_executable = default_cfg_obj["compression_executable"]
    vcf_config = default_cfg_obj["vcf_processing"]
    qc_configuration = QCSummaryConfig.model_validate(
        default_cfg_obj["qc_summary"]
    )
    population_frequency_config = default_cfg_obj["population_frequency_qc"]
    external_reference_staging = default_cfg_obj[
        "external_reference_staging"
    ]
    eaf_replacement_file = default_cfg_obj.get("eaf_replacement_file")
    eaf_replacement_column = default_cfg_obj.get("eaf_replacement_column")
    terminal_progress = default_cfg_obj.get("terminal_progress")
    if not isinstance(terminal_progress, dict):
        raise ConfigError(
            [],
            message=(
                "Resolved harmonisation configuration is missing the canonical "
                "terminal-progress settings. Rebuild it through the PostGWAS "
                "configuration loader."
            ),
        )
    progress_enabled = terminal_progress.get("enabled")
    progress_label_width = terminal_progress.get("outcome_label_width")
    if not isinstance(progress_enabled, bool):
        raise ConfigError(
            [],
            message=(
                "Resolved logging.show_progress must be true or false; found %r."
                % progress_enabled
            ),
        )
    if (
        isinstance(progress_label_width, bool)
        or not isinstance(progress_label_width, int)
        or progress_label_width < 1
    ):
        raise ConfigError(
            [],
            message=(
                "Resolved logging.terminal_label_width must be a positive "
                "integer; found %r." % progress_label_width
            ),
        )
    executables_prevalidated = bool(
        default_cfg_obj.get("executables_prevalidated", False)
    )

    # Every value the run uses, resolved once, reported everywhere.
    policies = _resolve_policies(default_cfg_obj, sample_column_dict)

    # The sample-sheet boundary has already resolved the canonical dataset
    # harmonisation root. All configured result paths are relative to it.
    output_folder = Path(
        sample_column_dict["output_folder"]
    ).expanduser().resolve()
    gwas2vcf_script = str(
        Path(__file__).parent / "adapters" / "gwas2vcf" / "main.py"
    )

    # Save the normalized root back for every chromosome and post-merge caller.
    sample_column_dict["output_folder"] = str(output_folder)
    # Clean whitespace from keys AND values
    sample_column_dict = {
        k.strip(): (v.strip() if isinstance(v, str) else v)
        for k, v in sample_column_dict.items()
    }
    try:
        output_folder.mkdir(parents=True, exist_ok=True)
    except Exception as e:
        raise PipelineError(
            "Failed to create the output directory.\n   Path: %s\n   Reason: %s"
            % (output_folder, e)
        ) from e

    sample_id = validate_filename_component(
        sample_column_dict.get("gwas_outputname"), "gwas_outputname", error_type=PipelineError,
    )
    log_dir = configured_output_path(
        output_folder, output_layout["logs_directory"], error_type=PipelineError,
    )
    progress = _HarmonisationProgress(
        enabled=progress_enabled,
        outcome_label_width=progress_label_width,
    )
    logger = PipelineLogger(
        sample_id=sample_id,
        scope="dataset",
        log_dir=str(log_dir),
        policies=policies,
        level=None,
        screen_level=None,
        log_path=str(configured_output_path(
            output_folder,
            output_layout["dataset_log"],
            error_type=PipelineError,
            dataset_id=sample_id,
        )),
        stage_progress=progress.dataset_stages,
    )
    manifest_path = configured_output_path(
        output_folder,
        output_layout["run_manifest"],
        error_type=PipelineError,
        dataset_id=sample_id,
    )
    manifest = None  # type: Optional[Dict[str, Any]]

    try:
        logger.blank()
        logger.info(
            "%s %s from %s."
            % ("Preparing" if preparation_only else "Harmonising", sample_id, sample_column_dict.get("sumstat_file"))
        )
        if executables_prevalidated:
            logger.info(
                "External executables and the bcftools liftover plugin were validated "
                "during run preflight and will be reused by every chromosome."
            )
        else:
            executables = require_binaries(
                executables,
                plugins=(str(vcf_config["liftover_plugin"]),)
                if policies.get("vcf.liftover_enabled") else (),
                logger=logger,
            )
        bcftools_bin = executables["bcftools"]
        _log_resolved_policies(logger, policies)

        manifest = {
            "sample_id": sample_id,
            "sumstat_file": sample_column_dict.get("sumstat_file"),
            "output_folder": str(output_folder),
            "defaults_file": str(default_cfg),
            "started": time.strftime("%Y-%m-%d %H:%M:%S"),
            "versions": {
                "python": platform.python_version(),
                "polars": getattr(pl, "__version__", "unknown"),
                "pandas": getattr(pd, "__version__", "unknown"),
                "platform": platform.platform(),
            },
            "config": dict(sample_column_dict),
            "policies": policies.resolved_dict(),
            "policies_changed_from_default": dict(
                (key, {"default": was, "value": now})
                for key, (was, now) in policies.changed_from_default().items()
            ),
            "status": "running",
        }
        _write_run_manifest(manifest_path, manifest)
        _announce(
            logger,
            "\n" + "\n".join([
                screen_line("info", "Resolved run settings", indent=4),
                screen_field(
                    "info", "Manifest", manifest_path,
                    indent=8, label_width=18,
                ),
                screen_field(
                    "count", "Settings", "%d total; %d changed from default" % (
                        len(policies.keys()), len(policies.changed_from_default()),
                    ), indent=8, label_width=18,
                ),
            ]),
        )
        _announce(
            logger,
            "\n" + "\n".join([
                screen_line("genetic", "Allele-frequency references", indent=4),
                screen_field(
                    "genetic", "VCF annotation / QC", "%s · %s" % (
                        default_comparison_af, comparison_cols,
                    ), indent=8, label_width=23,
                ),
                screen_field(
                    "genetic", "Strand / MAF–EAF", "%s · %s" % (
                        default_eaf_reference_source,
                        default_eaf_reference_column,
                    ), indent=8, label_width=23,
                ),
            ]),
        )

        build_reference_files = None
        input_line_count = None
        initial_identities = ()
        if prepared is None:
            with logger.step(
                1, DATASET_STEP_TOTAL, "Check configuration, header and build resources",
                "service.validate_harmonisation_inputs",
            ) as ctx:
                build_reference_files = validate_harmonisation_inputs(
                    sample_column_dict, default_cfg_obj, policies=policies, logger=logger,
                )
                ctx.info("Configuration, input header and build resources passed together.")
            with logger.step(
                2, DATASET_STEP_TOTAL, "Confirm the file header and input readability",
                "summary_statistics_io.inspect_summary_statistics_file",
            ) as ctx:
                ctx.info("All mapped columns were checked with the configuration; the header is not reread.")
                if preparation_only:
                    initial_identities = capture_preflight_file_identities(
                        [sample_column_dict["sumstat_file"], *build_reference_files.values()],
                        error_type=PipelineError,
                    )
                # Keep the existing single stream inspection inside this step
                # so a read failure immediately records FAILED and ACTION.
                _truncation_warnings, input_line_count = inspect_summary_statistics_file(
                    file_path=sample_column_dict["sumstat_file"],
                    io_buffer_bytes=vcf_config["io_buffer_bytes"],
                    policies=policies,
                    logger=logger,
                )
        else:
            logger.info("Reusing validated preparation for the current dataset.")

        # ---------------------------------------------------------
        # STEPS 03-08 + the per-chromosome fan-out
        # ---------------------------------------------------------
        dataset_extra = {}  # type: Dict[str, Any]
        try:
            chromosome_result = harmonise_chromosomes(
                sumstat_file=sample_column_dict["sumstat_file"],
                sample_column_dict=sample_column_dict,
                output_dir=sample_column_dict["output_folder"],
                resource_folder=sample_column_dict["resource_folder"],
                default_eaf_reference_source=default_eaf_reference_source,
                default_comparison_af_file=default_comparison_af,
                dbsnp=dbsnp,
                resource_layout=resource_layout,
                output_layout=output_layout,
                gwas2vcf_input=gwas2vcf_input,
                executables=executables,
                vcf_config=vcf_config,
                max_workers=threads,
                user_eaf_file=sample_column_dict["eaffile"],
                user_eaf_column=sample_column_dict["eafcolumn"],
                user_info_file=sample_column_dict["infofile"],
                user_info_column=sample_column_dict["infocolumn"],
                default_eaf_reference_column=default_eaf_reference_column,
                default_comparison_af_column=comparison_cols,
                build_reference_files=build_reference_files,
                build_check_colmap=build_check_colmap,
                default_eaf_colmap=default_eaf_colmap,
                gwas2vcf_main_script_path=gwas2vcf_script,
                external_eaf_colmap=external_eaf_colmap,
                external_info_colmap=external_info_colmap,
                external_reference_staging=external_reference_staging,
                policies=policies,
                logger=logger,
                input_line_count=input_line_count,
                progress=progress,
                preparation_only=preparation_only,
                prepared=prepared.dataset if prepared is not None else None,
                eaf_replacement_file=eaf_replacement_file,
                eaf_replacement_column=eaf_replacement_column,
            )
            if preparation_only:
                require_unchanged_preflight_files(initial_identities, error_type=PipelineError)
                reference_identities = preflight_resource_identities(chromosome_result.resource_preflight)
                require_unchanged_preflight_files(reference_identities, error_type=PipelineError)
                original_paths = {item.path for item in reference_identities}
                staged_paths = {path.resolve() for path in resource_preflight_file_paths(chromosome_result.resource_maps)} - original_paths
                work_paths = {Path(path) for path in chromosome_result.chromosome_files.values()} | staged_paths
                work_paths.add(chromosome_result.field_completeness_path)
                if policies.get("rejects.enabled"):
                    work_paths.update(configured_output_path(
                        output_folder, output_layout["chromosome_source_snapshot"],
                        dataset_id=sample_id, chromosome=chromosome,
                    ) for chromosome in chromosome_result.chromosome_files)
                work_fingerprints = tuple(prepared_work_fingerprint(path, error_type=PipelineError) for path in sorted(work_paths))
                manifest["status"] = "PREFLIGHT_PASSED"
                manifest["dataset"] = {"study_decisions": chromosome_result.dataset_study_decisions}
                _write_run_manifest(manifest_path, manifest)
                return PreparedHarmonisation(
                    chromosome_result, contract,
                    tuple({item.path: item for item in (*initial_identities, *reference_identities)}.values()),
                    work_fingerprints,
                )
            qc_results, grch_version = chromosome_result
        except PipelineError as exc:
            progress.fail_active_chromosomes()
            # The chromosomes that did complete still have QC worth keeping.
            if exc.results:
                partial = dict(exc.results)
                manifest["dataset"] = partial.pop("__dataset__", {})
                _save_qc_results(
                    qc_results=partial,
                    out_file=configured_output_path(
                        output_folder,
                        output_layout["qc_summary"],
                        error_type=PipelineError,
                        dataset_id=sample_id,
                    ),
                    allowed_chromosomes=policies.get("chromosome.allowed"),
                    delimiter=vcf_config["table_delimiter"],
                    null_output=vcf_config["table_null_output"],
                )
            manifest["status"] = getattr(exc, "status", "FAILED")
            manifest["failed_chromosomes"] = getattr(exc, "chromosomes", [])
            raise
        except BaseException:
            progress.fail_active_chromosomes()
            raise

        dataset_extra = qc_results.pop("__dataset__", {})
        manifest["dataset"] = dataset_extra

        qc_summary_path = configured_output_path(
            output_folder,
            output_layout["qc_summary"],
            error_type=PipelineError,
            dataset_id=sample_id,
        )
        postgwas_qc_df2 = _save_qc_results(
            qc_results=qc_results,
            out_file=qc_summary_path,
            allowed_chromosomes=policies.get("chromosome.allowed"),
            delimiter=vcf_config["table_delimiter"],
            null_output=vcf_config["table_null_output"],
        )

        logger.set_stage_progress(progress.start_post_merge())
        post_merge = _run_post_merge_stages(
            sample_column_dict=sample_column_dict,
            sample_id=sample_id,
            grch_version=grch_version,
            dataset_extra=dataset_extra,
            qc_results=qc_results,
            chromosome_qc_frame=postgwas_qc_df2,
            default_eaf_reference_source=default_eaf_reference_source,
            default_eaf_reference_column=default_eaf_reference_column,
            default_comparison_af=default_comparison_af,
            comparison_cols=comparison_cols,
            output_layout=output_layout,
            gwas2vcf_input=gwas2vcf_input,
            vcf_config=vcf_config,
            policies=policies,
            threads=threads,
            executables=executables,
            compression_executable=compression_executable,
            qc_configuration=qc_configuration,
            population_frequency_config=population_frequency_config,
            bcftools_bin=bcftools_bin,
            manifest=manifest,
            manifest_path=manifest_path,
            logger=logger,
        )
        primary_outputs = post_merge.primary_outputs
        assessment = post_merge.assessment
        population_frequency_result = post_merge.population_frequency
        status = post_merge.status
        manifest["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
        manifest["completed_at"] = datetime.now().astimezone().isoformat(
            timespec="seconds"
        )
        manifest["elapsed_seconds"] = round(time.time() - started_at, 2)
        _write_run_manifest(manifest_path, manifest)

        result = dict(primary_outputs)
        if manifest.get("raw_p_output"):
            result["raw_p_output"] = manifest["raw_p_output"]["path"]
        result.update(
            qc_assessment=assessment["reports"]["summary"],
            qc_filter_rules=assessment["reports"]["rules"],
            qc_assessment_json=assessment["reports"]["json"],
            population_frequency_qc=population_frequency_result.get("report"),
            status=status,
            manifest=str(manifest_path),
        )
        return result
    except KeyboardInterrupt as exc:
        _finalise_failed_run_manifest(
            manifest_path, manifest, exc, started_at, logger,
            status="INTERRUPTED",
        )
        raise
    except Exception as exc:
        _finalise_failed_run_manifest(
            manifest_path, manifest, exc, started_at, logger,
            status="FAILED",
        )
        raise
    finally:
        logger.close()
        progress.close()


def _write_combined_log(
    output_dir, sample_id, chromosome_statuses, output_layout,
):
    # type: (Any, str, Dict[str, Any]) -> Optional[str]
    """``logs/{sample}_combined.log`` — the dataset log then every chromosome log.

    Rewritten from scratch each time, unlike the per-chromosome logs, which are
    append-only so that every retry attempt is preserved.
    """
    dataset_log = configured_output_path(
        output_dir, output_layout["dataset_log"], dataset_id=sample_id,
    )
    combined = configured_output_path(
        output_dir, output_layout["combined_log"], dataset_id=sample_id,
    )
    sources = [dataset_log] + [
        configured_output_path(
            output_dir, output_layout["chromosome_log"],
            dataset_id=sample_id, chromosome=chromosome,
        )
        for chromosome in sorted(chromosome_statuses, key=chromosome_sort_key)
    ]
    try:
        # Streaming must never read its own output or replace a source log.
        if combined.exists() and not combined.is_file():
            return None
        for source in sources:
            if source == combined or (
                source.exists() and combined.exists() and source.samefile(combined)
            ):
                return None
        # Publish only a complete transcript; failed copies retain prior output.
        with TemporaryDirectory(dir=combined.parent) as directory:
            temporary = Path(directory) / combined.name
            with temporary.open("w", encoding="utf-8") as out:
                for source in sources:
                    if not source.is_file():
                        continue
                    out.write("===== %s =====\n" % source.name)
                    with source.open("r", encoding="utf-8", errors="replace") as handle:
                        shutil.copyfileobj(handle, out)
                    out.write("\n")
            publish_artifact_set([(temporary, combined)])
    except (OSError, RuntimeError):
        return None
    return str(combined)
