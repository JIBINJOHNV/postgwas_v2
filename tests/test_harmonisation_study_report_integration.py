"""Detailed reports reuse real preparation results and preserve early failures."""

from pathlib import Path
import json
import math
import os
import gzip
import time
from types import SimpleNamespace

import polars as pl
import pytest

from postgwas.config import load_configuration
from postgwas.core.pipeline_logging import PipelineLogger
from postgwas.core.statistics import normal_z_magnitude_from_ln_p
from postgwas.modules.harmonisation import service
from postgwas.modules.harmonisation.cli import _engine_defaults, get_harmonisation_parser
from postgwas.modules.harmonisation.concordance.analysis import _attach_harmonised_p_values
from postgwas.modules.harmonisation.p_values import harmonise_p_values
from postgwas.modules.harmonisation.rejects import SOURCE_INPUT_ROW_COLUMN
from postgwas.modules.harmonisation.policies import PolicyError, default_policies
from postgwas.modules.harmonisation.study_properties import (
    StudyPropertyError, resolve_study_properties,
)
from postgwas.modules.harmonisation.html_report import render_dataset_report
from postgwas.modules.harmonisation.study_reporting import render_study_decisions
from postgwas.modules.harmonisation.study_z_p_qc import assess_study_z_p


def test_malformed_policy_block_reports_configuration_error():
    with pytest.raises(service.ConfigError, match="must be a block of settings"):
        service._resolve_policies({"policies": "malformed"}, {})


def test_invalid_terminal_label_width_reports_configuration_error():
    defaults = _engine_defaults(load_configuration())
    defaults["terminal_progress"]["outcome_label_width"] = 0
    with pytest.raises(service.ConfigError, match="terminal_label_width must be a positive integer"):
        service.run_harmonisation_pipeline({}, defaults, threads=1)


def test_missing_resource_template_reports_configuration_error(tmp_path):
    with pytest.raises(service.PipelineError, match=r"resource_layout\.default_eaf setting is missing"):
        service.build_resource_map(
            chromosome="1", grch_version="GRCh37", target_build="GRCh38",
            resource_folder=str(tmp_path), user_eaf_file=None,
            default_eaf_reference_source="ALFA", default_comparison_af_file="ALFA",
            resource_layout={}, user_info_file=None, dbsnp="dbSNP",
            user_eaf_column=None, default_eaf_reference_column="EUR",
            default_comparison_af_column="EUR", user_info_column=None, validate_files=False,
        )


@pytest.mark.skipif(not hasattr(pl.LazyFrame, "collect_batches"), reason="Tests the Polars 2 streaming reader")
def test_streamed_tsv_projection_preserves_multiline_records_and_missing_values(tmp_path):
    from postgwas.core.dataframes import iter_csv_batches

    source = tmp_path / "projected.tsv"
    source.write_text('ID\tIGNORED\tVALUE\n"first\nrecord"\tx\t1e-400\nsecond\ty\tNA\n')
    result = pl.concat(list(iter_csv_batches(
        source, batch_rows=1, columns=["ID", "VALUE"], separator="\t",
        null_values=["NA"], infer_schema_length=0,
    )))

    assert result.to_dicts() == [
        {"ID": "first\nrecord", "VALUE": "1e-400"},
        {"ID": "second", "VALUE": None},
    ]


def test_orientation_polars_scan_retains_all_alleles_across_batches(tmp_path):
    from postgwas.modules.harmonisation.orientation_reference import read_study_orientation_reference

    source = tmp_path / "panel.tsv.gz"
    with gzip.open(source, "wt") as handle:
        handle.write("## example\n\nCHR\tPOS\tREF\tALT\tOTHER\tEUR\n1\t10\tC\tA\t0.4\t0.03\n"
                     "1\t10\tC\tG\t0.5\t0.12\n1\t20\tA\tG\t0.6\t0.2\n")
    mapping = {"chr": "CHR", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
    coordinates = pl.DataFrame({"CHR": ["1", "1"], "POS": [10, 30]})
    settings = default_policies().with_overrides({"strand.reference_batch_bytes": 1})

    scanned, evidence = read_study_orientation_reference(source, mapping, "EUR", coordinates, settings)
    assert evidence["method"] == "sequential"
    assert evidence["rows_read"] == 3
    assert scanned.to_dicts() == [
        {"CHR": "1", "POS": 10, "REF": "C", "ALT": "A", "EUR": .03},
        {"CHR": "1", "POS": 10, "REF": "C", "ALT": "G", "EUR": .12},
    ]
    absent, evidence = read_study_orientation_reference(
        source, mapping, "EUR", coordinates.filter(pl.col("POS") == 30), settings,
    )
    assert absent.is_empty() and evidence["rows_read"] == 3


def test_default_orientation_scan_checks_out_of_range_af_beyond_study_positions(tmp_path):
    from postgwas.modules.harmonisation.orientation_reference import read_study_orientation_reference

    source = tmp_path / "panel.tsv"
    source.write_text("CHR\tPOS\tREF\tALT\tEUR\n1\t10\tA\tG\t0.2\n1\t20\tT\tG\t1.2\n")
    mapping = {"chr": "CHR", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
    coordinates = pl.DataFrame({"CHR": ["1"], "POS": [10]})
    with pytest.raises(ValueError, match="outside 0 to 1"):
        read_study_orientation_reference(source, mapping, "EUR", coordinates, default_policies())


def test_large_chromosomes_share_one_memory_admission_slot():
    from postgwas.core.execution.scheduling import ResourceQueue
    from postgwas.modules.harmonisation.scheduling import chromosome_cpu_budget, large_chromosome_jobs

    policies = default_policies()
    costs = {"1": 4.0, "2": 4.0, "3": 3.0, "4": 3.0, "10": 2.0, "22": 1.0}
    large = large_chromosome_jobs(costs, policies)
    assert large == set("1234")
    assert chromosome_cpu_budget(8, policies) == 7
    assert chromosome_cpu_budget(1, policies) == 1

    queue = ResourceQueue(costs, budget=6, workers=7, exclusive=large)
    assert queue.admit() == "1"
    assert queue.admit() == "22"
    assert queue.admit() is None
    queue.complete("1")
    assert queue.admit() == "2"
    assert queue.admit() is None
    queue.complete("22")
    assert queue.admit() == "10"
    assert queue.admit() is None


@pytest.mark.parametrize("workers", [4, 7])
def test_chromosome_queue_overlaps_large_jobs_only_after_regular_work_finishes(workers):
    from postgwas.modules.harmonisation.scheduling import chromosome_resource_queue, large_chromosome_jobs

    policies = default_policies()
    workloads = {str(chrom): 23 - chrom for chrom in range(1, 23)}
    costs = dict.fromkeys(workloads, 1.0)
    protected = large_chromosome_jobs(workloads, policies)
    assert protected == {"1", "2", "3", "4"}
    overrides = policies.with_overrides({"execution.protected_large_chromosomes": ["chrX"]})
    assert large_chromosome_jobs({**workloads, "X": 1}, overrides) == {*protected, "X"}
    queue = chromosome_resource_queue(costs, workers, workers, protected, workloads=workloads)
    assert queue.admit() == "1"
    companions = []
    for _ in range(18):
        key = queue.admit()
        assert key not in protected and key is not None
        companions.append(key)
        if len(companions) < 18:
            queue.complete(key)
    assert queue.admit() is None
    queue.complete(companions[-1])
    assert queue.admit() == "2"
    assert queue.admit() == "3"
    assert queue.admit() == "4"


def test_protected_tail_overlaps_only_if_memory_allows():
    from postgwas.modules.harmonisation.scheduling import chromosome_resource_queue

    queue = chromosome_resource_queue({"1": 3.0, "2": 3.0}, 5, 4, {"1", "2"})
    assert queue.admit() == "1"
    assert queue.admit() is None
    queue.complete("1")
    assert queue.admit() == "2"


def test_external_eaf_admits_one_protected_chromosome_while_regular_jobs_remain(tmp_path, monkeypatch):
    from postgwas.modules.harmonisation import allele_frequency as af
    from postgwas.modules.harmonisation.scheduling import chromosome_resource_queue

    paths = {chromosome: tmp_path / f"chr{chromosome}.parquet"
             for chromosome in ("1", "2", "10", "22")}
    for path in paths.values():
        path.touch()
    rows = {"1": 400, "2": 300, "10": 200, "22": 100}
    policies = default_policies().with_overrides({
        "execution.total_cpu_budget": 3,
        "execution.memory_budget_gb": 16.0,
    })

    def run_queue(_jobs, workers, _policies, _emit, _progress, *,
                  reservations, available_memory, exclusive, workloads, **_):
        queue = chromosome_resource_queue(
            reservations, available_memory, workers, exclusive, workloads=workloads,
        )
        assert queue.admit() == ("1",)
        assert queue.admit() == ("22",)
        queue.complete(("22",))
        assert queue.admit() == ("10",)
        queue.complete(("10",))
        assert queue.admit() == ("2",)

    monkeypatch.setattr(af, "_run_orientation_reference_jobs", run_queue)
    af._run_selected_frequency_jobs(
        {(chromosome,): () for chromosome in paths}, rows, paths,
        {chromosome: {} for chromosome in paths}, policies, None, {},
        initial_external=True, progress=None, notify_progress=None,
    )


@pytest.mark.parametrize("failure_kind", ["memory", "worker"])
def test_orientation_workers_drain_before_retrying_only_unfinished_jobs(monkeypatch, failure_kind):
    from concurrent.futures import Future
    from contextlib import contextmanager
    from errno import EAGAIN
    from postgwas.modules.harmonisation import allele_frequency as af

    events = []

    @contextmanager
    def pool(workers, threads):
        events.append(("start", workers, threads))

        class Executor:
            def submit(self, _resource_wrapper, _worker, name):
                events.append(("submit", name))
                future = Future()
                if name == "chr2" and workers == 2:
                    failure = MemoryError("test allocation failure") if failure_kind == "memory" else OSError(EAGAIN, "worker unavailable")
                    future.set_exception(failure)
                else:
                    future.set_result(name)
                return future

        yield Executor()
        events.append(("drained", workers))

    monkeypatch.setattr(af, "bounded_polars_executor", pool)
    jobs = {(name, "EUR"): (name,) for name in ("chr1", "chr2", "chr3")}
    progress = []
    result = af._run_orientation_reference_jobs(
        jobs, 2, default_policies(), SimpleNamespace(warn=lambda message: None), progress.append,
    )

    assert list(sorted(result.values())) == ["chr1", "chr2", "chr3"]
    assert events == [
        ("start", 2, 1), ("submit", "chr1"), ("submit", "chr2"), ("drained", 2),
        ("start", 1, 1), ("submit", "chr2"), ("submit", "chr3"), ("drained", 1),
    ]
    assert "3/3" in progress[-1]


def test_elapsed_orientation_progress_uses_one_transient_line():
    from io import StringIO

    from rich.console import Console
    from postgwas.core.ui.progress import elapsed_progress

    screen = StringIO()
    with elapsed_progress("Preparing 22 orientation AF references · 6 concurrent jobs",
                          "Prepared 22 orientation AF references",
                          console=Console(file=screen, force_terminal=True, force_interactive=True, width=100)):
        pass
    output = screen.getvalue()
    assert "Preparing 22 orientation AF references · 6 concurrent jobs" in output
    assert "Prepared 22 orientation AF references" in output
    assert output.count("Preparing 22 orientation AF references") == 1


def test_elapsed_orientation_progress_clears_on_failure():
    from io import StringIO

    from rich.console import Console
    from postgwas.core.ui.progress import elapsed_progress

    screen = StringIO()
    with pytest.raises(RuntimeError, match="worker failed"):
        with elapsed_progress("Preparing references", "Prepared references",
                              console=Console(file=screen, force_terminal=False, width=100)):
            raise RuntimeError("worker failed")
    lines = screen.getvalue().splitlines()
    assert len(lines) == 2
    assert "failed or interrupted" in lines[-1]
    assert "Prepared references" not in screen.getvalue()


def test_native_eaf_preparation_pools_non_palindromic_pairs_across_chromosomes(tmp_path):
    from functools import partial
    from io import StringIO

    from rich.console import Console
    from postgwas.core.ui.progress import elapsed_progress
    from postgwas.modules.harmonisation.allele_frequency import validate_study_allele_frequency

    resources = {}
    for chromosome, frequencies in (("1", [.2, .6, .8]), ("2", [.4])):
        panel = tmp_path / f"panel{chromosome}.tsv"
        panel.write_text(
            "CHR\tPOS\tREF\tALT\tEUR\n" + "".join(
                f"{chromosome}\t{position}\tG\tA\t{frequency}\n"
                for position, frequency in enumerate(frequencies, 1)
            )
        )
        resources[chromosome] = {"default_eaf_file": panel, "default_eaf_reference_column": "EUR"}
    mapping = {"chr": "CHR", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
    columns = {"chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA", "eaf_col": "EAF"}
    study = pl.DataFrame({"CHR": ["1", "1", "1", "2"], "POS": [1, 2, 3, 1],
                          "EA": ["A"] * 4, "OA": ["G"] * 4, "EAF": [.2, .6, .8, .4]}
                         ).with_row_index(SOURCE_INPUT_ROW_COLUMN)
    settings = default_policies().with_overrides({
        "execution.total_cpu_budget": 4, "execution.threads_per_chromosome": 2,
        "execution.memory_budget_gb": 16, "execution.memory_gb_per_chromosome": 2,
        "eaf.non_effect_frequency_min_overlap": 4,
    })
    screen = StringIO()
    decisions, prepared = validate_study_allele_frequency(
        study, columns, {"eaf_column": "EAF", "eaf_is_maf": False}, resources, mapping,
        policies=settings,
        progress=partial(elapsed_progress, console=Console(file=screen, force_terminal=False, width=100)),
    )
    assert decisions["eaf_reference_preparation"]["workers"] == 2
    assert len(decisions["eaf_reference_preparation"]["reads"]) == 2
    assert decisions["eaf_alignment"]["comparable_variants"] == 4
    assert decisions["eaf_alignment"]["declared_eaf_correlation"] == pytest.approx(1)
    assert decisions["eaf_alignment"]["decision"] == "effect_allele_frequency"
    assert prepared.select(study.columns).equals(study)
    lines = screen.getvalue().splitlines()
    assert len(lines) == 2
    assert "Preparing 2 orientation AF references · 2 concurrent jobs" in lines[0]
    assert "Prepared 2 orientation AF references" in lines[1] and "total" in lines[1]
    assert "panel" not in screen.getvalue()


@pytest.mark.parametrize(("frequencies", "minimum", "expected"), [
    ([.9, .2, .8], 1000, "inconclusive"),
    ([.9, .2, .8], 2, "non_effect_allele_frequency"),
    ([.1, .8, .2], 2, "effect_allele_frequency"),
])
def test_native_eaf_preflight_gates_palindrome_and_reuses_reference(
    tmp_path, monkeypatch, frequencies, minimum, expected,
):
    from postgwas.modules.harmonisation import strand
    from postgwas.modules.harmonisation.allele_frequency import (
        StudyAlleleFrequencyError, validate_study_allele_frequency,
    )

    reference = tmp_path / "panel.tsv"
    reference.write_text(
        "CHR\tPOS\tREF\tALT\tEUR\n1\t10\tG\tA\t0.1\n"
        "1\t20\tC\tT\t0.2\n1\t30\tT\tA\t0.2\n",
        encoding="utf-8",
    )
    mapping = {"chr": "CHR", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
    study_columns = {
        "chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA",
        "eaf_col": "EAF", "beta_or_col": "BETA", "imp_z_col": "Z",
    }
    study = pl.DataFrame({
        "CHR": ["1"] * 3, "POS": [10, 20, 30], "EA": ["A", "C", "A"],
        "OA": ["G", "T", "T"], "EAF": frequencies,
        "BETA": [0.2, -0.1, 0.3], "Z": [2.0, -1.0, 3.0],
    }).with_row_index(SOURCE_INPUT_ROW_COLUMN)
    settings = default_policies().with_overrides({"eaf.non_effect_frequency_min_overlap": minimum})

    def preflight():
        return validate_study_allele_frequency(
            study, study_columns,
            {"strand": "mixed", "eaf_column": "EAF", "eaf_is_maf": False, "effect_type": "beta"},
            {"1": {"default_eaf_file": reference, "default_eaf_reference_column": "EUR"}},
            mapping, policies=settings,
        )

    if expected == "non_effect_allele_frequency":
        with pytest.raises(StudyAlleleFrequencyError, match="correct the sample-sheet mapping") as caught:
            preflight()
        assert caught.value.study_decisions["eaf_alignment"]["decision"] == expected
        report = render_study_decisions(caught.value.study_decisions)
        assert report.count("Other allele frequency supported") == 2
        return

    decisions, prepared = preflight()
    assert decisions["eaf_alignment"]["decision"] == expected
    assert decisions["eaf_alignment"]["comparable_variants"] == 2
    assert decisions["eaf_prepared_references"]["1"]["reference_read"]["method"] == "sequential"

    def unexpected_read(*args, **kwargs):
        pytest.fail("Chromosome step 4 reread the prepared orientation table")

    monkeypatch.setattr(strand, "_load_reference", unexpected_read)
    output, qc, _ = strand.harmonise_strand_orientation(
        "1", prepared, study_columns, reference, "EUR", mapping, study_decision=decisions, policies=settings,
    )
    report = render_study_decisions(decisions)
    assert report.count("Study EAF alignment") == 2
    compact = " ".join(report.split())
    if expected == "inconclusive":
        assert decisions["eaf_alignment"]["declared_eaf_correlation"] == pytest.approx(-1)
        assert output["POS"].to_list() == [10, 20]
        assert qc["palindromic_orientation_unavailable"] == 1
        assert compact.count("EAF cannot resolve A/T or C/G SNPs") == 2
    else:
        from postgwas.modules.harmonisation.qc_reporting import summarise_strand_orientation

        palindrome = output.filter(pl.col("POS") == 30)
        assert palindrome["BETA"].item() == .3 and palindrome["Z"].item() == 3.0
        assert compact.count("EAF eligible for A/T or C/G orientation") == 2
        summary = summarise_strand_orientation({
            "completed": ["1"],
            "chromosome_summaries": {"1": {"stage_qc": {"eaf_qc": {"strand_orientation": qc}}}},
        })
        assert summary["palindromic_resolution_counts"] == {"internal_eaf": 1}


def test_early_property_failure_retains_completed_decision_evidence():
    frame = pl.DataFrame({"BETA": [-.1, .1, .2, -.2], "P": [-.1, .2, .3, .4]})
    with pytest.raises(StudyPropertyError) as caught:
        resolve_study_properties(frame, {
            "beta_or_col": "BETA", "pval_col": "P", "declared_effect_type": "beta",
        })
    error = caught.value
    assert "negative" in str(error).lower()
    assert error.study_decisions["effect_type"] == "beta"
    assert error.study_decisions["effect_evidence"]["non_null"] == 4
    assert error.study_decisions["pvalue_evidence"]["negative"] == 1
    assert frame["P"].to_list() == [-.1, .2, .3, .4]


def _prepare(tmp_path, monkeypatch, *, fail_frequency=False, failure_stage=None,
             dataset_id="study", automatic_inference=False, zero_p_fixture=False):
    tmp_path.mkdir(parents=True, exist_ok=True)
    module = load_configuration().modules.harmonisation
    source = tmp_path / "study.tsv"
    pl.DataFrame({
        "CHR": ["1"] * 4, "POS": [10, 20, 30, None if zero_p_fixture else 40], "EA": ["G"] * 4,
        "OA": ["A"] * 4, "BETA": [-.1, .1, .2, -.2], "SE": [.1] * 4,
        "P": ["0.0", "0.3", "0.4", "0.00"] if zero_p_fixture else [.2, .3, .4, .5],
        "AF": [.1, .2, .7, .8],
        "INFO": [100.] * 4 if failure_stage == "info" else [.9] * 4,
    }).write_csv(source, separator="\t")
    mapping = {
        "gwas_outputname": dataset_id, "sumstat_file": str(source),
        "output_folder": str(tmp_path / "out"), "chr_col": "CHR", "pos_col": "POS",
        "ea_col": "EA", "oa_col": "OA", "beta_or_col": "BETA", "se_col": "SE",
        "pval_col": "P", "eaf_col": "AF", "declared_effect_type": "beta",
        "declared_pvalue_type": "raw", "ncontrol": "1000",
        "imp_info_col": "INFO", "info_source": "internal",
    }
    if automatic_inference:
        mapping.pop("declared_effect_type")
        mapping.pop("declared_pvalue_type")
    orientation_reference = tmp_path / "orientation.tsv"
    orientation_reference.write_text(
        "CHR\tPOS\tREF\tALT\tEUR\n" + "".join(
            f"1\t{position}\tA\tG\t{frequency}\n"
            for position, frequency in zip((10, 20, 30, 40), (.1, .2, .7, .8))
        ), encoding="utf-8",
    )
    resource_maps = {"1": {"default_eaf_file": str(orientation_reference),
        "default_eaf_reference_column": "EUR", "user_eaf_file": None,
        "user_info_file": None}}
    summary = dict.fromkeys(("unique_resource_files_checked", "indexed_vcfs_checked",
        "frequency_vcf_headers_checked", "fasta_indexes_checked", "table_headers_checked",
        "structured_text_files_checked"), 0)
    summary.update(chromosomes=["1"], file_identities=[], resources_by_chromosome=resource_maps)
    monkeypatch.setattr(service, "infer_genome_build", lambda *_a, **_k: {
        "inferred_build": "GRCh37", "input_variants": 4, "testable_variants": 4,
        "untestable_variants": 0,
        "matches": {"GRCh37": 4, "GRCh38": 0},
        "per_chromosome": {"1": {"assessment": "supports_selected_build",
            "testable_variants": 4, "matches": {"GRCh37": 4, "GRCh38": 0},
            "exclusive_snp_loci": {"GRCh37": 4, "GRCh38": 0}}},
    })
    monkeypatch.setattr(service, "resolve_strand_consensus", lambda *_a, **_k: {
        "strand": "forward", "strand_mode": "auto", "forward": 4, "reverse": 0,
        "ambiguous": 0, "informative": 4, "dominant_fraction": 1.,
        "minimum_informative_variants": 1, "consensus_threshold": .99,
        "reason": "known-forward reference fixture",
    })
    monkeypatch.setattr(service, "preflight_harmonisation_resources", lambda *_a, **_k: (resource_maps, summary))
    if failure_stage == "build":
        monkeypatch.setattr(service, "infer_genome_build", lambda *_a, **_k: {
            "inferred_build": "Ambiguous", "input_variants": 4, "testable_variants": 0,
            "untestable_variants": 4, "ambiguous_reason": "no informative build matches",
        })
    if failure_stage == "resources":
        def resources_fail(*_args, **_kwargs):
            raise service.ResourcePreflightError([{
                "resource": "FASTA", "chromosomes": ["1"],
                "path": str(tmp_path / "missing.fa"), "problem": "missing fixture reference",
            }])
        monkeypatch.setattr(service, "preflight_harmonisation_resources", resources_fail)
    if failure_stage == "replacement":
        def replacement_fail(*_args, **_kwargs):
            raise service.PipelineError("replacement reference fixture failed")
        monkeypatch.setattr(service, "_activate_eaf_replacement_resources", replacement_fail)
    if failure_stage == "staging":
        def staging_fail(*_args, **_kwargs):
            raise service.ExternalReferenceStagingError("staging fixture failure")
        monkeypatch.setattr(service, "stage_shared_external_reference_files", staging_fail)
    if failure_stage == "partition":
        def partition_fail(*_args, **_kwargs):
            raise OSError("partition fixture failure")
        monkeypatch.setattr(service, "write_chromosome_partitions", partition_fail)
    if failure_stage == "chromosome_set":
        from postgwas.modules.harmonisation.chromosome_partition import ChromosomePartitions
        writer = service.write_chromosome_partitions
        def mismatched_partitions(*args, **kwargs):
            parts = writer(*args, **kwargs)
            return ChromosomePartitions({"2": parts.paths["1"]}, {"2": parts.rows["1"]})
        monkeypatch.setattr(service, "write_chromosome_partitions", mismatched_partitions)
    if fail_frequency:
        from postgwas.modules.harmonisation.allele_frequency import StudyAlleleFrequencyError
        def fail(frame, columns, decisions, *_args, **_kwargs):
            raise StudyAlleleFrequencyError("reference fixture failure", study_decisions={
                **decisions, "eaf_reference_validation": {
                    "status": "failed", "comparable_variants": 3,
                    "minimum_overlap": 1000, "decision_reason": "insufficient_overlap",
                },
            })
        monkeypatch.setattr(service, "validate_study_allele_frequency", fail)
    with PipelineLogger(dataset_id, "dataset", str(tmp_path / "logs")) as logger:
        return service._prepare_dataset_for_chromosome_processing(
            sumstat_file=str(source), sample_column_dict=mapping,
            output_dir_path=tmp_path / "out", resource_folder=str(tmp_path),
            default_eaf_reference_source="fixture", default_comparison_af_file="fixture",
            dbsnp="fixture", resource_layout={}, output_layout=dict(module.output_layout.root),
            gwas2vcf_input=module.gwas2vcf_input.model_dump(), executables={},
            vcf_config=module.vcf_processing.model_dump(), user_eaf_file=None,
            user_eaf_column=None, user_info_file=None, user_info_column=None,
            default_eaf_reference_column="EUR", default_comparison_af_column="EUR",
            build_reference_files={}, build_check_colmap={},
            default_eaf_colmap={"chr": "CHR", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"},
            external_eaf_colmap={}, external_info_colmap={},
            external_reference_staging=module.external_reference_staging.model_dump(),
            policies=default_policies(), logger=logger, input_line_count=4,
        )


def test_resolved_report_and_manifest_evidence_follow_real_af_decision(tmp_path, monkeypatch, capsys):
    prepared = _prepare(tmp_path, monkeypatch)
    screen = capsys.readouterr().out
    assert screen.count("Study-wide decisions and evidence") == 1
    assert "Not required" in screen
    assert "Forward" in screen or "forward" in screen
    for key in ("effect_evidence", "pvalue_evidence", "beta_z_sign_consistency"):
        assert prepared.dataset_study_decisions[key] == prepared.study_decisions[key]
    assert prepared.dataset_study_decisions["effect_type_matches_declaration"] is True
    assert prepared.dataset_study_decisions["pvalue_type_matches_declaration"] is True
    assert prepared.dataset_study_decisions["se_scale_matches_declaration"] is None
    assert prepared.dataset_study_decisions["declaration_mismatches"] == []
    assert prepared.dataset_study_decisions["strand_consensus"]["minimum_informative_variants"] == 1
    partition = pl.read_parquet(prepared.chromosome_files["1"])
    assert partition["AF"].to_list() == [.1, .2, .7, .8]
    assert partition["BETA"].to_list() == [-.1, .1, .2, -.2]
    log = next((tmp_path / "logs").glob("*dataset.log")).read_text()
    assert log.index("Study-wide decisions and evidence") < log.index("Study EAF alignment")
    assert "Declared study EAF retained" in log
    assert log.index("Selected build") < log.index("Prepare chromosome files")
    assert log.index("Imputation-quality score") < log.index("typed Parquet chromosome work")
    assert screen.count("Selected build") == 1
    assert "Chromosome 1 build evidence" not in screen
    assert "Imputation-quality score" in screen.split("Study-wide decisions and evidence", 1)[1]
    assert prepared.study_decisions["info_score_type"] == "standard_info"
    assert prepared.genome_build_info["per_chromosome"]["1"]["matches"]["GRCh37"] == 4


def test_af_failure_renders_known_evidence_before_propagating(tmp_path, monkeypatch, capsys):
    from postgwas.modules.harmonisation.allele_frequency import StudyAlleleFrequencyError
    with pytest.raises(StudyAlleleFrequencyError, match="reference fixture failure"):
        _prepare(tmp_path, monkeypatch, fail_frequency=True)
    screen = capsys.readouterr().out
    assert screen.count("Study-wide decisions and evidence") == 1
    assert "insufficient_overlap" in screen or "insufficient overlap" in screen.lower()
    assert "reference fixture failure" in screen
    assert not list((tmp_path / "out").glob("*chr*.parquet"))


def test_failed_manifest_keeps_existing_measured_study_evidence(tmp_path):
    from postgwas.modules.harmonisation.allele_frequency import StudyAlleleFrequencyError
    error = StudyAlleleFrequencyError("insufficient overlap", study_decisions={
        "effect_type": "beta", "eaf_reference_validation": {
            "status": "failed", "comparable_variants": 3,
        },
    })
    error.genome_build_info = {"inferred_build": "GRCh37", "matches": {"GRCh37": 4}}
    path = tmp_path / "manifest.json"
    assert service._finalise_failed_run_manifest(
        path, {"status": "RUNNING"}, error, time.time(),
        SimpleNamespace(error=lambda *_args: None),
    )
    manifest = json.loads(path.read_text())
    assert manifest["status"] == "FAILED"
    assert manifest["failure"]["message"] == "insufficient overlap"
    assert manifest["dataset"]["study_decisions"] == error.study_decisions
    assert manifest["dataset"]["genome_build"] == error.genome_build_info


@pytest.mark.parametrize("failure_stage", ["build", "resources", "replacement"])
def test_preflight_failure_renders_and_preserves_completed_build_evidence(
    tmp_path, monkeypatch, capsys, failure_stage,
):
    with pytest.raises(Exception) as caught:
        _prepare(tmp_path, monkeypatch, failure_stage=failure_stage)
    screen = capsys.readouterr().out
    assert screen.count("Study-wide decisions and evidence") == 1
    assert caught.value.genome_build_info["input_variants"] == 4
    assert caught.value.genome_build_info["inferred_build"] == (
        "Ambiguous" if failure_stage == "build" else "GRCh37"
    )
    assert "Dataset stopped" in screen
    assert not list((tmp_path / "out").glob("*chr*.parquet"))


def test_report_reuses_existing_file_numbers_without_source_reads(tmp_path, monkeypatch):
    from postgwas.core.input_validation import InputValidationSession, record_file_validation
    from postgwas.core.validation_reporting import FileValidationDisplay
    paths = [tmp_path / "one" / "reference.tsv", tmp_path / "two" / "reference.tsv"]
    with InputValidationSession() as session:
        display = FileValidationDisplay(session, load_configuration())
        for path in paths:
            record_file_validation(path, "reference", checks=("schema",), status="passed")
        assert display.file_reference(str(paths[0])) == "File 1"
        assert display.file_reference(str(paths[1])) == "File 2"
        monkeypatch.setattr(Path, "open", lambda *_a, **_k: pytest.fail("report read a reference"))
        text = service._study_decisions_block({
            "eaf_column": "AF", "eaf_is_maf": True,
            "eaf_reference_validation": {"status": "passed", "comparable_variants": 2},
        }, genome_build_info={"inferred_build": "GRCh37"},
            build_reference_files={"GRCh37": str(paths[0])},
            resource_maps={"1": {"default_eaf_file": str(paths[1]), "default_eaf_reference_column": "EUR"}},
        )
    assert "File 1" in text and "File 2" in text
    assert str(paths[0]) not in text and str(paths[1]) not in text


@pytest.mark.parametrize("failure_stage,reason", [
    ("info", "INFO validation stopped"),
    ("staging", "staging fixture failure"),
    ("partition", "partition fixture failure"),
    ("chromosome_set", "different chromosome set"),
])
def test_late_preparation_failure_has_one_terminal_report_with_known_evidence(
        tmp_path, monkeypatch, capsys, failure_stage, reason):
    with pytest.raises(Exception, match=reason) as caught:
        _prepare(tmp_path, monkeypatch, failure_stage=failure_stage)
    screen = capsys.readouterr().out
    assert screen.count("Study-wide decisions and evidence") == 1
    assert screen.count("Selected build") == 1
    assert "Chromosome 1 build evidence" not in screen
    report = " ".join(screen.split()).split("Study-wide decisions and evidence", 1)[1]
    assert "Dataset stopped" in report and reason in report
    assert caught.value.study_decisions["effect_type"] == "beta"
    assert caught.value.study_decisions["pvalue_type"] == "raw"
    assert caught.value.genome_build_info["matches"]["GRCh37"] == 4
    assert "Final analysis completed" not in report
    if failure_stage != "info":
        assert caught.value.study_decisions["info_score_type"] == "standard_info"
    else:
        assert "info_score_type" not in caught.value.study_decisions


@pytest.mark.parametrize("failure", ["external_af", "replacement"])
def test_real_late_af_failure_does_not_replay_pending_study_report(tmp_path, monkeypatch, capsys, failure):
    if failure == "external_af":
        from test_harmonisation_external_af_preflight import (
            test_real_service_missing_native_af_enters_global_preparation_and_fails_before_workers,
        )
        test_real_service_missing_native_af_enters_global_preparation_and_fails_before_workers(
            tmp_path, monkeypatch, capsys, "inconclusive")
    else:
        from test_harmonisation_unified_frequency_policy import (
            test_service_activates_and_stages_external_maf_replacement_before_workers,
        )
        test_service_activates_and_stages_external_maf_replacement_before_workers(tmp_path, monkeypatch, True)
    screen = capsys.readouterr().out
    assert screen.count("Study-wide decisions and evidence") == 1
    assert screen.count("Selected build") == 1
    report = " ".join(screen.split()).split("Study-wide decisions and evidence", 1)[1]
    assert "Dataset stopped" in report
    assert "Effect type" in report and "P-value type" in report
    assert "accepted for assignment" not in report
    if failure == "replacement":
        assert "replacement frequency maf like" in report
        assert "Replacement distribution" in report
    else:
        assert "both rules failed" in report


def test_automatic_inference_notices_belong_to_single_orchestrated_report(tmp_path, monkeypatch, capsys):
    prepared = _prepare(tmp_path, monkeypatch, automatic_inference=True)
    screen = capsys.readouterr().out
    assert screen.count("Study-wide decisions and evidence") == 1
    assert "Effect type automatically inferred" not in screen
    assert "P-value type automatically inferred" not in screen
    report = " ".join(screen.split()).split("Study-wide decisions and evidence", 1)[1]
    assert "warning" in report.lower()
    assert "effect_type" in report and "pvalue.type" in report
    assert prepared.study_decisions["effect_type_source"] == "detector"
    assert prepared.study_decisions["pvalue_type_source"] == "detector"
    assert "AUTOMATIC EFFECT-TYPE INFERENCE" in prepared.study_decisions["effect_type_inference_warning"]
    assert "AUTOMATIC P-VALUE-TYPE INFERENCE" in prepared.study_decisions["pvalue_type_inference_warning"]


def test_direct_property_notices_remain_default_and_deferral_keeps_scientific_decisions(capsys):
    frame = pl.DataFrame({"BETA": [-.1, .1, .2, -.2], "P": [.2, .3, .4, .5]})
    columns = {"beta_or_col": "BETA", "pval_col": "P"}
    direct = resolve_study_properties(frame, columns)
    notice = capsys.readouterr().out
    assert notice.count("Effect type automatically inferred") == 1
    assert notice.count("P-value type automatically inferred") == 1
    deferred = resolve_study_properties(frame, columns, report_inference_warnings=False)
    assert capsys.readouterr().out == ""
    assert deferred == direct
    assert frame["BETA"].to_list() == [-.1, .1, .2, -.2]
    assert frame["P"].to_list() == [.2, .3, .4, .5]


def test_fatal_declaration_mismatch_is_immediate_even_when_routine_notices_deferred(capsys):
    frame = pl.DataFrame({"BETA": [-.1, .1, .2, -.2]})
    with pytest.raises(StudyPropertyError, match="DECLARATION MISMATCH") as caught:
        resolve_study_properties(frame, {"beta_or_col": "BETA", "declared_effect_type": "odds_ratio"},
            policies=default_policies().with_overrides({"validation.declaration_mismatch_action": "fail"}),
            report_inference_warnings=False)
    assert "DECLARATION MISMATCH" in capsys.readouterr().out
    assert caught.value.study_decisions["effect_type"] == "odds_ratio"
    assert caught.value.study_decisions["effect_type_matches_declaration"] is False


def _two_sided_z_for_lp(lp):
    return float(normal_z_magnitude_from_ln_p([-lp * math.log(10)], tail=2)[0])


def _study_z_p_policies(**overrides):
    return default_policies().with_overrides({
        "validation.study_z_p_batch_rows": 3,
        "validation.study_z_p_minimum_pairs": 1,
        **overrides,
    })


def test_study_qc_keeps_source_values_and_distinguishes_exact_boundaries(tmp_path):
    lp = [200., 250., 251., 280., 281., 400.]
    raw = ["1e-200", "1e-250", "1e-251", "1e-280", "1e-281", "1e-400"]
    z = [_two_sided_z_for_lp(value) for value in lp]
    original = pl.DataFrame({
        "P": [*raw, "0.0", "0.05", None, "not_a_p"],
        "Z": [*z, 2., None, 2., 2.],
        "BETA": [*(x / 10 for x in z), .2, .2, .2, .2],
        "SE": [.1] * 10,
    })
    mapping = {
        "pval_col": "P", "imp_z_col": "Z", "beta_or_col": "BETA", "se_col": "SE",
        "declared_pvalue_type": "raw", "declared_effect_type": "beta",
    }
    baseline = original.clone()
    with PipelineLogger("study", "dataset", str(tmp_path)) as logger:
        decisions = resolve_study_properties(original, mapping, policies=_study_z_p_policies(), logger=logger)
    result = decisions["study_z_p_agreement"]
    assert original.equals(baseline)
    assert {key: result[key] for key in (
        "reported_zero", "missing_pvalue", "invalid_pvalue", "supplied_z_pairs", "effect_se_pairs",
    )} == {
        "reported_zero": 1, "missing_pvalue": 1, "invalid_pvalue": 1,
        "supplied_z_pairs": 6, "effect_se_pairs": 1,
    }
    assert [band["compared"] for band in result["bands"]] == [7, 6, 4, 2]
    assert all(band["discordant"] == 0 for band in result["bands"])
    assert any("study_z_p_agreement" in path.read_text() for path in Path(tmp_path).glob("*.log"))
    screen = render_study_decisions(decisions, only=("Study-wide Z–P agreement",))
    assert "Study-wide Z–P agreement" in screen
    assert "LP > 280" in screen and "0 / 2 disagreed" in screen
    html = render_dataset_report({"dataset_id": "study"}, {"dataset": {"study_decisions": decisions}})
    assert "Study-wide Z–P agreement" in html and "95th percentile absolute gap (LP)" in html


def test_qc_uses_supplied_z_preferentially_and_reports_independent_se_cross_check():
    frame = pl.DataFrame({
        "P": ["1.342", "1.342", "0", None],
        "Z": [5., None, 0., 1.],
        "OR": [math.exp(.2), math.exp(.2), 1., None],
        "SE": [.1, .1, .1, .1],
    })
    report = assess_study_z_p(
        frame, {"pval_col": "P", "imp_z_col": "Z", "beta_or_col": "OR", "se_col": "SE"},
        {"pvalue_type": "neglog10", "effect_type": "odds_ratio", "se_scale": "log_odds"},
        _study_z_p_policies(**{"validation.study_z_p_minimum_pairs": 2}),
    )
    assert report["reported_zero"] == 0
    assert report["supplied_z_pairs"] == 2 and report["effect_se_pairs"] == 1
    assert report["z_beta_se_compared"] == 2 and report["z_beta_se_discordant"] == 1
    assert report["bands"][0]["discordant"] == 1 and report["status"] == "discordant"
    assert report["bands"][1]["status"] == "no_pairs"


def test_configured_bands_are_ordered_and_one_sided_input_is_reported_as_unsupported():
    with pytest.raises(PolicyError, match="study_z_p_strongest_lp"):
        _study_z_p_policies(**{"validation.study_z_p_strongest_lp": 290.})
    with pytest.raises(PolicyError, match="study_z_p_batch_rows"):
        _study_z_p_policies(**{"validation.study_z_p_batch_rows": 2.5})
    result = assess_study_z_p(
        pl.DataFrame({"P": ["0.05"], "Z": [1.96]}),
        {"pval_col": "P", "imp_z_col": "Z"}, {"pvalue_type": "raw"},
        _study_z_p_policies(**{"pvalue.se_tail": 1}),
    )
    assert result["status"] == "unsupported_test"


def _zero_p_study(missing_z=1):
    positive_z = [_two_sided_z_for_lp(320)] * (99 - missing_z) + [None] * missing_z
    return pl.DataFrame({
        SOURCE_INPUT_ROW_COLUMN: list(range(1, 106)),
        "P": ["1e-320"] * 99 + ["0.0", "0", "0.00", "0", "0", "1e-400"],
        "Z": [*positive_z, _two_sided_z_for_lp(270), _two_sided_z_for_lp(340),
              _two_sided_z_for_lp(290), None, 5., _two_sided_z_for_lp(400)],
        "BETA": [None] * 101 + [-1.0, None, None, None],
        "SE": [None] * 101 + [0.1, None, None, None],
    })


def _zero_p_harmonise(frame, **overrides):
    policies = _study_z_p_policies(**{
        "validation.study_z_p_recovery_agreement_fraction": 0.99,
        **overrides,
    })
    mapping = dict(pval_col="P", imp_z_col="Z", beta_or_col="BETA", se_col="SE")
    decisions = resolve_study_properties(frame, {
        **mapping, "declared_effect_type": "beta", "declared_pvalue_type": "raw",
    }, policies=policies)
    harmonised, qc, columns = harmonise_p_values(
        "1", frame, mapping, decision=decisions, policies=policies,
    )
    return harmonised, qc, columns, decisions, policies


def test_recovery_includes_missing_pairs_in_denominator_and_replays_for_validation():
    frame = _zero_p_study()
    result, qc, columns, decisions, policies = _zero_p_harmonise(frame)
    overall = decisions["study_z_p_agreement"]["bands"][0]
    assert overall["valid_positive_p"] == 100
    assert overall["recovery"]["within_tolerance"] == 99
    assert overall["recovery"]["unavailable"] == 1
    assert qc["zero_p_reported"] == 5
    assert qc["zero_p_recovered"] == 2
    assert qc["zero_p_recovered_capped"] == 1
    assert qc["zero_p_rejection_reasons"] == {
        "zero_p_conflicting_statistics": 1, "zero_p_no_usable_z": 1,
        "zero_p_insufficient_evidence": 1,
    }
    expected = result.filter(pl.col(SOURCE_INPUT_ROW_COLUMN) >= 100).select(
        (-pl.col(columns["pvalue_log_col"]) / math.log(10)).alias("lp")
    )["lp"].to_list()
    assert expected == pytest.approx([270., 307., 400.])
    audit_input = frame.rename({
        SOURCE_INPUT_ROW_COLUMN: "input_row", "P": "input_p_source", "Z": "input_z_supplied",
        "BETA": "input_beta", "SE": "input_se",
    })
    replayed = _attach_harmonised_p_values(audit_input, "raw", policies, decisions)
    assert replayed.filter(pl.col("input_row") >= 100).drop_nulls("input_lp")[
        "input_lp"
    ].to_list() == pytest.approx(expected)
    assert replayed.filter(pl.col("input_row") >= 100)["input_lp"].null_count() == 3


@pytest.mark.parametrize(("action", "recovered", "capped", "rejected"), [
    ("recover", 0, 0, 5), ("reject", 0, 0, 5), ("force-cap", 0, 5, 0),
])
def test_zero_modes_with_insufficient_agreement(action, recovered, capped, rejected):
    result, qc, columns, _, _ = _zero_p_harmonise(
        _zero_p_study(missing_z=2),
        **{"pvalue.zero_action": action, "pvalue.clip_low": 1e-275},
    )
    assert (qc["zero_p_recovered"], qc["zero_p_force_capped"], qc["zero_p_rejected"]) == (
        recovered, capped, rejected,
    )
    if action == "recover":
        assert qc["zero_p_rejection_reasons"]["zero_p_low_agreement"] == 3
    if action == "force-cap":
        corrected = result.filter(pl.col(SOURCE_INPUT_ROW_COLUMN).is_between(100, 104))
        assert corrected[columns["pval_col"]].to_list() == [1e-275] * 5


def test_configured_reporting_limit_checks_uncapped_estimate():
    _, qc, _, _, _ = _zero_p_harmonise(
        _zero_p_study(),
        **{"pvalue.zero_reported_max_p": 1e-310},
    )
    assert qc["zero_p_recovered"] == 1
    assert qc["zero_p_recovered_capped"] == 1
    assert qc["zero_p_rejection_reasons"]["zero_p_reporting_limit"] == 2


def test_zero_p_recovery_distinguishes_magnitude_beyond_validated_range():
    frame = pl.DataFrame({
        SOURCE_INPUT_ROW_COLUMN: [1, 2, 3],
        "P": ["1e-285", "0", "0"],
        "Z": [_two_sided_z_for_lp(lp) for lp in (285, 282, 290)],
        "BETA": [0.1, None, None],
        "SE": [None] * 3,
    })
    result, qc, columns, _, _ = _zero_p_harmonise(frame)
    assert result[SOURCE_INPUT_ROW_COLUMN].to_list() == [1, 2]
    assert result[columns["pvalue_log_col"]][-1] / -math.log(10) == pytest.approx(282)
    assert qc["zero_p_rejection_reasons"] == {"zero_p_unsupported_magnitude": 1}


def test_one_sided_zero_p_recovery_reports_unsupported_test():
    result, qc, _, decisions, _ = _zero_p_harmonise(_zero_p_study(), **{"pvalue.se_tail": 1})
    assert decisions["study_z_p_agreement"]["status"] == "unsupported_test"
    assert result[SOURCE_INPUT_ROW_COLUMN].to_list() == [*range(1, 100), 105]
    assert qc["zero_p_recovered"] == 0
    assert qc["zero_p_rejection_reasons"] == {
        "zero_p_test_unsupported": 3,
        "zero_p_conflicting_statistics": 1,
        "zero_p_no_usable_z": 1,
    }


def test_zero_p_help_and_cli_overrides_use_the_public_options():
    parser = get_harmonisation_parser()
    help_text = parser.format_help()
    for option in ("--zero-p-action", "--z-p-tolerance-log10", "--zero-p-min-agreement-percent"):
        assert option in help_text
    assert "--zero-p-se-action" not in help_text
    for flag in ("zero_p_action", "z_p_tolerance_log10", "zero_p_min_agreement_percent"):
        assert not hasattr(parser.parse_args([]), flag)
    assert parser.parse_args([
        "--zero-p-action", "recover", "--z-p-tolerance-log10", "0.5",
        "--zero-p-min-agreement-percent", "99.5",
    ]).zero_p_min_agreement_percent == 0.995
    for invalid in ("0", "100.01", "nan", "inf", "abc"):
        with pytest.raises(SystemExit):
            parser.parse_args(["--zero-p-min-agreement-percent", invalid])


def test_dual_source_positives_support_recovery_from_beta_and_se():
    frame = _zero_p_study(missing_z=0).with_columns(
        pl.when(pl.col(SOURCE_INPUT_ROW_COLUMN) <= 99)
        .then(pl.col("Z") * 0.1)
        .when(pl.col(SOURCE_INPUT_ROW_COLUMN) == 100)
        .then(pl.lit(_two_sided_z_for_lp(270) * 0.1))
        .otherwise(pl.col("BETA"))
        .alias("BETA"),
        pl.when(pl.col(SOURCE_INPUT_ROW_COLUMN) <= 100)
        .then(pl.lit(0.1))
        .otherwise(pl.col("SE"))
        .alias("SE"),
        pl.when(pl.col(SOURCE_INPUT_ROW_COLUMN) == 100)
        .then(None).otherwise(pl.col("Z")).alias("Z"),
    )
    result, qc, columns, decisions, _ = _zero_p_harmonise(frame)
    strongest = decisions["study_z_p_agreement"]["bands"][-1]
    assert strongest["recovery_by_source"]["beta_se"]["within_tolerance"] == 99
    assert qc["zero_p_recovered"] == 2
    recovered = result.filter(pl.col(SOURCE_INPUT_ROW_COLUMN) == 100)
    assert recovered[columns["pval_col"]].item() == pytest.approx(1e-270, abs=0, rel=1e-10)


def test_source_lp_zero_remains_p_one_even_with_zero_rejection():
    policies = _study_z_p_policies(**{"pvalue.zero_action": "reject"})
    frame = pl.DataFrame({"P": [0., 400.]})
    mapping = {"pval_col": "P", "declared_pvalue_type": "neglog10"}
    decisions = resolve_study_properties(frame, mapping, policies=policies)
    result, qc, columns = harmonise_p_values(
        "1", frame, mapping, policies=policies, decision=decisions,
    )
    assert qc.get("zero_p_rejected", 0) == 0
    assert result[columns["pval_col"]][0] == 1.
    assert result[columns["pvalue_exact_raw_col"]][1].lower() == "1e-400"


def test_positive_observation_at_the_export_ceiling_supports_recovery(tmp_path):
    frame = pl.DataFrame({
        "P": ["1e-307", "0"],
        "Z": [_two_sided_z_for_lp(307), _two_sided_z_for_lp(340)],
        SOURCE_INPUT_ROW_COLUMN: [10, 20],
    })
    mapping = {"pval_col": "P", "imp_z_col": "Z", "declared_pvalue_type": "raw"}
    policies = _study_z_p_policies()
    decisions = resolve_study_properties(frame, mapping, policies=policies)
    with PipelineLogger("zero-p", "dataset", str(tmp_path)) as logger:
        result, qc, columns = harmonise_p_values(
            "1", frame, mapping, policies=policies, decision=decisions, logger=logger,
        )
    assert qc["zero_p_recovered_capped"] == 1
    assert result[columns["pval_col"]].to_list() == [1e-307, 1e-307]
    recorded = "\n".join(path.read_text() for path in tmp_path.glob("*.log"))
    audit = [
        json.loads(line.split("zero_p_record ", 1)[1])
        for line in recorded.splitlines() if "zero_p_record " in line
    ]
    assert len(audit) == 1
    assert audit[0]["source_row"] == 20
    assert audit[0]["estimated_lp"] == pytest.approx(340.)
    assert audit[0]["exported_lp"] == 307.


@pytest.mark.parametrize("show_screen", [True, False])
def test_zero_p_summary_is_identical_in_screen_transcript_and_dataset_log(
    tmp_path, capfd, monkeypatch, show_screen,
):
    from postgwas.core.screen_logging import ScreenSettings, record_screen

    frame = _zero_p_study()
    _, _, _, decisions, policies = _zero_p_harmonise(frame)
    original = pl.concat([
        frame.select("P"),
        pl.DataFrame({"P": ["0e0", "-0", "0.01", "1e-400", None, "invalid"]}),
    ])
    decisions["input_zero_p_spellings"] = service.raw_zero_token_counts(original, "P")
    assert decisions["input_zero_p_spellings"] == {"-0": 1, "0": 3, "0.0": 1, "0.00": 1, "0e0": 1}

    columns = dict(pval_col="P", imp_z_col="Z", beta_or_col="BETA", se_col="SE")
    with PipelineLogger("study", "1", str(tmp_path)) as worker:
        harmonise_p_values("1", frame, columns, decision=decisions, policies=policies, logger=worker)
        summary = {**worker.summary(), "attempt": 2}

    screen_log = tmp_path / "screen.log"
    # The recorder owns process stdout. Pytest's capture stream points at
    # a duplicate descriptor, so give this preview the public stream path.
    with os.fdopen(1, "w", encoding="utf-8", closefd=False) as stdout, monkeypatch.context() as patch:
        patch.setattr(service.sys, "stdout", stdout)
        with PipelineLogger("study", "dataset", str(tmp_path), level="WARNING") as logger:
            with record_screen(ScreenSettings(show_screen=show_screen, log_file=screen_log)):
                audit = service._publish_zero_p_recovery(
                    logger, decisions, {"1": summary}, {"1": 2}, policies,
                )
    terminal = capfd.readouterr().out
    transcript = screen_log.read_text()
    canonical = (tmp_path / "study_dataset.log").read_text()
    title = "Reported zero P-value recovery"
    assert (title in terminal) is show_screen
    assert transcript.count(title) == canonical.count(title) == 1
    display_fields = [line for line in transcript.splitlines() if "🔹" in line]
    assert len(display_fields) == 13
    assert len({line.index(" : ") for line in display_fields}) == 1
    canonical_fields = [line for line in canonical.splitlines() if "🔹" in line]
    assert len(canonical_fields) == len(display_fields)
    assert all(logged.endswith(displayed) for logged, displayed in zip(canonical_fields, display_fields))
    assert audit["input_zero_total"] == 7
    assert audit["removed_before_recovery"] == audit["zero_p_recovered"] == 2
    assert audit["zero_p_reported"] == 5
    assert audit["zero_p_recovered_capped"] == 1
    assert audit["zero_p_rejected"] == 3
    audit_line = next(line for line in canonical.splitlines() if "zero_p_recovery_summary " in line)
    assert json.loads(audit_line.split("zero_p_recovery_summary ", 1)[1]) == audit
    worker_log = (tmp_path / "study_chr1.log").read_text()
    assert '"source_p": "0.0"' in worker_log
    assert '"statistic_source": "supplied_z"' in worker_log


def test_zero_p_report_does_not_treat_unrecorded_retry_as_a_filter(tmp_path, capsys):
    _, qc, _, decisions, policies = _zero_p_harmonise(_zero_p_study())
    decisions["input_zero_p_spellings"] = {"0": 5}
    summary = {"attempt": 1, "stage_qc": {"pval_detection_and_conversion_qc": qc}}
    with PipelineLogger("retry", "dataset", str(tmp_path)) as logger:
        audit = service._publish_zero_p_recovery(
            logger, decisions, {"1": summary, "2": summary}, {"1": 2, "2": 1}, policies,
        )
    assert audit["missing_chromosomes"] == ["1"]
    assert audit["removed_before_recovery"] is None
    assert audit["zero_p_reported"] == qc["zero_p_reported"]
    assert audit["rejection_reasons"] == qc["zero_p_rejection_reasons"]
    assert "1 / 2 chromosomes" in capsys.readouterr().out


def test_preparation_counts_literal_zero_on_input_row_removed_before_qc(tmp_path, monkeypatch):
    prepared = _prepare(tmp_path, monkeypatch, zero_p_fixture=True)
    assert prepared.study_decisions["input_zero_p_spellings"] == {"0.0": 1, "0.00": 1}
    assert prepared.study_decisions["study_z_p_agreement"]["reported_zero"] == 1
    assert prepared.ready_variants == 3


@pytest.mark.parametrize(("overrides", "expected_p", "floored"), [
    ({}, ["1e-300", "1e-307", "1e-307", "1e-307", "1e-307"], 3),
    ({"pvalue.raw_p_floor": 1e-306}, ["1e-300", "1e-306", "1e-306", "1e-306", "1e-306"], 4),
    ({"pvalue.raw_p_output_action": "preserve"}, None, 0),
])
def test_raw_p_side_output_uses_validated_inputs_and_keeps_vcf_lp(
    tmp_path, overrides, expected_p, floored,
):
    from decimal import localcontext
    import csv
    import gzip

    from postgwas.modules.harmonisation.adapters.gwas2vcf.pvalue_handler import PvalueHandler
    from postgwas.modules.harmonisation.cleanup import finalise_harmonisation_outputs
    from postgwas.modules.harmonisation.gwas2vcf_export import export_gwas2vcf_input

    config = load_configuration().modules.harmonisation
    layout = config.output_layout.root
    adapter = config.gwas2vcf_input.model_dump()
    policies = default_policies().with_overrides(overrides)
    expected_tokens = []
    adapter_lp = []
    for chrom, scale, tokens in (
        ("1", "raw", ["1e-300", "1e-307", "1.2e-323", "1e-350"]),
        ("2", "neglog10", ["323.2"]),
    ):
        columns = {
            "chr_col": "CHR", "pos_col": "BP", "snp_id_col": "SNP",
            "ea_col": "A1", "oa_col": "A2", "eaf_col": "EAF",
            "beta_col": "BETA", "se_col": "SE", "imp_z_col": "Z",
            "pval_col": "P", "ncontrol_col": "N", "neff_col": "NEFF",
        }
        frame = pl.DataFrame({"P": tokens}).with_columns(
            pl.int_range(1, pl.len() + 1).alias("BP"),
            pl.lit(chrom).alias("CHR"), pl.lit("rs1").alias("SNP"),
            pl.lit("G").alias("A1"), pl.lit("A").alias("A2"),
            pl.lit(.2).alias("EAF"), pl.lit(.1).alias("BETA"),
            pl.lit(.05).alias("SE"), pl.lit(2.).alias("Z"),
            pl.lit(1000).alias("N"), pl.lit(1000).alias("NEFF"),
            pl.lit("forward").alias("strand_action"),
        )
        adjusted, _, columns = harmonise_p_values("1", frame, columns, decision=scale)
        export_gwas2vcf_input(
            adjusted, columns, str(tmp_path), "study", chrom, genome_build="GRCh37",
            layout=layout, input_config=adapter,
        )
        with (tmp_path / layout["adapter_input"].format(dataset_id="study", chromosome=chrom)).open(
            newline="", encoding="utf-8"
        ) as source:
            raw = [row["PVAL"] for row in csv.DictReader(source, delimiter=adapter["delimiter"])]
        expected_tokens.extend(raw)
        with localcontext():
            handler = PvalueHandler()
            adapter_lp.extend(handler.neg_log_of_decimal(handler.parse_string(p)) for p in raw)

    outputs = finalise_harmonisation_outputs(
        str(tmp_path), "study", layout, adapter["delimiter"], ["1", "2"], {"1": 4, "2": 1},
        threads=1, compression_executable=None, policies=policies,
    )
    result = outputs["raw_p_output"]
    assert result["rows"] == 5 and result["floored"] == floored
    assert result["action"] == overrides.get("pvalue.raw_p_output_action", "floor")
    with gzip.open(result["path"], "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter=adapter["delimiter"]))
    assert [row["PVAL"] for row in rows] == (expected_tokens if expected_p is None else expected_p)
    assert [row["CHR"] for row in rows] == ["1", "1", "1", "1", "2"]
    assert expected_tokens[2:4] == ["1.2e-323", "1e-350"]
    assert adapter_lp == pytest.approx([300., 307., 322.92081875, 350., 323.2], abs=1e-6)
    for chrom, expected in (("1", expected_tokens[:4]), ("2", expected_tokens[4:])):
        source_name = Path(layout["adapter_input"].format(dataset_id="study", chromosome=chrom)).name
        archive = tmp_path / layout["adapter_input_archive"].format(dataset_id="study") / f"{source_name}.gz"
        with gzip.open(archive, "rt", encoding="utf-8", newline="") as handle:
            assert [row["PVAL"] for row in csv.DictReader(handle, delimiter=adapter["delimiter"])] == expected


@pytest.mark.parametrize("use_pigz", [True, False])
def test_archive_compression_replaces_stale_archive_without_prompt(tmp_path, capsys, use_pigz):
    from shutil import which

    from postgwas.modules.harmonisation.cleanup import _compress

    pigz = which("pigz") if use_pigz else None
    if use_pigz and pigz is None:
        pytest.skip("pigz is needed to exercise the native compressor")
    current = tmp_path / "study_chr13_vcf_input.tsv"
    target = current.with_suffix(".tsv.gz")
    current.write_bytes(b"SNP\tP\nrs1\t0.42\n")
    target.write_bytes(gzip.compress(b"old run\n"))
    unrelated = tmp_path / "other_study_chr13_vcf_input.tsv.gz"
    unrelated.write_bytes(gzip.compress(b"another study\n"))

    assert _compress([current], 1, executable=pigz) == [target]
    assert gzip.decompress(target.read_bytes()) == b"SNP\tP\nrs1\t0.42\n"
    assert gzip.decompress(unrelated.read_bytes()) == b"another study\n"
    assert not current.exists()
    assert set(tmp_path.iterdir()) == {target, unrelated}
    assert "Found 1 previous GWAS-to-VCF archive" in capsys.readouterr().out


def test_archive_compression_preserves_sources_on_validation_failure(tmp_path, monkeypatch):
    from postgwas.modules.harmonisation import cleanup

    current = tmp_path / "study_chr13_vcf_input.tsv"
    target = current.with_suffix(".tsv.gz")
    current.write_bytes(b"SNP\tP\nrs1\t0.42\n")
    previous = gzip.compress(b"old run\n")
    target.write_bytes(previous)

    def compress_incorrect_data(arguments, purpose, *, stdout_path, **kwargs):
        assert "-c" in arguments
        stdout_path.write_bytes(gzip.compress(b"incorrect data\n"))

    monkeypatch.setattr(cleanup, "resolve_executable", lambda executable, _label: executable)
    monkeypatch.setattr(cleanup, "run_checked_command", compress_incorrect_data)
    with pytest.raises(RuntimeError, match="differs from"):
        cleanup._compress([current], 1, executable="pigz")
    assert current.read_bytes() == b"SNP\tP\nrs1\t0.42\n"
    assert target.read_bytes() == previous
    assert set(tmp_path.iterdir()) == {current, target}


def test_archive_compression_refuses_symlink_destination(tmp_path):
    from postgwas.modules.harmonisation.cleanup import _compress

    current = tmp_path / "study_chr13_vcf_input.tsv"
    current.write_bytes(b"current input\n")
    protected = tmp_path / "protected.gz"
    protected.write_bytes(gzip.compress(b"protected\n"))
    target = current.with_suffix(".tsv.gz")
    target.symlink_to(protected)
    with pytest.raises(RuntimeError, match="Refusing to replace"):
        _compress([current], 1)
    assert current.is_file()
    assert target.is_symlink()
    assert gzip.decompress(protected.read_bytes()) == b"protected\n"


def test_raw_p_side_output_refuses_incomplete_rows_before_replacing_previous_file(tmp_path):
    from postgwas.modules.harmonisation.cleanup import _write_raw_p_output

    source = tmp_path / "chromosome.tsv"
    source.write_text("SNP\tPVAL\nrs1\t1e-350\n", encoding="utf-8")
    output = tmp_path / "compatibility.tsv.gz"
    output.write_bytes(b"previous output")
    with pytest.raises(RuntimeError, match="validated adapter input count is 2"):
        _write_raw_p_output(
            {"1": source}, output, {"pval_col": 1, "delimiter": "\t"}, {"1": 2},
            default_policies(),
        )
    assert output.read_bytes() == b"previous output"
    assert set(tmp_path.iterdir()) == {source, output}


@pytest.mark.parametrize(("case", "expected_status", "matched"), [
    ("complete", "success", 8),
    ("partial", "partial", 8),
    ("missing", "unavailable", None),
    ("unbalanced", "inconsistent", 8),
])
def test_terminal_and_flat_reports_reuse_final_strand_counts(
    tmp_path, monkeypatch, capsys, case, expected_status, matched,
):
    from postgwas.modules.harmonisation import cli, html_report, qc_reporting
    from postgwas.modules.harmonisation.sample_sheet import HarmonisationSampleSheetRow

    dataset = {
        "completed": ["1"],
        "failed": [],
        "chromosomes": {"1": {"status": "ok"}},
        "chromosome_summaries": {
            "1": {
                "stage_qc": {
                    "eaf_qc": {
                        "strand_orientation": {
                            "status": "success",
                            "initial_variants": 11,
                            "final_variants": 8 if case == "unbalanced" else 9,
                            "reference_file": "panel.tsv.gz",
                            "reference_population_column": "EUR",
                            "study_strand_consensus": "forward",
                            "actions": {
                                "forward": 4,
                                "forward_swapped": 2,
                                "reverse_complement": 1,
                                "reverse_complement_swapped": 1,
                                "reference_unmatched_retained": 1,
                            },
                            "reference_unmatched": 1,
                            "palindromic_ambiguous": 1,
                            "reference_ambiguous": 0,
                            "palindromic_resolution_counts": {"internal_eaf": 1},
                        },
                    },
                },
            },
        },
    }
    if case == "partial":
        dataset["chromosomes"]["2"] = {"status": "failed"}
        dataset["failed"] = ["2"]
    if case == "missing":
        dataset["chromosome_summaries"] = {}

    row = HarmonisationSampleSheetRow(
        dataset_id="study", input_file="/input/study.tsv",
        chromosome_column="CHR", position_column="POS", effect_allele_column="EA",
        other_allele_column="OA", effect_column="BETA", p_value_column="P",
        effect_allele_frequency_column="EAF", control_count=1000,
    )
    assessment = {
        "raw": {},
        "qc_passed": {},
        "sample_size_reference_quantile": 0.95,
        "field_labels": {
            "study_format_af": "FORMAT/AF",
            "imputation_format": "FORMAT/SI",
            "effective_sample_size_format": "FORMAT/NE",
            "external_info_af": "INFO/AF",
        },
    }
    monkeypatch.setattr(cli, "_read_qc_assessment_report", lambda *args, **kwargs: assessment)

    dataset["study_decisions"] = {"eaf_alignment": {
        "decision": "effect_allele_frequency", "column": "EAF",
        "panel": "ALFA", "populations": ["EUR"], "comparable_variants": 6,
        "minimum_overlap": 2, "declared_eaf_correlation": 0.99,
        "declared_eaf_mean_absolute_error": 0.015,
        "inverted_eaf_correlation": -0.99, "inverted_eaf_mean_absolute_error": 0.7,
    }}

    def reports(evidence):
        terminal = qc_reporting.harmonisation_qc_takeaway_lines(
            {}, assessment, genome_build_info={},
            study_decisions=dataset["study_decisions"],
            population_frequency={}, dataset_summary=evidence, merge_summary={},
            primary_outputs={}, final_status="PARTIAL",
        )
        flat_record = cli._run_summary_record(
            row, status="PARTIAL", manifest_path=tmp_path / "manifest.json",
            manifest={"dataset": evidence}, strand_reference_panel="panel",
            strand_reference_population="EUR", comparison_af_panel="panel",
            comparison_af_population="EUR",
        )
        return terminal, flat_record

    legacy_terminal, legacy_record = reports(dataset)
    assert legacy_record["strand_status"] == expected_status
    assert legacy_record["strand_matched"] == matched
    output = "\n".join(legacy_terminal)
    section = output.split("Study EAF alignment", 1)[1].split("\n\n", 1)[0]
    assert "Reported EAF vs reference" in section
    assert "1 − reported EAF vs reference" in section
    assert "Does EAF refer to the EA column?" in section
    assert "Palindromic SNP orientation (A/T, C/G)" in " ".join(section.split())
    manifest = {"dataset": dataset}
    dataset_html = html_report.render_dataset_report(legacy_record, manifest)
    run_html = html_report.render_run_report([legacy_record], {"study": manifest})
    for report in (dataset_html, run_html):
        assert "Study EAF alignment" in report
        assert "Reported EAF vs reference" in report
        assert "Does EAF refer to the EA column?" in report
        assert "Yes · the ALFA EUR comparison supports this" in report
        assert "Palindromic SNP orientation (A/T, C/G)" in report
        assert "Study EAF can be used when the SNP passes its orientation checks" in report
        assert "Variants matched to reference" in report
        assert qc_reporting.REFERENCE_ALLELE_MATCH_DEFINITION in report
    if case in ("complete", "partial"):
        assert "Variants matched to reference" in section
        assert qc_reporting.REFERENCE_ALLELE_MATCH_DEFINITION in " ".join(section.split())
        assert "Original effect allele matched ALT" in section and "5 / 8" in section
        assert "Original effect allele matched REF" in section and "3 / 8" in section
        assert "Original effect allele matched ALT</th><td>5 / 8" in dataset_html
        assert "Original effect allele matched REF</th><td>3 / 8" in dataset_html
        assert "Original effect allele matched ALT</td><td>5 / 8" in run_html
        assert "Original effect allele matched REF</td><td>3 / 8" in run_html
        if case == "partial":
            assert "1 / 2 (50.0000% of expected chromosomes)" in dataset_html
            assert "1 / 2 (50.0000% of expected chromosomes)" in run_html
        logger = PipelineLogger("study", "dataset", str(tmp_path))
        try:
            service._announce(logger, output)
        finally:
            logger.close()
        screen = " ".join(capsys.readouterr().out.split())
        assert "Study EAF alignment" in screen
        log = Path(logger.log_path).read_text(encoding="utf-8")
        assert "Study EAF alignment" in log and "Reported EAF vs reference" in log
        log_messages = " ".join(line.partition("] DS ")[2].strip() for line in log.splitlines())
        for text in (
            "Does EAF refer to the EA column?",
            "Yes · the ALFA EUR comparison supports this",
            "Palindromic SNP orientation (A/T, C/G)",
            "Study EAF can be used when the SNP passes its orientation checks",
        ):
            assert text in screen and text in log_messages
        assert qc_reporting.REFERENCE_ALLELE_MATCH_DEFINITION in log_messages
        assert "Original effect allele matched ALT" in log and "5 / 8" in log
        assert "Original effect allele matched REF" in log and "3 / 8" in log
    else:
        assert "Original effect allele" not in output
        assert "Original effect allele matched" not in dataset_html
        assert "Original effect allele matched" not in run_html
    summary = qc_reporting.summarise_strand_orientation(dataset)
    saved_dataset = json.loads(json.dumps({
        **dataset, qc_reporting.STRAND_ORIENTATION_SUMMARY_KEY: summary,
    }))

    def unexpected_aggregation(*args, **kwargs):
        pytest.fail("A report recalculated the saved strand-orientation summary")

    monkeypatch.setattr(qc_reporting, "summarise_strand_orientation", unexpected_aggregation)
    assert reports(saved_dataset) == (legacy_terminal, legacy_record)


def test_regenerated_qc_counts_appear_in_outcomes_and_pvalue_audit(tmp_path):
    import json
    from postgwas.modules.harmonisation.html_report import render_run_report

    thresholds = {"genome_wide": 5e-8, "suggestive": 1e-5, "nominal": 0.05}
    qc_path = tmp_path / "qc.json"
    qc_path.write_text(json.dumps({
        "genome_build": "GRCh38",
        "raw": {"num_records": 130, "num_snps": 125, "num_indels": 5},
        "qc_passed": {"num_records": 121, "num_snps": 121, "num_indels": 0},
        "qc_passed_pvalue_counts": {
            "thresholds": thresholds,
            "counts": {"snp": {"genome_wide": 17, "suggestive": 23, "nominal": 99}},
        },
    }), encoding="utf-8")
    manifest = {
        "qc_assessment": {"reports": {"json": qc_path.name}},
        "pvalue_stage_counts": {"thresholds": thresholds, "stages": {}},
    }
    record = {"dataset_id": "study", "manifest": str(tmp_path / "run_manifest.json")}
    html = render_run_report([record], {"study": manifest})
    top = html.split('<h3>P-value counts by stage</h3>', 1)
    assert "121 (96.80%)" in top[0] and "0 (0.00%)" in top[0]
    table = top[1].split("</table>", 1)[0]
    assert "VCF variants passed QC" in table
    assert '<td class="numeric">17</td>' in table
    assert '<td class="numeric">23</td>' in table
    assert ">99<" not in table and "P &lt; 0.05" not in table
    assert "report_context" not in manifest


def test_outcome_shares_population_cells_and_links_verified_significant_rows(tmp_path):
    import polars as pl
    from postgwas.modules.harmonisation.html_report import render_run_report
    from postgwas.modules.harmonisation.pvalue_stage_counts import count_pvalues

    thresholds = {"genome_wide": 5e-8, "suggestive": 1e-5, "nominal": 0.05}
    data = pl.DataFrame({
        "ID": ["threshold", "underflow", "suggestive", "boundary", "zero", "indel"],
        "EA": ["A", "A", "T", "T", "C", "CA"], "OA": ["G", "G", "G", "G", "G", "C"],
        "P": ["5e-8", "1e-400", "1e-6", "1e-5", "0", "1e-6"],
    })
    detail = tmp_path / "evidence" / "input.tsv"
    counts = count_pvalues(
        data, "P", thresholds, allele_columns=("EA", "OA"), detail_paths={"raw": detail},
    )["raw"]
    def population(r):
        return {
            "pearson_correlation": r, "mean_absolute_difference": 0.1,
            "inverted_mean_absolute_difference": 0.4,
        }
    manifest = {
        "pvalue_stage_counts": {"thresholds": thresholds, "stages": {"input": counts}},
        "population_frequency_qc": {
            "closest_population": "EUR", "comparable_variants": 200,
            "decision_thresholds": {"minimum_comparable_variants": 100},
            "populations": {"AFR": population(0.80), "SAS": population(0.9), "EUR": population(0.95)},
        },
    }
    report = tmp_path / "report.html"
    html = render_run_report([{"dataset_id": "study"}], {"study": manifest}, report_path=report)
    assert '<td rowspan="2">EUR (95.00%)</td><td rowspan="2">SAS (90.00%)</td>' in html
    assert 'href="report/pvalue/study/input/snp.genome_wide.1.html"' in html
    assert 'href="report/pvalue/study/input/snp.suggestive.1.html"' in html
    assert 'href="report/pvalue/study/input/indel.suggestive.1.html"' in html
    source = report.with_suffix("") / "pvalue/study/input/snp.suggestive.tsv"
    assert source.read_text().splitlines() == [
        "ID\tEA\tOA\tP", "threshold\tA\tG\t5e-8", "underflow\tA\tG\t1e-400", "suggestive\tT\tG\t1e-6",
    ]
    assert "The tables end at export to GWAS-to-VCF" not in html


def test_input_fields_show_combined_coordinates_once_and_keep_decisions_separate():
    from postgwas.modules.harmonisation.html_report import render_run_report

    def field(name, column):
        return {"field": name, "input_column": column}

    manifest = {
        "config": {"chr_pos_col": "LOCUS"},
        "dataset": {
            "field_completeness": {"fields": [field("chr", "LOCUS"), field("pos", "LOCUS"),
                                                field("beta", "OR"), field("se", "SE")]},
            "genome_build": {"inferred_build": "GRCh38", "testable_variants": 12},
            "study_decisions": {"effect_type": "odds_ratio", "strand": "forward", "pvalue_type": "raw"},
        },
    }
    report = render_run_report([{"dataset_id": "study"}], {"study": manifest})
    inputs = report.split("<h3>Input field checks</h3>", 1)[1].split("</table>", 1)[0]
    assert inputs.count("LOCUS") == 1
    assert "LOCUS → chromosome and position" in inputs
    assert "OR / SE" in inputs
    decisions = report.split('id="input-study-decisions"', 1)[1]
    headline, evidence = decisions.split("</table>", 1)
    assert "GRCh38" in headline and "OR converted to log odds" in headline
    assert "Genome-build testable variants" not in headline
    assert "Genome-build testable variants</td><td>12</td><td>—" in evidence


def test_study_decision_cells_link_to_strand_and_standard_error_evidence():
    from postgwas.modules.harmonisation.html_report import render_run_report

    manifest = {
        "dataset": {"study_decisions": {
            "strand_consensus": {
                "strand": "forward", "informative": 1200, "forward": 1194, "reverse": 6,
                "dominant_fraction": 0.995, "consensus_threshold": 0.99,
            },
            "pvalue_type": "raw",
            "pvalue_evidence": {
                "column": "P", "non_null": 1400, "min": 0.001, "max": 1.0, "above_threshold": 0,
                "detector_stats": {"detect_threshold": 1.05, "detect_min_count": 2, "detect_proportion": 0.001},
            },
            "se_scale": "log_odds",
            "se_scale_evidence": {
                "comparable_variants": 1400, "informative_variants": 120,
                "log_odds_agreement_fraction": 1.0, "raw_odds_ratio_agreement_fraction": 0.02,
            },
        }},
        "vcf_provenance": {"se_input_column": "STDERR", "se_input_scale": "Log-odds scale"},
    }
    html = render_run_report([{"dataset_id": "Study & test"}], {"Study & test": manifest})
    assert 'aria-label="Study &amp; test · Study strand">Forward</a>' in html
    assert 'aria-label="Study &amp; test · Standard-error scale">Log-odds scale</a>' in html
    assert '<th scope="col">Required cutoff</th>' in html
    assert "Dominant-strand share</td><td>99.50%</td><td>≥ 99.00%" in html
    assert "Input column</td><td>STDERR" in html
    p_target = html.split(' · P-value scale">Raw P</a>', 1)[0].rsplit('href="#', 1)[1].split('"', 1)[0]
    p_popup = html.split(f'<template id="{p_target}">', 1)[1].split("</template>", 1)[0]
    assert "Values above 1.05 for −log₁₀(P) detection</td><td>0 / 1,400</td><td>≥ 2" in p_popup
    assert "zero P-values" not in p_popup
    assert '<dialog id="study-decision-popup"' in html


def test_alignment_qc_coverage_uses_the_correct_stage_denominator():
    from postgwas.modules.harmonisation.html_report import _alignment_qc_rows

    counts = {
        "rows_out": {"value": 100, "complete": True},
        "final_eaf_null_rows": {"value": 10, "complete": True},
        "out_of_bound_eaf_count": {"value": 2, "complete": True},
    }
    rows = _alignment_qc_rows({}, {"counts": counts}, lambda record: record and record["value"])
    assert rows["Variants with EAF after alignment"] == "90 (90.00%)"
    assert rows["Variants missing EAF after alignment"] == "10 (10.00%)"
    assert rows["EAF values outside 0–1 at alignment QC"] == 2

    counts["final_eaf_null_rows"]["complete"] = False
    rows = _alignment_qc_rows({}, {"counts": counts}, lambda record: record and record["value"])
    assert rows["Variants with EAF after alignment"] is None
    assert rows["Variants missing EAF after alignment"] == 10


def test_run_report_orders_processing_production_and_final_qc():
    from postgwas.modules.harmonisation.html_report import render_run_report

    html = render_run_report([{"dataset_id": "study", "genome_build": "GRCh37"}], {})
    summary, production, qc = (
        html.index(f'id="{section}"') for section in ("pre-vcf-audit", "vcf-production", "vcf-qc")
    )
    assert summary < production < qc
    assert 'id="dataset-outcomes" data-postgwas-static-tables><h2>Dataset outcomes</h2>' in html
    navigation = html.split('aria-label="Report sections">', 1)[1].split("</nav>", 1)[0]
    for section in ("pre-vcf-audit", "vcf-production", "vcf-qc", "population-reference-review"):
        assert f'href="#{section}"' in navigation
        opening = html.split(f'id="{section}"', 1)[1].split("<summary>", 1)[0]
        assert opening.endswith('<details class="run-disclosure">')
    assert 'href="#pvalue-stage-losses"' not in navigation
    assert "chapter.open = true" in html
    se = html.index("08 · Standard error", summary)
    effect = html.index("10 · Effect estimates and P-value consistency", se)
    assert "Missing SE at final validation" in html[se:effect]
    assert "Missing SE at final validation" not in html[effect:production]
    assert 'id="vcf-production" data-postgwas-no-table-filters' in html
    assert 'id="vcf-qc" data-postgwas-no-table-filters' in html
    assert "Active QC conditions and rule results" in html[qc:]
    assert "Liftover · records rejected by the plugin" in html[production:qc]
    assert "Liftover · successfully lifted records removed by swap policy" in html[production:qc]
    assert html[production:qc].count("<table>") == 1
    assert "Processing stage and record status" in html[production:qc]
    assert "Source VCF normalisation · records retained" in html[production:qc]
    assert "VCF genome build assessed" in html[qc:]


def test_aligned_indels_with_different_original_alleles_are_retained():
    import math

    import polars as pl

    from postgwas.modules.harmonisation.policies import default_policies
    from postgwas.modules.harmonisation.summary_statistics_io import resolve_duplicate_variants

    frame = pl.DataFrame({
        "CHR": ["4", "4"], "POS": [66936911, 66936911],
        "EA": ["GATTT", "GATTT"], "OA": ["G", "G"],
        "BETA": [-math.log(0.98147), math.log(0.99491)],
        "SE": [0.0139, 0.0441], "P": [0.1777, 0.9079],
        "original_ea": ["G", "GATTT"], "original_oa": ["GATTT", "G"],
    }).with_columns(pl.struct("CHR", "POS", "original_ea", "original_oa").alias("original_key"))
    mapping = {
        "chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA",
        "beta_or_col": "BETA", "se_col": "SE", "pval_col": "P",
    }
    retained, report, counts = resolve_duplicate_variants(
        frame, mapping, policies=default_policies(), reference_aligned=True,
        original_allele_key="original_key",
    )
    assert retained.height == 2
    assert report.is_empty()
    assert counts["distinct_original_allele_rows_retained"] == 2


def test_removed_rows_drilldown_only_links_matching_evidence(tmp_path):
    from postgwas.modules.harmonisation.removal_drilldown import write_removal_drilldowns

    source = tmp_path / "rejected.tsv"
    source.write_text(
        "EA\tOA\tP\treject_step\treject_reason\n"
        "A\tAT\t0.01\t02 fix_chr_pos_allele\tconflicting_duplicate\n"
        "G\tGA\t0.02\t04 strand_orientation\tconflicting_duplicate\n",
        encoding="utf-8",
    )
    directory = tmp_path / "details"
    links = write_removal_drilldowns([source], directory, {
        0: ("input-duplicates", 2, ("conflicting_duplicate",), 1),
        1: ("all-removed", None, (), 2),
        2: ("bad-count", 4, (), 2),
    })
    assert set(links) == {0, 1}
    assert "0.01" in links[0].read_text()
    assert "0.02" not in links[0].read_text()
    assert "0.02" in links[1].read_text()
    assert "Download CSV" in links[0].read_text()
    assert (directory / "input-duplicates.csv").read_text().splitlines() == [
        "EA,OA,P,reject_step,reject_reason",
        "A,AT,0.01,02 fix_chr_pos_allele,conflicting_duplicate",
    ]
    assert not (directory / "bad-count.csv").exists()
    assert not (directory / "bad-count.1.html").exists()


def test_pre_vcf_removal_reasons_have_no_display_limit():
    from postgwas.modules.harmonisation.html_report import render_run_report

    reasons = {
        "conflicting_duplicate": 1, "non_standard_allele": 2, "info_missing": 3,
        "info_out_of_range": 4, "pval_null": 5, "zero_p_rejected": 0,
    }
    manifest = {"dataset": {"reject_counts": reasons}, "pvalue_stage_counts": {
        "thresholds": {"genome_wide": 5e-8, "suggestive": 1e-5, "nominal": 0.05},
    }}
    html = render_run_report([{"dataset_id": "study"}], {"study": manifest})
    detail = html.split("Removal reasons across pre-VCF steps", 1)[1].split("</details>", 1)[0]
    assert all(key.replace("_", " ").capitalize() in detail for key, value in reasons.items() if value)
    assert "Zero p rejected" not in detail
    assert html.count("<h3>P-value counts by stage</h3>") == 1
    assert "Additional P-value diagnostics" not in html


def test_normalisation_removal_evidence_preserves_removed_vcf_statistics(tmp_path):
    import csv
    import sys

    from postgwas.modules.harmonisation.normalisation_evidence import write_normalisation_removals

    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSTUDY\n"
    first = "1\t50\tkept\tA\tAT\t.\tPASS\t.\tES:SE:LP\t0.1:0.02:5\n"
    second = "1\t50\tremoved\tA\tAT\t.\tPASS\t.\tES:SE:LP\t0.3:0.04:7\n"
    all_records = [sys.executable, "-c", f"print({header + first + second!r}, end='')"]
    retained = [sys.executable, "-c", f"print({header + first!r}, end='')"]
    output = tmp_path / "removed.tsv"
    write_normalisation_removals(all_records, retained, output, 2, 1)
    with output.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert [row["decision"] for row in rows] == ["Retained", "Removed"]
    assert [row["ID"] for row in rows] == ["kept", "removed"]
    assert [row["STUDY"] for row in rows] == ["0.1:0.02:5", "0.3:0.04:7"]
    assert all(row["reject_reason"] == "normalisation_exact_duplicate" for row in rows)

    from postgwas.modules.harmonisation.removal_drilldown import write_removal_drilldowns
    links = write_removal_drilldowns([output], tmp_path / "details", {
        0: ("normalisation", 16, ("normalisation_exact_duplicate",), 1),
    })
    assert "Retained" in links[0].read_text()
    assert "Removed" in links[0].read_text()
    assert (tmp_path / "details" / "normalisation.csv").read_text().count("\n") == 3


def test_liftover_rejection_drilldown_preserves_vcf_fields(tmp_path):
    from postgwas.modules.harmonisation.removal_drilldown import write_liftover_rejection_drilldown

    source = tmp_path / "rejected.vcf"
    source.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tStudy\n"
        "1\t12\trs1\tA\tG\t.\tPASS\tAF=0.2\tES:SE\t0.1:0.02\n",
        encoding="utf-8",
    )
    assert write_liftover_rejection_drilldown(source, tmp_path / "bad-count", 2) is None
    page = write_liftover_rejection_drilldown(source, tmp_path / "details", 1)
    assert page is not None and "Download CSV" in page.read_text()
    csv_path = page.with_name("liftover-rejected.csv")
    assert "AF=0.2,ES:SE,0.1:0.02" in csv_path.read_text()


def test_outcome_qc_conditions_group_shared_rules_and_label_partial_evidence():
    from postgwas.modules.harmonisation.html_report import _outcome_qc_conditions

    def dataset(name, *conditions):
        return ({"dataset_id": name}, {"report_context": {"qc_assessment": {
            "genome_build": "GRCh37",
            "rules": [{"criterion": condition} for condition in conditions],
        }}})

    first, second = dataset("first", "INFO ≥ 0.7"), dataset("second", "INFO ≥ 0.7")
    common = _outcome_qc_conditions([first, second])
    assert common.count("<small>") == 1
    assert "VCF QC conditions (GRCh37)" in common
    varied = _outcome_qc_conditions([first, dataset("third", "INFO ≥ 0.8"), dataset("missing")])
    assert varied.count("<small>") == 2
    assert "GRCh37 · first" in varied and "GRCh37 · third" in varied
    assert "missing" not in varied


def test_final_vcf_qc_links_all_failed_rules_from_report_folder(tmp_path):
    import csv

    from postgwas.modules.harmonisation.html_report import render_run_report

    evidence = tmp_path / "assessment.csv"
    evidence.write_text(
        'CHROM,POS,REF,ALT,failed_qc_rules\n1,10,A,G,Allele frequency | Imputation quality\n',
        encoding="utf-8",
    )
    manifest = {"report_context": {"qc_assessment": {
        "genome_build": "GRCh37", "raw": {"num_records": 2, "num_snps": 2},
        "qc_passed": {"num_records": 1, "num_snps": 1},
        "excluded_total": 1, "unique_rule_only_total": 0, "overlap_variants": 1,
        "qc_failure_evidence": {"path": str(evidence), "rows": 1},
    }}}
    report = tmp_path / "report.html"
    html = render_run_report([{"dataset_id": "study"}], {"study": manifest}, report_path=report)
    relative = "report/final-vcf-qc/study/final-vcf-qc-exclusions.1.html"
    assert f'href="{relative}"' in html
    assert 'id="variant-details"' in html
    assert "Allele frequency | Imputation quality" in (tmp_path / relative).read_text()
    with (tmp_path / relative).with_name(evidence.name).open() as stream:
        assert next(csv.DictReader(stream))["failed_qc_rules"] == "Allele frequency | Imputation quality"


def test_nominal_stage_loss_counts_do_not_use_net_change(tmp_path):
    import csv

    import polars as pl

    from postgwas.modules.harmonisation.pvalue_stage_counts import count_pvalues
    from postgwas.modules.harmonisation.pvalue_transition import stage_losses

    thresholds = {"genome_wide": 5e-8, "suggestive": 1e-5, "nominal": 0.05}
    config = {"chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA",
              "snp_id_col": "ID", "pval_col": "P"}

    def evidence(name, positions):
        values = pl.DataFrame({"CHR": ["1"] * len(positions), "POS": positions,
                               "EA": ["A"] * len(positions), "OA": ["G"] * len(positions),
                               "P": ["0.01"] * len(positions)})
        return count_pvalues(values, "P", thresholds, allele_columns=("EA", "OA"),
                             detail_paths={"raw": tmp_path / f"{name}.tsv"})["raw"]

    rejected = tmp_path / "rejected.tsv"
    rejected.write_text("CHR\tPOS\tEA\tOA\tP\treject_reason\n1\t10\tA\tG\t0.01\tconflicting_duplicate\n")
    manifest = {"config": config, "dataset": {"rejected_variants_file": str(rejected)}, "pvalue_stage_counts": {
        "thresholds": thresholds, "stages": {"input": evidence("input", [10, 11]),
                                            "adapter_input": evidence("sent", [11, 12, 13])}}}
    counts = stage_losses(manifest, {}, tmp_path / "details")
    confirmed, unresolved, page = counts[0, "snp", "nominal"]
    assert (confirmed, unresolved) == (1, 0)
    assert counts[0, "snp", "suggestive"] == (0, 0, None)
    assert "Download CSV" in page.read_text()
    with page.with_name("stage-1-to-2.snp.nominal.csv").open() as stream:
        row = next(csv.DictReader(stream))
    assert row["Position"] == "10"
    assert row["Recorded removal reason or QC failure rules"] == "conflicting_duplicate"


def test_nominal_stage_losses_do_not_use_the_net_count_difference(tmp_path):
    from postgwas.modules.harmonisation.html_report import render_run_report
    from postgwas.core.io.significance_evidence import DETAIL_FLAGS, DETAIL_TYPE
    from postgwas.modules.harmonisation.pvalue_transition import stage_losses

    def evidence(name, records):
        path = tmp_path / f"{name}.tsv"
        header = ["CHROM", "POS", "REF", "ALT", "P", DETAIL_TYPE, *DETAIL_FLAGS.values()]
        lines = ["\t".join(header)]
        lines.extend(
            f"1\t{position}\tA\tG\t{pvalue}\tsnp\tfalse\t{str(float(pvalue) < 1e-5).lower()}\ttrue"
            for position, pvalue in records
        )
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        counts = {"nominal": len(records), "suggestive": sum(float(p) < 1e-5 for _, p in records)}
        return {"field": "P", "detail_files": [str(path)], "by_variant_type": {"snp": counts}}

    rejected = tmp_path / "rejected.tsv"
    rejected.write_text(
        "CHROM\tPOS\tREF\tALT\tP\treject_reason\n"
        "1\t10\tA\tG\t0.02\tconflicting_duplicate\n"
        "1\t10\tA\tG\t0.03\tconflicting_duplicate\n"
        "1\t11\tA\tG\t0.02\tduplicate_variant\n"
    )
    manifest = {
        "config": {"chr_col": "CHROM", "pos_col": "POS", "ea_col": "REF", "oa_col": "ALT", "pval_col": "P"},
        "dataset": {"rejected_variants_file": str(rejected)},
        "pvalue_stage_counts": {"thresholds": {"genome_wide": 5e-8, "suggestive": 1e-5, "nominal": 0.05}, "stages": {
            "input": evidence("input", [(10, "0.02"), (10, "0.03"), (11, "0.02"), (11, "0.02"), (20, "1e-6")]),
            "adapter_input": evidence("adapter", [(position, "0.02") for position in (20, 30, 40, 50, 60, 70)]),
        }},
    }
    losses = stage_losses(manifest, {}, tmp_path / "losses")
    confirmed, unresolved, page = losses[0, "snp", "nominal"]
    assert (confirmed, unresolved) == (2, 2)
    assert page and "Download CSV" in page.read_text()
    assert "duplicate_variant" in page.with_name("stage-1-to-2.snp.nominal.csv").read_text()
    assert losses[0, "snp", "suggestive"][:2] == (1, 0)
    assert "Matching record no longer qualifies" in (
        tmp_path / "losses" / "stage-1-to-2.snp.suggestive.csv"
    ).read_text()
    assert losses[0, "snp", "genome_wide"] == (0, 0, None)

    pending_path = tmp_path / "pending.html"
    pending = render_run_report(
        [{"dataset_id": "study"}], {"study": manifest}, report_path=pending_path, publish_details=False,
    )
    assert "Variant-detail tables are generated when the run finishes" in pending
    assert not pending_path.with_suffix("").exists()
    report = render_run_report([{"dataset_id": "study"}], {"study": manifest}, report_path=tmp_path / "combined.html")
    table = report.split('id="pvalue-stage-losses"', 1)[1].split("</table>", 1)[0]
    assert 'href="#pvalue-stage-losses">Variants lost</a>' in report
    assert '<details class="run-disclosure"><summary><h3>Variants lost between stages</h3></summary>' in table
    assert "P &lt; 0.05" in table
    assert "combined/pvalue-losses/study/stage-1-to-2.snp.nominal.1.html" in table
    assert 'id="variant-details"' in report


def test_population_review_shows_declared_and_closest_populations(tmp_path):
    from postgwas.modules.harmonisation.html_report import render_run_report
    from postgwas.modules.harmonisation.sample_sheet import (
        HarmonisationSampleSheetRow, to_harmonisation_input,
    )

    row = HarmonisationSampleSheetRow(
        dataset_id="study", input_file=tmp_path / "input.tsv", study_population="EUR",
        chromosome_column="CHR", position_column="POS", effect_allele_column="EA",
        other_allele_column="OA", effect_column="BETA", p_value_column="P",
        imputation_info_column="INFO", effect_allele_frequency_column="EAF", control_count=1000,
    )
    config = to_harmonisation_input(
        row, resource_directory=tmp_path, output_directory=tmp_path,
        output_layout={"dataset_directory": "{dataset_id}"},
    )
    assert config["study_population"] == "EUR"
    records = [{
        "dataset_id": "study", "strand_reference_panel": "ALFA", "strand_reference_population": "EUR",
        "comparison_af_panel": "1000G", "comparison_af_population": "AFR",
    }, {"dataset_id": "undeclared", "closest_population": "AFR"}]
    metrics = {
        population: {
            "pearson_correlation": correlation, "mean_absolute_difference": 0.02,
            "inverted_mean_absolute_difference": 0.65,
        }
        for population, correlation in (("AFR", 0.8), ("EAS", 0.98), ("EUR", 0.95))
    }
    manifests = {"study": {
        "config": config,
        "population_frequency_qc": {
            "closest_population": "EAS", "comparable_variants": 2000,
            "decision_thresholds": {"minimum_comparable_variants": 2000}, "populations": metrics,
        },
        "vcf_provenance": {
            "strand_reference_files": "/reference/GRCh37_ALFA_freq_chr1.tsv.gz",
            "population_af_reference_files": (
                "/reference/GRCh37_1000G_freq_chr1.vcf.gz | /reference/GRCh37_1000G_freq_chr2.vcf.gz"
            ),
        },
    }}
    html = render_run_report(records, manifests)
    review = html.split('id="population-reference-review"', 1)[1].split("</section>", 1)[0]
    assert '<th scope="col">Closest reference population</th>' in review
    assert '<td>EUR</td><td>EUR</td><td>AFR</td><td>1000G (GRCh37)</td>' in review
    assert "<td>Not declared</td>" in review
    assert "Declared vs." not in review and "Supplied study EAF" not in review
    assert 'href="#population-ranking-0"' in review and 'href="#population-ranking-1"' not in review
    assert "EAS (r = 0.9800)" in review
    popup = review.split('<template id="population-ranking-0">', 1)[1].split("</template>", 1)[0]
    assert "2,000 shared variants" in popup
    assert popup.index("<td>EAS</td>") < popup.index("<td>EUR</td>") < popup.index("<td>AFR</td>")
    assert "GRCh37_ALFA_freq_chr1.tsv.gz" in popup
    assert "GRCh37_1000G_freq_chr{chromosome}.vcf.gz" in popup and "/reference/" not in popup
    assert html.count('id="study-decision-popup"') == 1
    assert html.index('id="population-reference-review"') < html.index('id="pre-vcf-audit"')
