"""Explicit chromosome exclusions remain separate in every accounting view."""

from copy import deepcopy
from types import SimpleNamespace

import polars as pl
import pytest
from rich.cells import cell_len

from postgwas.config import load_configuration
from postgwas.core.pipeline_logging import PipelineLogger
from postgwas.modules.harmonisation import service
from postgwas.modules.harmonisation.cli import _engine_defaults
from postgwas.modules.harmonisation.html_report import (
    _input_section, _overview_inputs, _run_input_study_table, render_dataset_report, render_run_report,
)
from postgwas.modules.harmonisation.qc_reporting import (
    harmonisation_qc_summary_lines,
    harmonisation_qc_takeaway_lines,
)
from postgwas.modules.harmonisation.report_steps import dataset_steps
from postgwas.modules.harmonisation.policies import load_policies
from postgwas.modules.harmonisation.rejects import SOURCE_INPUT_ROW_COLUMN
from postgwas.modules.qc_summary.assessment import assess_variant_table


EXCLUSION_METRIC = "total_variant_removed_excluded_chromosomes"


def _counts():
    return {
        "total_variant_infile": 12,
        "total_variant_read": 12,
        EXCLUSION_METRIC: 2,
        "total_variant_removed_unsupported_chromosomes": 1,
        "total_variant_removed_missing_values": 1,
        "total_variant_removed_null_coords": 1,
        "total_variant_removed_non_standard_alleles": 1,
        "total_variant_removed_duplicates": 1,
        "total_variant_remaining_for_harmonisation": 5,
        "total_variant_ready_snps": 5,
        "total_variant_ready_indels_or_other": 0,
    }


def test_input_terminal_separates_user_exclusions_from_invalid_chromosomes():
    text = service._input_validation_summary_block(
        input_variants=12, variants_read=12, excluded_chromosomes=2,
        missing_required=1, invalid_coordinates=1, unsupported_chromosomes=1,
        non_standard_alleles=1, duplicate_variants=1, ready_variants=5,
        ready_snps=5, ready_indels_or_other=0,
    )
    assert "User-excluded chromosomes" in text
    assert "2" in next(line for line in text.splitlines() if "User-excluded" in line)
    assert "1" in next(line for line in text.splitlines() if "Unsupported" in line)


def test_html_cards_and_fallback_qc_preserve_recorded_exclusion_count():
    counts = _counts()
    original = deepcopy(counts)
    manifest = {"pre_vcf_summary": counts}
    for text in (
        _input_section({}, manifest),
        " ".join(body for _title, body, _span in _overview_inputs({}, manifest)),
    ):
        assert "User-excluded chromosomes" in text
        assert "Unsupported chromosomes" in text
    card = dataset_steps(manifest)[2]
    assert card["details"]["Observed evidence"]["Input accounting"][EXCLUSION_METRIC] == 2
    assert card["metrics"]["User-excluded chromosomes"] == 2
    table = service._fallback_qc_frame(counts)
    assert table.loc[table.metric == EXCLUSION_METRIC, "GLOBAL_VALUE"].tolist() == [2]
    assert counts == original


def test_html_opens_with_variant_pass_counts_cutoff_and_two_largest_qc_reasons(tmp_path):
    table = tmp_path / "variants.tsv"
    table.write_text(
        "CHROM\tPOS\tREF\tALT\tINFO_AF\tINFO_EXTERNAL_AF\tFORMAT_AF\tFORMAT_SI\tFORMAT_LP\tFORMAT_NEF\n"
        "1\t100\tA\tT\t0.2\t0.21\t0.2\t0.9\t8\t100\n"
        "1\t101\tC\tCT\t0.3\t0.65\t0.3\t0.9\t8\t100\n"
        "1\t102\tAG\tA\t0.001\t0.2\t0.001\t0.9\t1\t100\n"
        "1\t103\tG\tC\t0.001\t0.2\t0.001\t0.9\t1\t100\n"
    )
    config = load_configuration().modules.qc_summary
    thresholds = {"genome_wide": 5e-8, "suggestive": 1e-5, "nominal": 0.05}
    assessment = assess_variant_table(
        table, config, "GRCh37", "EUR", config.vcf_fields.model_dump(),
        delimiter=config.table.delimiter, null_values=config.table.null_values,
        reporting_pvalue_thresholds=thresholds,
    )
    assessment["genome_build"] = "GRCh37"
    assert [assessment["raw"][name] for name in ("num_insertions", "num_deletions", "num_palindromic_snps")] == [1, 1, 2]
    assert assessment["qc_passed"]["num_palindromic_snps"] == 1
    assert assessment["qc_passed"]["num_indels"] == 0
    assert assessment["qc_passed_pvalue_counts"]["counts"] == {
        "all": dict.fromkeys(thresholds, 1), "snp": dict.fromkeys(thresholds, 1),
        "indel": dict.fromkeys(thresholds, 0),
    }
    assert assessment["palindromic_qc_failures"] == {"failed_one_rule": 1, "failed_multiple_rules": 0}
    frequency = next(rule for rule in assessment["rules"] if rule["key"] == "allele_frequency")
    assert frequency["palindromic_failed"] == frequency["palindromic_unique"] == 1
    record = {"dataset_id": "study", "status": "OK"}
    vcf = tmp_path / "study.vcf.gz"
    vcf.touch()
    vcf.with_suffix(".gz.csi").touch()
    manifest = {
        "report_context": {"qc_assessment": assessment}, "qc_genome_build": "GRCh37",
        "output_builds": ["GRCh37"],
        "merged_vcfs": {"grch37": str(vcf)},
        "pvalue_stage_counts": {
            "builds": ["GRCh37"], "thresholds": thresholds,
            "stages": {
                "input": {"records": 5, "by_variant_type": {"snp": {"records": 3}, "indel": {"records": 2}}},
                "adapter_input": {"records": 4, "by_variant_type": {"snp": {"records": 2}, "indel": {"records": 2}}},
                "GRCh37": {"records": 4, "genome_wide": 2, "by_variant_type": {
                    "snp": {"records": 2, "genome_wide": 1}, "indel": {"records": 2, "genome_wide": 1},
                }},
            },
        },
    }
    standalone = render_dataset_report(record, manifest)
    combined = render_run_report([record], {"study": manifest})
    for report in (standalone, combined):
        outcome = report.split('<section class="overview dataset-outcome" data-postgwas-static-tables>', 1)[1].split('</section>', 1)[0]
        for stage, count, snps in (("Original summary statistics", 5, 3), ("Sent to GWAS-to-VCF", 4, 2), ("GRCh37 VCF file", 4, 2)):
            assert f'<td>{stage}</td><td class="numeric">{count}</td><td class="numeric">{snps}</td><td class="numeric">2</td>' in outcome
        assert 'Palindromic SNPs</td><td class="numeric">2</td><td class="numeric">1</td>' in outcome
        assert 'Insertions</td><td class="numeric">1</td><td class="numeric">0</td>' in outcome
        assert 'Deletions</td><td class="numeric">1</td><td class="numeric">0</td>' in outcome
        assert "Genome-wide reporting cutoff · P ≤ 5e-08" in outcome
        assert "Indels meeting cutoff" in outcome
        assert "Main contributors to QC failure" in outcome
        assert "Failed only this check" in outcome
        assert "Palindromic SNP QC by rule" in outcome
        assert 'GRCh37 VCF · passed QC</td><td>SNPs</td><td class="numeric">1</td><td class="numeric">1</td>' in outcome
        assert 'GRCh37 VCF · passed QC</td><td>Indels</td><td class="numeric">0</td><td class="numeric">0</td>' in outcome
    front = combined.split('id="dataset-outcomes"', 1)[1].split('</section>', 1)[0]
    assert "Indexed VCFs · study 1 / 1" in front
    assert "P-value counts by stage" in front
    assert front.count('<th scope="colgroup" colspan="3">') == 4
    assert front.count("P &lt; 1e-05") == front.count("P &lt; 0.05") == 4
    assert front.count('<td>study</td><td>SNPs</td>') == 2
    assert front.count('<td></td><td>Indels</td>') == 2
    assert '3 (60.00%)' in front and '1 (50.00%)' in front
    assert front.index("Study-wide decisions before GWAS-to-VCF") > front.index("P-value counts by stage")


def test_study_wide_decisions_use_dataset_columns_and_input_coverage():
    records = [{"dataset_id": "study-a", "input_variants": 10}, {"dataset_id": "study-b", "input_variants": 8}]
    manifests = {
        "study-a": {
            "dataset": {
                "field_completeness": {"fields": [
                    {"field": "beta", "input_column": "OR", "input_rows": 10, "post_parse_missing": 1},
                    {"field": "eaf", "input_column": "AF", "input_rows": 10, "post_parse_missing": 2},
                ]},
                "study_decisions": {"effect_type": "odds_ratio", "effect_type_matches_declaration": True,
                                    "eaf_selected_source": "study_supplied", "eaf_input_interpretation": "eaf"},
            },
        },
        "study-b": {
            "dataset": {
                "study_decisions": {"eaf_selected_source": "external_eaf"},
                "field_completeness": {"fields": [
                    {"field": "zscore", "input_column": "Z", "input_rows": 8, "post_parse_missing": 0},
                ]},
            },
            "vcf_provenance": {"af_input_column": "EUR"},
        },
    }
    table = _run_input_study_table(records, manifests)
    assert '<th scope="col">study-a</th><th scope="col">study-b</th>' in table
    assert "Odds ratio · OR · Declared and confirmed" in table
    assert "9 (90.00%)" in table
    assert "Internal · AF · EAF · 8 (80.00%)" in table
    assert "External reference · EUR" in table
    assert "Z-score · Z" in table and "8 (100.00%)" in table


@pytest.mark.parametrize("columns", [72, 120])
def test_final_qc_reports_stage_counts_and_configured_af_match_once(
    tmp_path, monkeypatch, columns,
):
    monkeypatch.setenv("COLUMNS", str(columns))
    table = tmp_path / "vcf_records.tsv"
    table.write_text(
        "CHROM\tPOS\tREF\tALT\tINFO_AF\tINFO_EXTERNAL_AF\t"
        "FORMAT_AF\tFORMAT_SI\tFORMAT_LP\tFORMAT_NEF\n"
        "1\t100\tA\tG\t0.2\t0.21\t0.2\t0.9\t8\t100\n"
        "1\t101\tC\tT\t0.3\t0.65\t0.3\t0.9\t8\t100\n"
        "1\t102\tC\tCT\t0.3\t.\t0.3\t0.9\t8\t100\n"
    )
    configuration = load_configuration().modules.qc_summary
    assessment = assess_variant_table(
        table, configuration, "GRCh37", "SAS",
        configuration.vcf_fields.model_dump(),
        delimiter=configuration.table.delimiter,
        null_values=configuration.table.null_values,
    )
    assessment["raw_vcf"] = str(tmp_path / "study.vcf.gz")
    assessment["genome_build"] = "GRCh37"
    report = "example_" + "long_" * 16 + "assessment.json"
    assessment["reports"] = {"json": str(tmp_path / report)}
    original = deepcopy(assessment)
    counts = dict(
        _counts(), total_variant_in_vcf_input=3,
        total_variant_removed_unsupported_chromosomes=1,
        total_variant_removed_palindromic_by_user=4,
        palindromic_user_filter_status="Enabled",
        palindromic_user_maf_cutoff=0.4,
        palindromic_at_user_filter=7,
        palindromic_at_user_maf_cutoff=3,
        palindromic_missing_eaf_at_user_filter=1,
        total_variant_retained_by_palindromic_user_filter=3,
        total_variant_removed_palindromic_orientation_unavailable=5,
        total_variant_removed_palindromic_frequency_conflict=2,
        palindromic_conflicts_forwarded=1,
        palindromic_conflicts_retained_consensus=2,
        strand_palindromic_af_discordant_retained=6,
        strand_palindromic_af_discordant_removed=0,
        total_variant_with_missing_eaf=8,
    )
    detailed = harmonisation_qc_summary_lines(counts, assessment)
    from rich.cells import cell_len
    from postgwas.core.ui.screen import style_screen_block, terminal_presentation, terminal_style
    from postgwas.modules.harmonisation.qc_reporting import compact_harmonisation_lines

    with terminal_presentation(load_configuration().logging):
        compact = "\n".join(compact_harmonisation_lines(
            counts, assessment, {}, {"sample_id": "study", "status": "OK"}, {},
        ))
        styled = style_screen_block(compact)
        separator_columns = {
            cell_len(line.split(" : ", 1)[0])
            for line in compact.splitlines() if " : " in line
        }
        assert len(separator_columns) == 1
        assert any(span.style == terminal_style("analysis") for span in styled.spans)
        assert any(span.style == terminal_style("decision") for span in styled.spans)
        assert styled.plain == compact
    assert "User filter · retained / removed" in " ".join(compact.split())
    assert "Population-frequency diagnostics" not in compact
    outcome = harmonisation_qc_takeaway_lines(
        counts, assessment, genome_build_info={}, study_decisions={},
        population_frequency={
            "closest_population": "EUR",
            "comparable_variants": 2,
            "populations": {
                "SAS": {"pearson_correlation": 0.79},
                "EUR": {"pearson_correlation": 0.99},
                "AFR": {"pearson_correlation": None},
            },
            "selected_population_check": {"status": "mismatch", "selected_column": "SAS"},
        },
        dataset_summary={
            "reconciliation": {
                "balanced": True, "complete": False,
                "unprocessed_failed_chromosome_rows": 4,
            },
            "completed": ["1"], "failed": ["2"],
        },
        merge_summary={"merge_status": "OK"},
        primary_outputs={"GRCh37": "study.vcf.gz"}, final_status="PARTIAL",
    )
    full_text = " ".join(" ".join(detailed + outcome).split())
    for field in (
        "Unsupported chromosomes removed : 1",
        "User palindromic SNP filter : Enabled",
        "Palindromic SNPs reaching user filter : 7",
        "User filter MAF cutoff : 0.4",
        "Palindromic SNPs at or above MAF cutoff : 3",
        "Palindromic SNPs with missing EAF : 1",
        "User filter · retained / removed : 3 / 4",
        "Orientation unavailable · retained / removed : 0 / 5",
        "Strand/EAF conflict · retained / removed : 3 / 2",
        "After orientation, discordant AF · retained / removed : 6 / 0",
        "Missing EAF at frequency alignment : 8",
    ):
        assert full_text.count(field) == 1
    for label in (
        "GWAS input data rows", "GWAS rows parsed", "GWAS rows exported for conversion",
        "Records in merged GRCh37 VCF", "Rows excluded by chromosome selection",
        "Variants passing QC rules", "Variants flagged by QC rules", "Delivered merged VCF",
        "Configured QC reference population", "Match to configured QC reference",
        "Assessment JSON",
        "FORMAT/NEF upper-tail diagnostic count",
    ):
        assert full_text.count(label) == 1
    assert "Rows excluded by chromosome selection : 2" in full_text
    assert "QC assessment results" not in full_text
    assert "Final QC takeaways" not in full_text
    assert "Best-matching population : EUR" in full_text
    assert "Configured QC reference population : SAS · differs from the best match" in full_text
    assert "EUR r=0.9900 · SAS r=0.7900 · AFR unavailable" in full_text
    assert "1 / 2 (50.0000%) with |AF difference| ≤ 0.2" in full_text
    assert "Variants passing QC rules : 1 (33.33%)" in full_text
    assert "Variants flagged by QC rules : 2 (66.67%)" in full_text
    assert "SNP QC results : 1 (50.00%) passed · 1 (50.00%) flagged" in full_text
    assert "4 parsed rows left unprocessed after chromosome failure" in full_text
    assert "dataset status PARTIAL" in full_text

    separators = {
        cell_len(line.split(" : ", 1)[0]) for line in outcome if " : " in line
    }
    assert len(separators) == 1
    value_column = separators.pop() + len(" : ")
    index = next(index for index, line in enumerate(outcome) if "Assessment JSON" in line)
    assert outcome[index + 1].startswith(" " * value_column)
    assert "".join(line[value_column:] for line in outcome[index + 1:]) == (
        report[len(outcome[index].split(" : ")[1]):]
    )
    assert all(cell_len(line) <= columns for line in outcome)
    assert assessment == original


@pytest.mark.parametrize("enabled,expected", [
    (False, ["2", "X", "1", "chrX", "23", "PAR1"]),
    (True, ["2", "1"]),
])
def test_startup_inventory_applies_canonical_exclusion_without_reordering(
    monkeypatch, enabled, expected,
):
    defaults = _engine_defaults(load_configuration())
    defaults["policies"]["chromosome"]["exclude_x"] = enabled
    seen = []

    def preflight(chromosomes, **kwargs):
        seen.append((list(chromosomes), kwargs["grch_version"]))
        return {}, {}

    monkeypatch.setattr(service, "preflight_harmonisation_resources", preflight)
    scope = SimpleNamespace(builds=["GRCh37", "GRCh38"],
                            chromosomes=["2", "X", "1", "chrX", "23", "PAR1"])
    service.preflight_configured_reference_scope(defaults, "/unused", scope)
    assert seen == [(expected, "GRCh37"), (expected, "GRCh38")]


def test_exact_resource_planning_never_resolves_excluded_chromosome_paths(monkeypatch):
    defaults = _engine_defaults(load_configuration())
    policies = load_policies({"chromosome": {"exclude_x": True}})
    resolved = []

    def resource_map(*, chromosome, **_kwargs):
        resolved.append(chromosome)
        return {"fixture": chromosome}

    monkeypatch.setattr(service, "build_resource_map", resource_map)
    monkeypatch.setattr(service, "validate_harmonisation_resource_maps",
                        lambda resources, **_kwargs: {"chromosomes": list(resources)})
    maps, summary = service.preflight_harmonisation_resources(
        ["2", "X", "1", "chrX", "PAR2"], grch_version="GRCh37", target_build="GRCh38",
        resource_folder="/unused", user_eaf_file=None, user_info_file=None,
        user_eaf_column=None, user_info_column=None,
        default_eaf_reference_source=defaults["default_eaf_reference_source"],
        default_comparison_af_file=defaults["default_comparison_af_file"],
        resource_layout=defaults["resource_layout"], dbsnp=defaults["default_dbsnp"],
        default_eaf_reference_column=defaults["default_eaf_reference_column"],
        default_comparison_af_column=defaults["default_comparison_af_column"],
        default_eaf_colmap=defaults["default_eaf_colmap"],
        external_eaf_colmap=defaults["external_eaf_colmap"],
        external_info_colmap=defaults["external_info_colmap"], executables={"bcftools": "unused"},
        vcf_config=defaults["vcf_processing"], policies=policies, require_default_eaf=True,
    )
    assert resolved == ["2", "1"]
    assert list(maps) == ["2", "1"]
    assert summary == {"chromosomes": ["2", "1"]}


def _preparation_arguments(tmp_path, *, only_x=False):
    module = load_configuration().modules.harmonisation
    source = tmp_path / "study.tsv"
    retained = [
        ["one", "1", "10", "G", "A", "-.1", ".1", ".2", ".1", ".9"],
        ["two", "1", "20", "G", "A", ".1", ".1", ".3", ".2", ".9"],
        ["three", "1", "30", "G", "A", ".2", ".1", ".4", ".7", ".9"],
        ["four", "1", "40", "G", "A", "-.2", ".1", ".5", ".8", ".9"],
    ]
    excluded = ["excluded", "chrX", ".", "bad", ".", "bad", "bad", "bad", "bad", "bad"]
    rows = [excluded] if only_x else [retained[0], excluded, *retained[1:]]
    source.write_text("\t".join([
        "SNP", "CHR", "POS", "EA", "OA", "BETA", "SE", "P", "AF", "INFO",
    ]) + "\n" + "\n".join("\t".join(row) for row in rows) + "\n")
    mapping = {
        "gwas_outputname": "study", "sumstat_file": str(source),
        "output_folder": str(tmp_path / "out"), "chr_col": "CHR", "pos_col": "POS",
        "snp_id_col": "SNP", "ea_col": "EA", "oa_col": "OA",
        "beta_or_col": "BETA", "se_col": "SE", "pval_col": "P", "eaf_col": "AF",
        "declared_effect_type": "beta", "declared_pvalue_type": "raw", "ncontrol": "1000",
        "imp_info_col": "INFO", "info_source": "internal",
    }
    return dict(
        sumstat_file=str(source), sample_column_dict=mapping,
        output_dir_path=tmp_path / "out", resource_folder=str(tmp_path),
        default_eaf_reference_source="fixture", default_comparison_af_file="fixture",
        dbsnp="fixture", resource_layout={}, output_layout=dict(module.output_layout.root),
        gwas2vcf_input=module.gwas2vcf_input.model_dump(), executables={},
        vcf_config=module.vcf_processing.model_dump(), user_eaf_file=None,
        user_eaf_column=None, user_info_file=None, user_info_column=None,
        default_eaf_reference_column="EUR", default_comparison_af_column="EUR",
        build_reference_files={}, build_check_colmap={}, default_eaf_colmap={},
        external_eaf_colmap={}, external_info_colmap={},
        external_reference_staging=module.external_reference_staging.model_dump(),
        policies=load_policies({"chromosome": {"exclude_x": True}}),
        input_line_count=len(rows),
    )


def test_real_preparation_excludes_x_before_every_scientific_decision(
    tmp_path, monkeypatch, capsys,
):
    arguments = _preparation_arguments(tmp_path)
    source = arguments["sumstat_file"]
    original_source = open(source).read()
    observations = {}

    def check_frame(name, frame):
        observations[name] = frame["SNP"].to_list()
        assert frame["CHR"].unique().to_list() == ["1"]
        assert frame[SOURCE_INPUT_ROW_COLUMN].to_list() == [1, 3, 4, 5]

    def build(frame, *_args, **_kwargs):
        check_frame("build", frame)
        return {"inferred_build": "GRCh37", "input_variants": 4,
                "testable_variants": 4, "untestable_variants": 0}

    def strand(*_args, **_kwargs):
        observations["strand"] = True
        return {"strand": "forward", "strand_mode": "auto", "forward": 4,
                "reverse": 0, "ambiguous": 0, "informative": 4,
                "dominant_fraction": 1., "minimum_informative_variants": 1,
                "consensus_threshold": .99, "reason": "known-forward fixture"}

    def resources(chromosomes, **_kwargs):
        observations["resources"] = list(chromosomes)
        assert list(chromosomes) == ["1"]
        maps = {"1": {"default_eaf_file": str(tmp_path / "unused.tsv"),
                "default_eaf_reference_column": "EUR", "user_eaf_file": None,
                "user_info_file": None}}
        summary = dict.fromkeys(("unique_resource_files_checked", "indexed_vcfs_checked",
            "frequency_vcf_headers_checked", "fasta_indexes_checked", "table_headers_checked",
            "structured_text_files_checked"), 0)
        summary.update(chromosomes=["1"], file_identities=[], resources_by_chromosome=maps)
        return maps, summary

    monkeypatch.setattr(service, "infer_genome_build", build)
    monkeypatch.setattr(service, "resolve_strand_consensus", strand)
    monkeypatch.setattr(service, "preflight_harmonisation_resources", resources)
    for name in ("resolve_study_properties", "validate_study_allele_frequency", "write_chromosome_partitions"):
        actual = getattr(service, name)

        def observe(frame, *args, _actual=actual, _name=name, **kwargs):
            check_frame(_name, frame)
            return _actual(frame, *args, **kwargs)

        monkeypatch.setattr(service, name, observe)

    with PipelineLogger("study", "dataset", str(tmp_path / "logs")) as logger:
        prepared = service._prepare_dataset_for_chromosome_processing(**arguments, logger=logger)

    assert set(observations) == {"build", "strand", "resources", "resolve_study_properties",
                                 "validate_study_allele_frequency", "write_chromosome_partitions"}
    assert prepared.rows_read == prepared.input_variants == 5
    assert prepared.removed_excluded_chromosomes == 1
    assert prepared.removed_unsupported_chromosomes == 0
    assert prepared.ready_variants == 4
    assert prepared.partition_rows == {"1": 4}
    assert prepared.field_completeness["input_rows"] == 4
    assert prepared.field_completeness["chromosome_exclusion"] == {
        "enabled": True, "excluded_chromosomes": ["X"], "excluded_rows": 1,
        "input_rows": 5, "retained_rows": 4,
    }
    partition = pl.read_parquet(prepared.chromosome_files["1"])
    assert partition["SNP"].to_list() == ["one", "two", "three", "four"]
    assert partition["BETA"].to_list() == [-.1, .1, .2, -.2]
    assert open(source).read() == original_source
    assert "User-excluded chromosomes" in capsys.readouterr().out


def test_x_only_preparation_fails_before_scientific_decisions_and_flushes_audit(
    tmp_path, monkeypatch,
):
    arguments = _preparation_arguments(tmp_path, only_x=True)
    for name in ("infer_genome_build", "resolve_strand_consensus", "resolve_study_properties",
                 "preflight_harmonisation_resources", "validate_study_allele_frequency",
                 "write_chromosome_partitions"):
        monkeypatch.setattr(service, name, lambda *args, _name=name, **kwargs:
                            pytest.fail(_name + " must not run for excluded-only data"))
    with PipelineLogger("study", "dataset", str(tmp_path / "logs")) as logger:
        with pytest.raises(ValueError, match="No variants remain after --exclude-chr-x"):
            service._prepare_dataset_for_chromosome_processing(**arguments, logger=logger)
    log = next((tmp_path / "logs").glob("*dataset.log")).read_text()
    assert "FAILED" in log
    assert "No variants remain after --exclude-chr-x" in log
    assert not list((tmp_path / "out").rglob("*.parquet"))
    reject_files = list((tmp_path / "out").rglob("*input*.tsv*"))
    assert len(reject_files) == 1
    rejects = pl.read_csv(reject_files[0], separator="\t")
    assert rejects.height == 1
    assert rejects["reject_reason"].to_list() == ["chromosome_excluded_by_user"]
