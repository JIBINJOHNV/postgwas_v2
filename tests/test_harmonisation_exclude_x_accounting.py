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
    _input_section, _overview_inputs, _pre_vcf_audit_report, _run_input_study_table,
    render_dataset_report, render_run_report,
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
    for report in (standalone,):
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
    assert '<th scope="colgroup" colspan="2">study</th>' in front
    assert front.count("P &lt; 1e-05") == front.count("P &lt; 0.05") == 4
    assert front.count('<td>study</td><td>SNPs</td>') == 1
    assert front.count('<td></td><td>Indels</td>') == 1
    assert '<td>Passed QC</td><td>P ≤ 5e-08</td><td class="numeric">1</td><td class="numeric">0</td>' in front
    assert '3 (60.00%)' in front and '1 (50.00%)' in front
    assert combined.index("Study-wide decisions before GWAS-to-VCF") > combined.index("P-value counts by stage")
    assert "Main contributors to QC failure" in combined
    assert 'class="dataset-group"' not in combined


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
            "config": {"provided_external_eaf_file": "/references/study_b_AF.tsv.gz"},
        },
    }
    table = _run_input_study_table(records, manifests)
    assert '<th scope="col">study-a</th><th scope="col">study-b</th>' in table
    assert "Odds ratio · OR · Declared and confirmed" in table
    assert "9 (90.00%)" in table
    assert "Internal · AF · EAF · 8 (80.00%)" in table
    assert "External reference · study_b_AF.tsv.gz · EUR" in table
    assert "/references/" not in table
    assert "Z-score · Z" in table and "8 (100.00%)" in table


def test_pre_vcf_audit_keeps_detected_and_action_counts_separate_and_stops_at_export():
    manifest = {
        "pre_vcf_summary": {"total_variant_infile": 8, "total_variant_rejected_end_to_end": 0,
                            "total_variant_in_vcf_input": 4},
        "policies": {"allele.palindromic_maf_min": 0.41, "eaf.out_of_range": "warn",
                     "pvalue.significance_genome_wide": 5e-8},
        "dataset": {"chromosomes": {"1": {}, "2": {}}, "chromosome_summaries": {"1": {
            "steps": [
                {"number": 4, "total": 16, "status": "success", "rows_in": 4, "rows_out": 4, "removed": 0},
                {"number": 15, "total": 16, "status": "success", "rows_in": 4, "rows_out": 3, "removed": 1},
            ],
            "stage_qc": {"eaf_qc": {"out_of_bound_eaf_count": 1, "eaf_degenerate_count": 0}},
            "qc_actions": [
                {"step": "04 eaf_harmonisation", "check": "EAF range", "matched": 1, "changed": 0,
                 "removed": 0, "before": 4, "outcome": "kept"},
                {"step": "15 converter", "check": "adapter-only check", "removed": 1},
            ],
        }}},
    }
    body = _pre_vcf_audit_report([{"dataset_id": "study"}], {"study": manifest})
    assert body.count('<h3>14 · Harmonised table export</h3>') == 1
    assert "15 · GWAS-to-VCF conversion" not in body and "adapter-only check" not in body
    assert "pvalue.significance_genome_wide" not in body
    assert body.count("allele.palindromic_maf_min") == 1 and "0.41" in body
    assert "Working EAF outside 0–1</td><td>1 (1 / 2 chromosomes recorded)" in body
    assert "Working EAF exactly 0 or 1</td><td>0 (1 / 2 chromosomes recorded)" in body
    assert "met this check’s condition 1 (1 / 2 chromosomes recorded)" in body
    assert "removed 0 (1 / 2 chromosomes recorded)" in body
    assert "Palindromic SNPs reaching the optional MAF filter</td><td>Not recorded" in body


def test_pre_vcf_input_checks_show_columns_filenames_and_formula_without_counts():
    manifest = {
        "config": {"ncase_col": "NCA", "ncontrol_col": "NCO"},
        "vcf_provenance": {"z_formula": "Z = BETA / SE", "sample_size_formula": "Neff = 4 / (1/Ncase + 1/Ncontrol)",
                           "sample_size_source": "case and control counts supplied by column or fixed value"},
        "dataset": {"field_completeness": {"fields": [
            {"field": "beta", "input_column": "OR", "input_rows": 10, "post_parse_missing": 1},
            {"field": "eaf", "source_kind": "configured_alternative",
             "source_values": {"eaffile": "/refs/1000G_EUR.tsv.gz", "eafcolumn": "EUR"}},
            {"field": "zscore", "source_kind": "configured_alternative"},
            {"field": "n", "input_column": "NCO"},
        ]}},
    }
    body = _pre_vcf_audit_report([{"dataset_id": "study"}], {"study": manifest})
    inputs = body.split("<h3>Input field checks</h3>", 1)[1].split("<h3", 1)[0]
    assert "Internal · OR" in inputs
    assert "External EAF · 1000G_EUR.tsv.gz · EUR" in inputs
    assert "Calculated · Z = BETA / SE" in inputs
    assert "Internal NCA (case count) · Internal NCO (control count) · Neff = 4 / (1/Ncase + 1/Ncontrol)" in inputs
    assert "/refs/" not in inputs and "configured alternative" not in inputs
    assert "10 assessed" not in inputs and "1 missing" not in inputs
    assert body.index("Input field checks") < body.index("Study-wide decisions before GWAS-to-VCF") < body.index("01 · Load chromosome")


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


@pytest.mark.parametrize("separate_annotations", [False, True])
def test_real_preparation_excludes_x_before_every_scientific_decision(
    tmp_path, monkeypatch, capsys, separate_annotations,
):
    arguments = _preparation_arguments(tmp_path)
    source = arguments["sumstat_file"]
    mapping = {"chr": "CHROM", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
    reference = tmp_path / "orientation.tsv"
    reference.write_text("CHROM\tPOS\tALT\tREF\tEUR\n1\t10\tG\tA\t0.1\n1\t20\tG\tA\t0.2\n"
                         "1\t30\tG\tA\t0.7\n1\t40\tG\tA\t0.8\n")
    arguments["default_eaf_colmap"] = mapping
    annotations = None
    annotation_reads = []
    if separate_annotations:
        from postgwas.modules.harmonisation import sample_annotations

        read = sample_annotations.read_reference_variant_table

        def observed_read(*args, **kwargs):
            annotation_reads.append(tuple(kwargs["value_columns"]))
            return read(*args, **kwargs)

        monkeypatch.setattr(sample_annotations, "read_reference_variant_table", observed_read)
        annotations = tmp_path / "annotations.tsv"
        annotations.write_text("CHROM\tPOS\tALT\tREF\tFREQ\tSCORE\n1\t10\tG\tA\t0.1\t0.9\n"
                               "1\t20\tA\tG\t0.8\t0.9\n1\t30\tG\tA\t0.7\t0.9\n1\t40\tG\tA\t0.8\t0.9\n")
        frame = pl.read_csv(source, separator="\t", infer_schema_length=0)
        frame.drop("AF", "INFO").write_csv(source, separator="\t")
        arguments.update(user_eaf_file=str(annotations), user_eaf_column="FREQ", user_info_file=str(annotations),
                         user_info_column="SCORE", external_eaf_colmap=mapping, external_info_colmap=mapping)
        arguments["sample_column_dict"].update(eaf_col=None, eaffile=str(annotations), eafcolumn="FREQ",
            imp_info_col=None, info_source="external", infofile=str(annotations), infocolumn="SCORE")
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
        maps = {"1": {"default_eaf_file": str(reference),
                "default_eaf_reference_column": "EUR",
                "user_eaf_file": str(annotations) if annotations else None,
                "user_info_file": str(annotations) if annotations else None}}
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
    assert partition[prepared.sample_columns["eaf_col"]].to_list() == pytest.approx([.1, .2, .7, .8])
    assert partition[prepared.sample_columns["imp_info_col"]].to_list() == pytest.approx([.9] * 4)
    assert prepared.study_decisions["eaf_selected_source"] == "study_supplied"
    assert prepared.study_decisions["info_score_type"] == "standard_info"
    frame, _, working = service.harmonise_allele_frequency(
        "1", partition, dict(prepared.sample_columns),
        default_eaf_file=str(reference), default_eaf_column="EUR", default_eaf_colmap=mapping,
        external_eaf_colmap=mapping, output_layout=arguments["output_layout"],
        output_delimiter=arguments["gwas2vcf_input"]["delimiter"],
        study_decision=prepared.study_decisions, policies=arguments["policies"],
    )
    frame, _, working = service.harmonise_imputation_quality("1", frame, working, policies=arguments["policies"])
    # The inline fixture uses G as effect while the reference ALT is G.
    assert frame[working["eaf_col"]].to_list() == pytest.approx([.1, .2, .7, .8])
    assert frame[working["imp_info_col"]].to_list() == pytest.approx([.9] * 4)
    if separate_annotations:
        assert annotation_reads == [("FREQ", "SCORE")]
        assert prepared.study_decisions["sample_annotations"]["eaf"]["swapped_key_matches"] == 1
        assert prepared.study_decisions["sample_annotations"]["info"]["missing_values"] == 0
        assert arguments["sample_column_dict"]["eaf_col"] is None
        rendered = render_run_report([{"dataset_id": "study"}], {"study": {
            "dataset": {"study_decisions": prepared.dataset_study_decisions,
                        "field_completeness": prepared.field_completeness},
            "config": arguments["sample_column_dict"],
        }})
        assert "Sample-sheet file · annotations.tsv · FREQ" in rendered
        assert "Sample-sheet file · annotations.tsv · SCORE" in rendered
        assert "4 allele matches · 0 unmatched" in rendered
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


def test_applied_eaf_identifies_the_selected_replacement_column():
    decisions = {"eaf_selected_source": "replacement_reference", "eaf_input_interpretation": "maf",
                 "eaf_replacement": {"file": "/references/replacement.tsv.gz", "column": "EUR"}}
    manifests = {
        "with-replacement": {"dataset": {"study_decisions": decisions,
            "field_completeness": {"fields": [{"field": "eaf", "input_column": "MAF"}]}}},
        "inline": {"dataset": {"field_completeness": {"fields": [{"field": "eaf", "input_column": "AF"}]}}},
    }
    rendered = _run_input_study_table([{"dataset_id": name} for name in manifests], manifests)
    assert "<td>Applied EAF</td><td>Replacement after MAF confirmation · replacement.tsv.gz · EUR</td><td>Internal · AF</td>" in rendered
    assert "<td>Original frequency before EAF replacement</td><td>Internal · MAF · MAF</td>" in rendered


def test_inline_eaf_wins_over_an_unavailable_external_file(tmp_path):
    import csv

    from postgwas.modules.harmonisation.concordance.service import _selected_eaf_row
    from postgwas.modules.harmonisation.sample_sheet import load_harmonisation_sample_sheet, to_harmonisation_input

    source = tmp_path / "study.tsv"
    source.write_text("CHR\tPOS\tEA\tOA\tAF\n1\t10\tA\tG\t0.1\n")
    unused = tmp_path / "unused.tsv"
    sheet = tmp_path / "samples.csv"
    record = {
        "input_file": str(source), "dataset_id": "study", "chromosome_column": "CHR",
        "position_column": "POS", "effect_allele_column": "EA", "other_allele_column": "OA",
        "effect_column": "BETA", "p_value_column": "P", "imputation_info_column": "INFO",
        "effect_allele_frequency_column": "AF", "external_eaf_file": str(unused),
        "external_eaf_column": "EUR", "control_count": "1000",
    }
    with sheet.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(record))
        writer.writeheader()
        writer.writerow(record)
    row = load_harmonisation_sample_sheet(sheet)[0]
    engine = to_harmonisation_input(
        row, resource_directory=tmp_path, output_directory=tmp_path,
        output_layout={"dataset_directory": "{dataset_id}"},
    )
    assert engine["eaf_col"] == "AF"
    assert engine["eaffile"] is None and engine["eafcolumn"] is None
    assert engine["provided_external_eaf_file"] == str(unused)
    assert _selected_eaf_row(row, {}).external_eaf_file is None
    assert row.external_eaf_file == unused


@pytest.mark.parametrize(("mode", "removed", "remaining"), [
    ("off", 0, [10, 20, 30, 40, 50]),
    ("snp-only", 2, [20, 30, 40, 50]),
    ("indel-only", 2, [10, 30, 40, 50]),
    ("any", 6, [40, 50]),
])
def test_multiallelic_filter_reads_study_pairs_and_reconciles_rejects(tmp_path, mode, removed, remaining):
    arguments = _preparation_arguments(tmp_path)
    pairs = [(10, "A", "G"), (10, "A", "C"), (20, "A", "AT"), (20, "A", "ATT"),
             (30, "A", "G"), (30, "A", "AT"), (40, "A", "G"), (40, "G", "A"), (50, "A", "G")]
    source = tmp_path / "study.tsv"
    source.write_text("SNP\tCHR\tPOS\tEA\tOA\tBETA\tSE\tP\tAF\tINFO\n" + "".join(
        f"v{i}\t1\t{pos}\t{ea}\t{oa}\t.2\t.1\t.05\t.25\t.9\n"
        for i, (pos, ea, oa) in enumerate(pairs)
    ))
    policies = arguments["policies"].with_overrides({"allele.remove_multiallelic": mode})
    result = service.read_summary_statistics(
        str(source), str(arguments["output_dir_path"]), arguments["sample_column_dict"],
        arguments["output_layout"], "\t", policies=policies, input_line_count=len(pairs),
    )
    frame, completeness = result[0], result[-1]
    assert frame["POS"].unique().sort().to_list() == remaining
    assert completeness["excluded_multiallelic_rows"] == removed
    counts = completeness["multiallelic"]["by_type"]
    assert {key: value["sites"] for key, value in counts.items()} == {
        "snp-only": 1, "indel-only": 1, "mixed": 1, "other": 0,
    }
    assert sum(value["removed_rows"] for value in counts.values()) == removed
    assert "Reported multiallelic sites" in _pre_vcf_audit_report(
        [{"dataset_id": "study"}], {"study": {"dataset": {"field_completeness": completeness}}},
    )


def test_multiallelic_cli_uses_shared_choice_colors_and_yaml_default():
    from postgwas.modules.harmonisation.cli import get_harmonisation_parser, resolve_harmonisation_configuration

    parser = get_harmonisation_parser(add_help=True)
    option = next(action for action in parser._actions if "--remove-multiallelic" in action.option_strings)
    assert "[bold green]Default:[/bold green] [green]off[/green]" in option.help
    assert all(f"[bright_yellow]{choice}[/bright_yellow]" in option.help for choice in option.choices)
    for args, expected in (([], "off"), (["--remove-multiallelic"], "any"),
                           (["--remove-multiallelic", "snp-only"], "snp-only"),
                           (["--remove-multiallelic", "indel-only"], "indel-only"),
                           (["--remove-multiallelic", "off"], "off")):
        config = resolve_harmonisation_configuration(args)
        assert load_policies(config.modules.harmonisation.policies).get("allele.remove_multiallelic") == expected
    with pytest.raises(SystemExit):
        parser.parse_args(["--remove-multiallelic", "mixed"])
