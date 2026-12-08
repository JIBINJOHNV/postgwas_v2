"""Exercise independent study and reference missing-AF policies on a VCF."""

import csv
import shutil
import subprocess
from pathlib import Path

import pytest
from rich.text import Text

from postgwas.cli.common import get_common_sumstat_filter_parser, sumstat_summary_arg_parser
from postgwas.config import load_configuration
from postgwas.modules.filtering.service import run_sumstat_filter
from postgwas.modules.qc_summary.assessment import run_vcf_qc_assessment
from postgwas.modules.qc_summary.service import resolve_qc_summary_configuration


@pytest.mark.skipif(not shutil.which("bcftools"), reason="bcftools is required")
@pytest.mark.parametrize("study_action", ["keep", "remove"])
@pytest.mark.parametrize("reference_action", ["keep", "remove"])
def test_missing_frequency_actions_are_independent(tmp_path, study_action, reference_action):
    vcf = tmp_path / "study_GRCh37_merged.vcf"
    header = [
        "##fileformat=VCFv4.2",
        "##genome_build=GRCh37",
        "##postgwas_version=test-version",
        "##postgwas_dataset_id=study",
        "##postgwas_vcf_status=complete",
        "##contig=<ID=6,length=171115067>",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Study AF">',
        '##INFO=<ID=EUR,Number=A,Type=Float,Description="Reference AF">',
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Study AF">',
        '##FORMAT=<ID=SI,Number=1,Type=Float,Description="Imputation quality">',
        '##FORMAT=<ID=LP,Number=1,Type=Float,Description="Negative log10 P">',
        '##FORMAT=<ID=NEF,Number=1,Type=Float,Description="Effective N">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSTUDY",
    ]
    frequencies = [
        ("agree", "0.1", "0.1", "0.1"),
        ("missing_format", ".", "0.1", "0.1"),
        ("missing_study", "0.1", ".", "0.1"),
        ("missing_reference", "0.1", "0.1", "."),
        ("missing_both", "0.1", ".", "."),
        ("discordant", "0.1", "0.1", "0.5"),
    ]
    rows = [
        f"6\t{position}\t{variant}\tA\tC\t.\tPASS\t"
        f"AF={study};EUR={reference}\tAF:SI:LP:NEF\t{sample}:0.9:7:1000"
        for position, (variant, sample, study, reference) in enumerate(frequencies, 1)
    ]
    vcf.write_text("\n".join(header + rows) + "\n")
    options = [
        "--missing-study-af-action", study_action,
        "--missing-reference-af-action", reference_action,
    ]
    filtering_args = get_common_sumstat_filter_parser().parse_args(options)
    filtering_args.vcf = vcf
    filtering_args.dataset_id = "study"
    filtering_args.output_directory = tmp_path / "filter"
    filtering_args.threads = 1
    result = run_sumstat_filter(filtering_args)
    observed = subprocess.check_output(
        ["bcftools", "query", "-f", "%ID\\n", result["filtered_vcf"]], text=True,
    ).splitlines()
    expected = ["agree"]
    if study_action == "keep":
        expected.extend(["missing_format", "missing_study"])
    if reference_action == "keep":
        expected.append("missing_reference")
        if study_action == "keep":
            expected.append("missing_both")
    assert observed == expected
    with Path(result["filter_reason_summary"]).open(newline="", encoding="utf-8") as handle:
        filtering_rows = list(csv.DictReader(handle, delimiter="\t"))
    reference_filter, = [
        row for row in filtering_rows
        if row["record_type"] == "rule" and row["reason"] == "Missing INFO/EUR"
    ]
    assert reference_filter["variant_count"] == "2"
    assert reference_filter["action"] == reference_action
    assert sum(
        int(row["variant_count"])
        for row in filtering_rows if row["record_type"] == "primary_removal"
    ) == len(frequencies) - len(expected)
    with Path(result["filter_summary_csv"]).open(newline="", encoding="utf-8") as handle:
        filter_summary, *filter_details = csv.DictReader(handle)
    assert int(filter_summary["variants_removed"]) == len(frequencies) - len(expected)
    assert next(
        row for row in filter_details
        if row["record_type"] == "rule" and row["reason"] == "Missing INFO/EUR"
    )["variant_count"] == reference_filter["variant_count"]
    filtering_html = Path(result["filter_html_report"]).read_text(encoding="utf-8")
    assert '<th scope="col">Variant count</th>' in filtering_html
    assert "<summary>Removal accounting and FILTER IDs</summary>" in filtering_html

    qc_args = sumstat_summary_arg_parser().parse_args(options)
    configuration = resolve_qc_summary_configuration(qc_args)
    defaults = load_configuration()
    qc = run_vcf_qc_assessment(
        vcf_path=vcf, output_directory=tmp_path / "qc", dataset_id="study",
        external_af_name="EUR", configuration=configuration.modules.qc_summary,
        bcftools_bin="bcftools", threads=1,
        genome_build_header=defaults.modules.harmonisation.vcf_processing.genome_build_header,
        supported_genome_builds=tuple(defaults.resources.genomes),
    )
    assert qc["raw"]["external_af_missing"] == 2
    assert qc["raw"]["study_af_missing"] == 2
    assert qc["raw"]["format_af_missing"] == 1
    assert qc["qc_passed"]["num_records"] == len(expected)
    assert qc["variant_qc_policy"] == result["variant_qc_policy"]
    summary_path = Path(qc["reports"]["csv"])
    with summary_path.open(newline="", encoding="utf-8") as handle:
        summary, = csv.DictReader(handle)
    assert int(summary["passed_all_checks"]) == len(expected)
    assert int(summary["failed_at_least_one_check"]) == len(frequencies) - len(expected)
    assert float(summary["percent_passed"]) == pytest.approx(100 * len(expected) / len(frequencies))
    with Path(qc["reports"]["summary"]).open(newline="", encoding="utf-8") as handle:
        metrics = csv.DictReader(handle, delimiter="\t")
        assert metrics.fieldnames == [
            "metric_group", "metric", "all_input_variants", "variants_passing_all_checks",
        ]
    with Path(qc["reports"]["rules"]).open(newline="", encoding="utf-8") as handle:
        reference_reason, = [
            row for row in csv.DictReader(handle, delimiter="\t")
            if row["reason"] == "Reference allele frequency missing"
        ]
    assert reference_reason["variant_count"] == "2"
    assert reference_reason["action"] == (
        "Fail this check" if reference_action == "remove" else "Pass this check"
    )
    qc_html = Path(qc["reports"]["html"]).read_text(encoding="utf-8")
    assert "<h1>GWAS-VCF QC Summary</h1>" in qc_html
    assert '<th scope="col">Variant count</th>' in qc_html


@pytest.mark.parametrize(
    "parser_factory,module_name",
    [
        (sumstat_summary_arg_parser, "qc_summary"),
        (get_common_sumstat_filter_parser, "filtering"),
    ],
)
def test_missing_frequency_help_and_validation(parser_factory, module_name):
    configuration = load_configuration()
    module = getattr(configuration.modules, module_name)
    policies = module.rules if module_name == "qc_summary" else module
    policies.missing_study_af_action = "keep"
    policies.missing_reference_af_action = "remove"
    parser = parser_factory(configuration=configuration)
    for field, expected_default in (
        ("missing_study_af_action", "keep"),
        ("missing_reference_af_action", "remove"),
    ):
        option = "--" + field.replace("_", "-")
        action = next(item for item in parser._actions if item.dest == field)
        assert f"Default: {expected_default}" in Text.from_markup(action.help).plain
        assert not hasattr(parser.parse_args([]), field)
        with pytest.raises(SystemExit) as error:
            parser.parse_args([option, "ignore"])
        assert error.value.code == 2
