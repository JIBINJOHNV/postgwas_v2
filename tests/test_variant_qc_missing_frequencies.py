"""Exercise independent study and reference missing-AF policies on a VCF."""

import shutil
import subprocess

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
