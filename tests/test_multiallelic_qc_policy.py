"""Check that QC assessment and BCFtools filtering select the same VCF sites."""

from argparse import Namespace
from pathlib import Path
import shutil
import subprocess

import pytest

from postgwas.cli.common import get_common_sumstat_filter_parser, sumstat_summary_arg_parser
from postgwas.config import load_configuration
from postgwas.config.models.modules.qc_summary import QCSummaryConfig
from postgwas.modules.filtering.service import run_sumstat_filter
from postgwas.modules.qc_summary.assessment import run_vcf_qc_assessment


BCFTOOLS = shutil.which("bcftools")
TABIX = shutil.which("tabix")


def write_vcf(path):
    header = """##fileformat=VCFv4.2
##genome_build=GRCh37
##postgwas_version="test"
##postgwas_dataset_id="study"
##postgwas_vcf_status="complete"
##postgwas_af_source="study column"
##postgwas_info_source="study column"
##postgwas_population_af_fields="INFO/AF | INFO/EUR"
##postgwas_pvalue_harmonisation="validated negative-log10 P-value"
##contig=<ID=1,length=1000>
##contig=<ID=2,length=1000>
##INFO=<ID=AF,Number=A,Type=Float,Description="Study allele frequency">
##INFO=<ID=EUR,Number=A,Type=Float,Description="Reference allele frequency">
##FORMAT=<ID=AF,Number=A,Type=Float,Description="Study allele frequency">
##FORMAT=<ID=SI,Number=1,Type=Float,Description="Imputation quality">
##FORMAT=<ID=LP,Number=1,Type=Float,Description="Negative log10 P-value">
##FORMAT=<ID=NEF,Number=1,Type=Float,Description="Effective sample size">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSTUDY
"""
    records = [
        ("1", 99, "nearby_deletion", "AA", "A"),
        ("1", 100, "split_snp_1", "A", "T"),
        ("1", 100, "split_snp_2", "A", "G"),
        ("1", 200, "duplicate_1", "A", "C"),
        ("1", 200, "duplicate_2", "A", "C"),
        ("1", 201, "different_position", "A", "T"),
        ("1", 300, "split_indel_1", "A", "AT"),
        ("1", 300, "split_indel_2", "A", "AG"),
        ("1", 400, "native_mixed", "A", "T,AT"),
        ("1", 500, "native_snp", "A", "C,G"),
        ("1", 600, "native_indel", "A", "AC,AG"),
        ("1", 700, "native_other", "AC", "GT,TT"),
        ("2", 100, "different_chromosome", "A", "G"),
    ]
    with path.open("w") as output:
        output.write(header)
        for chrom, pos, name, ref, alt in records:
            af = ",".join(["0.2"] * len(alt.split(",")))
            output.write(
                f"{chrom}\t{pos}\t{name}\t{ref}\t{alt}\t.\tPASS\tAF={af};EUR={af}"
                f"\tAF:SI:LP:NEF\t{af}:0.95:8:1000\n"
            )
    return {record[2] for record in records}


def query(vcf, pattern):
    return subprocess.check_output([BCFTOOLS, "query", "-f", pattern, str(vcf)], text=True)


@pytest.mark.skipif(not BCFTOOLS or not TABIX, reason="Requires BCFtools and Tabix")
@pytest.mark.parametrize(("mode", "selected"), [
    ("off", set()),
    ("snp-only", {"split_snp_1", "split_snp_2", "native_snp"}),
    ("indel-only", {"split_indel_1", "split_indel_2", "native_indel"}),
    ("any", {"split_snp_1", "split_snp_2", "split_indel_1", "split_indel_2",
             "native_snp", "native_indel", "native_mixed", "native_other"}),
])
def test_multiallelic_sites_in_qc_hard_and_soft_filtering(tmp_path, mode, selected):
    raw = tmp_path / "study.vcf"
    record_ids = write_vcf(raw)
    vcf = tmp_path / "study.vcf.gz"
    subprocess.run([BCFTOOLS, "view", "-Oz", "-o", str(vcf), str(raw)], check=True)
    subprocess.run([TABIX, "-p", "vcf", str(vcf)], check=True)
    configuration = load_configuration()
    qc_document = configuration.modules.qc_summary.model_dump()
    qc_document["rules"].update(include_indels=True, remove_multiallelic=mode)
    assessment = run_vcf_qc_assessment(
        vcf_path=vcf, output_directory=tmp_path / "qc", dataset_id="study",
        external_af_name="EUR", configuration=QCSummaryConfig.model_validate(qc_document),
        bcftools_bin=BCFTOOLS,
        genome_build_header=configuration.modules.harmonisation.vcf_processing.genome_build_header,
        supported_genome_builds=tuple(configuration.resources.genomes), threads=1,
    )
    result = run_sumstat_filter(Namespace(
        vcf=vcf, dataset_id="study", output_directory=tmp_path / "filter",
        include_indels=True, remove_multiallelic=mode, write_soft_filter_vcf=True, threads=1,
    ))
    assert assessment["qc_passed"]["num_records"] == result["variants_after"] == len(record_ids - selected)
    assert set(query(result["filtered_vcf"], "%ID\n").splitlines()) == record_ids - selected
    soft = dict(
        row.split("\t") for row in query(result["soft_filtered_vcf"], "%ID\t%FILTER\n").splitlines()
    )
    tag = configuration.modules.filtering.filter_reason_ids.multiallelic
    assert soft.keys() == record_ids
    assert {name for name, tags in soft.items() if tag in tags.split(";")} == selected
    for key in ("filtered_vcf", "soft_filtered_vcf"):
        header = subprocess.check_output([BCFTOOLS, "view", "-h", str(Path(result[key]))], text=True)
        assert f"##INFO=<ID={tag}," not in header
    assert result["filter_reason_reconciled"]


@pytest.mark.parametrize("parser_factory", [
    get_common_sumstat_filter_parser, sumstat_summary_arg_parser,
])
def test_shared_multiallelic_cli_modes(parser_factory):
    parser = parser_factory()
    assert not hasattr(parser.parse_args([]), "remove_multiallelic")
    assert parser.parse_args(["--remove-multiallelic"]).remove_multiallelic == "any"
    for mode in ("off", "snp-only", "indel-only", "any"):
        assert parser.parse_args(["--remove-multiallelic", mode]).remove_multiallelic == mode
    with pytest.raises(SystemExit):
        parser.parse_args(["--remove-multiallelic", "mixed"])


@pytest.mark.skipif(not BCFTOOLS or not TABIX, reason="Requires BCFtools and Tabix")
def test_active_filter_without_matching_sites_retains_plain_vcf_records(tmp_path):
    vcf = tmp_path / "study.vcf"
    write_vcf(vcf)
    eligible = {"nearby_deletion", "duplicate_1", "duplicate_2", "different_position"}
    vcf.write_text("".join(
        line for line in vcf.read_text().splitlines(keepends=True)
        if line.startswith("#") or line.split("\t")[2] in eligible
    ))
    result = run_sumstat_filter(Namespace(
        vcf=vcf, dataset_id="study", output_directory=tmp_path / "filter",
        include_indels=True, remove_multiallelic="any", write_soft_filter_vcf=True, threads=1,
    ))
    assert set(query(result["filtered_vcf"], "%ID\n").splitlines()) == eligible
    assert result["filter_reason_reconciled"]
