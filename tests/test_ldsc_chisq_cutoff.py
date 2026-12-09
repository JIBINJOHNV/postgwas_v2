"""Regression tests for the LDSC hard chi-square cutoff modes."""

from argparse import Namespace
import gzip

import pytest
from pydantic import ValidationError

from postgwas.cli.common import get_ldsc_pipeline_parser
from postgwas.core.errors import ConfigurationError
from postgwas.modules.ldsc.ldsc_runner import (
    LDSCError,
    LDSCReferenceValidation,
    _auto_chisq_filter,
)
from postgwas.modules.ldsc.service import resolve_ldsc_configuration


def test_auto_chisq_cutoff_uses_complete_rows_matching_both_references(tmp_path):
    source = tmp_path / "original.sumstats.gz"
    filtered = tmp_path / "filtered.sumstats.gz"
    reference = tmp_path / "reference.ldscore.gz"
    weights = tmp_path / "weights.ldscore.gz"

    def write_gzip(path, content):
        with gzip.open(path, "wt") as stream:
            stream.write(content)

    header = "SNP\tA1\tA2\tN\tZ\n"
    boundary = "rs1\tA\tG\t100000\t10\n"
    source_content = (
        header + boundary + "rs2\tA\tG\t80000\t11\n"
        "rs3\tA\tG\t500000\t1\nrs4\tA\tG\t900000\tNA\n"
    )
    write_gzip(source, source_content)
    ld_header = "CHR SNP BP L2\n"
    ld_rows = "1 rs1 1 1.0\n1 rs2 2 2.0\n1 rs4 4 1.5\n"
    write_gzip(reference, ld_header + ld_rows + "1 rs3 3 2.5\n")
    write_gzip(weights, ld_header + ld_rows)
    resources = LDSCReferenceValidation(
        None, tmp_path, tmp_path, (reference, weights), (reference,), (weights,),
    )

    metrics = _auto_chisq_filter(source, filtered, resources)

    assert metrics == {
        "cutoff": 100.0, "maximum_n": 100000.0, "munged_snps": 4,
        "complete_matched_snps": 2, "excluded_unmatched_or_incomplete": 2,
        "excluded_above_cutoff": 1, "retained_snps": 1,
    }
    with gzip.open(filtered, "rt") as stream:
        assert stream.read() == header + boundary
    with gzip.open(source, "rt") as stream:
        assert stream.read() == source_content

    write_gzip(weights, ld_header + "1 rs999 99 1.5\n")
    with pytest.raises(LDSCError, match="no complete SNPs"):
        _auto_chisq_filter(source, filtered, resources)


@pytest.mark.parametrize("value", ["auto", "80"])
def test_chisq_cutoff_resolves_from_cli_and_yaml(tmp_path, value):
    args = get_ldsc_pipeline_parser().parse_args(["--chisq-max", value])
    expected = "auto" if value == "auto" else 80.0
    assert resolve_ldsc_configuration(args).modules.ldsc.chisq_max == expected
    run_config = tmp_path / "ldsc.yaml"
    run_config.write_text(f"chisq_max: {value}\n", encoding="utf-8")
    assert resolve_ldsc_configuration(Namespace(
        run_config=str(run_config),
    )).modules.ldsc.chisq_max == expected


@pytest.mark.parametrize("value", ["0", "-1", "inf", "nan"])
def test_invalid_chisq_cutoff_fails_configuration_validation(value):
    args = get_ldsc_pipeline_parser().parse_args(["--chisq-max", value])
    with pytest.raises((ConfigurationError, ValidationError), match="chisq_max"):
        resolve_ldsc_configuration(args)
