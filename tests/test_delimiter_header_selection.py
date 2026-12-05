"""Header-aware detection is opt-in; general table contracts stay unchanged."""

import pytest

from postgwas.core.io.delimiters import detect_delimiter


@pytest.mark.parametrize("header_check, expected", [(None, " "), (lambda row: all(value.strip() for value in row), "\t")])
def test_header_check_excludes_artificial_empty_columns(tmp_path, header_check, expected):
    source = tmp_path / "padded.tsv"
    source.write_text("CHR \t BP \t BETA\n1 \t 100 \t 0.1\n")
    original = source.read_bytes()

    result = detect_delimiter(
        source, candidates=["tab", "space"], minimum_columns=2,
        maximum_columns=10, sample_lines=2, header_check=header_check,
    )

    assert result.value == expected
    assert source.read_bytes() == original


def test_header_check_can_reject_all_consistent_candidates(tmp_path):
    source = tmp_path / "empty_header.tsv"
    source.write_text("CHR\t\tBETA\n1\t100\t0.1\n")

    result = detect_delimiter(
        source, candidates=["tab", "space"], minimum_columns=2,
        maximum_columns=10, sample_lines=2, fail_policy="unknown",
        header_check=lambda row: all(value.strip() for value in row),
    )

    assert result.kind == "unknown"


def test_headerless_detection_keeps_numeric_first_row(tmp_path):
    source = tmp_path / "headerless.txt"
    source.write_text("1|100|0.1\n2|200|0.2\n")

    result = detect_delimiter(
        source, candidates=["tab", "pipe"], minimum_columns=2,
        maximum_columns=10, sample_lines=2,
    )

    assert result.value == "|"
    assert result.column_count == 3


def test_harmonisation_reports_unverified_parser_header(tmp_path, monkeypatch):
    import polars as pl
    from unittest.mock import Mock

    from postgwas.modules.harmonisation import input_validation

    source = tmp_path / "study.tsv"
    source.write_text("CHR\tPOS\tP\n1\t10\t0.05\n", encoding="utf-8")
    logger = Mock()

    def unreadable_header(*args, **kwargs):
        raise pl.exceptions.ComputeError("malformed CSV quoting")

    monkeypatch.setattr(input_validation.pl, "read_csv", unreadable_header)
    valid, problems = input_validation.validate_header(
        {"chr_col": "CHR", "pos_col": "POS", "pval_col": "P"}, str(source), logger=logger,
    )

    assert valid
    assert [(problem.config_key, problem.severity) for problem in problems] == [
        ("input.delimiter", "warning"),
    ]
    assert "malformed CSV quoting" in problems[0].issue
    assert "malformed CSV quoting" in logger.warn.call_args.args[0]
    logger.info.assert_not_called()


def test_harmonisation_header_uses_the_declared_separator(tmp_path):
    from postgwas.modules.harmonisation.input_validation import validate_header

    source = tmp_path / "study.csv"
    source.write_text("CHR,POS,P\n1,10,0.05\n", encoding="utf-8")
    mapping = {"chr_col": "CHR", "pos_col": "POS", "pval_col": "P"}
    valid, problems = validate_header({**mapping, "delimiter": "tab"}, str(source))
    assert not valid
    assert {problem.config_key for problem in problems if problem.category == "column_not_found"} == set(mapping)

    valid, problems = validate_header({**mapping, "delimiter": "comma"}, str(source))
    assert valid
    assert not problems
