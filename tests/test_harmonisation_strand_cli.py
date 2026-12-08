"""Configuration and help contracts for the strand options."""

import argparse

import pytest

from postgwas.core.errors import ConfigurationError
from postgwas.modules.harmonisation import cli
from postgwas.modules.harmonisation.policies import load_policies


def test_strand_cli_options_use_packaged_choices_and_no_argparse_defaults():
    parser = cli.get_harmonisation_parser()
    args = parser.parse_args([])
    assert len(cli.STRAND_CLI_POLICIES) == 7
    for policy in cli.STRAND_CLI_POLICIES:
        option = "--" + policy.key.replace(".", "-").replace("_", "-")
        action = next(action for action in parser._actions if option in action.option_strings)
        assert action.default == argparse.SUPPRESS
        assert not hasattr(args, action.dest)
        if policy.type == "enum":
            assert action.choices == policy.validator.members


def test_validation_help_describes_separate_concordance_outcome():
    parser = cli.get_harmonisation_parser()
    action = next(action for action in parser._actions if "--validate" in action.option_strings)
    assert "Report concordance findings without changing the harmonisation outcome" in action.help
    assert cli.format_cli_default(False) in action.help
    assert not hasattr(parser.parse_args([]), "validate")


def test_strand_cli_precedence_and_default(tmp_path):
    run = tmp_path / "run.yaml"
    run.write_text("policies:\n  strand:\n    af_tolerance: 0.15\n")
    config = cli.resolve_harmonisation_configuration([
        "--run-config", str(run),
        "--strand-unmatched-action", "retain",
        "--strand-af-tolerance", "0.25",
    ])
    policies = load_policies(config.modules.harmonisation.policies)
    assert policies.get("strand.unmatched_action") == "retain"
    assert policies.get("strand.af_tolerance") == 0.25
    assert policies.get("strand.palindromic_af_discordance_action") == "warn"


@pytest.mark.parametrize("value", ["-0.01", "1.01", "nan"])
def test_strand_tolerance_rejects_invalid_values(value):
    with pytest.raises(ConfigurationError, match="strand.af_tolerance"):
        config = cli.resolve_harmonisation_configuration([f"--strand-af-tolerance={value}"])
        load_policies(config.modules.harmonisation.policies)


@pytest.mark.parametrize("width", ["80", "120"])
def test_strand_help_preserves_separate_actions(monkeypatch, width):
    monkeypatch.setenv("COLUMNS", width)
    monkeypatch.setenv("NO_COLOR", "1")
    lines = cli.get_harmonisation_parser(add_help=True).format_help().splitlines()
    assert "Strand alignment and allele-frequency checks:" in lines
    option = next(i for i, line in enumerate(lines)
                  if line.lstrip().startswith("--strand-palindromic-af-discordance-action "))
    block = lines[option + 1:next(
        i for i in range(option + 1, len(lines)) if lines[i].lstrip().startswith("--")
    )]
    assert [line.lstrip().split()[1] for line in block if line.lstrip().startswith("•")] == [
        "warn", "reject", "fail",
    ]
    assert len({len(line) - len(line.lstrip()) for line in block if line.strip()}) == 1
    assert any("Default: warn" in line for line in block)

def test_retention_cli_resolves_all_policy_overrides():
    args = [
        "--strand-multiallelic-action", "assume-pairwise",
        "--eaf-missing-action", "reject",
        "--eaf-missing-fallback", "orientation-panel",
        "--eaf-degenerate-action", "null",
        "--info-missing-action", "fail",
        "--info-out-of-range-action", "keep",
    ]
    config = cli.resolve_harmonisation_configuration(args)
    policies = load_policies(config.modules.harmonisation.policies)
    assert policies.get("strand.multiallelic_action") == "assume-pairwise"
    assert policies.get("eaf.missing_action") == "reject"
    assert policies.get("eaf.missing_fallback") == "orientation-panel"
    assert policies.get("eaf.degenerate") == "null"
    assert policies.get("info.on_missing") == "fail"
    assert policies.get("info.out_of_range") == "keep"


@pytest.mark.parametrize(("missing_action", "expected_rows"), [("retain", 2), ("reject", 1)])
def test_missing_eaf_policy_preserves_other_final_checks(missing_action, expected_rows):
    import polars as pl

    from postgwas.modules.harmonisation.effect_validation import final_completeness_check

    config = cli.resolve_harmonisation_configuration(["--eaf-missing-action", missing_action])
    policies = load_policies(config.modules.harmonisation.policies).with_overrides({
        "final_check.require": ["eaf", "beta"],
    })
    frame = pl.DataFrame({"EAF": [None, 0.2, 0.2], "BETA": [0.1, 0.2, None]})
    result, qc, _ = final_completeness_check(
        "1", frame, {"eaf_col": "EAF", "beta_or_col": "BETA"}, policies=policies,
    )
    assert result.height == expected_rows
    assert qc["removed_by_reason"]["final_missing_beta"] == 1
    assert qc["missing_by_field"]["eaf"] == 1


def test_out_of_range_info_keep_preserves_original_finite_value():
    import polars as pl

    from postgwas.modules.harmonisation.imputation_quality import harmonise_imputation_quality

    config = cli.resolve_harmonisation_configuration([])
    policies = load_policies(config.modules.harmonisation.policies)
    frame = pl.DataFrame({
        "CHR": ["1", "1", "1"], "POS": [1, 2, 3],
        "EA": ["A"] * 3, "OA": ["G"] * 3, "INFO": [1.12, 1.02, None],
    })
    mapping = {
        "chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA",
        "imp_info_col": "INFO", "info_source": "internal",
        "resolved_info_score_type": "standard_info",
    }
    result, qc, updated = harmonise_imputation_quality("1", frame, mapping, policies=policies)
    assert result[updated["imp_info_col"]].to_list() == [1.12, 1.0, None]
    assert qc["retained_out_of_range"] == 1
    assert qc["rejected_out_of_range"] == 0


def test_orientation_frequency_fallback_excludes_self_comparison(tmp_path):
    import polars as pl

    from postgwas.modules.harmonisation.allele_frequency import harmonise_allele_frequency

    orientation = tmp_path / "orientation.tsv"
    orientation.write_text("CHR\tPOS\tREF\tALT\tEUR\n1\t10\tG\tA\t0.30\n1\t20\tG\tA\t0.35\n")
    frame = pl.DataFrame({
        "CHR": ["1", "1"], "POS": [10, 20], "EA": ["A", "A"], "OA": ["G", "G"],
        "EAF": [None, 0.4], "BETA": [0.2, 0.3],
    })
    mapping = {
        "chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA",
        "eaf_col": "EAF", "beta_or_col": "BETA",
        "gwas_outputname": "study", "output_folder": str(tmp_path),
    }
    panel_mapping = {"chr": "CHR", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
    layout = {
        "frequency_qc_directory": "eaf_qc",
        "missing_eaf": "eaf_qc/{dataset_id}_missing_chr{chromosome}.tsv",
        "out_of_range_eaf": "eaf_qc/{dataset_id}_range_chr{chromosome}.tsv",
        "post_orientation_duplicates": "eaf_qc/{dataset_id}_duplicates_chr{chromosome}.tsv",
    }
    config = cli.resolve_harmonisation_configuration(["--eaf-missing-fallback", "orientation-panel"])
    policies = load_policies(config.modules.harmonisation.policies)
    result, qc, _ = harmonise_allele_frequency(
        "1", frame, mapping, layout, "\t",
        external_eaf_colmap=panel_mapping, default_eaf_colmap=panel_mapping,
        default_eaf_file=str(orientation), default_eaf_column="EUR",
        study_decision={"strand": "forward", "eaf_is_maf": False, "effect_type": "beta"},
        policies=policies,
    )
    assert result["EAF"].to_list() == [0.3, 0.4]
    assert qc["orientation_eaf_fallback_count"] == 1
    assert qc["strand_af_comparable"] == 1
    audit = pl.read_csv(tmp_path / "eaf_qc/study_missing_chr1.tsv", separator="\t")
    assert audit["__postgwas_orientation_eaf_fallback"].to_list() == [True]


def test_default_unmatched_retention_preserves_study_values(tmp_path):
    import polars as pl

    from postgwas.modules.harmonisation.strand import harmonise_strand_orientation

    reference = tmp_path / "orientation.tsv"
    reference.write_text("CHR\tPOS\tREF\tALT\tEUR\n1\t10\tG\tA\t0.30\n")
    frame = pl.DataFrame({
        "CHR": ["1"] * 5, "POS": [10, 11, 12, 13, 14],
        "EA": ["A", "A", "A", "A", "GG"], "OA": ["G", "G", "G", "G", "G"],
        "EAF": [0.1, 0.2, 0.3, 0.4, 0.5], "BETA": [0.2] * 5, "Z": [2.0] * 5,
    })
    columns = {
        "chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA",
        "eaf_col": "EAF", "beta_or_col": "BETA", "imp_z_col": "Z",
    }
    panel = {"chr": "CHR", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
    config = cli.resolve_harmonisation_configuration([])
    result, qc, _ = harmonise_strand_orientation(
        "1", frame, columns, str(reference), "EUR", panel,
        defer_reference_to_converter=True,
        study_decision={"strand": "forward", "eaf_is_maf": False, "effect_type": "beta"},
        policies=load_policies(config.modules.harmonisation.policies),
    )
    assert result["POS"].to_list() == [10, 11, 12, 13, 14]
    assert result["EA"].to_list() == ["A", "A", "A", "A", "GG"]
    assert result["BETA"].to_list() == [0.2] * 5
    assert result["Z"].to_list() == [2.0] * 5
    assert result["EAF"].to_list() == pytest.approx([0.1, 0.2, 0.3, 0.4, 0.5])
    assert result["strand_reference_af"].to_list() == [0.3, None, None, None, None]
    assert qc["reference_unmatched_detected"] == 4
    assert qc["reference_unmatched_retained"] == 4
    assert qc["reference_unmatched"] == 0


@pytest.mark.parametrize("action", [None, "reject", "fail"])
def test_ambiguous_indels_are_forwarded_with_study_allele_order(tmp_path, action):
    import polars as pl

    from postgwas.modules.harmonisation.strand import StrandOrientationError, harmonise_strand_orientation

    reference = tmp_path / "orientation.tsv"
    reference.write_text("CHR\tPOS\tREF\tALT\tEUR\n" + "".join(
        f"1\t{pos}\tTA\tTAA\t0.30\n1\t{pos}\tTAA\tTA\t0.70\n" for pos in (1, 5, 9)
    ))
    frame = pl.DataFrame({
        "CHR": ["1"] * 3, "POS": [1, 5, 9], "EA": ["TA"] * 3, "OA": ["TAA"] * 3,
        "BETA": [0.2] * 3, "Z": [2.0] * 3,
    })
    columns = {"chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA",
               "beta_or_col": "BETA", "imp_z_col": "Z"}
    panel = {"chr": "CHR", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
    config = cli.resolve_harmonisation_configuration(["--strand-ambiguous-action", action] if action else [])
    kwargs = {
        "defer_reference_to_converter": True,
        "study_decision": {"strand": "forward", "eaf_is_maf": False, "effect_type": "beta"},
        "policies": load_policies(config.modules.harmonisation.policies),
    }
    if action == "fail":
        with pytest.raises(StrandOrientationError, match="ambiguously oriented"):
            harmonise_strand_orientation("1", frame, columns, str(reference), "EUR", panel, **kwargs)
        return
    result, qc, _ = harmonise_strand_orientation("1", frame, columns, str(reference), "EUR", panel, **kwargs)
    expected = [] if action == "reject" else [
        (pos, "TAA", "TA", 0.2, 2.0, None) for pos in (1, 5, 9)
    ]
    assert result.select("POS", "OA", "EA", "BETA", "Z", "strand_reference_af").rows() == expected
    assert qc["reference_ambiguous_forwarded"] == len(expected)
    assert qc["reference_ambiguous"] == 3 - len(expected)


def test_forwarded_ambiguous_rows_balance_the_strand_summary():
    from postgwas.modules.harmonisation.qc_reporting import summarise_strand_orientation

    qc = {
        "status": "success",
        "initial_variants": 3,
        "final_variants": 3,
        "reference_population_column": "EUR",
        "study_strand_consensus": "forward",
        "reference_file": "panel.tsv",
        "reference_unmatched": 0,
        "palindromic_ambiguous": 0,
        "reference_ambiguous": 0,
        "actions": {
            "forward": 1,
            "reference_unmatched_retained": 1,
            "reference_ambiguous_retained": 1,
        },
    }
    summary = summarise_strand_orientation({
        "completed": ["1"],
        "chromosome_summaries": {"1": {"stage_qc": {"eaf_qc": {"strand_orientation": qc}}}},
    })
    assert summary["status"] == "success"
    assert summary["variants_matched"] == 1
    assert summary["reference_ambiguous_forwarded"] == 1
    assert summary["accounting_balanced"] is True
