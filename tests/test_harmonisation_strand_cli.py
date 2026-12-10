"""Configuration and help contracts for the strand options."""

import argparse

import pytest
from rich.text import Text

from postgwas.core.errors import ConfigurationError
from postgwas.modules.harmonisation import cli
from postgwas.modules.harmonisation.policies import load_policies


@pytest.mark.parametrize("option", [
    "--strand-mode", "--zero-p-action", "--raw-p-output-action",
    "--orientation-af-source", "--comparison-af-source",
    "--eaf-missing-action",
])
def test_harmonisation_help_explains_each_choice_on_a_coloured_row(option):
    parser = cli.get_harmonisation_parser()
    action = next(action for action in parser._actions if option in action.option_strings)
    markup = Text.from_markup(action.help)
    colours = [(markup.plain[span.start:span.end], span.style) for span in markup.spans]
    assert ("Default:", "bold green") in colours
    assert ("Available options:", "bold bright_yellow") in colours
    for choice in action.choices:
        assert (choice, "bright_yellow") in colours

    lines = [line.strip() for line in parser.format_help().splitlines()]
    start = next(index for index, line in enumerate(lines) if line.startswith(option))
    end = next(index for index in range(start + 1, len(lines)) if lines[index].startswith("--"))
    assert [
        line.removeprefix("• ").partition(" — ")[0]
        for line in lines[start:end] if line.startswith("• ")
    ] == list(action.choices)


def test_strand_cli_options_use_packaged_choices_and_no_argparse_defaults():
    parser = cli.get_harmonisation_parser()
    args = parser.parse_args([])
    assert len(cli.STRAND_CLI_POLICIES) == 8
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
        i for i in range(option + 1, len(lines))
        if lines[i].lstrip().startswith("--") or (lines[i] and not lines[i].startswith(" "))
    )]
    assert [line.lstrip().split()[1] for line in block if line.lstrip().startswith("•")] == [
        "warn", "reject", "fail",
    ]
    label = next(line for line in block if line.strip() == "Available options:")
    column = label.index("Available options:")
    for line in block:
        if line.strip():
            expected_indent = 2 if line.lstrip().startswith("• ") else 0
            assert line.index(line.lstrip()) == column + expected_indent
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


def test_forwarded_rows_balance_the_strand_summary():
    from postgwas.modules.harmonisation.qc_reporting import summarise_strand_orientation

    qc = {
        "status": "success",
        "initial_variants": 4,
        "final_variants": 4,
        "reference_population_column": "EUR",
        "study_strand_consensus": "forward",
        "reference_file": "panel.tsv",
        "reference_unmatched": 0,
        "palindromic_ambiguous": 0,
        "reference_ambiguous": 0,
        "palindromic_conflicts_detected": 1,
        "palindromic_conflicts_forwarded": 1,
        "actions": {
            "forward": 1,
            "reference_unmatched_retained": 1,
            "reference_ambiguous_retained": 1,
            "palindromic_conflict_forwarded": 1,
        },
    }
    summary = summarise_strand_orientation({
        "completed": ["1"],
        "chromosome_summaries": {"1": {"stage_qc": {"eaf_qc": {"strand_orientation": qc}}}},
    })
    assert summary["status"] == "success"
    assert summary["variants_matched"] == 1
    assert summary["reference_ambiguous_forwarded"] == 1
    assert summary["palindromic_conflicts_forwarded"] == 1
    assert summary["accounting_balanced"] is True


@pytest.mark.parametrize(
    ("args", "expected_action", "expected_beta", "expected_eaf"),
    [
        ([], "palindromic_conflict_forwarded", -0.00170145, 0.380),
        (["--strand-palindromic-conflict-action", "retain-consensus"], "forward_swapped", 0.00170145, 0.620),
        (["--strand-palindromic-conflict-action", "reject"], None, None, None),
        (["--strand-ambiguous-action", "fail"], "fail", None, None),
    ],
)
def test_palindromic_conflict_actions(tmp_path, args, expected_action, expected_beta, expected_eaf):
    from unittest.mock import Mock

    import polars as pl

    from postgwas.modules.harmonisation.strand import StrandOrientationError, harmonise_strand_orientation

    # Real ADHD rs319948 at GRCh37 1:49093135 and its ALFA EUR allele pair.
    panel = tmp_path / "orientation.tsv"
    panel.write_text("CHR\tPOS\tREF\tALT\tEUR\n1\t49093135\tC\tG\t0.390707\n")
    frame = pl.DataFrame({
        "CHR": ["1"], "POS": [49093135], "EA": ["C"], "OA": ["G"],
        "BETA": [-0.00170145], "Z": [-0.181], "EAF": [0.380],
    })
    columns = {
        "chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA",
        "beta_or_col": "BETA", "imp_z_col": "Z", "eaf_col": "EAF",
    }
    mapping = {"chr": "CHR", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
    cfg = cli.resolve_harmonisation_configuration(args)
    logger = Mock()
    kwargs = {
        "study_decision": {
            "strand": "forward", "effect_type": "beta", "eaf_is_maf": False,
            "eaf_alignment": {"decision": "effect_allele_frequency"},
        },
        "policies": load_policies(cfg.modules.harmonisation.policies),
        "defer_reference_to_converter": True,
        "logger": logger,
    }
    if expected_action == "fail":
        with pytest.raises(StrandOrientationError, match="ambiguously oriented"):
            harmonise_strand_orientation("1", frame, columns, str(panel), "EUR", mapping, **kwargs)
        return

    result, qc, _ = harmonise_strand_orientation("1", frame, columns, str(panel), "EUR", mapping, **kwargs)
    assert qc["palindromic_conflicts_detected"] == 1
    [audit] = [
        record for record in logger.log.call_args_list
        if "Palindromic orientation conflict:" in record.args[1]
    ]
    assert "consensus_candidate_eaf" in audit.args[1]
    assert "palindromic_frequency_candidate" in audit.args[1]
    assert audit.kwargs["screen"] is False
    if expected_action is None:
        assert result.is_empty()
        assert qc["palindromic_frequency_conflict"] == 1
        return
    row = result.row(0, named=True)
    assert row["strand_action"] == expected_action
    assert row["BETA"] == pytest.approx(expected_beta)
    assert row["EAF"] == pytest.approx(expected_eaf)
    assert row["Z"] == pytest.approx(-0.181 if expected_beta < 0 else 0.181)
    if expected_action == "palindromic_conflict_forwarded":
        assert (row["EA"], row["OA"], row["strand_reference_af"]) == ("C", "G", None)
        assert qc["palindromic_conflicts_forwarded"] == 1
    else:
        assert (row["EA"], row["OA"]) == ("G", "C")
        assert qc["palindromic_conflicts_retained_consensus"] == 1
    assert qc["palindromic_frequency_conflict"] == 0


def test_harmonisation_help_groups_strand_options_in_workflow_order():
    parser = cli.get_harmonisation_parser(add_help=True)
    groups = {group.title: [action.option_strings[0] for action in group._group_actions]
              for group in parser._action_groups}
    assert list(groups)[2:] == [
        "Inputs and dataset selection", "Variant scope", "Run controls",
        "Allele-frequency reference panels", "Strand alignment and allele-frequency checks",
        "Effect-allele frequency handling", "Imputation quality", "P-value recovery and output",
        "Liftover", "Outputs and validation",
    ]
    strand = groups["Strand alignment and allele-frequency checks"]
    assert strand == [
        "--strand-mode", "--strand-unmatched-action", "--strand-ambiguous-action",
        "--strand-multiallelic-action", "--strand-palindromic-conflict-action",
        "--strand-af-tolerance", "--strand-af-discordance-action",
        "--strand-palindromic-af-discordance-action",
    ]
    assert set(groups["Run controls"]) == {
        "--threads", "--memory-gb", "--seed", "--hide-screen", "--resume", "--overwrite",
    }
    with pytest.raises(SystemExit):
        parser.parse_args(["--resume", "--overwrite"])


def test_concordance_keeps_forwarded_conflict_out_of_oriented_value_comparison():
    from types import SimpleNamespace
    import polars as pl

    from postgwas.modules.harmonisation.concordance.analysis import compare_input_to_vcf

    input_frame = pl.DataFrame({
        "CHR": [1], "BP": [101], "EA": ["A"], "OA": ["T"],
        "EAF": [0.2], "BETA": [0.2], "SE": [0.1], "Z": [2.0], "P": [0.01],
    })
    vcf_frame = pl.DataFrame({
        "CHROM": [1], "POS": [101], "ID": ["v1"], "REF": ["T"], "ALT": ["A"],
        "ES": [0.2], "AF": [0.2], "SE": [0.1], "EZ": [2.0], "LP": [2.0],
    })
    actions = vcf_frame.select("CHROM", "POS", "REF", "ALT").with_columns(
        pl.lit("palindromic_conflict_forwarded").alias("strand_action"),
    )
    mapping = SimpleNamespace(
        chromosome_column="CHR", position_column="BP", chromosome_position_column=None,
        effect_allele_column="EA", other_allele_column="OA", effect_allele_frequency_column="EAF",
        effect_column="BETA", standard_error_column="SE", z_score_column="Z", p_value_column="P",
    )
    defaults = cli.resolve_harmonisation_configuration([]).modules.harmonisation
    result = compare_input_to_vcf(
        input_frame, vcf_frame, mapping, effect_type="beta", p_value_type="raw",
        eaf_is_maf=False, strand_consensus="forward", settings=defaults.concordance_validation,
        policies=load_policies(defaults.policies), strand_action_frame=actions,
    )
    assert result.matched["match_type"].to_list() == ["palindromic_conflict_forwarded"]
    assert result.matched["orientation_comparable"].to_list() == [False]
    assert result.summary["palindromic_variants_excluded_from_orientation"] == 1


def test_remove_indels_resolves_yaml_default_and_explicit_cli_override(tmp_path):
    parser = cli.get_harmonisation_parser(add_help=True)
    group = next(group for group in parser._action_groups if group.title == "Variant scope")
    action = next(action for action in group._group_actions if "--remove-indels" in action.option_strings)
    assert action.default == argparse.SUPPRESS
    assert cli.format_cli_default(False) in action.help

    def remove_indels(args):
        config = cli.resolve_harmonisation_configuration(args)
        return load_policies(config.modules.harmonisation.policies).get("allele.remove_indels")

    assert remove_indels([]) is False
    assert remove_indels(["--remove-indels"]) is True
    config_file = tmp_path / "run.yaml"
    config_file.write_text("policies:\n  allele:\n    remove_indels: true\n")
    assert remove_indels(["--run-config", str(config_file)]) is True
    config_file.write_text("policies:\n  allele:\n    remove_indels: false\n")
    assert remove_indels(["--run-config", str(config_file), "--remove-indels"]) is True


@pytest.mark.parametrize(
    ("args", "kind"),
    [
        (["--remove-indels"], "indel"),
        (["--remove-indels", "--remove-mhc", "--mhc-chrom", "chr1",
          "--mhc-start", "102", "--mhc-end", "102"], "region"),
    ],
)
def test_user_exclusion_is_reported_separately_from_unmatched_variants(args, kind):
    import math
    from types import SimpleNamespace

    import polars as pl

    from postgwas.modules.harmonisation.concordance.analysis import compare_input_to_vcf

    config = cli.resolve_harmonisation_configuration(args)
    harmonisation = config.modules.harmonisation
    row = SimpleNamespace(
        chromosome_column="CHR", position_column="BP", chromosome_position_column=None,
        effect_allele_column="EA", other_allele_column="OA", effect_allele_frequency_column="EAF",
        effect_column="BETA", standard_error_column="SE", z_score_column=None, p_value_column="P",
        external_eaf_file=None, external_eaf_column=None,
    )
    input_frame = pl.DataFrame({
        "CHR": [1, 1], "BP": [101, 102], "EA": ["AC", "AT"], "OA": ["GT", "A"],
        "EAF": [0.2, 0.3], "BETA": [0.2, 0.1], "SE": [0.1, 0.1], "P": [0.05, 0.3],
    })
    vcf_frame = pl.DataFrame({
        "CHROM": [1], "POS": [101], "ID": ["mnv"], "REF": ["GT"], "ALT": ["AC"],
        "ES": [0.2], "SE": [0.1], "EZ": [2.0], "AF": [0.2], "LP": [-math.log10(0.05)],
    })
    result = compare_input_to_vcf(
        input_frame, vcf_frame, row, effect_type="beta", p_value_type="raw",
        eaf_is_maf=False, settings=harmonisation.concordance_validation,
        policies=load_policies(harmonisation.policies),
    )
    assert result.summary[f"input_excluded_{kind}_rows"] == 1
    assert result.summary["input_only_variants"] == 0
    assert result.summary["matched_variants"] == 1
    assert result.input_only["not_retained_reason"].to_list() == [f"{kind}_excluded_by_user"]


def test_palindromic_filter_cli_uses_yaml_defaults_and_separate_enable_flag(tmp_path):
    parser = cli.get_harmonisation_parser(add_help=True)
    scope = next(group for group in parser._action_groups if group.title == "Variant scope")
    actions = {action.dest: action for action in scope._group_actions}
    for name, default in (("remove_palindromic", False), ("palindromic_maf_min", 0.4)):
        assert actions[name].default == argparse.SUPPRESS
        assert cli.format_cli_default(default) in actions[name].help

    config_file = tmp_path / "palindromic.yaml"
    config_file.write_text("policies:\n  allele:\n    remove_palindromic: true\n    palindromic_maf_min: 0.45\n")

    def resolved(args):
        config = cli.resolve_harmonisation_configuration(args)
        policies = load_policies(config.modules.harmonisation.policies)
        return policies.get("allele.remove_palindromic"), policies.get("allele.palindromic_maf_min")

    assert resolved([]) == (False, 0.4)
    assert resolved(["--palindromic-maf-min", "0"]) == (False, 0.0)
    assert resolved(["--remove-palindromic"]) == (True, 0.4)
    assert resolved(["--run-config", str(config_file)]) == (True, 0.45)
    assert resolved(["--run-config", str(config_file), "--palindromic-maf-min", "0.50"]) == (
        True, 0.5,
    )


@pytest.mark.parametrize("value", ["-0.01", "0.51", "nan", "inf", "invalid"])
def test_palindromic_filter_rejects_invalid_cutoffs(value):
    with pytest.raises(ConfigurationError, match="palindromic"):
        config = cli.resolve_harmonisation_configuration([f"--palindromic-maf-min={value}"])
        load_policies(config.modules.harmonisation.policies)


@pytest.mark.parametrize(
    ("enable", "cutoff", "external", "fallback", "expected"),
    [
        (False, 0.42, False, False, []),
        (True, 0.42, False, False, [1, 2, 5, 6]),
        (True, 0.42, True, False, [1, 2, 5, 6]),
        (True, 0.42, True, True, [1, 2, 5, 6]),
        (True, 0.0, True, False, [1, 2, 3, 4, 5, 6]),
        (True, 0.5, False, False, [5, 6]),
        (True, 0.05, False, False, [1, 2, 3, 4, 5, 6]),
    ],
)
def test_palindromic_filter_uses_the_selected_working_eaf(
    tmp_path, enable, cutoff, external, fallback, expected,
):
    import polars as pl

    from postgwas.modules.harmonisation.allele_frequency import harmonise_allele_frequency
    from postgwas.modules.harmonisation.rejects import RejectCollector, SOURCE_INPUT_ROW_COLUMN

    args = ["--strand-mode", "reference_aligned", "--palindromic-maf-min", str(cutoff)]
    if enable:
        args.append("--remove-palindromic")
    if fallback:
        args.extend(["--eaf-missing-fallback", "orientation-panel"])
    config = cli.resolve_harmonisation_configuration(args).modules.harmonisation
    positions = list(range(1, 11))
    frequencies = [0.42, 0.58, 0.419, 0.581, 0.5, None, 0.5, 0.67, 0.68, 0.69]
    study = pl.DataFrame({
        "CHR": ["1"] * 10, "POS": positions,
        "EA": ["A", "T", "G", "C", "T", "C", "A", "C", "G", "T"],
        "OA": ["T", "A", "C", "G", "A", "G", "G", "A", "A", "C"],
        "BETA": [0.1] * 10,
    }).with_row_index(SOURCE_INPUT_ROW_COLUMN, offset=1)
    if not external:
        study = study.with_columns(pl.Series("INTERNAL", frequencies))
    reference = study.select(
        pl.col("CHR").alias("CHROM"), "POS", pl.col("EA").alias("ALT"), pl.col("OA").alias("REF"),
    )
    orientation = tmp_path / "orientation.tsv"
    reference.with_columns(pl.Series("EUR", [0.22, 0.23, 0.24, 0.25, 0.26, 0.52, 0.48, 0.67, 0.68, 0.69])).write_csv(
        orientation, separator="\t",
    )
    frequency_file = tmp_path / "external.tsv"
    reference.with_columns(pl.Series("VALUE", frequencies)).write_csv(frequency_file, separator="\t")
    refmap = {"chr": "CHROM", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
    rejected = RejectCollector(
        source_snapshot=study, logger=None, out_path=str(tmp_path / "rejects.tsv"),
        delimiter="\t", compress=False,
    )
    result, qc, _ = harmonise_allele_frequency(
        "1", study,
        {
            "gwas_outputname": "study", "output_folder": str(tmp_path),
            "chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA",
            "beta_or_col": "BETA", "eaf_col": None if external else "INTERNAL",
            "eafcolumn": "VALUE" if external else None,
        },
        dict(config.output_layout.root), "\t",
        eaffile=str(frequency_file) if external else None,
        external_eaf_colmap=refmap,
        default_eaf_file=str(orientation), default_eaf_column="EUR", default_eaf_colmap=refmap,
        policies=load_policies(config.policies), rejects=rejected,
        study_decision={"strand": "forward", "effect_type": "beta", "eaf_is_maf": False if not external else None},
    )
    audit = rejected.frame()
    assert qc["palindromic_removed_by_user"] == len(expected)
    assert qc["palindromic_retained_by_user_filter"] == 6 - len(expected)
    assert qc["palindromic_at_user_filter"] == 6
    assert qc["palindromic_missing_eaf_at_user_filter"] == (0 if fallback else 1)
    assert qc["palindromic_at_user_maf_cutoff"] + qc["palindromic_missing_eaf_at_user_filter"] == (
        len(expected) if enable else 4
    )
    assert result["POS"].to_list() == [pos for pos in positions if pos not in expected]
    assert audit["POS"].cast(pl.Int64).to_list() == expected
    assert audit["reject_reason"].to_list() == ["palindromic_excluded_by_user"] * len(expected)
    assert set(result["BETA"]) == {0.1}
    if expected:
        details = dict(audit.select(pl.col("POS").cast(pl.Int64), "reject_detail").iter_rows())
        assert all(f"Minimum MAF {cutoff}" in detail for detail in details.values())
        assert "working EAF 0.5" in details[5]
        if external:
            assert "frequency source external_eaf" in details[5]
        if 6 in details:
            assert ("working EAF 0.52; frequency source orientation-panel fallback"
                    if fallback else "working EAF missing") in details[6]


def test_filtered_empty_chromosome_has_no_expected_adapter_output():
    from postgwas.modules.harmonisation.service import _completed_adapter_row_expectations

    dataset = {
        "completed": ["1", "2"],
        "completed_without_variants": ["1"],
        "chromosome_summaries": {"1": {"rows_out": 0}, "2": {"rows_out": 5}},
        "reconciliation": {"rows_exported": 5},
    }
    assert _completed_adapter_row_expectations(dataset) == {"2": 5}
    dataset.update(completed=["1"], reconciliation={"rows_exported": 0})
    assert _completed_adapter_row_expectations(dataset) == {}


def test_harmonisation_region_cli_uses_packaged_defaults_and_keeps_enable_separate(tmp_path):
    parser = cli.get_harmonisation_parser(add_help=True)
    scope = next(group for group in parser._action_groups if group.title == "Variant scope")
    actions = {action.dest: action for action in scope._group_actions}
    for name, value in (("remove_mhc", False), ("mhc_chrom", "6"), ("mhc_start", 25000000),
                        ("mhc_end", 35000000)):
        assert actions[name].default == argparse.SUPPRESS
        assert cli.format_cli_default(value) in actions[name].help

    def resolved(args):
        config = cli.resolve_harmonisation_configuration(args).modules.harmonisation
        policies = load_policies(config.policies)
        return (
            policies.get("chromosome.remove_mhc"), policies.get("chromosome.mhc_chromosome"),
            policies.get("chromosome.mhc_start"), policies.get("chromosome.mhc_end"),
        )

    assert resolved([]) == (False, "6", 25000000, 35000000)
    assert resolved(["--mhc-chrom", "chr8"]) == (False, "chr8", 25000000, 35000000)
    config_path = tmp_path / "region.yaml"
    config_path.write_text(
        "policies:\n  chromosome:\n    remove_mhc: true\n    mhc_chromosome: X\n"
        "    mhc_start: 100\n    mhc_end: 200\n"
    )
    assert resolved(["--run-config", str(config_path), "--mhc-end", "300"]) == (True, "X", 100, 300)


@pytest.mark.parametrize(
    "args",
    [
        ["--mhc-start", "0"],
        ["--mhc-start", "160", "--mhc-end", "159"],
        ["--mhc-end", "3.5"],
        ["--mhc-chrom", "not_a_chromosome"],
    ],
)
def test_harmonisation_region_cli_rejects_invalid_intervals(args):
    with pytest.raises(ConfigurationError, match=r"mhc[_-]"):
        config = cli.resolve_harmonisation_configuration(["--remove-mhc", *args]).modules.harmonisation
        load_policies(config.policies)


def test_liftover_cli_keeps_swaps_by_default_and_supports_source_only():
    defaults = load_policies(cli.resolve_harmonisation_configuration([]).modules.harmonisation.policies)
    assert defaults.get("vcf.liftover_enabled") is True
    assert defaults.get("vcf.liftover_swap") == "keep"
    config = cli.resolve_harmonisation_configuration(["--no-liftover", "--liftover-swap", "exclude"])
    policies = load_policies(config.modules.harmonisation.policies)
    assert policies.get("vcf.liftover_enabled") is False
    assert policies.get("vcf.liftover_swap") == "exclude"


@pytest.mark.parametrize(("source", "target"), [("GRCh37", "GRCh38"), ("GRCh38", "GRCh37")])
def test_source_only_output_validation_does_not_require_target(tmp_path, source, target):
    from postgwas.modules.harmonisation.service import PipelineError, _resolved_harmonisation_outputs

    layout = {"merged_build_vcf": "{dataset_id}_{build}.vcf.gz",
              "merged_raw_vcf": "{dataset_id}_{build}_raw.vcf.gz"}
    config = {"target_builds": {source: target, target: source}}
    for name in (f"study_{source}.vcf.gz", f"study_{source}_raw.vcf.gz"):
        (tmp_path / name).write_text("fixture")
    assert set(_resolved_harmonisation_outputs(
        tmp_path, "study", source, layout, config, liftover_enabled=False,
    )) == {source, "gwas2vcf"}
    with pytest.raises(PipelineError, match=target):
        _resolved_harmonisation_outputs(tmp_path, "study", source, layout, config)


def test_source_only_preflight_skips_liftover_plugin_and_target_files(monkeypatch):
    from postgwas.modules.harmonisation import resource_preflight

    config = cli.resolve_harmonisation_configuration(["--no-liftover"])
    requirements = {}
    def resolve(executables, *, plugins):
        requirements["plugins"] = plugins
        return executables

    monkeypatch.setattr(cli, "require_binaries", resolve)
    cli._resolve_harmonisation_executables(config)
    assert requirements["plugins"] == ()

    resources = {
        "default_comparison_af_file": "study-panel.vcf.gz",
        "dbsnp_file": "dbsnp.vcf.gz",
        "genome_fasta_file": "source.fa",
        "annot_path": "source.gff",
    }
    checked = set()
    def check_file(path):
        checked.add(str(path))
        return None

    monkeypatch.setattr(resource_preflight, "_basic_file_problem", check_file)
    monkeypatch.setattr(resource_preflight, "_index_path", lambda path, _: path)
    resource_preflight.recheck_preflighted_resource_map(
        "1", resources, require_default_eaf=False, liftover_enabled=False,
    )
    assert checked == {*resources.values(), "source.fa.fai"}


def test_annotation_and_output_build_cli_overrides():
    from postgwas.modules.harmonisation import cli
    from postgwas.modules.harmonisation.policies import load_policies

    config = cli.resolve_harmonisation_configuration([
        "--no-consequence-annotation", "--output-builds", "GRCh38",
    ])
    policies = load_policies(config.modules.harmonisation.policies)
    assert policies.get("vcf.consequence_annotation_enabled") is False
    assert policies.get("vcf.output_builds") == "GRCh38"


def test_output_build_help_displays_shared_defaults_and_choices():
    from postgwas.modules.harmonisation import cli

    help_text = " ".join(cli.get_harmonisation_parser().format_help().split())
    assert "--output-builds BUILD" in help_text
    assert "Default: both" in help_text
    assert "Available options: • GRCh37 • GRCh38 • both" in help_text


def test_no_liftover_rejects_an_explicit_request_for_both_builds():
    from postgwas.modules.harmonisation import cli
    from postgwas.core.errors import ConfigurationError

    with pytest.raises(ConfigurationError, match="Publishing both builds requires liftover"):
        cli.resolve_harmonisation_configuration(["--no-liftover", "--output-builds", "both"])


def test_output_build_selector_preserves_legacy_no_liftover_and_rejects_conversion():
    from postgwas.modules.harmonisation.policies import default_policies, published_output_builds

    policies = default_policies().with_overrides({"vcf.liftover_enabled": False})
    assert published_output_builds(policies, "GRCh37", "GRCh38") == ("GRCh37",)
    with pytest.raises(ValueError, match="Publishing GRCh38 from GRCh37 requires liftover"):
        published_output_builds(
            policies.with_overrides({"vcf.output_builds": "GRCh38"}), "GRCh37", "GRCh38",
        )
