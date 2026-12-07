"""Configuration and help contracts for the strand options."""

import argparse

import pytest

from postgwas.core.errors import ConfigurationError
from postgwas.modules.harmonisation import cli
from postgwas.modules.harmonisation.policies import load_policies


def test_strand_cli_options_use_packaged_choices_and_no_argparse_defaults():
    parser = cli.get_harmonisation_parser()
    args = parser.parse_args([])
    assert len(cli.STRAND_CLI_POLICIES) == 6
    for policy in cli.STRAND_CLI_POLICIES:
        option = "--" + policy.key.replace(".", "-").replace("_", "-")
        action = next(action for action in parser._actions if option in action.option_strings)
        assert action.default == argparse.SUPPRESS
        assert not hasattr(args, action.dest)
        if policy.type == "enum":
            assert action.choices == policy.validator.members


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
