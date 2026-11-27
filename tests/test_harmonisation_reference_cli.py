"""Independent reference selection must reach the existing harmonisation engine."""
from pathlib import Path

import pytest
import yaml

from postgwas.core.errors import ConfigurationError
from postgwas.modules.harmonisation.cli import (
    _engine_defaults,
    get_harmonisation_parser,
    resolve_harmonisation_configuration,
)
from postgwas.modules.harmonisation.service import build_resource_map


def resource_map(arguments):
    config = resolve_harmonisation_configuration(arguments)
    defaults = _engine_defaults(config)
    return build_resource_map(
        chromosome="1", grch_version="GRCh37", target_build="GRCh38",
        resource_folder="/reference", user_eaf_file=None, user_info_file=None,
        default_eaf_reference_source=defaults["default_eaf_reference_source"],
        default_comparison_af_file=defaults["default_comparison_af_file"],
        resource_layout=defaults["resource_layout"], dbsnp=defaults["default_dbsnp"],
        user_eaf_column=None, user_info_column=None,
        default_eaf_reference_column=defaults["default_eaf_reference_column"],
        default_comparison_af_column=defaults["default_comparison_af_column"],
        validate_files=False,
    )


def test_default_reference_paths_use_alfa_for_both_roles():
    resources = resource_map([])
    assert resources["default_eaf_file"] == "/reference/GRCh37/default_af/tab_files/GRCh37_ALFA_freq_chr1.tsv.gz"
    assert resources["default_comparison_af_file"] == "/reference/GRCh37/external_af/vcf_files/GRCh37_ALFA_freq_chr1.vcf.gz"
    assert resources["default_eaf_reference_column"] == "EUR"
    assert resources["default_comparison_af_column"] == "EUR"


@pytest.mark.parametrize("arguments,orientation,comparison,population", [
    (["--orientation-af-source", "1000G", "--orientation-af-column", "AFR"], "1000G", "ALFA", "AFR"),
    (["--comparison-af-source", "1000G"], "ALFA", "1000G", "EUR"),
    (["--orientation-af-source", "wgs_ukb", "--comparison-af-source", "1000G"], "wgs_ukb", "1000G", "EUR"),
])
def test_cli_panels_are_independent_and_reach_resource_resolution(arguments, orientation, comparison, population):
    resources = resource_map(arguments)
    assert Path(resources["default_eaf_file"]).name == f"GRCh37_{orientation}_freq_chr1.tsv.gz"
    assert Path(resources["default_comparison_af_file"]).name == f"GRCh37_{comparison}_freq_chr1.vcf.gz"
    assert resources["default_eaf_reference_column"] == population
    assert resources["default_comparison_af_column"] == "EUR"


def test_omitted_cli_options_preserve_yaml_and_explicit_options_override_only_their_keys(tmp_path):
    path = tmp_path / "run.yaml"
    path.write_text(yaml.safe_dump({"modules": {"harmonisation": {
        "default_eaf": {"source": "1000G", "column": "AFR"},
        "comparison_af": {"source": "1000G", "column": "EAS"},
    }}}))
    resources = resource_map(["--run-config", str(path)])
    assert "GRCh37_1000G_freq_chr1.tsv.gz" in resources["default_eaf_file"]
    assert resources["default_eaf_reference_column"] == "AFR"
    assert resources["default_comparison_af_column"] == "EAS"
    resources = resource_map(["--run-config", str(path), "--orientation-af-source", "ALFA",
                              "--comparison-af-column", "EUR"])
    assert "GRCh37_ALFA_freq_chr1.tsv.gz" in resources["default_eaf_file"]
    assert "GRCh37_1000G_freq_chr1.vcf.gz" in resources["default_comparison_af_file"]
    assert resources["default_eaf_reference_column"] == "AFR"
    assert resources["default_comparison_af_column"] == "EUR"


@pytest.mark.parametrize("arguments", [
    ["--orientation-af-source", "unknown"],
    ["--orientation-af-source"],
    ["--orientation-af-column"],
    ["--orientation-af-column", "   "],
])
def test_invalid_orientation_selection_fails_before_resource_access(arguments):
    with pytest.raises(ConfigurationError):
        resolve_harmonisation_configuration(arguments)


def test_help_explains_reference_roles_and_reads_defaults_from_configuration():
    help_text = " ".join(get_harmonisation_parser().format_help().split())
    assert "--orientation-af-source SOURCE" in help_text
    assert "--orientation-af-column COLUMN" in help_text
    assert "study EAF/MAF validation" in help_text
    assert "population-frequency annotation" in help_text
    assert help_text.count("Default: ALFA") >= 2
    assert "Default: 1000G" not in help_text
