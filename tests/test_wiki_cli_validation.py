"""Documentation-command validation without executing scientific analyses."""

from __future__ import annotations

from pathlib import Path
import runpy
import shlex

import pytest


VALIDATOR = Path(__file__).parents[1] / "tools/docs/validate_wiki_cli.py"
MAGMA_REQUIRED_HELP = (
    "  --snp-location-file PATH  Required: SNP-coordinate input.\n"
    "  --p-value-file PATH\n"
    "                           Required: Variant P-value input.\n"
)


@pytest.fixture
def validator():
    return runpy.run_path(str(VALIDATOR))


@pytest.mark.parametrize(
    ("arguments", "expected"),
    [
        ("", ""),
        ("--modules", ""),
        ("--modules finemap", "--modules finemap"),
        ("--modules flames [pipeline options]", "--modules flames"),
        (
            "--modules finemap --methods standard --finemap-method susie "
            "--vcf study.vcf.gz --run-config missing.yaml --threads 2",
            "--modules finemap --methods standard --finemap-method susie",
        ),
        (
            "--modules=finemap --methods=standard cojo-slct "
            "--finemap-method=finemap",
            "--modules finemap --methods standard cojo-slct "
            "--finemap-method finemap",
        ),
        (
            "--modules single_cell --tools scdrs ldsc_celltype --vcf study.vcf.gz",
            "--modules single_cell --tools scdrs ldsc_celltype",
        ),
        ("--modules mixer --analysis gsa", "--modules mixer --analysis gsa"),
        (
            "--modules gcta_cojo --cojo-mode cond",
            "--modules gcta_cojo --cojo-mode cond",
        ),
        (
            "--modules gcta_gene --method fastbat_set --gmt pathways.gmt",
            "--modules gcta_gene --method fastbat_set --gmt pathways.gmt",
        ),
        (
            "--modules gcta_gene --method fastbat_set --gmt '[cohort].gmt'",
            "--modules gcta_gene --method fastbat_set --gmt '[cohort].gmt'",
        ),
        (
            "--modules gcta_gene --method fastbat_set --gmt '[pipeline options].gmt'",
            "--modules gcta_gene --method fastbat_set --gmt '[pipeline options].gmt'",
        ),
        ("--modules flames '[pipeline options]'", "--modules flames"),
        (
            "--modules gcta_gene --method fastbat_set --fastbat-set-list sets.txt",
            "--modules gcta_gene --method fastbat_set --fastbat-set-list sets.txt",
        ),
        (
            "--modules magma heritability --apply-filter --apply-imputation --apply-visualization",
            "--modules magma heritability --apply-filter --apply-imputation --apply-visualization",
        ),
        ("--apply-filter", "--apply-filter"),
    ],
)
def test_pipeline_help_preserves_documented_workflow_context(
    validator, arguments, expected,
):
    tokens = shlex.split("postgwas pipeline " + arguments)
    assert validator["_pipeline_help_arguments"](tokens) == [
        "pipeline", *shlex.split(expected), "--help",
    ]


def test_pipeline_recipe_requires_modules_even_with_yaml(validator):
    tokens = shlex.split("postgwas pipeline --run-config run.yaml")
    assert validator["_missing_recipe_options"](tokens, "") == {"--modules"}


@pytest.mark.parametrize(
    "selection",
    [
        "--modules unknown_target",
        "--modules finemap --methods wrong --finemap-method wrong",
        "--modules single_cell --tools wrong",
        "--modules mixer --analysis wrong",
        "--modules gcta_gene --method wrong",
        "--modules gcta_cojo --cojo-mode wrong",
    ],
)
def test_invalid_selectors_are_not_discarded_or_replaced(validator, selection):
    tokens = shlex.split("postgwas pipeline " + selection)
    assert validator["_pipeline_help_arguments"](tokens) == [
        "pipeline", *shlex.split(selection), "--help",
    ]


@pytest.mark.parametrize("option", ["--tools", "--method=", "--finemap-method"])
def test_missing_selector_value_is_not_silently_discarded(validator, option):
    tokens = shlex.split("postgwas pipeline --modules finemap " + option)
    with pytest.raises(validator["CliDocumentationError"], match="has no value"):
        validator["_pipeline_help_arguments"](tokens)


@pytest.mark.parametrize(
    "help_text",
    [
        "  --analysis {univariate,gsa,all}  Select analysis.\n",
        "  --analysis ANALYSIS  Choices: {univariate,gsa,all}.\n",
        "  --analysis ANALYSIS  Select analysis. Available options: univariate, gsa, all.\n",
        "  --analysis ANALYSIS  Select analysis. Available options:\n"
        "                       univariate, gsa, all.\n",
        "  --analysis ANALYSIS  Select analysis.\n"
        "                       Available options:\n"
        "                       • univariate — Fit one trait.\n"
        "                       • gsa\n"
        "                       • all\n",
    ],
)
def test_choice_reader_accepts_argparse_and_shared_help_styles(validator, help_text):
    assert validator["_choice_options"](help_text) == {
        "--analysis": {"univariate", "gsa", "all"},
    }


def test_choice_reader_does_not_treat_description_references_as_option_aliases(validator):
    help_text = (
        "  --duplicate-policy POLICY  Resolve duplicates before\n"
        "                            --merge-alleles. Available options: error, exclude_all.\n"
        "  --merge-alleles PATH       Read the SNP-and-allele table.\n"
        "  --method METHOD           Select the method; --gmt supplies pathways.\n"
        "                            --fastbat-set-list is another source.\n"
        "                            Available options: fastbat_gene, fastbat_set.\n"
        "  --gmt PATH                Read the pathway table.\n"
        "  --reference PATH          A reference template such as chr{chromosome}.\n"
    )
    assert validator["_choice_options"](help_text) == {
        "--duplicate-policy": {"error", "exclude_all"},
        "--method": {"fastbat_gene", "fastbat_set"},
    }


def test_choice_reader_preserves_real_option_aliases(validator):
    assert validator["_choice_options"](
        "  --analysis MODE, --mode MODE  Available options: univariate, gsa.\n"
    ) == {
        "--analysis": {"univariate", "gsa"},
        "--mode": {"univariate", "gsa"},
    }


@pytest.mark.parametrize("selection", ["--analysis invalid", "--analysis=invalid"])
def test_invalid_choice_is_rejected_in_both_option_syntaxes(validator, selection):
    errors = validator["_documented_choice_errors"](
        shlex.split("postgwas pipeline --modules mixer " + selection),
        {"--analysis": {"univariate", "gsa", "all"}},
    )
    assert len(errors) == 1
    assert "--analysis value(s) invalid" in errors[0]


@pytest.mark.parametrize("selection", ["--analysis gsa", "--analysis=gsa"])
def test_valid_choice_is_accepted_in_both_option_syntaxes(validator, selection):
    assert validator["_documented_choice_errors"](
        shlex.split("postgwas pipeline --modules mixer " + selection),
        {"--analysis": {"univariate", "gsa", "all"}},
    ) == []


@pytest.mark.parametrize(("token", "expected"), [
    ("--analysis", "--analysis"),
    ("--analysis=gsa", "--analysis"),
    ("data --unknown file.tsv", None),
])
def test_only_actual_option_tokens_are_classified_as_options(validator, token, expected):
    assert validator["_clean_option"](token) == expected


def test_current_installation_commands_are_not_harvested_as_analyses(
    validator, monkeypatch, tmp_path,
):
    readme = tmp_path / "README.md"
    readme.write_text(
        "```bash\n"
        "bash tools/setup/install_postgwas.sh --name postgwas\n"
        "conda activate postgwas\n"
        "postgwas --help\n"
        "```\n",
        encoding="utf-8",
    )
    globals_ = validator["documented_commands"].__globals__
    monkeypatch.setitem(globals_, "ROOT_README", readme)
    monkeypatch.setitem(globals_, "_published_sources", lambda manifest: ())
    assert validator["documented_commands"]() == ((readme, "postgwas --help"),)


@pytest.mark.parametrize("command,expected", [
    ("bash tools/setup/install_postgwas.sh --update --name postgwas --jobs 2", ()),
    ("bash tools/setup/install_postgwas.sh --name 'postgwas' --work-directory '/scratch/my runs'", ()),
    ("docker run --name postgwas --rm postgwas:local postgwas --help", ("postgwas --help",)),
])
def test_environment_or_container_names_do_not_become_cli_invocations(
        validator, monkeypatch, tmp_path, command, expected):
    readme = tmp_path / "README.md"
    readme.write_text("```bash\n" + command + "\n```\n", encoding="utf-8")
    globals_ = validator["documented_commands"].__globals__
    monkeypatch.setitem(globals_, "ROOT_README", readme)
    monkeypatch.setitem(globals_, "_published_sources", lambda manifest: ())
    assert validator["documented_commands"](include_inline=False) == tuple(
        (readme, invocation) for invocation in expected)


def test_validator_uses_selected_help_and_separates_cache_entries(
    validator, monkeypatch,
):
    commands = [
        "postgwas pipeline --modules finemap --help",
        "postgwas pipeline --modules finemap --methods standard "
        "--finemap-method susie --vcf study.vcf.gz --help",
        "postgwas pipeline --modules finemap --methods standard "
        "--finemap-method susie --vcf another_study.vcf.gz --help",
    ]
    calls = []

    def run_help(executable, arguments):
        calls.append(arguments)
        text = "  --modules MODULE\n  --methods METHOD\n  --finemap-method METHOD\n"
        if "--finemap-method" in arguments:
            text += "  --vcf PATH\n"
        return text

    globals_ = validator["validate_documented_commands"].__globals__
    monkeypatch.setitem(globals_, "_command_inventory", lambda executable: ({"pipeline"}, set()))
    monkeypatch.setitem(
        globals_, "documented_commands",
        lambda manifest, **kwargs: tuple((VALIDATOR, command) for command in commands),
    )
    monkeypatch.setitem(globals_, "_run_help", run_help)
    assert validator["validate_documented_commands"]() == 3
    assert calls == [
        ["pipeline", "--modules", "finemap", "--help"],
        ["pipeline", "--modules", "finemap", "--methods", "standard",
         "--finemap-method", "susie", "--help"],
    ]


def test_validator_reports_invalid_current_style_choice(validator, monkeypatch):
    globals_ = validator["validate_documented_commands"].__globals__
    monkeypatch.setitem(globals_, "_command_inventory", lambda executable: ({"pipeline"}, set()))
    monkeypatch.setitem(
        globals_, "documented_commands",
        lambda manifest, **kwargs: ((VALIDATOR, "postgwas pipeline --modules mixer --analysis wrong"),),
    )
    monkeypatch.setitem(
        globals_, "_run_help",
        lambda executable, arguments: (
            "  --modules MODULE\n"
            "  --analysis ANALYSIS  Available options: univariate, gsa, all.\n"
        ),
    )
    with pytest.raises(validator["CliDocumentationError"], match="unsupported choice"):
        validator["validate_documented_commands"]()


@pytest.mark.parametrize("usage", [
    "Usage: postgwas magma --snp-location-file PATH --p-value-file PATH [--gene-set-file PATH]\n\nOptions:",
    "usage: postgwas magma --snp-location-file PATH\n                      --p-value-file PATH [options]\n\nOptions:",
])
def test_required_usage_ignores_optional_and_wrapped_groups(validator, usage):
    help_text = usage + "\n" + MAGMA_REQUIRED_HELP + (
        "  --gene-set-file PATH      Required: When running gene-set analysis.\n"
    )
    assert validator["_usage_required_options"](help_text) == {"--snp-location-file", "--p-value-file"}


def test_incomplete_magma_recipe_is_rejected(validator, monkeypatch):
    globals_ = validator["validate_documented_commands"].__globals__
    monkeypatch.setitem(globals_, "_command_inventory", lambda executable: ({"magma"}, set()))
    monkeypatch.setitem(globals_, "documented_commands", lambda manifest, **kwargs: (
        (VALIDATOR, "postgwas magma --dataset-id STUDY"),
    ))
    monkeypatch.setitem(globals_, "_run_help", lambda executable, arguments:
        "Usage: postgwas magma --snp-location-file PATH --p-value-file PATH [options]\n\n"
        + MAGMA_REQUIRED_HELP +
        "  --dataset-id NAME\n")
    with pytest.raises(validator["CliDocumentationError"], match="incomplete CLI recipe") as error:
        validator["validate_documented_commands"]()
    assert "--p-value-file, --snp-location-file" in str(error.value)


@pytest.mark.parametrize("option", ["--p-value-file values.tsv", "--p-value-file=values.tsv"])
def test_complete_recipe_accepts_both_value_syntaxes(validator, option):
    tokens = shlex.split("postgwas magma --snp-location-file snps.tsv " + option)
    assert not validator["_missing_recipe_options"](tokens,
        "Usage: postgwas magma --snp-location-file PATH --p-value-file PATH [options]\n\n"
        + MAGMA_REQUIRED_HELP)


def test_recipe_bare_required_flag_is_not_a_value(validator):
    assert validator["_missing_recipe_options"](
        ["postgwas", "magma", "--p-value-file"],
        "Usage: postgwas magma --p-value-file PATH\n\n" + MAGMA_REQUIRED_HELP,
    ) == {"--p-value-file"}


def test_placeholder_yaml_and_help_are_not_claimed_to_be_complete_recipes(validator):
    for args in (["--run-config", "resources.yaml"], ["--help"]):
        assert not validator["_missing_recipe_options"](
            ["postgwas", "magma", *args], "Usage: postgwas magma --p-value-file PATH\n\n"
            + MAGMA_REQUIRED_HELP)


def test_defaulted_direct_susie_selector_is_not_an_invented_requirement(validator):
    help_text = (
        "Usage: postgwas finemap --finemap-method {susie,finemap} [options]\n\n"
        "  --finemap-method METHOD  Fine-mapping method. (Default: susie)\n"
        "                           Available options: susie, finemap.\n"
        "  --susie-input-file PATH  Required: For the SuSiE method.\n"
        "  --locus-file PATH        Required: Locus table.\n"
        "  --finemap-ld-reference PREFIX  Required: PLINK reference.\n"
    )
    tokens = shlex.split(
        "postgwas finemap --susie-input-file 'study [meta].tsv' --locus-file loci.tsv "
        "--finemap-ld-reference reference --dataset-id STUDY --output-directory results"
    )
    assert validator["_usage_required_options"](help_text) == set()
    assert validator["_missing_recipe_options"](tokens, help_text) == set()
    assert validator["_choice_options"](help_text)["--finemap-method"] == {"susie", "finemap"}


def test_required_option_alias_and_wrapped_label_are_preserved(validator):
    help_text = (
        "Usage: postgwas magma --p-value-file PATH [options]\n\n"
        "  --p-value-file PATH, --pval-file PATH\n"
        "                            Required: Variant P-values.\n"
        "  --reference PATH          This mentions Required: in ordinary prose.\n"
    )
    assert validator["_usage_required_options"](help_text) == {"--p-value-file"}
    assert not validator["_missing_recipe_options"](
        shlex.split("postgwas magma --pval-file values.tsv"), help_text,
    )


@pytest.mark.parametrize("arguments", [
    ["[options]"], ["[overrides]"], ["[arguments]"], ["[args]"],
    ["[pipeline", "options]"], ["[pipeline options]"],
])
def test_executable_synopsis_abbreviations_are_rejected(validator, arguments):
    with pytest.raises(validator["CliDocumentationError"], match="must not abbreviate"):
        validator["_missing_recipe_options"](["postgwas", "magma", *arguments], "")


@pytest.mark.parametrize("filename", [
    "study[meta].tsv", "data/[cohort]/study.tsv", "data [meta]/study.tsv",
    "data --help file.tsv", "data --run-config file.tsv", "data --unknown file.tsv",
])
def test_harvested_quoted_filenames_preserve_tokens_and_required_checks(
    validator, monkeypatch, tmp_path, filename,
):
    tokens = ["postgwas", "magma", "--snp-location-file", filename]
    readme = tmp_path / "README.md"
    readme.write_text("```bash\n" + shlex.join(tokens) + "\n```\n", encoding="utf-8")
    globals_ = validator["documented_commands"].__globals__
    monkeypatch.setitem(globals_, "ROOT_README", readme)
    monkeypatch.setitem(globals_, "_published_sources", lambda manifest: ())
    commands = validator["documented_commands"](include_inline=False)
    assert len(commands) == 1
    harvested = shlex.split(commands[0][1])
    assert harvested == tokens
    help_text = (
        "Usage: postgwas magma --snp-location-file PATH --p-value-file PATH [options]\n\n"
        + MAGMA_REQUIRED_HELP
    )
    assert validator["_missing_recipe_options"](harvested, help_text) == {"--p-value-file"}
    monkeypatch.setitem(globals_, "REPOSITORY_ROOT", tmp_path)
    monkeypatch.setitem(globals_, "_command_inventory", lambda executable: ({"magma"}, set()))
    monkeypatch.setitem(globals_, "_run_help", lambda executable, arguments: help_text)
    with pytest.raises(validator["CliDocumentationError"], match="incomplete CLI recipe"):
        validator["validate_documented_commands"]()


def test_pipeline_recipe_checks_upstream_references_not_generated_inputs(validator):
    required = validator["_pipeline_required_options"](
        ["postgwas", "pipeline", "--modules", "magma"])
    assert {"--vcf", "--dataset-id", "--output-directory", "--magma-ld-reference", "--gene-location-file"} <= required
    assert not {"--snp-location-file", "--p-value-file", "--format"} & required


def test_fenced_and_inline_commands_have_distinct_completeness_scope(validator, monkeypatch, tmp_path):
    readme = tmp_path / "README.md"
    readme.write_text("`postgwas magma`\n```bash\npostgwas magma --help\n```\n", encoding="utf-8")
    globals_ = validator["documented_commands"].__globals__
    monkeypatch.setitem(globals_, "ROOT_README", readme)
    monkeypatch.setitem(globals_, "_published_sources", lambda manifest: ())
    assert validator["documented_commands"](include_inline=False) == ((readme, "postgwas magma --help"),)
    assert len(validator["documented_commands"]()) == 2


def test_sumstat_filter_is_available_only_as_a_pipeline_target():
    from postgwas.pipeline.registry import REGISTRY

    assert "sumstat_filter" not in REGISTRY.commands()
    assert REGISTRY.require_pipeline_enabled("sumstat_filter").runner


def test_qc_is_available_only_as_a_pipeline_target():
    from postgwas.pipeline.registry import REGISTRY

    commands = REGISTRY.commands()
    assert "qc" not in commands
    assert "qc_summary" not in commands
    assert REGISTRY.require_pipeline_enabled("qc_summary").runner


def test_heritability_is_available_only_as_a_pipeline_target():
    from postgwas.pipeline.registry import REGISTRY

    assert "heritability" not in REGISTRY.commands()
    target = REGISTRY.require_pipeline_enabled("heritability")
    assert target.runner
    assert "formatter" in target.dependencies


@pytest.mark.parametrize("width", [80, 120])
def test_top_level_help_lists_all_public_commands_and_pipeline_targets(monkeypatch, width):
    from io import StringIO

    from rich.console import Console

    from postgwas import __main__ as cli
    from postgwas.pipeline.registry import REGISTRY

    stream = StringIO()
    monkeypatch.setattr(cli, "console", Console(file=stream, width=width))
    cli.print_global_help()

    help_text = stream.getvalue()
    available_modules = help_text.split("Shared Screen Options", 1)[0]
    rows = {
        (cells[1].strip(), cells[2].strip())
        for line in available_modules.splitlines()
        if (cells := line.split("│"))[0] == "" and len(cells) == 5
    }
    assert "Available Modules" in available_modules
    assert ("—", "qc_summary") in rows
    assert {direct for direct, _ in rows} - {"", "—"} == set(REGISTRY.commands())
    assert {target for _, target in rows} - {"", "—"} == {
        name for name in REGISTRY.names()
        if (spec := REGISTRY.get(name)).pipeline_enabled and (spec.runner or spec.pipeline_group)
    }
    assert "--modules qc_summary --help" in help_text


@pytest.mark.parametrize("modules", [("sumstat_filter",), ("sumstat_filter", "qc_summary")])
def test_filtering_upper_bound_help_describes_pass_conditions(validator, modules):
    import sys

    help_text = validator["_run_help"](
        sys.executable, ["-m", "postgwas", "pipeline", "--modules", *modules, "--help"],
    )
    normalized = " ".join(help_text.split())
    assert normalized.count("--maximum-neglog10-p VALUE") == 1
    assert normalized.count("--maximum-maf VALUE") == 1
    assert "Variants pass when −log10(P) is at or below this maximum" in normalized
    assert "Variants pass when study minor allele frequency is at or below this maximum" in normalized


def test_imputation_help_examples_parse_and_resolve_frequency_reference(
    validator, tmp_path, monkeypatch,
):
    import gzip
    import sys

    from postgwas.core.errors import ConfigurationError
    from postgwas.modules.imputation.service import resolve_imputation_configuration
    from postgwas.modules.harmonisation.policies import load_policies
    from postgwas.pipeline import cli as pipeline_cli

    help_text = validator["_run_help"](
        sys.executable, ["-m", "postgwas", "pipeline", "--modules", "imputation", "--help"],
    )
    recipes = [
        shlex.split(recipe)[2:]
        for recipe in validator["_logical_commands"](help_text.split("\nWorkflow examples\n", 1)[1])
        if recipe.startswith("postgwas pipeline ")
    ]
    assert len(recipes) == 3
    monkeypatch.chdir(tmp_path)
    for directory in ("reference/pred_ld", "reference/gwas2vcf"):
        (tmp_path / directory).mkdir(parents=True)
    with gzip.open(tmp_path / "study_GRCh38.vcf.gz", "wt") as study:
        study.write("##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    parsed = []
    monkeypatch.setattr(
        pipeline_cli, "_prepare_and_execute_pipeline",
        lambda args, plan, configuration: parsed.append(args),
    )
    for arguments in recipes:
        assert "--vcf" in arguments
        assert "--pred-ld-input-directory" not in arguments
        monkeypatch.setattr(sys, "argv", ["postgwas pipeline", *arguments])
        pipeline_cli.main()

    configured_run, custom_run, scope_run = map(resolve_imputation_configuration, parsed)
    configured, custom = configured_run.modules.imputation, custom_run.modules.imputation
    assert configured.allele_frequency.reference_vcf is None
    assert configured.allele_frequency.reference_info_tag is None
    assert custom.allele_frequency.reference_vcf == Path("reference/GRCh38_EUR.vcf.gz")
    assert custom.allele_frequency.reference_info_tag == "EUR"
    assert custom.allele_frequency.maximum_difference == 0.10
    assert (custom.allele_frequency.method, custom.sample_counts.method, custom.info_score.method) == (
        "median", "median", "median",
    )
    assert (custom.palindromic_action, custom.palindromic_maf_cutoff) == ("exclude", 0.40)
    scope = load_policies(scope_run.modules.harmonisation.policies)
    assert scope.get("allele.remove_indels") is True
    assert scope.get("allele.remove_palindromic") is True
    assert scope.get("allele.palindromic_maf_min") == 0.42

    arguments = [
        *recipes[0], "--apply-filter", "--remove-mhc", "--mhc-start", "100",
        "--harmonisation-remove-mhc", "--harmonisation-mhc-start", "200",
    ]
    monkeypatch.setattr(sys, "argv", ["postgwas pipeline", *arguments])
    pipeline_cli.main()
    args = parsed[-1]
    assert args.remove_mhc is True
    assert args.mhc_start == 100
    policies = load_policies(resolve_imputation_configuration(args).modules.harmonisation.policies)
    assert policies.get("chromosome.remove_mhc") is True
    assert policies.get("chromosome.mhc_start") == 200

    monkeypatch.setattr(sys, "argv", ["postgwas pipeline", *recipes[0], "--apply-filter", "--remove-mhc"])
    pipeline_cli.main()
    policies = load_policies(
        resolve_imputation_configuration(parsed[-1]).modules.harmonisation.policies
    )
    assert policies.get("chromosome.remove_mhc") is False

    config = tmp_path / "run.yaml"
    config.write_text(
        "modules:\n  imputation:\n    allele_frequency: {method: median}\n"
        "  harmonisation:\n    policies: {allele: {remove_indels: false, palindromic_maf_min: 0.30}}\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(sys, "argv", [
        "postgwas pipeline", *recipes[2], "--run-config", str(config),
    ])
    pipeline_cli.main()
    yaml_run = resolve_imputation_configuration(parsed[-1])
    assert yaml_run.modules.imputation.allele_frequency.method == "median"
    policies = load_policies(yaml_run.modules.harmonisation.policies)
    assert policies.get("allele.remove_indels") is True
    assert policies.get("allele.palindromic_maf_min") == 0.42

    parsed[-1].reharmonisation_palindromic_maf_min = 0.51
    with pytest.raises(ConfigurationError, match="palindromic_maf_min"):
        resolve_imputation_configuration(parsed[-1])


@pytest.mark.parametrize("width", ["80", "120"])
def test_imputation_help_inherits_shared_harmonisation_options(validator, monkeypatch, width):
    import re
    import sys

    from postgwas.modules.harmonisation.cli import (
        get_harmonisation_parser,
        get_reharmonisation_parser,
        reharmonisation_override_paths,
    )

    standalone = get_harmonisation_parser()
    excluded = {"--sample-sheet", "--fixed-info", "--eaf-replacement-file", "--eaf-replacement-column"}
    general_groups = {"options", "Inputs and dataset selection", "Run controls"}
    expected = {
        option: action for group in standalone._action_groups if group.title not in general_groups
        for action in group._group_actions for option in action.option_strings
        if option not in excluded
    }
    shared = get_reharmonisation_parser()
    assert set(reharmonisation_override_paths()) == {action.dest for action in shared._actions}
    assert set(expected) == {option for action in shared._actions for option in action.option_strings}
    for action in shared._actions:
        original = expected[action.option_strings[0]]
        assert (action.help, action.choices, action.default) == (
            original.help, original.choices, original.default,
        )
    assert shared.parse_known_args(sorted(excluded))[1] == sorted(excluded)

    monkeypatch.setenv("COLUMNS", width)
    help_text = validator["_run_help"](
        sys.executable, ["-m", "postgwas", "pipeline", "--modules", "imputation", "--help"],
    )
    options = set(re.findall(r"(?m)^  (--[\w-]+)", help_text))
    assert set(expected) <= options
    assert excluded.isdisjoint(options)
    assert "Variant scope:" in help_text
    assert "--pred-ld-input-directory" not in options


def test_imputation_is_available_only_as_a_pipeline_target(monkeypatch, capsys):
    import sys

    from postgwas import __main__ as cli
    from postgwas.pipeline.registry import REGISTRY

    assert "imputation" not in REGISTRY.commands()
    assert REGISTRY.require_pipeline_enabled("imputation").runner
    monkeypatch.setattr(sys, "argv", ["postgwas", "imputation", "--help"])
    assert cli.main() == 2
    assert "unknown module 'imputation'" in capsys.readouterr().out

    monkeypatch.setattr(sys, "argv", [
        "postgwas", "pipeline", "--modules", "imputation",
        "--pred-ld-input-directory", "formatted",
    ])
    with pytest.raises(SystemExit) as error:
        cli.main()
    assert error.value.code == 2
    assert "unrecognized arguments: --pred-ld-input-directory" in " ".join(
        capsys.readouterr().out.split()
    )


def test_filtering_help_shows_configured_bounds_in_a_combined_plan(validator, tmp_path):
    import sys

    config = tmp_path / "filter.yaml"
    config.write_text(
        "modules:\n  filtering:\n    maximum_neglog10_p: 12\n    maf_max: 0.17\n"
        "  qc_summary:\n    rules:\n      maf_max: 0.2\n"
    )
    for modules in (["sumstat_filter"], ["sumstat_filter", "qc_summary"], ["qc_summary", "sumstat_filter"]):
        help_text = validator["_run_help"](
            sys.executable,
            ["-m", "postgwas", "pipeline", "--modules", *modules, "--run-config", str(config), "--help"],
        )
        normalized = " ".join(help_text.split())
        if len(modules) == 1:
            assert "Default: 12.0" in normalized
            assert "Default: 0.17" in normalized
        else:
            assert "Default: filtering 12.0; QC summary unset" in normalized
            assert "Default: filtering 0.17; QC summary 0.2" in normalized


@pytest.mark.parametrize("target", ["locus_analysis", "finemap"])
def test_filtering_and_clumping_help_explains_mhc_scope(validator, target):
    import sys

    help_text = validator["_run_help"](
        sys.executable,
        ["-m", "postgwas", "pipeline", "--modules", target, "--apply-filter", "--help"],
    )
    normalized = " ".join(help_text.split())
    assert "Filtering coordinate overrides apply to filtering only" in normalized
    assert "Default: filtering false; LD clumping true" in normalized


@pytest.mark.parametrize("width", ["80", "120"])
def test_filtering_mhc_help_shows_inputs_without_build_defaults(validator, monkeypatch, width):
    import sys

    monkeypatch.setenv("COLUMNS", width)
    help_text = validator["_run_help"](
        sys.executable, ["-m", "postgwas", "pipeline", "--modules", "sumstat_filter", "--help"],
    )
    for text in (
        "Exclude variants in the MHC region.",
        "Set the MHC chromosome when --remove-mhc is enabled.",
        "Set the first MHC position to exclude (1-based, inclusive).",
        "Set the last MHC position to exclude (1-based, inclusive).",
    ):
        assert text in " ".join(help_text.split())
    assert "GRCh37=" not in help_text
    assert "GRCh38=" not in help_text


@pytest.mark.parametrize("width", ["80", "120"])
def test_visualization_help_shows_case_insensitive_plot_options(validator, monkeypatch, width):
    import sys

    monkeypatch.setenv("COLUMNS", width)
    help_text = validator["_run_help"](
        sys.executable, ["-m", "postgwas", "pipeline", "--modules", "visualization", "--help"],
    )
    options = help_text.split("Plot selection:", 1)[1].split("Flags:", 1)[0]
    lines = options.strip("\n").splitlines()
    description_column = lines[0].index("Choose")
    for line in lines[1:]:
        if line.strip():
            expected_indent = 2 if line.lstrip().startswith("• ") else 0
            assert line.index(line.lstrip()) == description_column + expected_indent
    assert "(Default: both)" in " ".join(options.split())
    assert "Available options: • both • qq • manhattan" in " ".join(options.split())
    examples = help_text.split("Workflow examples", 1)[1]
    assert "Create separate Manhattan and QQ plots" in examples
    assert "--plot-type qq" in examples and "--plot-type manhattan" in examples
    assert "Export a complete configuration" in examples


@pytest.mark.parametrize(
    ("module", "example_options"),
    [
        ("annot_ldblock", ("--ld-region-dir reference/ld_blocks", "--ld-block-populations EUR AFR EAS")),
        ("locus_analysis", ("--ld-region-dir reference/ld_blocks", "--ld-folder reference/pairwise_ld",
                      "--cojo-reference-prefix reference/EUR_plink")),
    ],
)
def test_ld_modules_are_pipeline_only(validator, module, example_options):
    import subprocess
    import sys

    direct = subprocess.run(
        [sys.executable, "-m", "postgwas", module, "--help"],
        capture_output=True,
    )
    assert direct.returncode == 2
    help_text = validator["_run_help"](
        sys.executable, ["-m", "postgwas", "pipeline", "--modules", module, "--help"],
    )
    examples = " ".join(help_text.split("Workflow examples", 1)[1].split())
    assert f"--modules {module}" in examples
    assert f"--pipeline {module}" in examples
    assert all(option in examples for option in example_options)


def test_visualization_help_examples_show_cli_only_consequence_selection(validator):
    import sys

    help_text = validator["_run_help"](
        sys.executable, ["-m", "postgwas", "pipeline", "--modules", "visualization", "--help"],
    )
    example = help_text.split("Highlight only missense variants from INFO/BCSQ:", 1)[1]
    example = example.split("Plot two-count", 1)[0]
    options = " ".join(help_text.split("Consequence highlighting:", 1)[1].split("Plot thresholds:", 1)[0].split())
    assert "--csq" not in help_text
    assert "Highlighting is off when unset (Default: unset)" in options
    assert "read only when highlighting is enabled (Default: BCSQ)" in options
    assert "missense synonymous non_coding" in options
    assert "available values" in options
    assert "--highlight-terms coding" in help_text
    assert "--highlight-min-lp" in options and "(Default: 7.30103)" in options
    assert "--point-size" in help_text and "(Default: 0.1)" in help_text
    assert "--consequence-info-field BCSQ" in example
    assert "--highlight-terms missense" in example
    assert "--run-config" not in example



@pytest.mark.parametrize("option", ("--pdf", "--png", "--pheno"))
def test_visualization_rejects_removed_options(validator, option):
    import subprocess
    import sys

    command = [sys.executable, "-m", "postgwas", "pipeline", "--modules", "visualization"]
    help_text = validator["_run_help"](sys.executable, command[1:] + ["--help"])
    assert option not in help_text
    result = subprocess.run([*command, option, "unused"], capture_output=True, text=True)
    assert result.returncode == 2
    assert option in result.stdout + result.stderr


def test_harmonisation_help_has_two_copy_ready_examples(validator):
    import re
    import sys

    from postgwas.modules.harmonisation.cli import get_harmonisation_parser

    help_text = validator["_run_help"](
        sys.executable, ["-m", "postgwas", "harmonisation", "--help"],
    )
    options, examples = help_text.split("\nExamples\n", 1)
    assert "--exclude-chr-x" in options
    assert "--output-builds BUILD" in options

    commands = re.findall(r"(?m)^  postgwas [^\n]+", examples.replace("\\\n", " "))
    assert len(commands) == 2
    run, export = map(shlex.split, commands)
    assert run[:2] == ["postgwas", "harmonisation"]
    parsed = get_harmonisation_parser().parse_args(run[2:])
    assert parsed.sample_sheet and parsed.resource_directory and parsed.output_directory
    assert export[:3] == ["postgwas", "config", "export"]
    assert "--module" in export and "harmonisation" in export
    assert "docs/wiki/harmonisation/run-harmonisation.md#command-examples" in examples
