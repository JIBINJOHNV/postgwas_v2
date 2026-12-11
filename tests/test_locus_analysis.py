from postgwas.config import load_configuration
from postgwas.pipeline.registry import MODULES


def test_locus_analysis_has_one_canonical_configuration():
    modules = load_configuration().modules
    assert modules.locus_analysis.methods == ["region", "standard"]
    assert "locus_analysis" in {spec.name for spec in MODULES}


def test_combined_methods_share_one_lossless_vcf_query(tmp_path, monkeypatch):
    from postgwas.modules.locus_analysis import common

    config = load_configuration().modules.locus_analysis
    region = common.region_query_columns(config, config.population.value)
    standard = common.standard_query_columns(config)
    calls = []

    def query(vcf, path, dataset, columns, executable, **kwargs):
        calls.append(tuple(columns.values()))
        path.write_text(
            "\t".join(columns) + "\nX\t42\t00001\tA\tG\t.\t0.1\t0.2\t9\tblock\n"
        )

    monkeypatch.setattr(common, "extract_vcf_table", query)
    working = tmp_path / "projection.tsv"
    projection = common.read_locus_projection(
        "study.vcf.gz", working, "STUDY", "bcftools", config, region
    )
    projected = common.remap_locus_projection(projection, region, standard)
    assert len(calls) == 1
    assert projected.select("chrcol", "rsIDcol", "becol").row(0) == ("X", "00001", None)
    assert not working.exists()


def test_all_three_methods_plan_prepares_annotation_and_gcta_once():
    from postgwas.pipeline.planner import build_pipeline_plan, resolve_pipeline_dependency_overrides

    configuration = load_configuration()
    arguments = ("--methods", "region", "standard", "cojo-slct")
    overrides = resolve_pipeline_dependency_overrides(arguments, configuration)
    plan = build_pipeline_plan(("locus_analysis",), dependency_overrides=overrides)
    assert plan.steps == ("annot_ldblock", "formatter", "locus_analysis")


def test_multi_method_cli_lists_missing_references_together(monkeypatch, capsys):
    import sys

    import pytest

    from postgwas.pipeline.cli import main

    monkeypatch.setattr(sys, "argv", [
        "postgwas pipeline", "--modules", "locus_analysis", "--methods",
        "region", "standard", "cojo-slct",
    ])
    with pytest.raises(SystemExit) as error:
        main()
    assert error.value.code == 2
    output = capsys.readouterr()
    diagnostics = output.err + output.out
    assert "Required argument not provided: --ld-folder." in diagnostics
    assert "Required argument not provided: --cojo-reference-prefix." in diagnostics
    assert "Required argument not provided: --ld-region-dir." in diagnostics


def test_shared_projection_matches_single_method_tables(tmp_path, monkeypatch):
    from pathlib import Path

    from postgwas.modules.locus_analysis import common
    from postgwas.modules.locus_analysis.ld_prune_region import ld_clump_by_regions
    from postgwas.modules.locus_analysis.ld_prune_standard import vcf_to_standard_ldclump

    config = load_configuration().modules.locus_analysis
    region = common.region_query_columns(config, config.population.value)
    standard = common.standard_query_columns(config)
    variant = dict(zip(region.values(), ["1", "42", "00001", "A", "G", "0.2", "0.1", "0.3", "9", "EUR-1_0_100"]))
    calls = []

    def query(vcf, path, dataset, columns, executable, **kwargs):
        calls.append(columns)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\t".join(columns) + "\n" + "\t".join(
            variant[expression] for expression in columns.values()
        ) + "\n")

    monkeypatch.setattr(common, "extract_vcf_table", query)
    shared = common.read_locus_projection(
        "study.vcf.gz", tmp_path / "projection.tsv", "STUDY", "bcftools", config, region
    )
    standard_projection = common.remap_locus_projection(shared, region, standard)
    shared_region = ld_clump_by_regions(
        "study.vcf.gz", str(tmp_path / "combined"), "STUDY", bcftools="bcftools",
        population="EUR", configuration=config, projection=shared,
    )
    shared_standard, _ = vcf_to_standard_ldclump(
        "study.vcf.gz", str(tmp_path / "combined"), "STUDY", "bcftools",
        configuration=config, projection=standard_projection,
    )
    assert len(calls) == 1
    single_region = ld_clump_by_regions(
        "study.vcf.gz", str(tmp_path / "single"), "STUDY", bcftools="bcftools",
        population="EUR", configuration=config,
    )
    single_standard, _ = vcf_to_standard_ldclump(
        "study.vcf.gz", str(tmp_path / "single"), "STUDY", "bcftools",
        configuration=config,
    )
    assert len(calls) == 3
    assert shared_region["significant_blocks"] == single_region["significant_blocks"] == 1
    for shared_file, single_file in (
        (shared_region["ldpruned_sig_file"], single_region["ldpruned_sig_file"]),
        (shared_standard, single_standard),
    ):
        assert Path(shared_file).read_bytes() == Path(single_file).read_bytes()


def test_locus_help_puts_method_first_and_scopes_annotation_options():
    import re
    import subprocess
    import sys

    for method in ("region", "standard", "cojo-slct"):
        help_text = subprocess.check_output(
            [sys.executable, "-m", "postgwas", "pipeline", "--methods", method,
             "--modules", "locus_analysis", "--help"],
            text=True,
        )
        options = help_text.partition("Workflow examples")[0]
        entries = re.findall(r"^  (--?[\w-]+)", options, re.M)
        assert entries[0] == "--methods"
        assert "--modules" not in entries
        assert "--gcta" not in entries
        assert ("--ld-region-dir" in entries) == (method == "region")
        assert ("--ld-block-populations" in entries) == (method == "region")
        if method == "region":
            assert re.search(r"--ld-block-populations POPULATION \[POPULATION \.\.\.\]\s+Required:", options)


def test_locus_parser_uses_configured_gcta_and_preserves_standalone_override():
    import pytest

    from postgwas.modules.gcta_cojo.cli import get_gcta_cojo_selection_parser
    from postgwas.modules.locus_analysis.arguments import get_locus_analysis_parser

    assert get_gcta_cojo_selection_parser().parse_args(["--gcta", "/example/gcta64"]).gcta == "/example/gcta64"
    with pytest.raises(SystemExit):
        get_locus_analysis_parser().parse_args(["--gcta", "/example/gcta64"])


def test_all_methods_expand_before_planning_and_parsing():
    from postgwas.modules.locus_analysis.arguments import get_locus_analysis_parser
    from postgwas.pipeline.planner import build_pipeline_plan, resolve_pipeline_dependency_overrides

    args = get_locus_analysis_parser().parse_args(["--methods", "all"])
    assert args.clumping_methods == ["region", "standard", "cojo-slct"]
    overrides = resolve_pipeline_dependency_overrides(("--methods", "all"), load_configuration())
    plan = build_pipeline_plan(("locus_analysis",), dependency_overrides=overrides)
    assert plan.steps == ("annot_ldblock", "formatter", "locus_analysis")


def test_all_methods_cannot_be_combined_with_an_individual_method():
    import pytest

    from postgwas.core.errors import ConfigurationError
    from postgwas.modules.locus_analysis.arguments import get_locus_analysis_parser
    from postgwas.pipeline.planner import resolve_pipeline_dependency_overrides

    flags = ("--methods", "all", "region")
    with pytest.raises(SystemExit):
        get_locus_analysis_parser().parse_args(flags)
    with pytest.raises(ConfigurationError, match="Use --methods all on its own"):
        resolve_pipeline_dependency_overrides(flags, load_configuration())


def test_finemap_help_accepts_all_locus_methods():
    import subprocess
    import sys

    help_text = subprocess.check_output(
        [sys.executable, "-m", "postgwas", "pipeline", "--modules", "finemap",
         "--methods", "all", "--finemap-method", "susie", "--help"],
        text=True,
    )
    options = help_text.partition("Workflow examples")[0]
    assert "--ld-region-dir" in options
    assert "--cojo-reference-prefix" in options
    assert "--ld-folder" in options
