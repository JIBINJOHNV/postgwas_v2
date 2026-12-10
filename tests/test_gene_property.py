from postgwas.config import load_configuration
from postgwas.pipeline.planner import build_pipeline_plan
from postgwas.pipeline.registry import REGISTRY


def test_gene_property_runs_the_existing_magma_backend():
    assert "gene_property" not in REGISTRY.commands()
    assert load_configuration().modules.gene_property.method == "magma"
    assert build_pipeline_plan(("gene_property",)).steps == (
        "formatter", "magma", "gene_property",
    )


def test_gene_property_method_cli_is_yaml_backed():
    from postgwas.modules.gene_property.cli import get_gene_property_pipeline_parser
    from postgwas.modules.gene_property.service import resolve_gene_property_configuration

    parser = get_gene_property_pipeline_parser()
    assert not hasattr(parser.parse_args([]), "gene_property_method")
    args = parser.parse_args(["--method", "magma"])
    assert resolve_gene_property_configuration(args).modules.gene_property.method == "magma"


def test_gene_property_rejects_unsupported_backend():
    import pytest

    from postgwas.modules.gene_property.cli import get_gene_property_pipeline_parser

    with pytest.raises(SystemExit) as exc:
        get_gene_property_pipeline_parser().parse_args(["--method", "ldsc"])
    assert exc.value.code == 2


def test_gene_property_keeps_magma_dependency_for_flames():
    steps = build_pipeline_plan(("flames",)).steps
    assert steps.index("magma") < steps.index("gene_property") < steps.index("flames")


def test_combined_pipeline_keeps_gene_property_method_separate(monkeypatch, capsys):
    import sys

    import pytest

    from postgwas.pipeline.cli import main

    monkeypatch.setattr(sys, "argv", [
        "postgwas pipeline", "--modules", "gene_property", "gene_association",
        "--gene-property-method", "magma", "--method", "magma", "--help",
    ])
    with pytest.raises(SystemExit) as exc:
        main()
    assert exc.value.code == 0
    help_text = capsys.readouterr().out
    assert "--gene-property-method METHOD" in help_text
    assert "--method METHOD [METHOD ...]" in help_text
