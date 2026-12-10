from argparse import Namespace
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from postgwas.config import load_configuration
from postgwas.modules.gene_scoring.cli import configure, method_dependencies
from postgwas.modules.gene_scoring.reporting import write_gene_scoring_report
from postgwas.pipeline.planner import build_pipeline_plan


@pytest.mark.parametrize("selection,methods", [
    ("pops", ("pops",)), ("kpops", ("kpops",)), ("all", ("pops", "kpops")),
])
def test_pipeline_plans_selected_scoring_methods(selection, methods):
    config = load_configuration()
    overrides = method_dependencies(
        ("--modules", "gene_scoring", "--gene-scoring-method", selection), config,
    )
    plan = build_pipeline_plan(["gene_scoring"], dependency_overrides=overrides)
    assert plan.steps == ("formatter", "magma", *methods, "gene_scoring")


def test_common_options_preserve_backend_cli_override():
    args = Namespace(
        gene_scoring_genome_build="GRCh37",
        kpops_genome_build="GRCh38",
        gene_scoring_use_magma_covariates=False,
    )
    configure(args, ("pops", "kpops"), load_configuration())
    assert args.pops_genome_build == "GRCh37"
    assert args.kpops_genome_build == "GRCh38"
    assert args.use_magma_covariates is args.kpops_use_magma_covariates is False


def test_report_includes_shared_unique_and_unscored_genes(tmp_path):
    pops = tmp_path / "pops.tsv"
    kpops = tmp_path / "kpops.tsv"
    pd.DataFrame({
        "gene_id": ["ENSG_SHARED", "ENSG_SHARED2", "ENSG_POP", "ENSG_MISSING"],
        "pops_score": [1.0, 3.0, 2.0, None],
        "gene_analysis_status": ["scored", "scored", "scored", "input_target_excluded_from_pops"],
    }).to_csv(pops, sep="\t", index=False)
    pd.DataFrame({
        "ENSGID": ["ENSG_SHARED", "ENSG_SHARED2", "ENSG_KPOP"],
        "PoPS_Score": [5.0, 2.0, 4.0],
    }).to_csv(kpops, sep="\t", index=False)
    config = configure(Namespace(), ("pops", "kpops"), load_configuration())
    from postgwas.core.contracts import RunContext

    formatter = tmp_path / "formatter.html"
    formatter.write_text("<html><body><main><p>Prepared GWAS input</p></main></body></html>")
    magma = tmp_path / "magma.html"
    magma.write_text("<html><body><main><p>Validated gene associations</p></main></body></html>")
    context = RunContext(validations={
        "pops": SimpleNamespace(resources=(
            None, {"rows_path": "features.rows", "chunks": []}, {"path": "pops-genes.tsv"},
            {"controls": {"path": "control.features"}},
        )),
        "kpops": SimpleNamespace(resources=(
            None, {"annotation": "kpops-genes.tsv", "kernel_genes": "kernel.genes", "kernel": "kernel.bin"},
        )),
    })
    context.update({
        "pops_integrated_results": pops,
        "kpops": {"kpops_file": kpops, "summary": {"excluded_target_genes": 1}},
        "formatter": {"magma": {"html_report": formatter}},
        "magma": {"magma_pipeline_summary_html": magma},
    })
    report = write_gene_scoring_report(
        tmp_path, "study", config.modules, context,
        analysis_vcf="study.vcf.gz", validation_audit="input_validation.yaml",
    )
    html = report.read_text()
    for value in (
        "ENSG_SHARED", "ENSG_POP", "ENSG_KPOP", "ENSG_MISSING",
        "PoPS rank", "K-POPS rank", "Spearman rank correlation", "-1.0000",
        "Prepared GWAS input", "Validated gene associations", "input_target_excluded_from_pops",
        "MAGMA targets excluded", "control.features", "kernel.bin", "study.vcf.gz",
        "input_validation.yaml",
    ):
        assert value in html
    single = configure(Namespace(), ("kpops",), load_configuration())
    single_html = write_gene_scoring_report(
        tmp_path, "kpops_only", single.modules, context,
    ).read_text()
    assert "ENSG_KPOP" in single_html
    assert "Rank difference" not in single_html
    with pytest.raises(ValueError, match="Validated K-POPS output is missing"):
        write_gene_scoring_report(tmp_path, "study", config.modules, {"pops_integrated_results": pops})


@pytest.mark.parametrize("index,methods", [
    (0, ("pops",)), (1, ("kpops",)), (2, ("pops", "kpops")),
])
def test_help_example_resolves_required_pipeline_values(monkeypatch, tmp_path, index, methods):
    import gzip
    import shlex
    import sys

    from postgwas.modules.gene_scoring.cli import get_pipeline_examples
    from postgwas.pipeline import cli

    guide = Path(__file__).resolve().parents[1] / "docs/wiki/modules/gene-scoring.md"
    examples = [
        block.splitlines()[2:] for block in guide.read_text().split("```")
        if block.startswith("console\npostgwas pipeline " + chr(92))
    ]
    flags = tuple(line.strip().removesuffix(chr(92)).strip() for line in examples[index])
    assert flags == get_pipeline_examples()[index][2]
    monkeypatch.chdir(tmp_path)
    (tmp_path / "study.vcf.gz").write_bytes(gzip.compress(b"##fileformat=VCFv4.2\n"))
    for flag in flags:
        option, _, value = flag.partition(" ")
        if option in {"--gene-location-file", "--magma-ld-reference"}:
            path = tmp_path / value
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("placeholder\n")
    monkeypatch.setattr(sys, "argv", ["postgwas", *(
        token for flag in flags for token in shlex.split(flag)
    )])
    observed = []

    def capture(args, plan, configuration):
        observed.append((args, plan, configuration))

    monkeypatch.setattr(cli, "_prepare_and_execute_pipeline", capture)
    cli.main()
    [(args, plan, configuration)] = observed
    assert tuple(configuration.modules.gene_scoring.methods) == methods
    assert tuple(step for step in plan.steps if step in ("pops", "kpops")) == methods
    assert not hasattr(args, "magma_association_prefix")


def test_report_renders_unavailable_agreement_for_disjoint_scores(tmp_path):
    pops = tmp_path / "pops.tsv"
    pops.write_text("gene_id\tpops_score\nENSG_A\t4.2\n")
    kpops = tmp_path / "kpops.tsv"
    kpops.write_text("ENSGID\tPoPS_Score\nENSG_B\t-2.1\n")
    context = {"pops_integrated_results": pops, "kpops": {"kpops_file": kpops}}
    config = configure(Namespace(), ("pops", "kpops"), load_configuration())
    report = write_gene_scoring_report(tmp_path, "disjoint", config.modules, context)
    html = report.read_text()
    assert "<td>Scored by both</td>\n      <td>0</td>" in html
    assert "<td>Unavailable</td>" in html
    assert "ENSG_A" in html and "ENSG_B" in html
