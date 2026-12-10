from argparse import Namespace
from pathlib import Path

import pandas as pd
import pytest

from postgwas.config import load_configuration
from postgwas.core.errors import ConfigurationError
from postgwas.modules.effector_genes.cli import configure, method_dependencies
from postgwas.modules.effector_genes.reporting import write_effector_genes_report
from postgwas.pipeline.planner import build_pipeline_plan


@pytest.mark.parametrize("selection,expected", [
    ("caldera", ("caldera",)), ("flames", ("flames",)), ("all", ("caldera", "flames")),
])
def test_select_backends_and_share_prerequisites(selection, expected):
    config = load_configuration()
    overrides = method_dependencies(
        ("--modules", "effector_genes", "--effector-gene-method", selection), config,
    )
    plan = build_pipeline_plan(["effector_genes"], dependency_overrides=overrides)
    assert plan.steps[-len(expected)-1:] == (*expected, "effector_genes")
    for module in ("magma", "pops", "finemap"):
        assert plan.steps.count(module) == 1
    assert ("gene_property" in plan.steps) == ("flames" in expected)


def test_caldera_rejects_grch38_before_execution():
    with pytest.raises(ConfigurationError, match="requires GRCh37"):
        configure(Namespace(genome_build="GRCh38"), ("caldera", "flames"), load_configuration())
    configure(Namespace(genome_build="GRCh38"), ("flames",), load_configuration())


def test_comparison_keeps_credible_sets_separate_and_retains_method_only_genes(tmp_path):
    first, second = [tmp_path / f"cs{i}.tsv" for i in (1, 2)]
    for path in (first, second):
        path.write_text("cred1\tprob1\n1:10:A:G\t1\n")
    (tmp_path / "indexfile.txt").write_text(
        "Filename\tGenomicLocus\ncs1.tsv\tL1\ncs2.tsv\tL1\n"
    )
    caldera = tmp_path / "caldera.tsv"
    caldera.write_text("locus\tensgid\tcaldera\nL1::cs1.tsv\tENSG0001\t1\nL1::cs2.tsv\tENSG0002\t1\n")
    flame_index = tmp_path / "flames_index.tsv"
    flame_index.write_text(
        f"Filename\tGenomicLocus\tAnnotfiles\n{first}\tL1\tann1\n{second}\tL1\tann2\n"
    )
    raw = tmp_path / "flames.raw"
    raw.write_text("filename\tensg\tFLAMES_scaled\tFLAMES_causal\nann1\tENSG0001\t1\t0\nann2\tENSG0003\t1\t0\n")
    context = {
        "finemap": {"flames_input": str(tmp_path)},
        "caldera": {"caldera_file": caldera, "published_files": [caldera]},
        "flames": {"flames_index": flame_index, "flames_raw_file": raw, "published_files": [raw]},
    }
    config = configure(Namespace(), ("caldera", "flames"), load_configuration())
    outputs = write_effector_genes_report(tmp_path, "study", config.modules, context, validation_audit=None)
    comparison = pd.read_csv(outputs["comparison_table"], sep="\t")
    assert list(comparison["Credible-set file"]) == ["cs1.tsv", "cs2.tsv", "cs2.tsv"]
    assert list(comparison["Ensembl gene ID"]) == ["ENSG0001", "ENSG0002", "ENSG0003"]
    assert comparison["CALDERA rank"].notna().sum() == 2
    assert comparison["FLAMES rank"].notna().sum() == 2
    assert comparison["FLAMES prioritised"].dropna().eq(0).all()
    assert "Credible sets with a shared top-ranked gene" in Path(outputs["html_report"]).read_text()
    single = configure(Namespace(), ("caldera",), load_configuration())
    single_outputs = write_effector_genes_report(
        tmp_path, "caldera_only", single.modules, context, validation_audit=None,
    )
    assert set(single_outputs) == {"html_report"}
    assert "Scored genes" in Path(single_outputs["html_report"]).read_text()
    raw.write_text("filename\tensg\tFLAMES_scaled\tFLAMES_causal\nunknown\tENSG0001\t1\t0\n")
    with pytest.raises(ValueError, match="unmatched credible sets"):
        write_effector_genes_report(tmp_path, "invalid", config.modules, context, validation_audit=None)


@pytest.mark.parametrize("index", range(3))
def test_examples_resolve_complete_pipeline_arguments(monkeypatch, tmp_path, index):
    import gzip
    import shlex
    import sys

    from postgwas.modules.effector_genes.cli import get_pipeline_examples
    from postgwas.pipeline import cli

    _, _, flags = get_pipeline_examples()[index]
    monkeypatch.chdir(tmp_path)
    (tmp_path / "study_GRCh37.vcf.gz").write_bytes(gzip.compress(b"##fileformat=VCFv4.2\n"))
    for flag in flags:
        option, _, value = flag.partition(" ")
        if value.startswith("reference/"):
            path = tmp_path / value
            if option in {"--ld-region-dir", "--ld-folder", "--flames-annotation-directory"}:
                path.mkdir(parents=True, exist_ok=True)
            else:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("placeholder\n")
    monkeypatch.setattr(sys, "argv", ["postgwas", *(
        token for flag in flags for token in shlex.split(flag)
    )])
    observed = []
    monkeypatch.setattr(cli, "_prepare_and_execute_pipeline", lambda args, plan, config: observed.append(plan))
    cli.main()
    assert observed[0].steps[-1] == "effector_genes"
