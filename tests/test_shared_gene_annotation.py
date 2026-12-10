from argparse import Namespace

import pytest

from postgwas.config import load_configuration
from postgwas.core.errors import MissingRequiredArgumentsError
from postgwas.pipeline import cli, gene_annotation
from postgwas.pipeline.planner import build_pipeline_plan


@pytest.mark.parametrize("target,dependencies,expected", [
    ("gene_association", ("magma", "gcta_gene"), ("magma.loc", "gcta.txt")),
    ("gene_set_association", ("magma", "gcta_gene"), ("magma.loc",)),
    ("gene_scoring", ("pops", "kpops"), ("magma.loc", "scoring.tsv")),
])
def test_shared_annotation_generates_native_files(tmp_path, target, dependencies, expected):
    source = tmp_path / "genes.tsv"
    source.write_text("tss\tName\tstrand\tEND\tchr\tstart\tEnSgId\n50\tA\t-\t50\t1\t10\tENSG00000000001\n")
    result_root = tmp_path / "output"
    args = Namespace(gene_annotation=source, output_directory=result_root)
    config = load_configuration()
    plan = build_pipeline_plan([target], dependency_overrides={target: dependencies})
    gene_annotation.prepare_annotation(args, config, plan)
    files = {p.name: p.read_text() for p in result_root.rglob("*") if p.is_file()}
    assert set(files) == set(expected)
    assert files["magma.loc"] == "ENSG00000000001\t1\t10\t50\t-\tA\n"
    if "gcta.txt" in files:
        assert files["gcta.txt"] == "1\t10\t50\tENSG00000000001\n"
    if "scoring.tsv" in files:
        assert files["scoring.tsv"] == "ENSGID\tCHR\tTSS\tNAME\nENSG00000000001\t1\t50\tA\n"
        assert args.pops_gene_location_file == args.kpops_gene_annotation_file
    if target == "gene_set_association":
        assert args.gene_list == args.gene_location_file


def test_missing_shared_input_uses_canonical_error():
    with pytest.raises(MissingRequiredArgumentsError, match=r"Required argument not provided: --gene-annotation"):
        cli._require_pipeline_arguments(
            Namespace(), ("gene_scoring",), load_configuration(),
            explicitly_requested_modules=("gene_scoring",),
        )


@pytest.mark.parametrize("row,reason", [
    ("ENSGID,ensgid,START\n", "duplicate header"),
    ("ENSGID,CHR,START\n", "missing columns"),
    ("ENSGID,CHR,START,END,STRAND,NAME,TSS\nENSG00000000001,1,10,50,+,A,70\n", "invalid START"),
])
def test_invalid_annotation_stops_before_writing(tmp_path, row, reason):
    source = tmp_path / "genes.csv"
    source.write_text(row)
    result_root = tmp_path / "output"
    args = Namespace(gene_annotation=source, output_directory=result_root)
    plan = build_pipeline_plan(["gene_scoring"])
    with pytest.raises(ValueError, match=reason):
        gene_annotation.prepare_annotation(args, load_configuration(), plan)
    assert not result_root.exists()
