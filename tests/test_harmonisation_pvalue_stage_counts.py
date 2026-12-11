"""Input, adapter and VCF P-value count contracts."""

import shutil
import subprocess

import polars as pl
import pytest

from postgwas.config import load_configuration
from postgwas.core.paths import configured_output_path
from postgwas.modules.harmonisation.html_report import render_run_report
from postgwas.modules.harmonisation.policies import PolicyError, default_policies, load_policies
from postgwas.modules.harmonisation.pvalue_stage_counts import (
    assemble_stage_counts,
    count_pvalues,
    render_stage_counts,
    render_variant_pvalue_tables,
    significance_thresholds,
)
from postgwas.modules.harmonisation.summary_statistics_io import load_summary_statistics_table
from postgwas.modules.harmonisation.vcf_processing import concat_vcfs_by_build


def test_original_text_and_strict_cutoff_boundaries(tmp_path):
    source = tmp_path / "study.tsv"
    raw = ["5e-8", "5.00000000000000000001e-8", "1e-5", "9.99999999999999999999e-6",
           "0.05", "0.04999999999999999999", "0.0", "-0", "1e-400", "-1e-400",
           "1.00000000000000000001", "NaN", "invalid", "1"]
    source.write_text("ID\tP\n" + "".join(f"{i}\t{value}\n" for i, value in enumerate(raw)))
    frame, _ = load_summary_statistics_table(str(source), {"pval_col": "P"})
    assert frame.get_column("P").to_list() == raw
    stats = count_pvalues(frame, "P", significance_thresholds(default_policies()))["raw"]
    assert stats == {
        "records": 14, "genome_wide": 2, "suggestive": 4, "nominal": 6,
        "zero_p": 2, "missing_or_invalid": 4, "field": "P", "scale": "raw",
        "zero_spellings": {"-0": 1, "0.0": 1},
    }
    assert frame.schema["P"] == pl.String



def test_counts_are_available_before_the_first_row_filter(tmp_path, monkeypatch):
    from postgwas.modules.harmonisation import summary_statistics_io

    source = tmp_path / "study.tsv"
    source.write_text("CHR\tP\n1\t5e-8\nX\t1e-400\n1\t0.0\n")
    observed = {}

    class FirstFilterReached(Exception):
        pass

    def stop_after_read(frame, *_args, **_kwargs):
        assert frame.height == 3
        assert observed["raw"]["genome_wide"] == 2
        assert observed["raw"]["zero_p"] == 1
        raise FirstFilterReached

    monkeypatch.setattr(summary_statistics_io, "filter_excluded_chromosomes", stop_after_read)
    with pytest.raises(FirstFilterReached):
        summary_statistics_io.read_summary_statistics(
            str(source), str(tmp_path), {"pval_col": "P", "gwas_outputname": "study"},
            {}, "\t", policies=load_policies({"rejects.enabled": False}),
            input_line_count=3, pvalue_stage_evidence=observed,
        )


def test_log_zero_is_probability_one_and_printed_cutoff_is_audited():
    frame = pl.DataFrame({"LP": ["0", "-1e-400", "1.30103", "5", "7.30103", None, "inf"]})
    counts = count_pvalues(frame, "LP", significance_thresholds(default_policies()),
                           scales=("neglog10",), vcf=True)["neglog10"]
    assert counts["zero_p"] == 0
    assert counts["missing_or_invalid"] == 3
    assert (counts["genome_wide"], counts["suggestive"], counts["nominal"]) == (1, 1, 3)
    assert counts["printed_cutoff_counts"] == {"genome_wide": 1, "suggestive": 1, "nominal": 1}


def test_variant_type_counts_reconcile_including_exact_boundaries_and_invalid_values():
    frame = pl.DataFrame({
        "A1": ["A", "A", "AT", "AT", "A", "A", "A"],
        "A2": ["C", "C", "A", "A", "<INS>", "AG", "C"],
        "P": ["5e-8", "0", "1e-400", "0", "0.01", "0.05", None],
    })
    thresholds = significance_thresholds(default_policies())
    counts = count_pvalues(frame, "P", thresholds, allele_columns=("A1", "A2"))["raw"]
    by_type = counts.pop("by_variant_type")
    assert counts == count_pvalues(frame, "P", thresholds)["raw"]
    assert counts["zero_spellings"] == {"0": 2}
    assert by_type["snp"]["missing_or_invalid"] == 1
    assert by_type["indel"]["records"] == 3
    assert by_type["indel"]["genome_wide"] == 1
    assert by_type["nonstandard"]["nominal"] == 1
    table = "\n".join(render_variant_pvalue_tables({
        "stages": {"input": {**counts, "by_variant_type": by_type}}, "thresholds": thresholds,
    }))
    assert "SNPs" in table and "Sequence-resolved indels" in table
    assert "GWAS-to-VCF output, merged" not in table


def test_rejects_reversed_reporting_thresholds():
    with pytest.raises(PolicyError, match="significance_genome_wide"):
        load_policies({"pvalue.significance_genome_wide": 0.01})


@pytest.mark.skipif(
    not all(shutil.which(name) for name in ("bash", "bcftools", "tabix")),
    reason="bash, bcftools and tabix are required",
)
def test_all_five_stages_use_recorded_counts_and_render_in_order(tmp_path):
    configuration = load_configuration().modules.harmonisation
    config = configuration.vcf_processing.model_dump()
    layout = dict(configuration.output_layout.root)
    policies = default_policies()
    thresholds = significance_thresholds(policies)
    input_rows = pl.DataFrame({"P": ["0", "5e-8", "0.05", "0.1", "1e-6", None]})
    input_counts = count_pvalues(input_rows, "P", thresholds)["raw"]
    adapter = pl.DataFrame({"PVAL": ["5e-8", "0.05", "1e-6", "0.1"]})
    adapter_counts = count_pvalues(adapter, "PVAL", thresholds)["raw"]
    dataset = {
        "study_decisions": {"input_pvalue_counts": input_counts},
        "chromosome_summaries": {"1": {"stage_qc": {"adapter_pvalue_counts": adapter_counts}}},
        "completed": ["1"],
    }
    header = (
        '##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n'
        '##FORMAT=<ID=LP,Number=1,Type=Float,Description="Negative log P">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tstudy\n'
    )
    for group, values in (
        ("chromosome_raw_vcf", (7.30103, 1.30103, 6, 1)),
        ("chromosome_annotated_vcf", (7.30103, 6, 1)),
        ("chromosome_lifted_vcf", (6, 1)),
    ):
        output = configured_output_path(
            tmp_path, layout[group], dataset_id="study", chromosome="1",
            build="GRCh37", target_build="GRCh38",
        )
        data = "".join(f"1\t{i}\t.\tA\t{'C' if i % 2 else 'AT'}\t.\tPASS\t.\tLP\t{value}\n"
                       for i, value in enumerate(values, 1))
        subprocess.run(["bcftools", "view", "-Oz", "-o", output, "-"],
                       input=header + data, text=True, check=True)
        subprocess.run(["bcftools", "index", "-t", output], check=True)
    merges = concat_vcfs_by_build(
        str(tmp_path), "study", "GRCh37", ["1"], 1, layout,
        {"bash": "bash", "bcftools": "bcftools", "tabix": "tabix"},
        config, policies=policies, pvalue_thresholds=thresholds,
    )
    merged_counts = merges["pvalue_stage_counts"]
    assert merged_counts["GRCh37"]["by_variant_type"]["snp"]["records"] == 2
    assert merged_counts["GRCh37"]["by_variant_type"]["indel"]["records"] == 1
    audit = assemble_stage_counts(dataset, merges, ("GRCh37", "GRCh38"), thresholds)
    assert [x["records"] for x in audit["stages"].values()] == [6, 4, 4, 3, 2]
    assert [x["genome_wide"] for x in audit["stages"].values()] == [1, 1, 1, 1, 0]
    screen = render_stage_counts("study", audit)
    html = render_run_report([{"dataset_id": "study"}], {"study": {"pvalue_stage_counts": audit}})
    pvalue_audit = html.split('id="pvalue-stage-audit"', 1)[1].split("</details>", 1)[0]
    assert "Statistical and frequency diagnostics" not in html
    original_audit = pvalue_audit.split("Sent to GWAS-to-VCF", 1)[0]
    assert "SNPs · Genome-wide significant" not in original_audit
    assert "Missing or invalid P" in original_audit
    for text in (screen, pvalue_audit):
        positions = [text.index(stage) for stage in (
            "Original summary statistics", "Sent to GWAS-to-VCF", "GWAS-to-VCF output, merged",
            "Final GRCh37 VCF", "Final GRCh38 VCF",
        )]
        assert positions == sorted(positions)
    assert "Records at printed VCF cutoffs" in html
    del merged_counts["GRCh38"]
    partial = assemble_stage_counts(dataset, {"pvalue_stage_counts": merged_counts},
                                    ("GRCh37", "GRCh38"), thresholds)
    assert "GRCh38" not in partial["stages"]
    assert "—" in render_stage_counts("study", partial)
