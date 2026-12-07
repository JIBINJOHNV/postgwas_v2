"""Regression coverage for the standalone imputation report pair."""

import csv
import gzip
import json

import polars as pl
import pytest

from postgwas.modules.imputation.reporting import write_imputation_run_report


@pytest.mark.parametrize("case_control", [True, False])
def test_report_reconciles_final_study_ids_and_uses_matching_filenames(tmp_path, case_control):
    combined = pl.DataFrame({
        "chr": ["22"] * 5, "snp": ["observed", "kept", "rejected", "removed", "no_frequency"],
        "imputed": ["no", "yes", "yes", "yes", "yes"],
        "af_harmonisation_handoff": [
            None, "eligible", "eligible", "reference_discordant", "estimate_unavailable",
        ],
        "af_qc": [None, "concordant", "reference_unavailable", "discordant", "estimate_unavailable"],
        "af_reference_difference": [None, .01, None, .3, None],
        "AF": [.2, .2, .3, .4, None], "SI": [.9, .9, .8, .9, None],
        "SS": [200, 200, 200, 200, None], "NC": [150, 150, 150, 150, None],
        "ncase_col": [50, 50, 50, 50, None],
        "af_positive_links": [None, 2, 2, 2, 0], "af_negative_links": [None, 1, 1, 0, 0],
        "info_score_input_variants": [None, 3, 3, 2, 0],
        "sample_count_input_variants": [None, 3, 3, 2, 0],
    })
    correlation = pl.DataFrame({
        "chromosome": ["22"], "imputed_markers": [4], "beta_corr": [.92], "z_corr": [.93],
    })
    rejected = tmp_path / "rejected.tsv.gz"
    with gzip.open(rejected, "wt") as stream:
        stream.write("snp\timputed\treject_reason\nrejected\tyes\treference_unmatched\n")
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"dataset": {"rejected_variants_file": str(rejected)}}))
    outputs = {"manifest": manifest, "status": "OK"}
    for build in ("GRCh38", "GRCh37"):
        vcf = tmp_path / f"{build}.vcf.gz"
        outputs[build] = vcf
        with gzip.open(vcf, "wt") as stream:
            stream.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSTUDY\n")
            stream.write("22\t1\tkept\tC\tT\t.\tPASS\t.\tID:ES\tobserved:0.1\n")
            if build == "GRCh38":
                stream.write("22\t2\trs2\tC\tA\t.\tPASS\t.\tES:ID\t0.2:kept\n")
    log = tmp_path / "engine.log"
    log.write_text("TOP-LD chr22 exact allele links: kept 19 of 22; rejected 3.\n")

    reports = write_imputation_run_report(
        output_directory=tmp_path, basename="imputation_run_report", dataset_id="STUDY",
        input_build="GRCh38", target_builds=("GRCh38", "GRCh37"), combined=combined,
        correlations=correlation, outputs=outputs, files={"PRED-LD run log": log},
        case_control=case_control, settings={"AF method": "mean"},
    )
    assert set(reports.values()) == {
        str(tmp_path / "imputation_run_report.html"), str(tmp_path / "imputation_run_report.csv"),
    }
    with (tmp_path / "imputation_run_report.csv").open() as stream:
        row, = list(csv.DictReader(stream))
    prefix = "Report / Imputation summary / "
    assert row[prefix + "Status"] == "COMPLETED"
    assert row[prefix + "Removed before re-harmonisation"] == "2"
    assert row[prefix + "Handoff IDs without a recorded outcome"] == "0"
    assert row["Report / Final VCF counts / GRCh38 / Unique imputed variants"] == "1"
    assert row["Report / Final VCF counts / GRCh37 / Unique imputed variants"] == "0"
    assert row["Report / Reference AF agreement / Agreement (% of comparable variants)"] == "50.0"
    assert row["Report / Step 2 TOP-LD validation / LD links rejected"] == "3"
    assert ("Report / Estimated fields / Estimated case count / Median" in row) is case_control
    html = (tmp_path / "imputation_run_report.html").read_text()
    assert 'href="imputation_run_report.csv"' in html
    assert 'class="overview-panel"' in html
    assert 'id="postgwas-table-interactivity-style"' in html
