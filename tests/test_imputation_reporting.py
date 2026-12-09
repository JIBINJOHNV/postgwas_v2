"""Regression coverage for the standalone imputation report pair."""

import csv
import gzip
import json

import polars as pl
import pytest

from postgwas.config.models.modules.imputation import PredLDOverlapConfig
from postgwas.modules.imputation.engines.pred_ld.pred_ld_runner import overlap_correlations
from postgwas.modules.imputation.reporting import _reference_af_difference_bands, write_imputation_run_report


def test_reference_difference_bands_use_the_agreement_cutoff_and_keep_ties():
    imputed = pl.DataFrame({
        "af_qc": ["concordant"] * 5 + ["discordant", "reference_unavailable"],
        "af_reference_difference": [.01, .05, .08, .3 - .2, .2, .201, None],
    })
    assert _reference_af_difference_bands(imputed, .2, [.05, .1]) == [
        ("Below 5", 1, 1), ("5 to below 10", 2, 3), ("10 to 20 inclusive", 2, 5),
    ]
    tighter = imputed.filter(pl.col("af_reference_difference") <= .05)
    assert _reference_af_difference_bands(tighter, .05, [.05, .1]) == [
        ("At or below 5", 2, 2),
    ]


def test_overlap_comparisons_use_observed_af_and_independent_filters():
    pairs = pl.DataFrame({
        "observed_af": [.009, .01, .42, .421, .58, .579, .99, .5, None],
        "observed_a1": ["A"] * 9,
        "observed_a2": ["T"] * 7 + ["C", "T"],
        "beta_imp": list(range(9)), "beta_nonimp": list(reversed(range(9))),
        "z_imp": list(range(9)), "z_nonimp": list(range(9)),
    })
    cfg = PredLDOverlapConfig(minimum_observed_af=.01, maximum_palindromic_maf=.42)
    actual = overlap_correlations(pairs, "pearson", cfg)
    assert actual["overlap_pairs"] == 9
    assert actual["overlap_pairs_missing_af"] == 1
    assert actual["overlap_minimum_af_pairs"] == 7
    assert actual["overlap_palindromic_maf_pairs"] == 6
    assert actual["overlap_minimum_af_beta_corr"] == pytest.approx(-1)
    assert actual["overlap_palindromic_maf_z_corr"] == pytest.approx(1)

    changed = cfg.model_copy(update={"minimum_observed_af": .99, "maximum_palindromic_maf": .5})
    actual = overlap_correlations(pairs, "spearman", changed)
    assert actual["overlap_minimum_af_pairs"] == 1
    assert actual["overlap_minimum_af_beta_corr"] is None
    assert actual["overlap_palindromic_maf_pairs"] == 8
    for invalid in (-.01, .51, float("nan")):
        with pytest.raises(ValueError):
            PredLDOverlapConfig(minimum_observed_af=.01, maximum_palindromic_maf=invalid)


@pytest.mark.parametrize("case_control", [True, False])
@pytest.mark.parametrize("harmonisation_rows_read", [4, 3, None])
def test_report_reconciles_final_study_ids_and_uses_matching_filenames(
    tmp_path, case_control, harmonisation_rows_read,
):
    combined = pl.concat([pl.DataFrame({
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
    }), pl.DataFrame({
        "chr": ["22"], "snp": ["observed_removed"], "imputed": ["no"],
    })], how="diagonal")
    correlation = pl.DataFrame({
        "chromosome": ["22"], "imputed_markers": [4], "beta_corr": [.92], "z_corr": [.93],
        "pred_ld_output_rows": [7], "pred_ld_observed_rows": [2], "pred_ld_imputed_rows": [5],
        "verified_ld_input_variants": [2],
        "overlap_pairs": [10], "overlap_pairs_missing_af": [1],
        "overlap_minimum_af_pairs": [8], "overlap_minimum_af_beta_corr": [.94],
        "overlap_minimum_af_z_corr": [.95],
        "overlap_palindromic_maf_pairs": [7], "overlap_palindromic_maf_beta_corr": [.96],
        "overlap_palindromic_maf_z_corr": [.97],
    })
    rejected = tmp_path / "rejected.tsv.gz"
    with gzip.open(rejected, "wt") as stream:
        stream.write("snp\timputed\treject_reason\nrejected\tyes\treference_unmatched\n"
                     "observed_removed\tno\tregion_excluded_by_user\n")
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({
        "dataset": {
            "rejected_variants_file": str(rejected), "rejected_variants_rows": 2,
            "reconciliation": {"rows_read": harmonisation_rows_read},
        },
    }))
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
    formatted_input = tmp_path / "formatter" / "pred_ld"
    formatted_input.mkdir(parents=True)
    formatter_result = {
        "rows_in": 4, "rows_out": 2, "rows_excluded": 2,
        "identifier_missing_rows_excluded": 1, "identifier_duplicate_rows_excluded": 0,
        "rows_excluded_unconfigured_chromosome": 0, "schema_rows_excluded": 1,
        "rows_out_by_chromosome": {"22": 2}, "files": [tmp_path / "chr22.tsv"],
    }

    reports = write_imputation_run_report(
        output_directory=tmp_path, basename="imputation_run_report", dataset_id="STUDY",
        input_build="GRCh38", target_builds=("GRCh38", "GRCh37"), combined=combined,
        correlations=correlation, outputs=outputs,
        files={"PRED-LD run log": log, "PRED-LD input summary statistics": formatted_input},
        case_control=case_control, settings={
            "AF method": "mean", "Engine": "pred_ld", "Reference mode": "TOP_LD",
            "Correlation method": "pearson", "Overlap minimum observed AF": .02,
            "Overlap maximum palindromic MAF": .43,
            "Maximum AF difference": .2, "AF difference report breakpoints": [.05, .1],
        },
        formatter_result=formatter_result, input_vcf_records=4,
    )
    assert set(reports.values()) == {
        str(tmp_path / "imputation_run_report.html"), str(tmp_path / "imputation_run_report.csv"),
    }
    with (tmp_path / "imputation_run_report.csv").open() as stream:
        row, = list(csv.DictReader(stream))
    prefix = "Report / Imputation summary / "
    status = "COMPLETED WITH WARNINGS" if harmonisation_rows_read == 3 else "COMPLETED"
    assert row[prefix + "Status"] == status
    assert row[prefix + "Rows read by re-harmonisation"] == (
        "" if harmonisation_rows_read is None else str(harmonisation_rows_read)
    )
    counts = {
        "Input GWAS-VCF records": 4, "Rows supplied to PRED-LD": 2,
        "Total raw PRED-LD output rows": 7, "Observed rows in raw PRED-LD output": 2,
        "Imputed rows in raw PRED-LD output": 5, "Imputed rows removed during consolidation": 1,
        "Newly imputed variants": 4, "Total rows in combined table": 6,
        "Imputed rows removed before re-harmonisation": 2,
        "Imputed rows sent to re-harmonisation": 2, "Observed rows sent to re-harmonisation": 2,
        "Total rows sent to re-harmonisation": 4, "Imputed rows rejected during re-harmonisation": 1,
        "Observed rows rejected during re-harmonisation": 1, "Total rejection rows during re-harmonisation": 2,
    }
    assert {label: row[prefix + label] for label in counts} == {
        label: str(number) for label, number in counts.items()
    }
    assert row[prefix + "Imputation engine"] == "pred_ld"
    assert row[prefix + "LD reference mode"] == "TOP_LD"
    assert row["Report / PRED-LD input preparation / Rows excluded by the formatter"] == "2"
    assert row["Report / PRED-LD input preparation / Input variants with verified LD links to newly imputed variants"] == "2"
    overlap = "Report / Overlapping variant comparisons / "
    assert row[overlap + "Observed effect-allele frequency ≥ 0.02 / Matched pairs"] == "8"
    assert row[overlap + "Exclude palindromic variants with MAF > 0.43 / Pairs excluded"] == "3"
    assert row["Report / Chromosome results / 22 / PRED-LD input rows"] == "2"
    assert row["Report / Chromosome results / 22 / Raw PRED-LD output rows"] == "7"
    assert row[prefix + "Handoff IDs without a recorded outcome"] == "0"
    assert row["Report / Final VCF counts / GRCh38 / Unique imputed variants"] == "1"
    assert row["Report / Final VCF counts / GRCh37 / Unique imputed variants"] == "0"
    assert row["Report / Reference AF agreement / Agreement (% of comparable variants)"] == "50.0"
    bands = "Report / Reference AF difference bands / "
    assert row[bands + "Below 5 / Variants in band"] == "1"
    assert row[bands + "10 to 20 inclusive / Cumulative variants"] == "1"
    assert row["Report / Step 2 TOP-LD validation / LD links rejected"] == "3"
    assert ("Report / Estimated fields / Estimated case count / Median" in row) is case_control
    html = (tmp_path / "imputation_run_report.html").read_text()
    assert 'href="imputation_run_report.csv"' in html
    assert 'href="formatter/pred_ld"' in html
    assert 'Reference AF difference bands' in html
    assert 'class="overview-panel"' in html
    assert 'id="postgwas-table-interactivity-style"' in html
    assert html.index("Total rows sent to re-harmonisation") < html.index('aria-label="Report sections"')
    header = html.split('aria-label="Report sections"', 1)[0]
    for label, value in (
        ("Imputed rows also present in the input", "1"),
        ("β correlation range across chromosomes", "0.9200 to 0.9200"),
        ("Z-score correlation range across chromosomes", "0.9300 to 0.9300"),
    ):
        assert f'{label}</div><div class="metric-value">{value}</div>' in header
