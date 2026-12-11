from types import SimpleNamespace

from postgwas.core.io.reports import write_html_report
from postgwas.modules.harmonisation.concordance.reporting import (
    METRICS, render_comparison_report, variant_rows,
)
from postgwas.modules.harmonisation.html_report import render_dataset_report, render_run_report


def test_gwas_vcf_comparison_is_written_and_linked(tmp_path):
    snvs = dict(input_unique_variants=1, vcf_unique_variants=1,
                exact_matched_variants=1, input_only_variants=0, vcf_only_variants=0)
    indels = dict(input_unique_variants=2, vcf_unique_variants=1,
                  exact_matched_variants=1, input_only_variants=1, vcf_only_variants=0)
    other = dict.fromkeys(snvs, 0)
    summary = dict(
        input_rows=3, vcf_records=2, input_unique_variants=3, vcf_unique_variants=2,
        input_invalid_rows=0, vcf_invalid_rows=0, input_duplicate_rows=0,
        vcf_duplicate_records=0, input_only_variants=1, vcf_only_variants=0,
        matched_variants=2, representation_changes=1, value_mismatch_variants=1,
        input_insertions=1, input_deletions=0, vcf_insertions=1, vcf_deletions=0,
        matched_type_transitions={"snp": {"snp": 1}, "indel": {"indel": 1}},
        position_diagnostics=dict(input_unmatched_positions=1, vcf_unmatched_positions=0,
                                  shared_unmatched_positions=0),
        match_types={"direct": 2}, palindromic_comparison_basis="not_applicable",
        palindromic_variants_compared=0, palindromic_variants_excluded_from_orientation=0,
        variant_types={"snps": snvs, "indels": indels, "other_variants": other},
    )
    metric = dict(observed=1, concordant=1, missing_in_vcf=0,
                  unavailable_in_input=0, excluded_orientation=0)
    snv_metrics = {key: metric for _, key in METRICS}
    indel_metrics = dict(snv_metrics)
    indel_metrics["allele_frequency"] = dict(metric, observed=0, concordant=0, missing_in_vcf=1)
    analysis = SimpleNamespace(
        summary=summary, status="WARNING",
        metric_summary_by_variant_type={"snps": snv_metrics, "indels": indel_metrics},
        position_metric_summary_by_variant_type={},
    )
    source = dict(dataset_id="study", input_file="input.tsv", input_build="GRCh37",
                  vcf="harmonised.vcf.gz", genome_build="GRCh37")
    report = tmp_path / "study_gwas_vcf_comparison.html"
    standalone = render_comparison_report(analysis, source, {}, report)
    write_html_report(standalone, report)
    assert ("  Insertions", 1, 1) in variant_rows(summary)
    assert ("  Direction unresolved", 1, 0) in variant_rows(summary)
    assert "Statistics for chromosome, position and allele-pair matches" in standalone
    assert "Variant type among shared pairs" in standalone
    assert "Missing in VCF" in standalone

    record = {"dataset_id": "study"}
    manifest = {"concordance_validation": {"status": "WARNING", "reports": {"html": str(report)}}}
    for rendered in (
        render_dataset_report(record, manifest, report_path=tmp_path / "dataset.html"),
        render_run_report([record], {"study": manifest}, report_path=tmp_path / "run.html"),
    ):
        assert f'href="{report.name}"' in rendered
        assert "Statistics for chromosome, position and allele-pair matches" not in rendered
