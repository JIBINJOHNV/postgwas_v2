from types import SimpleNamespace

from postgwas.core.io.reports import write_html_report
from postgwas.modules.harmonisation.concordance.reporting import (
    METRICS, frequency_source_context, render_comparison_report, statistic_sources, variant_rows,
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


def test_variant_drilldowns_stream_and_filter_existing_exports(tmp_path, monkeypatch):
    from postgwas.modules.harmonisation.concordance import variant_details

    source = tmp_path / "mismatches.tsv"
    source.write_text(
        "input_variant_type\tvcf_id\tinput_p\tvcf_lp\teffect_checked\t"
        "effect_concordant\teffect_observed\n"
        "snp\trs1\t0.02\t2\ttrue\tfalse\ttrue\n"
        "snp\trs2\t0.03\t\ttrue\tfalse\tfalse\n"
        "snp\t<snp3>\t0.04\t3\ttrue\tfalse\ttrue\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(variant_details, "PAGE_ROWS", 1)
    pages = variant_details.write_variant_details(
        tmp_path / "details", {"mismatches": str(source)}, "\t", ("effect",),
    )
    key = "mismatches.snp.effect.mismatch"
    first = pages[key].read_text()
    second = pages[key].with_name(f"{key}.2.html").read_text()
    missing = pages["mismatches.snp.effect.missing"].read_text()
    assert "rs1" in first and "rs2" not in first
    assert f'{key}.2.html">Next' in first and "../mismatches.tsv" in first
    assert "&lt;snp3&gt;" in second and f'{key}.1.html">Previous' in second
    assert "rs2" in missing and "rs1" not in missing


def test_statistic_sources_show_the_selected_frequency_and_actual_vcf_fields():
    cases = [
        (None, "EAF", None, "GWAS summary-statistics column", "EAF"),
        ("/panels/af.tsv.gz", None, None, "External EAF file from sample sheet", "EUR"),
        ("/panels/replacement.tsv.gz", "MAF", {"selected": True}, "MAF replacement file", "EUR"),
    ]
    for file, inline, replacement, expected, column in cases:
        row = SimpleNamespace(external_eaf_file=file, external_eaf_column="EUR",
                              effect_allele_frequency_column=inline)
        context = {
            **frequency_source_context(row, replacement),
            "effect_type": "odds_ratio",
            "frequency_type": "effect_allele_frequency",
            "gwas_effect_column": "OR",
            "gwas_z_column": "Z",
            "vcf_es_field": "[%ES]",
            "vcf_af_field": "[%AF]",
            "vcf_ez_field": "[%EZ]",
        }
        sources = {name: (value, field) for name, value, field in statistic_sources(context)}
        frequency, field = sources["Allele frequency"]
        assert expected in frequency and f"column {column}" in frequency and field == "FORMAT/AF"
        if file:
            assert file.split("/")[-1] in frequency and file not in frequency
        assert sources["Effect size"] == ("OR · Odds ratio converted to log odds", "FORMAT/ES")
        assert sources["Z score"][0].startswith("Z · ") and sources["Z score"][1] == "FORMAT/EZ"


def test_duplicate_pages_keep_groups_and_representatives_together(tmp_path, monkeypatch):
    from postgwas.modules.harmonisation.concordance import variant_details

    monkeypatch.setattr(variant_details, "PAGE_ROWS", 2)
    source = tmp_path / "input_only.tsv"
    source.write_text(
        "input_row\tdirect_key\tinput_beta\tkept_input_row\tkept_input_beta\tnot_retained_reason\n"
        "2\t1:10:A:G\t0.2\t\t\tduplicate_input_variant\n"
        "3\t1:11:C:T\t0.3\t1\t0.8\tduplicate_input_variant\n"
        "8\t1:10:A:G\t0.4\t\t\tduplicate_input_variant\n",
        encoding="utf-8",
    )
    first_path = variant_details.write_variant_details(
        tmp_path / "details", {"input_only": str(source)}, "\t", (),
    )["input_duplicates"]
    first = first_path.read_text()
    second = first_path.with_name("input_duplicates.2.html").read_text()
    assert "1:10:A:G · All rows removed" in first
    assert "0.2" in first and "0.4" in first and "0.3" not in first
    assert "1:11:C:T · One representative kept" in second
    assert "Kept for comparison" in second and "0.8" in second


def test_full_alleles_can_swap_for_concordance_but_not_for_duplicate_detection():
    import polars as pl
    from postgwas.modules.harmonisation.concordance.analysis import _canonical_key, _join_matches
    from postgwas.modules.harmonisation.summary_statistics_io import resolve_duplicate_variants

    source = pl.DataFrame({
        "chr": ["1"] * 5,
        "pos": [100, 100, 100, 100, 200],
        "ea": ["TAA", "TAAA", "TA", "TAA", "A"],
        "oa": ["TA", "TAA", "TAA", "TA", "C"],
        "beta": [0.1, 0.2, -0.1, 0.1, 0.3],
    })
    mapping = dict(chr_col="chr", pos_col="pos", ea_col="ea", oa_col="oa", beta_or_col="beta")
    for aligned in (False, True):
        retained, _, counts = resolve_duplicate_variants(source, mapping, reference_aligned=aligned)
        assert retained.height == 4
        assert counts["consistent_rows_removed"] == 1
        assert retained["ea"].to_list() == ["TAA", "TAAA", "TA", "A"]

    input_variants = source[[0, 1, 4]].with_row_index("input_row").with_columns(
        _canonical_key("chr", "pos", "ea", "oa").alias("direct_key"),
        pl.col("ea").alias("input_effect_allele"),
    )
    vcf = pl.DataFrame({
        "vcf_row": [1, 2], "chr": ["1", "1"], "pos": [100, 200],
        "vcf_ref": ["TAA", "G"], "vcf_alt": ["TA", "T"],
    }).with_columns(
        _canonical_key("chr", "pos", "vcf_ref", "vcf_alt", ordered=True).alias("vcf_key"),
        _canonical_key("chr", "pos", "vcf_ref", "vcf_alt").alias("vcf_match_key"),
    )
    matched, only = _join_matches(input_variants, vcf)
    assert matched["input_row"].to_list() == [0]
    assert only["input_row"].to_list() == [1, 2]
