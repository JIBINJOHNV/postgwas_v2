"""Parent reports saved decisions, including evidence before a later failure."""
from copy import deepcopy
from io import StringIO
from pathlib import Path
import pytest
from postgwas.core.pipeline_logging import PipelineLogger, print_chromosome_summary


def render(summary, status='OK'):
    return print_chromosome_summary(1,'study',1,status,1,'',summary,stream=StringIO(),width=120)


def test_completed_stage_evidence_survives_later_failure(tmp_path):
    logger = PipelineLogger('study',1,str(tmp_path))
    with logger.step(4,16,'Allele frequency','eaf',rows_in=100) as ctx:
        ctx.extra.update(final_variants=90, missing_eaf_count=3, eaf_degenerate_count=2,
            eaf_degenerate_action='reject', eaf_degenerate_removed=2,
            external_merge_usable_match_fraction=.9,external_merge_min_match_fraction=.8,
            post_orientation_duplicates={'duplicate_rows':5,'rows_removed':4},
            post_orientation_duplicate_policy={'conflicting_action':'fail_dataset','selection_order':['completeness','input_order']})
        ctx.rows_out=90
        logger.decide('Frequency direction',{'source':'external'},'Keep effect-allele frequency')
        logger.qc('SPECIAL_CHECK','Recorded policy kept rows',100,90,outcome='kept',matched=7)
    with pytest.raises(ValueError):
        with logger.step(5,16,'Sample size','size',rows_in=90):
            raise ValueError('sample counts rejected')
    logger.log_recorded_checks()
    summary=logger.summary();logger.close();before=deepcopy(summary)
    text=render(summary,'FAILED')
    assert 'Allele alignment and frequency QC' in text
    assert 'Keep effect-allele frequency' in text
    assert '90.00%' in text and '80.00%' in text
    assert 'EAF exactly 0 or 1' in text and '2 variants removed (QC policy: reject)' in text
    assert 'fail_dataset' in text and 'completeness' in text
    assert 'Recorded checks (counts overlap)' not in text
    assert 'SPECIAL_CHECK' not in text
    log = Path(summary["log_path"]).read_text(encoding="utf-8")
    assert "Recorded checks (counts overlap)" in log
    assert "SPECIAL_CHECK:" in log and "matched=7" in log
    assert 'failed' in text and 'sample counts rejected' in text
    assert 'Imputation quality' not in text
    assert summary==before


def test_recorded_checks_are_log_only_even_at_info_screen_level(tmp_path):
    logger = PipelineLogger("study", 1, str(tmp_path), screen_level="INFO")
    try:
        logger.qc("reference unmatched", "Checked the reference", 10, 10)
        before = logger.summary()["qc_actions"]
        logger.log_recorded_checks()
        assert "Recorded checks (counts overlap)" not in logger.screen_text()
        assert logger.summary()["qc_actions"] == before
    finally:
        logger.close()

    log = Path(logger.log_path).read_text(encoding="utf-8")
    assert "Recorded checks (counts overlap)" in log
    assert "reference unmatched: outcome='not recorded' before=10 after=10 removed=0 changed=0 matched=0" in log


@pytest.mark.parametrize('status',['ran','off','skipped','not recorded'])
def test_both_concordance_checks_have_explicit_status(status):
    summary={'stage_qc':{'effect_statistics_validation_qc':{
        'beta_se_z_concordance':{'status':status,'action':'reject','checked':1000,'discordant':7,'removed':7},
        'z_pval_concordance':{'status':'off','action':'warn'},'removed_total':7}}}
    text=render(summary)
    assert 'BETA/SE/Z status' in text and status in text
    assert 'Z/P status' in text and 'off' in text
    assert 'BETA, SE and Z' not in text
    assert 'BETA/SE/Z disagreements' in text and '7' in text


def test_duplicate_policy_is_saved_without_changing_scientific_rows(tmp_path):
    import polars as pl
    from postgwas.config import load_configuration
    from postgwas.modules.harmonisation.cli import _engine_defaults
    from postgwas.modules.harmonisation.allele_frequency import _resolve_reference_aligned_duplicates
    from postgwas.modules.harmonisation.policies import default_policies
    mapping={'chr_col':'CHR','pos_col':'POS','ea_col':'EA','oa_col':'OA','snp_id_col':'SNP','gwas_outputname':'study'}
    frame=pl.DataFrame({'CHR':['1'],'POS':[101],'EA':['G'],'OA':['A'],'SNP':['rs1']})
    logger=PipelineLogger('study',1,str(tmp_path/'logs'))
    policies=default_policies()
    with logger.step(4,16,'Allele frequency','eaf',rows_in=1) as ctx:
        retained, stats=_resolve_reference_aligned_duplicates(chromosome='1',df=frame,
            sample_column_dict={**mapping,'output_folder':str(tmp_path)},
            output_layout=_engine_defaults(load_configuration())['output_layout'],
            output_delimiter='\t',policies=policies,logger=logger,ctx=ctx,rejects=None)
    summary=logger.summary();logger.close()
    saved=summary['steps'][0]['extra']['post_orientation_duplicate_policy']
    assert saved['conflicting_action']==policies.get('duplicates.conflicting_action')
    assert saved['selection_order']==policies.get('duplicates.selection_order')
    assert retained.equals(frame) and stats['rows_removed']==0


def test_reject_summary_uses_recorded_steps_and_reconciles_counts(tmp_path):
    import csv

    import polars as pl

    from postgwas.modules.harmonisation.effect_from_z import STEP_LABEL as RECONSTRUCTION_STEP
    from postgwas.modules.harmonisation.effect_validation import STEP_LABEL as VALIDATION_STEP
    from postgwas.modules.harmonisation.rejects import (
        SOURCE_INPUT_ROW_COLUMN,
        RejectCollector,
        concat_reject_files,
    )
    from postgwas.modules.harmonisation.service import _write_reject_reason_table

    source = pl.DataFrame({"variant": ["rs1", "rs2", "rs3"]}).with_row_index(
        SOURCE_INPUT_ROW_COLUMN,
    )
    shard = tmp_path / "chr1.tsv"
    rejects = RejectCollector(source, None, str(shard), "\t", compress=False)
    survivors = rejects.reject(source, pl.col("variant") == "rs1", RECONSTRUCTION_STEP, "z_invalid")
    survivors = rejects.reject(survivors, pl.col("variant") == "rs2", VALIDATION_STEP, "z_invalid")
    assert survivors["variant"].to_list() == ["rs3"]
    rejects.flush()

    combined = concat_reject_files(
        [shard], tmp_path / "rejected.tsv.gz", delimiter="\t", batch_rows=1,
    )
    counts = combined["reject_counts_by_step_and_reason_by_source"][str(shard)]
    path, totals = _write_reject_reason_table(
        tmp_path / "reject_reasons.tsv", {"input": {}, "1": counts, "2": {}}, "\t",
    )
    with open(path, encoding="utf-8") as handle:
        summary = list(csv.DictReader(handle, delimiter="\t"))
    rows = pl.read_csv(combined["path"], separator="\t", infer_schema_length=0)
    assert [(row["step"], row["reject_reason"]) for row in summary[:-1]] == list(
        rows.select("reject_step", "reject_reason").iter_rows()
    )
    assert [(row["input"], row["1"], row["2"], row["total"]) for row in summary[:-1]] == [
        ("0", "1", "0", "1"), ("0", "1", "0", "1"),
    ]
    assert summary[-1]["reject_reason"] == "TOTAL"
    assert int(summary[-1]["total"]) == totals["z_invalid"] == combined["rows"] == 2
    assert "eaf_unmatched_external" not in totals


def test_empty_reject_summary_has_only_zero_total(tmp_path):
    import csv

    from postgwas.modules.harmonisation.service import _write_reject_reason_table

    path, totals = _write_reject_reason_table(
        tmp_path / "reject_reasons.tsv", {"input": {}, "1": {}}, "\t",
    )
    with open(path, encoding="utf-8") as handle:
        summary = list(csv.DictReader(handle, delimiter="\t"))
    assert [(row["reject_reason"], row["total"]) for row in summary] == [("TOTAL", "0")]
    assert sum(totals.values()) == 0


def test_harmonisation_reports_use_the_service_chromosome_order():
    from postgwas.modules.harmonisation import html_report, resource_preflight, service

    chromosomes = {"MT", "XY", "Y", "X", "10", "2"}
    expected = ["2", "10", "X", "Y", "XY", "MT"]
    issue, = resource_preflight._issue_records({("panel", "path", "issue"): chromosomes})
    assert issue["chromosomes"] == expected
    assert sorted(chromosomes, key=service.chromosome_sort_key) == expected
    assert sorted(chromosomes, key=html_report._chromosome_sort_key) == expected
    assert sorted(["chr10", "chr2"], key=html_report._chromosome_sort_key) == ["chr2", "chr10"]


@pytest.mark.parametrize("invalid", [None, "", ".", "..", "a/b", "a\\b", "a\x00b"])
def test_retry_cleanup_refuses_invalid_filename_components(tmp_path, invalid):
    from postgwas.modules.harmonisation.cleanup import remove_partial_chromosome_outputs

    with pytest.raises(ValueError, match="filename component"):
        remove_partial_chromosome_outputs(tmp_path, invalid, "1", {})


def test_retry_cleanup_matches_dataset_and_chromosome_names_literally(tmp_path):
    from postgwas.config import load_configuration
    from postgwas.modules.harmonisation.cleanup import remove_partial_chromosome_outputs

    layout = dict(load_configuration().modules.harmonisation.output_layout.root)
    matching = tmp_path / "study[1]_chrX[2]_vcf_input.tsv"
    other_study = tmp_path / "study1_chrX[2]_vcf_input.tsv"
    other_chromosome = tmp_path / "study[1]_chrX2_vcf_input.tsv"
    for path in (matching, other_study, other_chromosome):
        path.write_text("fixture\n", encoding="utf-8")

    assert remove_partial_chromosome_outputs(tmp_path, "study[1]", "X[2]", layout) == 1
    assert set(tmp_path.iterdir()) == {other_study, other_chromosome}
