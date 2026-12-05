"""Repeated-record summaries must expose actual reasons without changing selection."""
from copy import deepcopy
from io import StringIO

import polars as pl
import pytest

from postgwas.config import load_configuration
from postgwas.core.pipeline_logging import print_chromosome_summary
from postgwas.modules.harmonisation.allele_frequency import _resolve_reference_aligned_duplicates
from postgwas.modules.harmonisation.cli import _engine_defaults
from postgwas.modules.harmonisation.policies import default_policies


def resolve(frame, tmp_path):
    mapping = {'gwas_outputname':'study','output_folder':str(tmp_path),
               'chr_col':'CHR','pos_col':'POS','ea_col':'EA','oa_col':'OA',
               'beta_or_col':'BETA','se_col':'SE','imp_z_col':'Z','pval_col':'P','eaf_col':'EAF'}
    return _resolve_reference_aligned_duplicates(
        '1', frame, mapping, _engine_defaults(load_configuration())['output_layout'],
        '\t', default_policies())


def render(statistics):
    summary={'stage_qc':{'eaf_qc':{'post_orientation_duplicates':statistics}}}
    before=deepcopy(summary)
    text=print_chromosome_summary(1,'study',1,'OK',1,'',summary,stream=StringIO(),width=200)
    assert summary==before
    return ' '.join(text.split())


def frame(positions):
    return pl.DataFrame({'CHR':['1']*len(positions),'POS':positions,
                         'EA':['G']*len(positions),'OA':['A']*len(positions),
                         'BETA':[0.1]*len(positions),'SE':[0.1]*len(positions),
                         'Z':[1.0]*len(positions),'P':[0.3]*len(positions),
                         'EAF':[0.3]*len(positions)})


def test_ten_repeated_variants_report_exact_combination_and_separate_record_counts(tmp_path):
    source=frame([position for position in range(10) for _ in range(2)])
    source=source.with_row_index('row').with_columns(
        pl.when(pl.col('row')==17).then(0.2).when(pl.col('row')==19).then(-0.1).otherwise(pl.col('BETA')).alias('BETA'),
        pl.when(pl.col('row')==17).then(0.4).when(pl.col('row')==19).then(0.7).otherwise(pl.col('EAF')).alias('EAF'),
        pl.when(pl.col('row')==19).then(pl.lit('A')).otherwise(pl.col('EA')).alias('EA'),
        pl.when(pl.col('row')==19).then(pl.lit('G')).otherwise(pl.col('OA')).alias('OA'),
    ).drop('row')
    before=source.clone()
    retained,statistics=resolve(source,tmp_path)
    assert source.equals(before)
    assert retained['POS'].to_list()==list(range(8))
    assert statistics['conflicting_field_combinations']==[
        {'fields':['beta','eaf'],'variants':1,'records_removed':2}]
    text=render(statistics)
    for expected in [
        'Repeated variant records', 'variants appearing more than once=10',
        'records for these variants=20', 'variants with one record kept=8',
        'extra copies removed=8',
        'variants removed because BETA and EAF values differ=1',
        'records removed because BETA and EAF values differ=2',
        'variants removed because effect/other-allele order is reversed=1',
        'records removed because effect/other-allele order is reversed=2',
        'total records removed=12', 'records kept=8',
    ]:
        assert expected in text
    assert 'extra copies removed=8, variants removed' in text
    assert 'duplicate groups=' not in text


@pytest.mark.parametrize('column,field,label',[
    ('BETA','beta','BETA'),('SE','se','SE'),('Z','zscore','Z-score'),
    ('P','pval','P-value'),('EAF','eaf','EAF')])
def test_real_differing_field_is_named(column,field,label,tmp_path):
    source=frame([100,100]).with_row_index('row').with_columns(
        pl.when(pl.col('row')==1).then(pl.col(column)+0.1).otherwise(pl.col(column)).alias(column)
    ).drop('row')
    retained,statistics=resolve(source,tmp_path)
    assert retained.height==0
    assert statistics['conflicting_field_combinations']==[
        {'fields':[field],'variants':1,'records_removed':2}]
    assert f'variants removed because {label} values differ=1' in render(statistics)


def test_no_repeats_has_compact_zero_summary(tmp_path):
    source=frame([100,101])
    retained,statistics=resolve(source,tmp_path)
    assert retained.equals(source)
    text=render(statistics)
    assert 'variants appearing more than once=0, total records removed=0' in text
    assert 'different' not in text and 'conflicting' not in text


def test_older_summary_does_not_invent_differing_fields():
    text=render({'duplicate_groups':1,'duplicate_rows':2,'consistent_groups':0,
                 'conflicting_groups':1,'conflicting_rows_removed':2,'rows_removed':2,
                 'consistent_rows_removed':0,'swapped_orientation_groups':0,
                 'swapped_orientation_rows_removed':0})
    assert 'differing fields not recorded' in text
    assert 'BETA values differ' not in text


def test_three_and_two_records_share_one_reason_without_inflating_variant_count(tmp_path):
    source=frame([100,100,100,200,200]).with_row_index('row').with_columns(
        pl.when(pl.col('row').is_in([1,4])).then(0.2).otherwise(pl.col('BETA')).alias('BETA')
    ).drop('row')
    retained,statistics=resolve(source,tmp_path)
    assert retained.height==0
    assert statistics['conflicting_field_combinations']==[
        {'fields':['beta'],'variants':2,'records_removed':5}]
    text=render(statistics)
    assert 'variants removed because BETA values differ=2' in text
    assert 'records removed because BETA values differ=5' in text
    assert 'total records removed=5, records kept=0' in text


@pytest.mark.parametrize(("case", "effect", "policy", "expected_ids"), [
    ("equivalent", -0.1, "fail_dataset", [9, 10]),
    ("conflict", 0.1, "remove_all", [10]),
    ("conflict", 0.1, "fail_dataset", None),
    ("palindromic", -0.1, "remove_all", [10]),
    ("singleton", -0.1, "remove_all", [9, 10]),
])
def test_deferred_swapped_duplicates_through_orientation_and_concordance(
    tmp_path, case, effect, policy, expected_ids,
):
    from postgwas.modules.harmonisation.allele_frequency import (
        AlleleFrequencyError,
        harmonise_allele_frequency,
    )
    from postgwas.modules.harmonisation.concordance.analysis import _apply_duplicate_report
    from postgwas.modules.harmonisation.rejects import RejectCollector, SOURCE_INPUT_ROW_COLUMN
    from postgwas.modules.harmonisation.strand import prepare_study_reference_matches
    from postgwas.modules.harmonisation.summary_statistics_io import (
        DEFERRED_DUPLICATE_COLUMN,
        resolve_duplicate_variants,
    )

    palindromic = case == "palindromic"
    other = "T" if palindromic else "G"
    frequency = 0.5 if palindromic else 0.3
    source = frame([100, 100, 200]).with_columns(
        pl.Series(SOURCE_INPUT_ROW_COLUMN, [8, 9, 10], dtype=pl.UInt32),
        pl.Series("EA", ["A", other, "G"]),
        pl.Series("OA", [other, "A", "A"]),
        pl.Series("BETA", [0.1, effect, 0.1]),
        pl.Series("Z", [1.0, -1.0, 1.0]),
        pl.Series("EAF", [frequency, 1 - frequency, 0.3]),
        pl.Series("INFO", [0.90, 0.95, 0.90]),
    )
    mapping = {
        "gwas_outputname": "study", "output_folder": str(tmp_path),
        "chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA",
        "beta_or_col": "BETA", "se_col": "SE", "imp_z_col": "Z", "pval_col": "P",
        "eaf_col": "EAF", "imp_info_col": "INFO",
    }
    policies = default_policies().with_overrides({"duplicates.conflicting_action": policy})
    collector = RejectCollector(source, None, str(tmp_path / "rejected.tsv"), "\t", compress=False)
    early, report, _ = resolve_duplicate_variants(source, mapping, policies=policies, rejects=collector)
    assert early.equals(source)
    assert report["duplicate_action"].to_list() == ["deferred", "deferred"]
    assert report["duplicate_conflicting_fields"].null_count() == 2

    layout = _engine_defaults(load_configuration())["output_layout"]
    reference = tmp_path / "reference.tsv"
    reference.write_text(
        f"CHROM\tPOS\tREF\tALT\tEUR\n1\t100\t{other}\tA\t{frequency}\n1\t200\tA\tG\t0.30\n",
        encoding="utf-8",
    )
    columns = {"chr": "CHROM", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
    source_ids = early[SOURCE_INPUT_ROW_COLUMN].is_in(report["duplicate_input_row"])
    marked = early.with_columns(source_ids.alias(DEFERRED_DUPLICATE_COLUMN))
    if case == "singleton":
        marked = marked.filter(pl.col(SOURCE_INPUT_ROW_COLUMN) != 8)
    if case == "equivalent":
        excluded_ids = marked.filter(pl.col(DEFERRED_DUPLICATE_COLUMN)).select(SOURCE_INPUT_ROW_COLUMN)
        pairs, candidates, _ = prepare_study_reference_matches(
            marked, mapping, "EAF", str(reference), "EUR", columns, policies,
            diagnostic_exclusions=excluded_ids,
        )
        assert pairs.height == 1
        assert sorted(candidates[SOURCE_INPUT_ROW_COLUMN].to_list()) == [8, 9, 10]

    args = ("1", marked, mapping, layout, "\t")
    kwargs = dict(
        default_eaf_file=str(reference), default_eaf_column="EUR", default_eaf_colmap=columns,
        external_eaf_colmap=columns, policies=policies, rejects=collector,
        study_decision={"strand": "mixed", "eaf_is_maf": False, "effect_type": "beta"},
    )
    if expected_ids is None:
        with pytest.raises(AlleleFrequencyError, match="unsafe reference-aligned duplicate"):
            harmonise_allele_frequency(*args, **kwargs)
        assert collector.counts() == {"conflicting_duplicate": 2}
        return

    oriented, qc, _ = harmonise_allele_frequency(*args, **kwargs)
    assert oriented[SOURCE_INPUT_ROW_COLUMN].to_list() == expected_ids
    if case == "equivalent":
        assert qc["post_orientation_duplicates"]["consistent_groups"] == 1
        assert collector.counts() == {"duplicate_variant": 1}
    elif case == "conflict":
        assert collector.counts() == {"conflicting_duplicate": 2}
    elif palindromic:
        assert sum(collector.counts().values()) == 2
        assert not qc["post_orientation_duplicates"]["duplicate_groups"]

    post_actions = pl.read_csv(
        qc["post_orientation_duplicates"]["report"],
        separator="\t", columns=["duplicate_input_row", "duplicate_action"],
    )
    prepared = source.select(
        pl.col(SOURCE_INPUT_ROW_COLUMN).alias("input_row"),
        pl.concat_str(["CHR", "POS"], separator=":").alias("direct_key"),
        pl.col("BETA").alias("input_beta"), pl.col("SE").alias("input_se"),
        pl.col("Z").alias("input_z_supplied"), pl.col("EAF").alias("input_af"),
        pl.col("P").alias("input_p"), pl.lit(True).alias("valid_input_variant"),
    )
    early_report = report.select("duplicate_input_row", "duplicate_action").join(
        prepared, left_on="duplicate_input_row", right_on="input_row", how="inner",
    )
    if case == "singleton":
        assert post_actions.rows() == [(9, "kept")]
    with pytest.raises(ValueError, match="require the chromosome post-orientation"):
        _apply_duplicate_report(prepared, early_report)
    comparable, excluded = _apply_duplicate_report(prepared, early_report, post_actions)
    assert comparable["input_row"].to_list() == expected_ids
    assert excluded["input_row"].to_list() == sorted({8, 9, 10} - set(expected_ids))
