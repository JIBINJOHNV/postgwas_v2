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
