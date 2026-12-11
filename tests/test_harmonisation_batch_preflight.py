"""Structural startup and immutable per-study preparation contracts."""
import csv
import json
import re
import subprocess
import sys
from argparse import Namespace
from pathlib import Path
from string import ascii_lowercase
from types import SimpleNamespace
from unittest.mock import Mock

import pytest
import yaml

from postgwas.config import load_configuration
from postgwas.core.direct_execution import run_direct_with_checkpoint
from postgwas.core.errors import ConfigurationError, StartupFailure
from postgwas.core.paths import configured_output_path
from postgwas.core.input_validation import InputValidationSession, capture_preflight_file_identities
from postgwas.modules.harmonisation import cli, service, resource_preflight as resources
from postgwas.modules.harmonisation.concordance.service import _report_concordance_findings
from postgwas.modules.harmonisation.policies import default_policies
from postgwas.modules.harmonisation.sample_sheet import load_harmonisation_sample_sheet
from postgwas.modules.harmonisation.shared.runtime import prepared_work_fingerprint
from test_harmonisation_resource_preflight import _resource_maps, _mock_bcftools, MAPPING, VCF_CONFIG

# Existing local compressed-input tests import this path; the portable batch
# fixtures below generate their own inputs and never read this local manifest.
FIXTURE = Path(__file__).parent / 'data/harmonisation/manifest_v2.csv'


def successful_engine_result(**kwargs):
    """Persist the required report contract for a mocked successful engine."""
    columns=kwargs['sample_column_dict']
    manifest=configured_output_path(columns['output_folder'],
        kwargs['default_cfg']['output_layout']['run_manifest'],dataset_id=columns['gwas_outputname'])
    manifest.parent.mkdir(parents=True,exist_ok=True)
    assessment=manifest.parent/'fixture_assessment.json'
    assessment.write_text(json.dumps({'raw':{},'qc_passed':{}}))
    manifest.write_text(json.dumps({'status':'OK','qc_assessment':{'reports':{'json':str(assessment)}}}))
    return {'status':'OK','manifest':str(manifest)}


def sheet(tmp_path, count=3):
    """Create independent valid studies without repository or private data."""
    baseline = {
        'trait_type': 'case_control',
        'chromosome_column': 'CHR', 'position_column': 'POS',
        'effect_allele_column': 'EA', 'other_allele_column': 'OA',
        'effect_allele_frequency_column': 'EAF', 'effect_column': 'BETA',
        'effect_type': 'beta', 'standard_error_column': 'SE',
        'p_value_column': 'P', 'p_value_type': 'raw',
        'control_count': 2000, 'control_count_column': None,
        'case_count': 1000, 'imputation_info_column': 'INFO',
        'z_score_column': None, 'external_eaf_file': None,
        'external_eaf_column': None, 'delimiter': 'tab',
    }
    records = []
    for index in range(count):
        dataset_id = f'study-{ascii_lowercase[index]}'
        source = tmp_path / f'{dataset_id}.tsv'
        source.write_text('CHR\tPOS\tEA\tOA\tEAF\tBETA\tSE\tP\tINFO\n'
            '1\t101\tC\tA\t0.2\t0.1\t0.1\t0.3173105079\t0.95\n'
            '1\t202\tG\tA\t0.7\t-0.2\t0.1\t0.0455002639\t0.9\n', encoding='utf-8')
        records.append({**baseline, 'dataset_id': dataset_id, 'input_file': str(source)})
    return records


def write_sheet(path, records):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)
    return path


def test_concordance_findings_do_not_fail_completed_harmonisation(tmp_path, monkeypatch):
    cfg = config(tmp_path)
    cfg.modules.harmonisation.concordance_validation.enabled = True
    source = write_sheet(tmp_path / 'studies.csv', sheet(tmp_path))
    monkeypatch.setattr(cli, 'preflight_configured_reference_scope', lambda *a, **k: None)

    prepared_runs = {}
    def harmonise(**kwargs):
        name = kwargs["sample_column_dict"]["gwas_outputname"]
        if kwargs.get("preparation_only"):
            prepared = service.PreparedHarmonisation(
                SimpleNamespace(genome_build="GRCh37"), "fixture contract", (),
            )
            prepared_runs[name] = prepared
            return prepared
        assert kwargs["prepared"] is prepared_runs[name]
        result = successful_engine_result(**kwargs)
        path = Path(result['manifest'])
        manifest = json.loads(path.read_text())
        manifest['dataset'] = {'genome_build': {'inferred_build': 'GRCh37'}}
        path.write_text(json.dumps(manifest))
        result['GRCh37'] = str(path.with_suffix('.vcf.gz'))
        return result

    def validate(*, row, run_manifest, report_only, **kwargs):
        assert report_only is True
        path = Path(run_manifest)
        summary = path.with_name('concordance_summary.tsv')
        status = 'FAIL' if row.dataset_id == 'study-b' else 'PASS'
        mismatch_count = 3 if status == 'FAIL' else 0
        analysis = SimpleNamespace(status=status, summary={
            'status': status,
            'value_mismatch_variants': mismatch_count,
            'variant_types': {'indels': {
                'status': status, 'value_mismatch_variants': mismatch_count,
            }},
        })
        _report_concordance_findings(analysis)
        summary.write_text(f'run\tstatus\t{analysis.status}\n')
        validation = {'status': analysis.status, 'summary': analysis.summary, 'reports': {'summary': str(summary)}}
        manifest = json.loads(path.read_text())
        manifest['concordance_validation'] = validation
        path.write_text(json.dumps(manifest))
        return validation

    monkeypatch.setattr(cli, 'run_harmonisation_pipeline', harmonise)
    monkeypatch.setattr(
        'postgwas.modules.harmonisation.concordance.service.run_concordance_validation', validate,
    )
    results = cli.run_harmonisation(Namespace(sample_sheet=source), configuration=cfg, resolved_executables={})

    assert list(results) == ['study-a', 'study-b', 'study-c']
    assert all(result['status'] == 'OK' for result in results.values())
    affected = results['study-b']
    validation = affected['concordance_validation']
    assert validation['status'] == 'WARNING'
    assert validation['summary']['variant_types']['indels']['status'] == 'WARNING'
    assert validation['summary']['value_mismatch_variants'] == 3
    assert Path(validation['reports']['summary']).read_text() == 'run\tstatus\tWARNING\n'
    assert 'Variants with mismatches: 3' in Path(affected['html_report']).read_text()
    log = cli._top_run_log(cfg, cfg.run.output_directory)
    assert 'Concordance identified 3 variant(s) with mismatches for study-b' in log.read_text()


@pytest.mark.parametrize("has_legacy_column", [False, True])
@pytest.mark.parametrize("encoding", ["utf-8", "utf-8-sig"])
def test_current_sheet_accepts_excel_csv_and_ignores_legacy_version(
    tmp_path, has_legacy_column, encoding,
):
    records = sheet(tmp_path, count=1)
    if has_legacy_column:
        records = [dict(config_version="obsolete", **records[0])]
    path = write_sheet(tmp_path / "studies.csv", records)
    path.write_text(path.read_text(), encoding=encoding)

    rows = load_harmonisation_sample_sheet(path)

    assert len(rows) == 1
    assert rows[0].dataset_id == "study-a"
    assert "config_version" not in rows[0].model_dump()


def config(tmp_path):
    root = tmp_path / 'references'
    root.mkdir()
    return load_configuration(cli_overrides={
        'resources.root': str(root), 'run.output_directory': str(tmp_path / 'results'),
        'execution.retries': 2,
    })


def report(cfg):
    path = cfg.run.output_directory / cfg.modules.harmonisation.runtime.top_metadata_directory / cfg.modules.harmonisation.runtime.preflight_report_file
    with path.open() as handle:
        return list(csv.DictReader(handle))


@pytest.mark.parametrize('hidden', [False, True])
def test_unknown_public_dataset_id_stops_before_checkpoints(tmp_path, hidden):
    cfg = config(tmp_path)
    records = sheet(tmp_path)
    if hidden:
        records[0]['p_value_type'] = 'unsupported'
    path = write_sheet(tmp_path / 'studies.csv', records)
    args = [
        sys.executable, '-B', '-m', 'postgwas', 'harmonisation', '--sample-sheet', str(path),
        '--resource-directory', str(cfg.resources.root),
        '--output-directory', str(cfg.run.output_directory),
        '--validate',
    ]
    args += ['--dataset-id=unknown', '--hide-screen', '--overwrite'] if hidden else [
        '--dataset-id', 'unknown',
    ]
    result = subprocess.run(args, capture_output=True, text=True, check=False)
    assert result.returncode == 2
    message = "dataset_id 'unknown' is not present in sample sheet"
    if hidden:
        assert result.stdout == result.stderr == ''
    else:
        assert message in ' '.join((result.stdout + result.stderr).split())
    metadata = cfg.run.output_directory / cfg.modules.harmonisation.runtime.top_metadata_directory
    log = (metadata / cfg.logging.filename).read_text()
    assert message in log
    assert 'Use an exact dataset_id from the sheet as --dataset-id.' in ' '.join(log.split())
    screen = (cfg.run.output_directory / cfg.logging.screen_log_file).read_text()
    assert message in ' '.join(screen.split())
    assert 'Failed 1/1' in screen
    assert not (cfg.run.output_directory / cfg.run.resume_policy.checkpoint_directory).exists()
    assert not (metadata / cfg.modules.harmonisation.runtime.preflight_report_file).exists()
    assert not list(cfg.run.output_directory.rglob('*.vcf*'))


@pytest.mark.parametrize('problem', ['missing_plugin', 'missing_binary', 'plugin_probe_failed'])
@pytest.mark.parametrize('hidden', [False, True])
def test_public_dependency_failure_is_reported_before_checkpoints(tmp_path, monkeypatch, problem, hidden):
    cfg = config(tmp_path)
    path = write_sheet(tmp_path / 'studies.csv', sheet(tmp_path))
    bcftools = tmp_path / 'test tools' / 'bcftools'
    bcftools.parent.mkdir()
    if problem != 'missing_binary':
        command = (
            "printf 'fill-tags\\n'" if problem == 'missing_plugin'
            else "printf 'plugin loader failed\\n' >&2; exit 1"
        )
        bcftools.write_text(f'#!/bin/sh\n{command}\n')
        bcftools.chmod(0o755)
    run_config = tmp_path / 'run.yaml'
    run_config.write_text(yaml.safe_dump({
        'modules': {'harmonisation': {}},
        'resources': {'executables': {'bcftools': str(bcftools)}},
    }))
    monkeypatch.setenv('CONDA_PREFIX', str(tmp_path / 'active environment'))
    monkeypatch.delenv('BCFTOOLS_PLUGINS', raising=False)
    args = [
        sys.executable, '-B', '-m', 'postgwas', 'harmonisation', '--sample-sheet', str(path),
        '--run-config', str(run_config), '--resource-directory', str(cfg.resources.root),
        '--output-directory', str(cfg.run.output_directory), '--validate',
    ]
    if hidden:
        args.extend(['--hide-screen', '--overwrite'])
    result = subprocess.run(args, capture_output=True, text=True, check=False)
    assert result.returncode == 2
    reason = {
        'missing_plugin': 'Required bcftools plugin(s) not available: liftover',
        'missing_binary': 'bcftools executable does not exist or is empty',
        'plugin_probe_failed': 'plugin loader failed',
    }[problem]
    output_root = cfg.run.output_directory
    metadata = output_root / cfg.modules.harmonisation.runtime.top_metadata_directory
    screen = (output_root / cfg.logging.screen_log_file).read_text()
    canonical = (metadata / cfg.logging.filename).read_text()
    canonical = re.sub(r'^\[[^\n]+\] RUN\s+', '', canonical, flags=re.MULTILINE)
    for record in (screen, canonical):
        message = ' '.join(record.split())
        assert 'Startup dependency' in message
        assert reason in message
        compact = ''.join(message.split())
        assert ''.join(str(bcftools.resolve()).split()) in compact
        assert ''.join(str(tmp_path.resolve() / 'active environment').split()) in compact
        assert 'Activate the PostGWAS environment' in message
    if hidden:
        assert result.stdout == result.stderr == ''
    else:
        assert 'Startup dependency' in result.stderr
    assert 'Initial preflight' not in screen
    assert 'Failed 1/1' in screen
    assert not (output_root / cfg.run.resume_policy.checkpoint_directory).exists()
    assert not list(output_root.rglob('*.vcf*'))


@pytest.mark.parametrize('problem', ['missing_arguments', 'missing_sheet', 'missing_references', 'duplicate_input'])
def test_public_startup_validation_preserves_diagnostics_without_checkpointing(tmp_path, problem):
    cfg = config(tmp_path)
    output = cfg.run.output_directory
    metadata = output / cfg.modules.harmonisation.runtime.top_metadata_directory
    args = [sys.executable, '-B', '-m', 'postgwas', 'harmonisation', '--output-directory', str(output)]
    if problem != 'missing_arguments':
        rows = sheet(tmp_path)
        if problem == 'duplicate_input':
            rows[1]['input_file'] = rows[0]['input_file']
        path = tmp_path / 'studies.csv'
        if problem != 'missing_sheet':
            write_sheet(path, rows)
        bcftools = tmp_path / 'bcftools'
        bcftools.write_text("#!/bin/sh\nprintf 'liftover\\n'\n")
        bcftools.chmod(0o755)
        run_config = tmp_path / 'run.yaml'
        run_config.write_text(yaml.safe_dump({
            'modules': {'harmonisation': {'resource_preflight': {'chromosomes': ['22']}}},
            'resources': {'executables': {'bcftools': str(bcftools)}},
        }))
        args.extend(['--sample-sheet', str(path), '--run-config', str(run_config),
                     '--resource-directory', str(cfg.resources.root)])
    result = subprocess.run(args, capture_output=True, text=True, check=False)
    assert result.returncode == 2
    message = ' '.join(result.stderr.split())
    assert 'Startup validation' in message
    if problem == 'missing_arguments':
        assert 'Required argument not provided: --sample-sheet' in message
        assert 'Required argument not provided: --resource-directory' in message
    elif problem == 'missing_sheet':
        assert '--sample-sheet does not exist or is empty' in message
        assert 'studies.csv' in message
    else:
        assert 'File ' in message and 'reference problems' in message
        assert (metadata / cfg.modules.harmonisation.runtime.preflight_report_file).is_file()
        if problem == 'duplicate_input':
            assert 'Duplicate dataset or input identities' in message
    assert 'Startup validation' in (metadata / cfg.logging.filename).read_text()
    assert not (output / cfg.run.resume_policy.checkpoint_directory).exists()
    assert not list(output.rglob('*.vcf*'))


def test_preflight_reports_first_row_error_when_no_study_can_run(tmp_path, monkeypatch):
    cfg = config(tmp_path)
    rows = sheet(tmp_path)
    for row in rows:
        row['effect_type'] = 'ODDS_RATO'
    path = write_sheet(tmp_path / 'studies.csv', rows)
    monkeypatch.setattr(cli, 'preflight_configured_reference_scope', lambda *args, **kwargs: None)
    run = Mock(side_effect=AssertionError('No eligible study should enter the engine'))
    monkeypatch.setattr(cli, '_run_validated_rows', run)
    with pytest.raises(cli.HarmonisationPreflightError, match='ODDS_RATO'):
        cli.run_harmonisation(Namespace(sample_sheet=path), configuration=cfg, resolved_executables={})
    run.assert_not_called()
    assert len([item for item in report(cfg) if item['status'] == 'failed']) == len(rows)


@pytest.mark.parametrize("failure", ["exit_code", "system_exit", "exception", "startup"])
def test_direct_failure_without_scientific_outputs_does_not_fingerprint_inputs(tmp_path, monkeypatch, failure):
    output = tmp_path / "results"
    cfg = config(tmp_path)
    source = tmp_path / "input.txt"
    source.write_text("tracked input")
    fingerprint = Mock(side_effect=AssertionError("Startup failure must not hash inputs"))
    monkeypatch.setattr("postgwas.core.checkpointing.file_fingerprint", fingerprint)

    def operation():
        screen = output / cfg.logging.screen_log_file
        audit = output / cfg.logging.file_validation.direct_report_file.format(command="visualization")
        diagnostics = [screen, audit, screen.parent / cfg.logging.filename]
        if failure == "startup":
            diagnostics.append(output / "module_preflight_report.txt")
        for file in diagnostics:
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_text("diagnostic output")
        if failure == "system_exit":
            raise SystemExit(2)
        if failure == "exception":
            raise RuntimeError("validation failed")
        return StartupFailure(2) if failure == "startup" else 2

    def invoke():
        return run_direct_with_checkpoint(
            operation, module_name="visualization", public_command="visualization",
            arguments=("--vcf", str(source)), configuration=cfg, output_directory=output,
        )

    if failure in {"system_exit", "exception"}:
        with pytest.raises(SystemExit if failure == "system_exit" else RuntimeError):
            invoke()
    else:
        assert invoke() == 2
    fingerprint.assert_not_called()
    assert not (output / cfg.run.resume_policy.checkpoint_directory).exists()


def test_all_schema_rows_and_independent_fields_are_reported(tmp_path):
    records = sheet(tmp_path)
    records[0].update(control_count='bad', control_count_column=None, effect_column=None, z_score_column=None)
    records[2].update(effect_allele_frequency_column=None, external_eaf_file=None, external_eaf_column=None)
    records[2]['input_file'] = str(tmp_path / 'missing.tsv')
    path = write_sheet(tmp_path / 'studies.csv', records)
    issues = []
    rows = load_harmonisation_sample_sheet(path, issues=issues)
    assert [row.dataset_id for row in rows] == ['study-b']
    text = '\n'.join(item['problem'] for item in issues)
    for expected in ('row 2', 'row 4', 'positive whole number', 'effect_column', 'no allele-frequency source', 'missing.tsv'):
        assert expected in text
    with pytest.raises(ConfigurationError, match='row 4'):
        load_harmonisation_sample_sheet(path)


def test_malformed_row_and_blank_lines_keep_actual_line_numbers(tmp_path):
    records = sheet(tmp_path)
    records[2]['p_value_type'] = 'unsupported'
    path = write_sheet(tmp_path / 'studies.csv', records)
    lines = path.read_text().splitlines()
    path.write_text('\n'.join([lines[0], '', lines[1], 'broken,row', lines[2], lines[3]])+'\n')
    issues = []
    load_harmonisation_sample_sheet(path, issues=issues)
    assert {item['row'] for item in issues} == {4, 6}


def test_bad_csv_dispatches_only_valid_rows_with_failed_row_evidence(tmp_path, monkeypatch):
    monkeypatch.setattr(cli, 'preflight_configured_reference_scope', lambda *a, **k: None)
    cfg = config(tmp_path)
    records = sheet(tmp_path, 4)
    records[0]['p_value_type'] = 'unsupported'
    path = write_sheet(tmp_path / 'studies.csv', records)
    events = []
    def engine(**kwargs):
        name = kwargs['sample_column_dict']['gwas_outputname']
        events.append(name)
        raise AssertionError('Malformed CSV must stop before scientific preparation')
    monkeypatch.setattr(cli, 'run_harmonisation_pipeline', engine)
    launch = Mock(return_value={'dispatched': True})
    monkeypatch.setattr(cli, '_run_validated_rows', launch)
    assert cli.run_harmonisation(Namespace(sample_sheet=path), configuration=cfg, resolved_executables={}) == {'dispatched': True}
    assert events == []
    launch.assert_called_once()
    assert [r.dataset_id for r in launch.call_args.args[2]] == ['study-b', 'study-c', 'study-d']
    assert set(launch.call_args.kwargs['preflight_failures']) == {'study-a'}
    assert (cfg.run.output_directory / 'run_metadata' / cfg.modules.harmonisation.runtime.resolved_config_file).is_file()
    rows = report(cfg)
    assert {row['dataset_id'] for row in rows if row['status']=='failed'} == {'study-a'}
    assert next(row for row in rows if row['dataset_id']=='study-c')['status']=='passed'
    log = (cfg.run.output_directory / 'run_metadata' / cfg.logging.filename).read_text()
    assert 'study-a' in log


def test_startup_dispatches_rows_without_preparing_all_studies(tmp_path, monkeypatch):
    monkeypatch.setattr(cli, 'preflight_configured_reference_scope', lambda *a, **k: None)
    cfg = config(tmp_path)
    path = write_sheet(tmp_path / 'studies.csv', sheet(tmp_path))
    events = []
    def engine(**kwargs):
        name = kwargs['sample_column_dict']['gwas_outputname']
        events.append(name)
        raise AssertionError('Startup must not read GWAS content')
    def execute(*args, **kwargs):
        assert events == []
        assert 'prepared_runs' not in kwargs
        assert [row.dataset_id for row in args[2]] == ['study-a', 'study-b', 'study-c']
        return {'ok': True}
    monkeypatch.setattr(cli, 'run_harmonisation_pipeline', engine)
    monkeypatch.setattr(cli, '_run_validated_rows', execute)
    assert cli.run_harmonisation(Namespace(sample_sheet=path), configuration=cfg, resolved_executables={}) == {'ok': True}
    assert all(row['status']=='passed' for row in report(cfg))


def test_preparation_rejects_changed_inputs_and_config(tmp_path):
    path = tmp_path / 'study.tsv'
    path.write_text('initial\n')
    identities = capture_preflight_file_identities([path])
    prepared = service.PreparedHarmonisation(None, service.configuration_digest([{'study': 'one'}, {}]), identities)
    prepared.validate({'study': 'one'}, {})
    with pytest.raises(service.PipelineError, match='configuration changed'):
        prepared.validate({'study': 'two'}, {})
    path.write_text('changed\n')
    with pytest.raises(service.PipelineError, match='changed after'):
        prepared.validate({'study': 'one'}, {})


def validate_maps(maps):
    return resources.validate_harmonisation_resource_maps(
        maps, bcftools='bcftools', vcf_config=VCF_CONFIG,
        grch_version="GRCh37",
        default_eaf_colmap=MAPPING, external_eaf_colmap=MAPPING,
        external_info_colmap=MAPPING, policies=default_policies(), require_default_eaf=True,
    )


@pytest.mark.parametrize('alias', ['same', 'symlink', 'hardlink'])
def test_same_file_maf_conflict_reports_both_chromosomes(tmp_path, monkeypatch, alias):
    maps = _resource_maps(tmp_path)
    for chrom, values in maps.items():
        original = Path(values['default_eaf_file'])
        target = tmp_path / ('alias'+chrom+'.tsv')
        if alias == 'symlink':
            target.symlink_to(original)
        elif alias == 'hardlink':
            target.hardlink_to(original)
        else:
            target = original
        values['user_eaf_file'] = str(target)
        values['user_eaf_column'] = 'EUR'
    monkeypatch.setattr(resources, 'run_checked_command', _mock_bcftools)
    with pytest.raises(resources.ResourcePreflightError) as error:
        validate_maps(maps)
    issues = [item for item in error.value.issues if 'same file' in item['problem']]
    assert {chrom for item in issues for chrom in item['chromosomes']} == {'1', '2'}
    assert all('default_eaf.source' in item['problem'] for item in issues)


@pytest.mark.parametrize("alias", [False, True])
def test_same_file_non_maf_and_exact_cutoff_remain_valid(tmp_path, monkeypatch, alias):
    maps = _resource_maps(tmp_path)
    for chrom, values in maps.items():
        path = Path(values['default_eaf_file'])
        # Exactly 95%, not greater than 95%: keep declared EAF semantics.
        path.write_text('CHROM\tPOS\tREF\tALT\tEUR\n' + ''.join(
            '%s\t%d\tA\tG\t%s\n' % (chrom, index+1, .2 if index<19 else .8)
            for index in range(20)
        ))
        target = path
        if alias:
            target = tmp_path / ('same_reference_'+chrom+'.tsv')
            target.symlink_to(path)
        values.update(user_eaf_file=str(target), user_eaf_column='EUR')
    monkeypatch.setattr(resources, 'run_checked_command', _mock_bcftools)
    assert validate_maps(maps)['status'] == 'passed'


def test_shared_reference_checks_reused_but_changed_index_rechecked(tmp_path, monkeypatch):
    maps = _resource_maps(tmp_path)
    calls = Mock(side_effect=_mock_bcftools)
    monkeypatch.setattr(resources, 'run_checked_command', calls)
    with InputValidationSession(pipeline=False):
        validate_maps(maps)
        initial = calls.call_count
        validate_maps(maps)
        assert calls.call_count == initial
        index = Path(maps['1']['default_comparison_af_file']+'.tbi')
        index.write_text('changed index\n')
        validate_maps(maps)
        assert calls.call_count == initial+1


def test_config_header_and_resource_problems_are_combined(tmp_path):
    rows = load_harmonisation_sample_sheet(write_sheet(tmp_path / 'studies.csv', sheet(tmp_path, 1)))
    cfg = config(tmp_path)
    defaults = cli._engine_defaults(cfg, resolved_executables={})
    engine = cli.to_harmonisation_input(rows[0], resource_directory=cfg.resources.root,
        output_directory=cfg.run.output_directory, output_layout=defaults['output_layout'])
    engine['ea_col'] = 'MISSING_ALLELE'
    engine['eaffile'] = str(tmp_path / 'missing_eaf.tsv')
    with pytest.raises(service.ConfigError) as error:
        service.validate_harmonisation_inputs(engine, defaults)
    for value in ('MISSING_ALLELE', 'missing_eaf.tsv', 'GRCh37_check_file', 'GRCh38_check_file'):
        assert value in str(error.value)


def test_generated_work_uses_content_fingerprint_not_metadata(tmp_path):
    import os
    path = tmp_path / 'work.parquet'
    path.write_bytes(b'original prepared bytes')
    contract = service.configuration_digest([{}, {}])
    with InputValidationSession(pipeline=False):
        prepared = service.PreparedHarmonisation(None, contract, (), (prepared_work_fingerprint(path, error_type=service.PipelineError),))
        original = path.stat()
        os.utime(path, ns=(original.st_atime_ns, original.st_mtime_ns + 1000000000))
        prepared.validate({}, {})
        path.write_bytes(b'changed prepared bytes!')
        os.utime(path, ns=(original.st_atime_ns, original.st_mtime_ns))
        with pytest.raises(service.PipelineError, match='work file changed'):
            prepared.validate({}, {})


def test_invalid_path_does_not_hide_later_row_errors(tmp_path):
    records = sheet(tmp_path)
    invalid = tmp_path / 'symlink_loop'
    invalid.symlink_to(invalid)
    records[0]['input_file'] = str(invalid)
    records[2]['p_value_type'] = 'unsupported'
    path = write_sheet(tmp_path / 'paths.csv', records)
    issues = []
    rows = load_harmonisation_sample_sheet(path, issues=issues)
    assert [row.dataset_id for row in rows] == ['study-b']
    assert {item['row'] for item in issues} == {2, 4}


@pytest.mark.parametrize("edit", [
    "metadata_before_hash", "metadata_during_hash", "metadata_during_baseline",
    "replacement_during_baseline", "content", "missing", "unstable",
])
def test_direct_checkpoint_handles_reference_changes_after_preflight(tmp_path, monkeypatch, edit):
    from postgwas.core import checkpointing

    output = tmp_path / "results"
    cfg = config(tmp_path)
    source = tmp_path / "reference.tbi"
    source.write_bytes(b"index")
    manifest = output / "run_metadata/checkpoints/harmonisation_direct.yaml"
    original = checkpointing.file_fingerprint
    hashes = []

    def fingerprint(path, **kwargs):
        result = original(path, **kwargs)
        if Path(path) == source:
            hashes.append(result["sha256"])
            if edit == "replacement_during_baseline" and len(hashes) == 1:
                replacement = source.with_suffix(".replacement")
                replacement.write_bytes(source.read_bytes())
                replacement.replace(source)
            if edit == "unstable" or len(hashes) == {
                "metadata_during_baseline": 1, "metadata_during_hash": 2,
            }.get(edit):
                source.chmod(0o600 if source.stat().st_mode & 0o077 else 0o644)
        return result

    monkeypatch.setattr(checkpointing, "file_fingerprint", fingerprint)

    def operation():
        from postgwas.core.direct_execution import establish_checkpoint_input_baseline

        establish_checkpoint_input_baseline()
        assert len(hashes) == (2 if edit.endswith("_during_baseline") else 1)
        output.mkdir(parents=True, exist_ok=True)
        (output / "result.tsv").write_text("validated result")
        if edit == "content":
            source.write_bytes(b"other")
        elif edit == "missing":
            source.unlink()
        else:
            source.chmod(0o600 if source.stat().st_mode & 0o077 else 0o644)
        return 0

    def invoke():
        return run_direct_with_checkpoint(
            operation, module_name="harmonisation", public_command="harmonisation",
            arguments=(), configuration=cfg, output_directory=output,
            additional_inputs={"reference": source},
        )

    if edit == "unstable":
        with pytest.raises(RuntimeError, match="Input checksum preflight failed"):
            invoke()
        assert not (output / "result.tsv").exists()
        assert not manifest.exists()
    elif edit in {"content", "missing"}:
        reason = "input content changed" if edit == "content" else "missing or empty"
        with pytest.raises(RuntimeError, match="Checkpoint finalization failed.*" + reason):
            invoke()
        assert (output / "result.tsv").is_file()
        assert not manifest.exists()
    else:
        assert invoke() == 0
        document = yaml.safe_load(manifest.read_text())
        assert document["status"] == "COMPLETED"
        assert document["inputs"][str(source)]["sha256"] == hashes[0]
        assert len(set(hashes)) == 1
        assert "input_metadata_changed_content_verified" in (
            manifest.parent / "checkpoint_events.log"
        ).read_text()


@pytest.mark.parametrize("change_content", [False, True])
def test_public_checkpoint_fingerprints_selected_studies_and_reference_indexes(
    tmp_path, monkeypatch, capsys, change_content,
):
    from postgwas import __main__ as dispatcher
    from postgwas.core import checkpointing

    cfg = config(tmp_path)
    records = sheet(tmp_path, count=2)
    sheet_path = write_sheet(tmp_path / "studies.csv", records)
    defaults = cli._engine_defaults(cfg)
    build = cfg.modules.harmonisation.resource_preflight.builds[0]
    comparison = cfg.resources.root / defaults["resource_layout"]["comparison_af"].format(
        build=build, chromosome="1", source=defaults["default_comparison_af_file"],
    )
    comparison.parent.mkdir(parents=True)
    comparison.write_bytes(b"reference VCF")
    indexes = [Path(str(comparison) + suffix) for suffix in (".tbi", ".csi")]
    for index in indexes:
        index.write_bytes(b"selected index")
    unrelated = cfg.resources.root / "unrelated.tsv.gz.tbi"
    unrelated.write_bytes(b"unrelated index")
    selected = Path(records[0]["input_file"])
    other = Path(records[1]["input_file"])
    phases = []
    seen = set()
    original = checkpointing.file_fingerprint

    def fingerprint(path, **kwargs):
        assert phases
        seen.add(Path(path))
        return original(path, **kwargs)

    def preflight(*args, **kwargs):
        phases.append("validated")
        return {}

    def analysis(*args, **kwargs):
        from postgwas.core.direct_execution import establish_checkpoint_input_baseline

        assert {comparison, *indexes} <= seen
        assert selected not in seen
        establish_checkpoint_input_baseline(paths=(selected,))
        assert selected in seen
        assert unrelated not in seen and other not in seen
        phases.append("analysis")
        if change_content:
            indexes[0].write_bytes(b"modified index")
        else:
            indexes[0].chmod(0o600)
        unrelated.unlink()
        (cfg.run.output_directory / "fixture.vcf").write_text("result")
        return [{}]

    monkeypatch.setattr(checkpointing, "file_fingerprint", fingerprint)
    monkeypatch.setattr(cli, "_resolve_harmonisation_executables", lambda _: {})
    monkeypatch.setattr(cli, "_preflight_rows", preflight)
    monkeypatch.setattr(cli, "_run_validated_rows", analysis)
    monkeypatch.setattr(sys, "argv", [
        "postgwas", "harmonisation", "--sample-sheet", str(sheet_path),
        "--dataset-id", records[0]["dataset_id"],
        "--resource-directory", str(cfg.resources.root),
        "--output-directory", str(cfg.run.output_directory),
    ])
    assert dispatcher.main() == int(change_content)
    manifest = cfg.run.output_directory / "run_metadata/checkpoints/harmonisation_direct.yaml"
    terminal = " ".join(capsys.readouterr().out.split())
    if change_content:
        assert "Failed 1/1" in terminal
        assert "Completed 1/1" not in terminal
        assert "Checkpoint finalization failed" in terminal
        assert not manifest.exists()
        assert (cfg.run.output_directory / "fixture.vcf").is_file()
        return
    data = yaml.safe_load(manifest.read_text())
    assert data["status"] == "COMPLETED"
    assert str(indexes[0]) in data["inputs"]
    assert str(unrelated) not in data["inputs"]
    assert "Completed 1/1" in terminal
