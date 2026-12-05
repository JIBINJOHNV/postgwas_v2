"""The combined report presents saved run evidence in dataset columns."""

from postgwas.modules.harmonisation.html_report import render_run_report


def test_run_matrix_displays_dataset_specific_mhc_rules_and_keeps_zero_p_placeholders():
    records = [{"dataset_id": name, "status": "OK"} for name in ("study_one", "study_two")]
    manifests = {}
    for record, enabled in zip(records, (False, True)):
        name = record["dataset_id"]
        manifest = {"sample_id": name}
        rules = []
        if enabled:
            rules.append({
                "key": "mhc_region",
                "label": "MHC-region scope",
                "criterion": "6:20–30 inclusive",
                "failed_raw": 7,
            })
        manifest["report_context"] = {"qc_assessment": {
            "genome_build": "GRCh38", "variant_qc_policy": {"remove_mhc": enabled},
            "rules": rules, "excluded_total": 7 if enabled else 0,
        }}
        manifest["vcf_header_summary"] = {
            "GRCh37": {"records": 96, "snvs": 94, "indels": 1, "other": 1, "chromosomes": 2},
            "GRCh38": {"records": 94, "snvs": 89, "indels": 5, "other": 0, "chromosomes": 2},
        }
        manifests[name] = manifest

    html = render_run_report(records, manifests)
    primary = html.split("Dataset audit details", 1)[0]
    assert '<th scope="col">study_one</th><th scope="col">study_two</th>' in primary
    assert primary.index("Dataset outcome and outputs</h2>") < primary.index("Reported zero P-value recovery</h3>")
    assert primary.index("MHC-region exclusion</h4>") < primary.index("Combined QC results</h4>")
    assert "<td>MHC exclusion rule</td><td>Disabled</td><td>Enabled</td>" in primary
    assert "<td>Variants excluded by the MHC rule</td><td>0</td><td>7</td>" in primary
    assert "<td>GRCh37 · total passing QC</td><td>Not assessed</td><td>Not assessed</td>" in primary
    assert "<td>Zero-P rows given an estimated P-value</td><td>Not recorded</td><td>Not recorded</td>" in primary
    assert "<td>Indels</td><td>1</td><td>1</td>" in primary
    assert 'type="file"' not in html


def test_harmonisation_run_writer_replaces_initial_report_with_completed_outcome(tmp_path):
    from postgwas.modules.harmonisation.cli import _write_html_reports

    run_path = tmp_path / "harmonisation_run_report.html"
    dataset_paths = {"study": tmp_path / "study_harmonisation_report.html"}
    records = {"study": {"dataset_id": "study", "status": "RUNNING"}}
    manifests = {"study": {}}
    _write_html_reports(
        run_path=run_path, records=records, manifests=manifests, dataset_paths=dataset_paths,
    )
    assert "<td>Harmonisation</td><td>RUNNING</td>" in run_path.read_text()

    records["study"].update(status="OK", input_variants=25, qc_passed_variants=20)
    manifests["study"] = {"qc_genome_build": "GRCh37", "vcf_header_summary": {
        "GRCh37": {"records": 25, "snvs": 24, "indels": 1},
    }}
    _write_html_reports(
        run_path=run_path, records=records, manifests=manifests, dataset_paths=dataset_paths,
        changed_dataset="study",
    )
    html = run_path.read_text()
    assert "<td>Harmonisation</td><td>OK</td>" in html
    assert "<td>GRCh37 · total passing QC</td><td>20 / 25 (80.0000% of VCF records)</td>" in html
    assert dataset_paths["study"].is_file()
