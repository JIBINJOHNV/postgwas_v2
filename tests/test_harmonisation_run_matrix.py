"""The combined report presents saved run evidence in dataset columns."""

import csv

from postgwas.modules.harmonisation.html_report import render_dataset_report, render_run_report


def test_dataset_report_uses_shared_section_order_and_keeps_sample_evidence(tmp_path):
    vcf = tmp_path / "study_GRCh37.vcf.gz"
    vcf.touch()
    vcf.with_suffix(".gz.tbi").touch()
    record = {"dataset_id": "study", "status": "OK", "input_variants": 25, "qc_passed_variants": 20}
    manifest = {
        "qc_genome_build": "GRCh37", "merged_vcfs": {"grch37": str(vcf)},
        "vcf_header_summary": {"GRCh37": {"records": 25}, "GRCh38": {"records": 24}},
        "dataset": {"chromosomes": {"1": {"status": "ok", "attempts": 2}}},
    }
    sample = render_dataset_report(record, manifest, report_path=tmp_path / "study.html")
    combined = render_run_report([record], {"study": manifest})
    sample_overview, audit = sample.split("Detailed evidence by processing step", 1)
    combined_overview = combined.split("Dataset audit details", 1)[0]
    headings = ("Dataset outcome and outputs", "Study preparation", "Genome build and strand",
                "Effect size", "Standard error", "P-value", "INFO score", "Allele frequency",
                "VCF quality control")
    for report in (sample_overview, combined_overview):
        positions = [report.index(f"<h2>{heading}</h2>") for heading in headings]
        assert positions == sorted(positions)
        assert "<td>GRCh38 · total passing QC</td><td>Not assessed</td>" in report
    assert 'href="study_GRCh37.vcf.gz.tbi"' in sample_overview
    assert "Chromosome 1" in audit and "Chromosome scheduling, completion and retries" in audit
    assert "Results at a glance" not in sample


def test_failed_dataset_shows_failure_before_processing_audit():
    report = render_dataset_report(
        {"dataset_id": "study", "status": "PREFLIGHT_FAILED", "failure_stage": "initial preflight"},
        {"failure": {"message": "Reference file missing"}},
    )
    overview, _, audit = report.partition("Detailed evidence by processing step")
    assert "Reference file missing" in overview and "initial preflight" in overview
    assert "VCF downloads" not in overview
    assert "No chromosome outcomes were recorded" in audit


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

    evidence = {}
    html = render_run_report(records, manifests, csv_evidence=evidence)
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
    rule = "Report / VCF quality control / Variant QC rules and results / MHC-region exclusion"
    assert evidence["study_one"][f"{rule} / Variants excluded by the MHC rule"] == "0"
    assert evidence["study_two"][f"{rule} / Variants excluded by the MHC rule"] == "7"


def test_harmonisation_run_writer_replaces_initial_report_with_completed_outcome(tmp_path):
    from postgwas.modules.harmonisation.cli import _write_html_reports

    run_path = tmp_path / "harmonisation_run_report.html"
    csv_path = run_path.with_suffix(".csv")
    dataset_paths = {"study": tmp_path / "study_harmonisation_report.html"}
    records = {"study": {"dataset_id": "study", "status": "RUNNING"}}
    manifests = {"study": {}}
    _write_html_reports(
        run_path=run_path, csv_path=csv_path, records=records, manifests=manifests, dataset_paths=dataset_paths,
    )
    assert "<td>Harmonisation</td><td>RUNNING</td>" in run_path.read_text()

    records["study"].update(status="OK", input_variants=25, qc_passed_variants=20,
                            af_concordance_percent=0.123456789, strand_accounting_balanced=True)
    manifests["study"] = {"qc_genome_build": "GRCh37", "vcf_header_summary": {
        "GRCh37": {"records": 25, "snvs": 24, "indels": 1},
    }}
    _write_html_reports(
        run_path=run_path, csv_path=csv_path, records=records, manifests=manifests, dataset_paths=dataset_paths,
        changed_dataset="study",
    )
    html = run_path.read_text()
    assert "<td>Harmonisation</td><td>OK</td>" in html
    assert "<td>GRCh37 · total passing QC</td><td>20 / 25 (80.0000% of VCF records)</td>" in html
    with csv_path.open(newline="") as stream:
        row, = csv.DictReader(stream)
    assert row["status"] == "OK"
    assert row["Report / Dataset outcome and outputs / GRCh37 · total passing QC"] == "20 / 25 (80.0000% of VCF records)"
    assert any("Standard error" in name for name in row if name.startswith("Report /"))
    assert any("Chromosome harmonisation" in name and row[name] for name in row if name.startswith("Audit /"))
    assert row["af_concordance_percent"] == "0.123456789"
    assert "<td>af_concordance_percent</td><td>0.123456789</td>" in html
    assert row["strand_accounting_balanced"] == "true"
    assert "<td>strand_accounting_balanced</td><td>true</td>" in html
    assert dataset_paths["study"].is_file()
