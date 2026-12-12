from postgwas.config import load_configuration
from postgwas.pipeline.registry import MODULES


def test_locus_analysis_has_one_canonical_configuration():
    modules = load_configuration().modules
    assert modules.locus_analysis.methods == ["region", "standard"]
    assert "locus_analysis" in {spec.name for spec in MODULES}


def test_combined_methods_share_one_lossless_vcf_query(tmp_path, monkeypatch):
    from postgwas.modules.locus_analysis import common

    config = load_configuration().modules.locus_analysis
    region = common.region_query_columns(config, config.population.value)
    standard = common.standard_query_columns(config)
    calls = []

    def query(vcf, path, dataset, columns, executable, **kwargs):
        calls.append(tuple(columns.values()))
        path.write_text(
            "\t".join(columns) + "\nX\t42\t00001\tA\tG\t.\t0.1\t0.2\t9\tblock\n"
        )

    monkeypatch.setattr(common, "extract_vcf_table", query)
    working = tmp_path / "projection.tsv"
    projection = common.read_locus_projection(
        "study.vcf.gz", working, "STUDY", "bcftools", config, region
    )
    projected = common.remap_locus_projection(projection, region, standard)
    assert len(calls) == 1
    assert projected.select("chrcol", "rsIDcol", "becol").row(0) == ("X", "00001", None)
    assert not working.exists()


def test_all_three_methods_plan_prepares_annotation_and_gcta_once():
    from postgwas.pipeline.planner import build_pipeline_plan, resolve_pipeline_dependency_overrides

    configuration = load_configuration()
    arguments = ("--methods", "region", "standard", "cojo-slct", "--ld-block-annotation", "refresh")
    overrides = resolve_pipeline_dependency_overrides(arguments, configuration)
    plan = build_pipeline_plan(("locus_analysis",), dependency_overrides=overrides)
    assert plan.steps == ("annot_ldblock", "formatter", "locus_analysis")


def test_multi_method_cli_lists_missing_references_together(monkeypatch, capsys):
    import sys

    import pytest

    from postgwas.pipeline.cli import main

    monkeypatch.setattr(sys, "argv", [
        "postgwas pipeline", "--modules", "locus_analysis", "--methods",
        "region", "standard", "cojo-slct", "--ld-block-annotation", "refresh",
    ])
    with pytest.raises(SystemExit) as error:
        main()
    assert error.value.code == 2
    output = capsys.readouterr()
    diagnostics = output.err + output.out
    assert "Required argument not provided: --ld-folder." in diagnostics
    assert "Required argument not provided: --cojo-reference-prefix." in diagnostics
    assert "Required argument not provided: --ld-region-dir." in diagnostics


def test_shared_projection_matches_single_method_tables(tmp_path, monkeypatch):
    from pathlib import Path

    from postgwas.modules.locus_analysis import common
    from postgwas.modules.locus_analysis.ld_prune_region import ld_clump_by_regions
    from postgwas.modules.locus_analysis.ld_prune_standard import vcf_to_standard_ldclump

    config = load_configuration().modules.locus_analysis
    region = common.region_query_columns(config, config.population.value)
    standard = common.standard_query_columns(config)
    variant = dict(zip(region.values(), ["1", "42", "00001", "A", "G", "0.2", "0.1", "0.3", "9", "EUR-1_0_100"]))
    calls = []

    def query(vcf, path, dataset, columns, executable, **kwargs):
        calls.append(columns)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\t".join(columns) + "\n" + "\t".join(
            variant[expression] for expression in columns.values()
        ) + "\n")

    monkeypatch.setattr(common, "extract_vcf_table", query)
    shared = common.read_locus_projection(
        "study.vcf.gz", tmp_path / "projection.tsv", "STUDY", "bcftools", config, region
    )
    standard_projection = common.remap_locus_projection(shared, region, standard)
    shared_region = ld_clump_by_regions(
        "study.vcf.gz", str(tmp_path / "combined"), "STUDY", bcftools="bcftools",
        population="EUR", configuration=config, projection=shared,
    )
    shared_standard, _ = vcf_to_standard_ldclump(
        "study.vcf.gz", str(tmp_path / "combined"), "STUDY", "bcftools",
        configuration=config, projection=standard_projection,
    )
    assert len(calls) == 1
    single_region = ld_clump_by_regions(
        "study.vcf.gz", str(tmp_path / "single"), "STUDY", bcftools="bcftools",
        population="EUR", configuration=config,
    )
    single_standard, _ = vcf_to_standard_ldclump(
        "study.vcf.gz", str(tmp_path / "single"), "STUDY", "bcftools",
        configuration=config,
    )
    assert len(calls) == 3
    assert shared_region["significant_blocks"] == single_region["significant_blocks"] == 1
    for shared_file, single_file in (
        (shared_region["ldpruned_sig_file"], single_region["ldpruned_sig_file"]),
        (shared_standard, single_standard),
    ):
        assert Path(shared_file).read_bytes() == Path(single_file).read_bytes()


def test_locus_help_puts_method_first_and_scopes_annotation_options():
    import re
    import subprocess
    import sys

    for method in ("region", "standard", "cojo-slct"):
        help_text = subprocess.check_output(
            [sys.executable, "-m", "postgwas", "pipeline", "--methods", method,
             "--modules", "locus_analysis", "--ld-block-annotation", "refresh", "--help"],
            text=True,
        )
        options = help_text.partition("Workflow examples")[0]
        entries = re.findall(r"^  (--?[\w-]+)", options, re.M)
        assert entries[0] == "--methods"
        assert "--modules" not in entries
        assert "--gcta" not in entries
        assert ("--ld-region-dir" in entries) == (method == "region")
        assert ("--ld-block-populations" in entries) == (method == "region")
        if method == "region":
            assert re.search(r"--ld-block-populations POPULATION \[POPULATION \.\.\.\]\s+Required:", options)


def test_locus_parser_uses_configured_gcta_and_preserves_standalone_override():
    import pytest

    from postgwas.modules.gcta_cojo.cli import get_gcta_cojo_selection_parser
    from postgwas.modules.locus_analysis.arguments import get_locus_analysis_parser

    assert get_gcta_cojo_selection_parser().parse_args(["--gcta", "/example/gcta64"]).gcta == "/example/gcta64"
    with pytest.raises(SystemExit):
        get_locus_analysis_parser().parse_args(["--gcta", "/example/gcta64"])


def test_all_methods_expand_before_planning_and_parsing():
    from postgwas.modules.locus_analysis.arguments import get_locus_analysis_parser
    from postgwas.pipeline.planner import build_pipeline_plan, resolve_pipeline_dependency_overrides

    args = get_locus_analysis_parser().parse_args(["--methods", "all"])
    assert args.clumping_methods == ["region", "standard", "cojo-slct"]
    overrides = resolve_pipeline_dependency_overrides(("--methods", "all"), load_configuration())
    plan = build_pipeline_plan(("locus_analysis",), dependency_overrides=overrides)
    assert plan.steps == ("formatter", "locus_analysis")


def test_all_methods_cannot_be_combined_with_an_individual_method():
    import pytest

    from postgwas.core.errors import ConfigurationError
    from postgwas.modules.locus_analysis.arguments import get_locus_analysis_parser
    from postgwas.pipeline.planner import resolve_pipeline_dependency_overrides

    flags = ("--methods", "all", "region")
    with pytest.raises(SystemExit):
        get_locus_analysis_parser().parse_args(flags)
    with pytest.raises(ConfigurationError, match="Use --methods all on its own"):
        resolve_pipeline_dependency_overrides(flags, load_configuration())


def test_finemap_help_accepts_all_locus_methods():
    import subprocess
    import sys

    help_text = subprocess.check_output(
        [sys.executable, "-m", "postgwas", "pipeline", "--modules", "finemap",
         "--methods", "all", "--finemap-method", "susie", "--help"],
        text=True,
    )
    options = help_text.partition("Workflow examples")[0]
    assert "--ld-region-dir" in options
    assert "--cojo-reference-prefix" in options
    assert "--ld-folder" in options


def test_terminal_summary_separates_methods_and_aligns_counts():
    from rich.cells import cell_len

    from postgwas.modules.locus_analysis.reporting import render_ld_clumping_summary

    summary = {
        "dataset_id": "STUDY",
        "genome_build": "GRCh37",
        "population": "EUR",
        "methods": ["region", "standard", "cojo-slct"],
        "status": "partial_reference",
        "outputs": {"summary_csv": "summary.csv", "html_report": "report.html"},
        "region": {
            "significant_blocks": 28,
            "ld_blocks": 1697,
            "annotated_variants": 6733182,
            "genome_wide_significant_outside_ld_regions": 0,
        },
        "cojo": {
            "selected_signals": 29,
            "genomic_loci": 29,
            "merge_distance_bp": 250000,
            "reference_overlap_variants": 6732856,
            "summary_variants": 6763786,
            "reference_overlap_fraction": 6732856 / 6763786,
            "reference_samples": 503,
            "reference_sample_size_warning_threshold": 4000,
            "reference_missing_variants": 30930,
            "configured_exclusion_membership": {"missing_summary": 37101, "missing_reference": 0},
            "conditional_reconstruction_status": "not_requested",
            "warnings": ["Full reference warning", "Full overlap warning", "Full exclusion warning"],
        },
        "standard": {
            "reference_coverage_status": "partial",
            "input_significant_variants": 1427,
            "significant_variants": 1418,
            "skipped_significant_variants": 9,
            "independent_significant_snps": 77,
            "lead_snps": 33,
            "genomic_risk_loci": 27,
            "reference_exclusion_reasons": {"missing_from_reference": 9},
        },
    }
    screen = render_ld_clumping_summary(summary, label_width=42)
    _, region = screen.split("Region-based analysis [region]")
    region, standard = region.split("Standard LD clumping [standard]")
    standard, cojo = standard.split("GCTA-COJO stepwise selection [cojo-slct]")
    assert "partial LD-reference coverage for standard" in screen
    assert "Significant LD blocks" in region
    assert "Genomic risk loci" not in region
    assert "COJO-selected signals" not in standard
    assert "COJO-selected signals" in cojo and "Physical loci" in cojo
    assert "6,732,856 / 6,763,786 (99.54%)" in cojo
    assert "• 503 LD-reference samples · more than 4,000 recommended" in cojo
    assert "30,930" in cojo and "37,101" in cojo
    assert "3 COJO warnings" in cojo
    assert cojo.count("•") == 3
    assert sum(line.startswith("─") for line in screen.splitlines()) == 4
    assert "9 GWS variants were missing from the LD reference" in standard
    assert "Position not found in LD reference" not in standard
    assert "🧮" not in screen
    assert all(
        len({cell_len(row.rstrip()) for row in section.splitlines()
             if " : " in row and any(label in row for label in labels)}) == 1
        for section, labels in (
            (region, ("Significant LD blocks", "LD blocks tested", "Annotated variants")),
            (cojo, ("COJO-selected signals", "Physical loci", "LD-reference samples ")),
        )
    )
    single = render_ld_clumping_summary(
        {**summary, "methods": ["region"], "standard": None, "cojo": None, "status": "completed"},
        label_width=42,
    )
    assert sum(line.startswith("─") for line in single.splitlines()) == 2
    assert "Saved reports" in single
    assert "[standard]" not in single and "[cojo-slct]" not in single
    assert "Full reference warning" not in cojo

    rows = [
        line for line in standard.splitlines()
        if any(label in line for label in (
            "GWS variants supplied", "GWS variants retained",
            "GWS variants excluded", "Independent significant SNPs",
            "Lead SNPs", "Genomic risk loci",
        ))
    ]
    assert [row.split(" : ")[1].strip() for row in rows] == [
        "27", "33", "77", "1,427", "1,418", "9",
    ]
    assert len({cell_len(row.split(" : ")[0]) for row in rows}) == 1
    assert len({cell_len(row) for row in rows}) == 1


def test_report_explains_zero_outside_blocks_and_nine_missing_reference_positions():
    from postgwas.modules.locus_analysis.reporting import render_ld_reference_explanation

    region = {"genome_wide_significant_outside_ld_regions": 0}
    standard = {"reference_exclusion_reasons": {"missing_from_reference": 9}}

    notice = render_ld_reference_explanation(region, standard)
    assert "without an LD-block annotation (0)" in notice
    assert "Positions absent from that inventory (9)" in notice
    assert "their pairwise LD cannot be assessed" in notice
    assert "coordinate overlap only" in notice
    assert render_ld_reference_explanation({}, standard) == ""
    assert render_ld_reference_explanation(region, {}) == ""


def test_html_overview_displays_both_standard_exclusion_boundary_counts():
    from postgwas.modules.locus_analysis.reporting import render_ld_clumping_html

    summary = {
        "dataset_id": "STUDY",
        "genome_build": "GRCh37",
        "population": "EUR",
        "methods": ["standard"],
        "status": "partial_reference",
        "inputs": {},
        "execution": {},
        "scientific_policy": {},
        "outputs": {},
        "standard": {
            "input_significant_variants": 12,
            "significant_variants": 9,
            "skipped_significant_variants": 3,
            "genomic_risk_loci": 2,
            "reference_exclusions_within_reported_locus_boundaries": 2,
            "reference_exclusions_outside_reported_locus_boundaries": 1,
            "_reference_exclusion_details": [
                {"canonical_id": "1_100_A_G", "reported_locus_boundary_status": "inside_reported_locus_boundary"},
                {"canonical_id": "1_110_A_C", "reported_locus_boundary_status": "inside_reported_locus_boundary"},
                {"canonical_id": "1_200_C_T", "reported_locus_boundary_status": "outside_all_reported_locus_boundaries"},
            ],
        },
    }
    report = render_ld_clumping_html(summary)
    overview = report.split("Results at a glance", 1)[1].split("<section>", 1)[0]
    assert "GWS submitted to standard clumping</div><div class=\"metric-value\">12" in overview
    assert "GWS excluded</div><div class=\"metric-value\">3" in overview
    assert "Excluded outside all reported locus boundaries</div><div class=\"metric-value\">1" in overview
    assert "Excluded inside reported locus boundaries (coordinate only)</div><div class=\"metric-value\">2" in overview
    assert 'id="reference-exclusion-locus-audit"' in report
    assert 'data-table-filter="reference-exclusion-locus-audit"' not in report
    assert "Outside all reported locus boundaries" in report
    assert "Inside reported locus boundary" in report


def test_formatter_shares_one_vcf_query_with_locus_methods_and_resumes(tmp_path, monkeypatch):
    import shutil
    from argparse import Namespace
    from pathlib import Path
    from types import SimpleNamespace

    import pytest

    from postgwas.core.contracts import RunContext
    from postgwas.modules.formatting import table
    from postgwas.modules.formatting.service import run_formatter_direct
    from postgwas.modules.locus_analysis import common
    from postgwas.modules.locus_analysis.ld_prune_region import ld_clump_by_regions
    from postgwas.modules.locus_analysis.ld_prune_standard import vcf_to_standard_ldclump
    from postgwas.pipeline import runners

    bcftools = shutil.which("bcftools")
    if bcftools is None:
        pytest.skip("bcftools is required for formatter and locus output parity")
    fixture = Path(__file__).parent / "fixtures/formatting/harmonised.vcf"
    source = tmp_path / "annotated.vcf"
    source.write_text(fixture.read_text().replace(
        "#CHROM", '##INFO=<ID=eUr_ldBLOCK,Number=1,Type=String,Description="EUR block">\n#CHROM',
        1,
    ).replace("PASS\t.\tES:", "PASS\teUr_ldBLOCK=EUR-1_0_500\tES:", 1))
    configuration = load_configuration(cli_overrides={
        "modules.locus_analysis.methods": ["region", "standard", "cojo-slct"],
        "modules.locus_analysis.ld_block_annotation": "reuse",
    })
    locus = configuration.modules.locus_analysis

    def args(directory):
        return Namespace(
            vcf=str(source), dataset_id="STUDY", output_directory=str(directory),
            format=["gcta_gene"], bcftools=bcftools, resume=True,
        )

    baseline = run_formatter_direct(args(tmp_path / "baseline"), include_html=False)
    calls = []
    query = table.extract_vcf_table

    def counted_query(*args, **kwargs):
        calls.append(args[3])
        return query(*args, **kwargs)

    monkeypatch.setattr(table, "extract_vcf_table", counted_query)
    monkeypatch.setattr(runners, "_validate_current_pipeline_vcf", lambda *a: {
        "indexed": SimpleNamespace(header=source.read_text().split("#CHROM", 1)[0]),
    })
    monkeypatch.setattr(runners, "configure_reference_variant_identifiers", lambda *a: None)

    def run_pipeline_formatter():
        pipeline_args = args(tmp_path / "shared")
        pipeline_args.modules = ["locus_analysis", "formatter"]
        pipeline_args.clumping_methods = locus.methods
        pipeline_args.ld_block_annotation = locus.ld_block_annotation
        evidence = SimpleNamespace(resources=SimpleNamespace(
            configuration=configuration,
            cojo_reference_validation=SimpleNamespace(prefix=tmp_path / "reference"),
        ))
        ctx = RunContext(validations={"locus_analysis": evidence})
        result = runners.run_formatter_runner(pipeline_args, ctx)
        assert ctx["formatter"] == result
        return result

    result = run_pipeline_formatter()
    gcta = result["gcta_gene"]
    assert len(calls) == 1
    assert list(calls[0].values()).count("%INFO/eUr_ldBLOCK") == 1
    assert Path(gcta["summary_statistics_input_file"]).read_bytes() == Path(
        baseline["gcta_gene"]["summary_statistics_input_file"]
    ).read_bytes()

    shared = gcta["locus_projection"]
    expression = common.resolve_region_ld_block_expression(locus, source.read_text())
    region, standard, rows = common.formatter_locus_projections(
        shared, locus, ld_block_expression=expression,
    )
    assert rows == gcta["rows_in"]
    assert region["EUR_LDblock"].null_count() > 0
    assert region["EUR_LDblock"][0] == "EUR-1_0_500"

    def run_locus_components(directory, region_projection=None, standard_projection=None):
        region_results = ld_clump_by_regions(
            source, str(directory), "STUDY", population="EUR", bcftools=bcftools,
            configuration=locus, projection=region_projection, ld_block_expression=expression,
        )
        standard_file, _ = vcf_to_standard_ldclump(
            source, str(directory), "STUDY", bcftools,
            configuration=locus, projection=standard_projection,
        )
        return (
            Path(region_results["ldpruned_sig_file"]).read_bytes(),
            region_results["genome_wide_significant_outside_ld_regions"],
            Path(standard_file).read_bytes(),
        )

    assert run_locus_components(tmp_path / "shared-locus", region, standard) == run_locus_components(
        tmp_path / "separate-locus",
    )
    resumed = run_pipeline_formatter()
    assert resumed["gcta_gene"]["resumed"]
    assert resumed["gcta_gene"]["locus_projection"] == shared
    assert len(calls) == 1


def test_ld_block_reuse_matches_header_tag_text_and_rejects_ambiguity():
    import pytest

    from postgwas.modules.locus_analysis.common import (
        LDClumpingError,
        resolve_region_ld_block_expression,
    )

    config = load_configuration().modules.locus_analysis
    line = '##INFO=<ID=eUr_ldBLOCK,Description="LD block",Type=String,Number=1>'
    header = "\n".join(("##fileformat=VCFv4.2", "##source=test", line, "#CHROM"))
    assert resolve_region_ld_block_expression(config, header) == "%INFO/eUr_ldBLOCK"
    assert resolve_region_ld_block_expression(config, "\n" * 20 + line) == "%INFO/eUr_ldBLOCK"
    with pytest.raises(LDClumpingError, match="multiple case-insensitive matches"):
        resolve_region_ld_block_expression(config, header + "\n" + line.replace("eUr_ldBLOCK", "EUR_LDblock"))
    with pytest.raises(LDClumpingError, match="INFO/EUR_LDblock is missing"):
        resolve_region_ld_block_expression(config, header.replace("eUr_ldBLOCK", "AFR_LDblock"))
    with pytest.raises(LDClumpingError, match="Number=1 and Type=String"):
        resolve_region_ld_block_expression(config, header.replace("Number=1", "Number=2"))


def test_ld_block_pipeline_uses_existing_tag_or_annotates_from_beds(tmp_path, monkeypatch):
    import sys

    from postgwas.modules.locus_analysis import cli as locus_cli
    from postgwas.pipeline import cli as pipeline_cli

    source = tmp_path / "study.vcf.gz"
    source.write_bytes(b"VCF placeholder")
    bed = tmp_path / "blocks"
    bed.mkdir()
    arguments = [
        "postgwas pipeline", "--modules", "locus_analysis", "--methods", "region",
        "--vcf", str(source), "--dataset-id", "STUDY",
        "--output-directory", str(tmp_path / "out"),
    ]
    results = []
    reads = []

    def record_plan(args, plan, configuration):
        results.append(plan.steps)

    def header(*args, **kwargs):
        reads.append(args[0])
        return header_text

    monkeypatch.setattr(pipeline_cli, "_prepare_and_execute_pipeline", record_plan)
    monkeypatch.setattr("postgwas.core.vcf.read_vcf_header", header)
    monkeypatch.setattr("postgwas.core.paths.resolve_executable", lambda *a, **k: "bcftools")

    header_text = '##INFO=<ID=eUr_ldBLOCK,Number=1,Type=String,Description="LD block">'
    monkeypatch.setattr(sys, "argv", arguments + ["--ld-region-dir", str(bed)])
    pipeline_cli.main()
    assert results[-1] == ("locus_analysis",)
    assert reads == [str(source)]

    header_text = header_text.replace("eUr_ldBLOCK", "AFR_LDblock")
    pipeline_cli.main()
    assert results[-1] == ("annot_ldblock", "locus_analysis")
    assert reads == [str(source), str(source)]

    monkeypatch.setattr(sys, "argv", arguments + [
        "--ld-block-annotation", "refresh", "--ld-region-dir", str(bed),
    ])
    pipeline_cli.main()
    assert results[-1] == ("annot_ldblock", "locus_analysis")
    assert len(reads) == 2
    assert locus_cli.get_ld_clumping_pipeline_dependency_overrides(
        ["--methods", "region"], load_configuration(),
    ) == {"locus_analysis": ()}


def test_region_pipeline_reuses_mixed_case_tag_and_refresh_requires_beds(tmp_path):
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    import pytest

    bcftools = shutil.which("bcftools")
    if not bcftools:
        pytest.skip("bcftools is required for a real annotated VCF")

    fixture = Path(__file__).parent / "fixtures/formatting/harmonised.vcf"
    source = tmp_path / "annotated.vcf"
    source.write_text(fixture.read_text().replace(
        "#CHROM", '##INFO=<ID=eUr_LdBlOcK,Number=1,Type=String,Description="Block">\n#CHROM', 1,
    ).replace("PASS\t.\tES:", "PASS\teUr_LdBlOcK=EUR-1_0_500\tES:", 1))
    vcf = source.with_suffix(".vcf.gz")
    subprocess.run([bcftools, "view", "-Oz", "-o", str(vcf), str(source)], check=True)
    subprocess.run([bcftools, "index", "--tbi", str(vcf)], check=True)

    output = tmp_path / "results"
    command = [
        sys.executable, "-m", "postgwas", "pipeline",
        "--modules", "locus_analysis", "--methods", "region",
        "--vcf", str(vcf), "--dataset-id", "STUDY", "--population", "EUR",
        "--output-directory", str(output),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Pipeline complete · total runtime" in result.stdout
    assert "All tasks completed successfully" not in result.stdout
    assert "All 3 stages completed" not in result.stdout
    assert not list(output.glob("*_annot_ldblock"))
    assert len(list(output.rglob("*_Locus_Analysis_Report.html"))) == 1
    assert any(
        "eUr_LdBlOcK" in path.read_text()
        for path in output.rglob("*_locus_analysis.log")
    )

    refresh = subprocess.run(
        command + ["--ld-block-annotation", "refresh"], capture_output=True, text=True,
    )
    assert refresh.returncode == 2
    assert "Required argument not provided: --ld-region-dir" in " ".join(
        (refresh.stdout + refresh.stderr).split()
    )

    bgzip = shutil.which("bgzip")
    tabix = shutil.which("tabix")
    if not bgzip or not tabix:
        return
    bed_dir = tmp_path / "beds"
    bed_dir.mkdir()
    bed = bed_dir / "GRCh37_EUR_ldetect.bed.gz"
    with bed.open("wb") as stream:
        subprocess.run(
            [bgzip, "-c"], input=b"1\t0\t500\tEUR-1_0_500\n",
            stdout=stream, check=True,
        )
    subprocess.run([tabix, "-p", "bed", str(bed)], check=True)

    unannotated = tmp_path / "unannotated.vcf.gz"
    subprocess.run([bcftools, "view", "-Oz", "-o", str(unannotated), str(fixture)], check=True)
    subprocess.run([bcftools, "index", "--tbi", str(unannotated)], check=True)
    fallback = command.copy()
    fallback[fallback.index("--vcf") + 1] = str(unannotated)
    fallback[fallback.index("--output-directory") + 1] = str(tmp_path / "fallback")
    missing = subprocess.run(fallback, capture_output=True, text=True)
    assert missing.returncode != 0
    assert "INFO/EUR_LDblock is missing" in " ".join((missing.stdout + missing.stderr).split())

    bed_options = ["--ld-region-dir", str(bed_dir), "--ld-block-populations", "EUR"]
    result = subprocess.run(fallback + bed_options, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert len(list((tmp_path / "fallback").glob("*_annot_ldblock"))) == 1

    refresh = command.copy()
    refresh[refresh.index("--output-directory") + 1] = str(tmp_path / "refreshed")
    result = subprocess.run(
        refresh + ["--ld-block-annotation", "refresh", *bed_options],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    refreshed = next((tmp_path / "refreshed").glob("*_annot_ldblock/*_ldblock.vcf.gz"))
    header = subprocess.check_output([bcftools, "view", "-h", str(refreshed)], text=True)
    assert "##INFO=<ID=EUR_LDblock," in header
    assert "##INFO=<ID=eUr_LdBlOcK," not in header


def test_exclusion_boundary_lookup_suppresses_only_grouped_sortedness_warning(monkeypatch):
    import warnings

    import polars as pl

    from postgwas.modules.locus_analysis.ld_prune_standard import (
        _classify_reference_exclusions_by_locus,
    )

    join = pl.DataFrame.join_asof

    def warn_then_join(left, right, **kwargs):
        warnings.warn("Sortedness of columns cannot be checked when 'by' groups provided")
        warnings.warn("Other join diagnostic")
        return join(left, right, **kwargs)

    monkeypatch.setattr(pl.DataFrame, "join_asof", warn_then_join)
    loci = pl.DataFrame({
        "CHR": ["2", "1"], "START": [90, 100], "END": [100, 200],
        "Genomic_locus": [2, 1],
    })
    exclusions = [
        {
            "chromosome": chromosome, "position": position,
            "canonical_id": f"{chromosome}_{position}_A_G", "input_variant_id": ".",
            "reason": "missing_from_reference", "observed_reference_ids": "",
            "action": "warning_skip",
        }
        for chromosome, position in [("2", 101), ("1", 100), ("2", 100)]
    ]
    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter("always")
        result = _classify_reference_exclusions_by_locus(exclusions, loci)

    assert [row["overlapping_genomic_loci"] for row in result] == ["", "1", "2"]
    assert [str(item.message) for item in recorded] == ["Other join diagnostic"]


def test_compact_pipeline_progress_keeps_the_validated_stage_result():
    from io import StringIO

    from rich.console import Console

    from postgwas.core.ui.progress import PipelineStageController

    for announce in (False, True):
        stream = StringIO()
        controller = PipelineStageController(
            "Locus Analysis progress",
            ("Validate locus outputs",),
            console=Console(file=stream, force_terminal=False, width=100),
            announce_all_stages=announce,
        )
        controller.start(1)
        controller.complete(1)
        screen = stream.getvalue()
        assert "Completed 1/1 · Validate locus outputs" in screen
        assert ("All 1 stages completed" in screen) is announce
