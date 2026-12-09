"""Native, small-data regressions for association plotting and configuration."""

import argparse
import gzip
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

import pandas as pd
import pytest
import yaml

from postgwas.config import load_configuration
from postgwas.modules.visualization import service
from postgwas.cli.common import get_assoc_plot_parser as build_parser


@pytest.fixture
def native_vcf(tmp_path):
    pysam = pytest.importorskip("pysam")
    if not all(shutil.which(tool) for tool in ("bcftools", "Rscript")):
        pytest.skip("native Manhattan tests require bcftools and Rscript")
    raw = tmp_path / "input.vcf"
    raw.write_text(
        '##fileformat=VCFv4.2\n##genome_build=GRCh37\n'
        '##postgwas_version="test"\n'
        '##postgwas_dataset_id="STUDY"\n'
        '##postgwas_vcf_status="harmonised"\n'
        '##contig=<ID=1,length=249250621>\n##contig=<ID=5,length=180915260>\n'
        '##FORMAT=<ID=LP,Number=A,Type=Float,Description="LP">\n'
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        '##FORMAT=<ID=ES,Number=A,Type=Float,Description="ES">\n'
        '##FORMAT=<ID=SE,Number=A,Type=Float,Description="SE">\n'
        '##FORMAT=<ID=EZ,Number=A,Type=Float,Description="EZ">\n'
        '##FORMAT=<ID=SI,Number=A,Type=Float,Description="SI">\n'
        '##FORMAT=<ID=SS,Number=A,Type=Integer,Description="SS">\n'
        '##FORMAT=<ID=NEF,Number=A,Type=Float,Description="NEF">\n'
        '##FORMAT=<ID=NC,Number=A,Type=Integer,Description="NC">\n'
        '##FORMAT=<ID=NCO,Number=A,Type=Integer,Description="NCO">\n'
        '##INFO=<ID=AS,Number=2,Type=Integer,Description="Allelic counts">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSTUDY\n'
        '1\t100\t1_100_A_G\tA\tG\t.\tPASS\tAS=5,5\tLP:AF\t3.25:0.2\n'
        '5\t200\t5_200_C_T\tC\tT\t.\tPASS\tAS=0,10\tLP:AF\t20:0.3\n'
        '5\t300\t5_300_G_A\tG\tA\t.\tPASS\tAS=2,8\tLP:AF\t.:0.4\n'
    )
    vcf = Path(str(raw) + ".gz")
    pysam.tabix_compress(str(raw), str(vcf))
    pysam.tabix_index(str(vcf), preset="vcf")
    return vcf


def plot_args(tmp_path, vcf, **values):
    return argparse.Namespace(
        vcf=str(vcf), dataset_id="STUDY", output_directory=str(tmp_path / "out"),
        threads=1, memory_gb=1,
        **({"plot_type": "manhattan", "save_plot_data": True} | values),
    )


@pytest.mark.parametrize("role", ("version", "dataset_id", "status"))
@pytest.mark.parametrize("value", (None, '""', '"unterminated', '<ID=invalid>'))
def test_direct_visualization_rejects_invalid_provenance_before_work(
    monkeypatch, tmp_path, role, value,
):
    vcf = tmp_path / "study.vcf.gz"
    vcf.write_bytes(b"header-query-fixture")
    headers = load_configuration().modules.formatting.input_contract.provenance_headers.model_dump()
    metadata = {name: '"recorded"' for name in headers.values()}
    name = headers[role]
    if value is None:
        del metadata[name]
    else:
        metadata[name] = value
    header = "##fileformat=VCFv4.2\n" + "".join(
        f"##{key}={payload}\n" for key, payload in metadata.items()
    ) + "##genome_build=GRCh37\n##contig=<ID=1,length=249250621>\n#CHROM\n"

    def forbidden(*_args, **_kwargs):
        pytest.fail("Invalid provenance reached index/sample/R/plotting work")

    monkeypatch.setattr(service, "resolve_executable", lambda value, _label: value)
    monkeypatch.setattr(service.subprocess, "run", forbidden)
    monkeypatch.setattr("postgwas.core.vcf.read_vcf_header", lambda *_args, **_kwargs: header)
    monkeypatch.setattr("postgwas.core.vcf.count_indexed_vcf_records", forbidden)
    monkeypatch.setattr("postgwas.core.vcf.select_vcf_sample", forbidden)

    with pytest.raises(RuntimeError, match=name):
        service.run_visualization(plot_args(tmp_path, vcf))

    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("custom_headers", (False, True))
def test_visualization_accepts_recorded_origin_with_configured_header_names(
    monkeypatch, tmp_path, custom_headers,
):
    vcf = tmp_path / "study.vcf.gz"
    vcf.write_bytes(b"header-query-fixture")
    overrides = {}
    if custom_headers:
        overrides["modules.formatting.input_contract.provenance_headers"] = {
            "version": "origin_version", "dataset_id": "origin_study",
            "status": "origin_status",
        }
    configuration = load_configuration(cli_overrides=overrides)
    headers = configuration.modules.formatting.input_contract.provenance_headers.model_dump()
    values = {"version": "older-release", "dataset_id": "STUDY", "status": "harmonised"}
    header = "##fileformat=VCFv4.2\n" + "".join(
        f'##{headers[role]}="{value}"\n' for role, value in values.items()
    ) + (
        "##genome_build=GRCh37\n##contig=<ID=1,length=249250621>\n"
        '##FORMAT=<ID=LP,Number=A,Type=Float,Description="LP">\n'
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSTUDY\n"
    )
    monkeypatch.setattr(service, "load_run_configuration_for_module", lambda *_args, **_kwargs: configuration)
    monkeypatch.setattr(service, "resolve_executable", lambda value, _label: value)
    monkeypatch.setattr("postgwas.core.vcf.read_vcf_header", lambda *_args, **_kwargs: header)
    monkeypatch.setattr("postgwas.core.vcf.count_indexed_vcf_records", lambda *_args, **_kwargs: 1)
    monkeypatch.setattr("postgwas.core.vcf.select_vcf_sample", lambda *_args, **_kwargs: "STUDY")

    def runtime(command, **_kwargs):
        assert command[-1] == "--check-runtime"
        return subprocess.CompletedProcess(command, 0, stdout="test runtime\n")

    monkeypatch.setattr(service.subprocess, "run", runtime)
    _, indexed, _, runtime_text, _ = service.resolve_plot_inputs(plot_args(tmp_path, vcf))

    assert indexed.header == header
    assert indexed.variant_count == 1 and indexed.sample == "STUDY"
    assert indexed.genome_build == "GRCh37"
    assert runtime_text == "test runtime"
    assert not (tmp_path / "out").exists()


def test_native_first_row_offsets_and_loglog(native_vcf, tmp_path):
    args = plot_args(tmp_path, native_vcf, min_lp=3.1, loglog_pval=5.5, max_height=25.5)
    result = service.run_visualization(args)
    points = pd.read_csv(result["plot_data_csv"])
    assert list(points.pos) == [100, 200]  # headerless VCF query must retain row 1
    assert list(points.raw_lp) == [3.25, 20]
    expected_offset = sum([249250621, 243199373, 198022430, 191154276]) + 4 * 20_000_000
    assert list(points.chrompos) == [100, expected_offset + 200]
    assert points.lp.iloc[0] == 3.25
    assert points.lp.iloc[1] == pytest.approx(5.5 * math.log10(20) / math.log10(5.5))
    log = Path(result["log"]).read_text()
    assert "--max-height=25.5" in log and "--min-lp=3.1" in log
    assert "--significance=5e-08" in log and "--suggestive=1e-05" in log
    assert "VALIDATED: 2 plotted records; 1 excluded" in log
    assert "Plot caption:" not in log
    assert "--axis-label-rows=1" in log
    assert "Chromosome label angle: -90 degrees; size: 6 pt" in log
    assert "Chromosome axis: 1, 2, 3, 4, 5; label rows: 1" in log
    assert Path(result["plot_png"]).read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    assert b"<svg" in Path(result["plot_svg"]).read_bytes()[:8192]
    pdf = Path(result["plot"]).read_bytes()
    assert pdf.startswith(b"%PDF-")
    # R's PDF device writes each page as an uncompressed /Page object.
    assert pdf.count(b"/Type /Page ") == 1


@pytest.mark.parametrize("output_format", ["png", "pdf"])
def test_yaml_values_and_explicit_cli_precedence(native_vcf, tmp_path, output_format):
    config = tmp_path / "run.yaml"
    config.write_text(yaml.safe_dump({"modules": {"visualization": {
        "file_format": output_format, "minimum_neglog10_p": 10.5,
        "width": 8.25, "significance_threshold": 1e-9,
    }}}))
    values = {"run_config": str(config)}
    if output_format == "pdf":
        values["min_lp"] = 3.1
    result = service.run_visualization(plot_args(tmp_path, native_vcf, **values))
    assert Path(result["plot"]).suffix == "." + output_format
    log = Path(result["log"]).read_text()
    assert "--width=8.25" in log and "--significance=1e-09" in log
    assert '"file_format": "%s"' % output_format in log
    points = pd.read_csv(result["plot_data_csv"])
    assert len(points) == (2 if output_format == "pdf" else 1)


def test_allelic_shift_exact_binomial_is_capped(native_vcf, tmp_path):
    result = service.run_visualization(plot_args(tmp_path, native_vcf, allelic_shift=True, min_lp=0))
    points = pd.read_csv(result["plot_data_csv"])
    assert points.raw_lp.iloc[0] == 0
    assert points.raw_lp.iloc[1] == pytest.approx(-math.log10(2 / 1024))


@pytest.mark.parametrize("values,match", [
    ({"genome_build": "GRCh38"}, "does not match"),
])
def test_invalid_inputs_fail_before_output(native_vcf, tmp_path, values, match):
    with pytest.raises(Exception, match=match):
        service.run_visualization(plot_args(tmp_path, native_vcf, **values))
    assert not (tmp_path / "out").exists()


def test_no_points_is_failure_not_completion(native_vcf, tmp_path):
    with pytest.raises(RuntimeError, match="failed"):
        service.run_visualization(plot_args(tmp_path, native_vcf, min_lp=100))
    assert not list((tmp_path / "out").glob("*.pdf"))
    assert "FAILED:" in (tmp_path / "out" / "STUDY_visualization.log").read_text()


def test_successful_external_exit_without_outputs_is_failure(native_vcf, tmp_path, monkeypatch):
    original = service.subprocess.run

    def fake_render(command, **kwargs):
        if command[0].endswith("Rscript") and "--check-runtime" not in command:
            return subprocess.CompletedProcess(command, 0)
        return original(command, **kwargs)

    monkeypatch.setattr(service.subprocess, "run", fake_render)
    with pytest.raises(RuntimeError, match="does not exist or is empty"):
        service.run_visualization(plot_args(tmp_path, native_vcf))


@pytest.mark.parametrize("values", [
    {"loglog_pvalue": 1}, {"loglog_pvalue": 0.5},
    {"minimum_af": 0.6}, {"significance_threshold": 0},
    {"maximum_height": 1}, {"allelic_shift": True, "minimum_af": 0.1},
    {"pvalue_field": "LP;invalid"}, {"png_dpi": 0},
    {"qq_points_file": "points.csv"}, {"plot_data_csv_file": "points.tsv"},
    {"axis_label_rows": 0}, {"axis_label_angle": 91},
    {"highlight_min_lp": -1}, {"manhattan_point_size_override": 0},
    {"axis_label_font_size": 0}, {"caption_font_size": 0},
    {"y_axis_tick_font_size": 0}, {"extreme_lp_threshold": 15, "extreme_lp_break": 15},
    {"extreme_lp_break": 0}, {"extreme_upper_scale_ratio": 1.1}, {"extreme_lp_gap_fraction": 1},
])
def test_invalid_configuration(values):
    with pytest.raises(Exception):
        load_configuration(cli_overrides={"modules.visualization." + key: value for key, value in values.items()})


def test_parser_defaults_do_not_override_yaml():
    parser = build_parser()
    args = parser.parse_args([])
    for key in (*service._PLOT_OPTIONS, *service._CONSEQUENCE_OPTIONS, "genome_build", "save_plot_data"):
        assert not hasattr(args, key)


def test_bundled_assembly_lengths_match_ucsc_reference_invariants():
    import re

    adapter = (Path(service.__file__).parent / "resources" / "assoc_plot.R").read_text()
    # Full primary-chromosome vectors from UCSC hg19/hg38 chrom.sizes, cited in
    # the module documentation; guards the upstream +1000-bp hg19 errors.
    expected = [
        [249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
         159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
         115169878, 107349540, 102531392, 90354753, 81195210, 78077248,
         59128983, 63025520, 48129895, 51304566, 155270560],
        [248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
         159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
         114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
         58617616, 64444167, 46709983, 50818468, 156040895],
    ]
    observed = [[int(value.strip()) for value in match.split(",")]
                for match in re.findall(r"chrlen <- setNames\(c\(([\d, ]+)\)", adapter)]
    assert observed == expected


def test_pipeline_help_does_not_claim_unimplemented_qq_plots():
    from postgwas.pipeline.cli import _add_pipeline_selection_arguments
    from postgwas.pipeline.registry import REGISTRY

    parser = argparse.ArgumentParser()
    _add_pipeline_selection_arguments(parser)
    assert "QQ" not in parser.format_help()
    assert "visualization" not in REGISTRY.commands()


def test_visualization_wiki_contract_matches_validated_runtime():
    root = Path(__file__).parents[1]
    text = (root / "docs/wiki/modules/visualization.md").read_text()
    assert "# Visualization" in text and "### Pipeline mode" in text
    for obsolete in ("unknown_sample", "first VCF", "PNG wins", "assocplot_<timestamp>", "--pdf", "--png", "--pheno"):
        assert obsolete not in text
    for required in ("single-sample", "PDF, PNG, and SVG", "_manhattan_points.csv.gz", "log10(LP)"):
        assert required in text


@pytest.mark.parametrize("old,new,match", [
    ("Number=A", "Number=2", "must be numeric"),
    ("1\t100\t1_100_A_G\tA\tG\t", "1\t100\t1_100_A_G\tA\tG,T\t", "failed"),
    ("3.25:0.2", "-1:0.2", "failed"),
])
def test_invalid_record_contract(native_vcf, tmp_path, old, new, match):
    import pysam

    with gzip.open(native_vcf, "rt") as handle:
        content = handle.read().replace(old, new)
    raw = tmp_path / "invalid.vcf"
    raw.write_text(content)
    compressed = Path(str(raw) + ".gz")
    pysam.tabix_compress(str(raw), str(compressed))
    pysam.tabix_index(str(compressed), preset="vcf")
    with pytest.raises(Exception, match=match):
        service.run_visualization(plot_args(tmp_path, compressed, min_lp=0))


def test_pipeline_preflight_resolves_plot_runtime_and_header(native_vcf, tmp_path):
    from postgwas.pipeline.preflight import preflight_visualization
    from preflight_support import pipeline_input_vcf_evidence

    evidence = preflight_visualization(
        plot_args(tmp_path, native_vcf),
        preflight_evidence=pipeline_input_vcf_evidence(),
    )
    assert evidence.module == "visualization"
    assert "data.table" in evidence.resources["runtime"]
    assert not (tmp_path / "out").exists()


def test_pipeline_common_vcf_evidence_precedes_plot_runtime(monkeypatch):
    from postgwas.pipeline.preflight import preflight_visualization

    def forbidden_runtime(*args, **kwargs):
        raise AssertionError("R runtime must not run before common VCF validation")

    monkeypatch.setattr(service, "resolve_plot_inputs", forbidden_runtime)
    with pytest.raises(RuntimeError, match="shared input-VCF validation"):
        preflight_visualization(argparse.Namespace(), preflight_evidence=None)


def test_native_coding_highlight_keeps_unannotated_sites(native_vcf, tmp_path):
    import pysam

    bcftools = os.environ.get("POSTGWAS_TEST_SPLIT_VEP_BCFTOOLS")
    if not bcftools:
        pytest.skip("Set POSTGWAS_TEST_SPLIT_VEP_BCFTOOLS to a tested split-vep-enabled executable")
    with gzip.open(native_vcf, "rt") as handle:
        content = handle.read().replace(
            '#CHROM\t', '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations. Format: Allele|Consequence">\n#CHROM\t',
        ).replace("AS=5,5\t", "AS=5,5;CSQ=G|missense_variant\t")
    raw = tmp_path / "annotated.vcf"
    raw.write_text(content)
    compressed = Path(str(raw) + ".gz")
    pysam.tabix_compress(str(raw), str(compressed))
    pysam.tabix_index(str(compressed), preset="vcf")
    config = tmp_path / "annotated.yaml"
    config.write_text(yaml.safe_dump({
        "modules": {"visualization": {"flag_coding": True, "consequence_info_field": "CSQ", "highlight_min_lp": 0}},
        "resources": {"executables": {"bcftools": bcftools}},
    }))
    result = service.run_visualization(plot_args(tmp_path, compressed, run_config=str(config)))
    points = pd.read_csv(result["plot_data_csv"])
    assert list(points.pos) == [100, 200]
    assert list(points.coding) == [True, False]


@pytest.mark.parametrize("chromosome", ["chr5", "chrX", "MT"])
def test_configured_chromosome_normalization(native_vcf, tmp_path, chromosome):
    import pysam

    with gzip.open(native_vcf, "rt") as handle:
        content = handle.read().replace("ID=1,", "ID=chr1,").replace("\n1\t", "\nchr1\t")
    length = {"chr5": 180915260, "chrX": 155270560, "MT": 16569}[chromosome]
    content = content.replace("ID=5,length=180915260", "ID=%s,length=%s" % (chromosome, length)).replace("\n5\t", "\n%s\t" % chromosome)
    raw = tmp_path / "labels.vcf"
    raw.write_text(content)
    compressed = Path(str(raw) + ".gz")
    pysam.tabix_compress(str(raw), str(compressed))
    pysam.tabix_index(str(compressed), preset="vcf")
    if chromosome == "MT":
        with pytest.raises(RuntimeError, match="failed"):
            service.run_visualization(plot_args(tmp_path, compressed))
    else:
        result = service.run_visualization(plot_args(tmp_path, compressed))
        points = pd.read_csv(result["plot_data_csv"])
        assert list(points.source_chrom) == ["chr1", chromosome]
        assert list(points.chrom.astype(str)) == ["1", chromosome[3:]]
        assert "labels changed: 2" in Path(result["log"]).read_text()


def test_plot_ceiling_counts_only_visible_associations(native_vcf, tmp_path):
    result = service.run_visualization(plot_args(tmp_path, native_vcf, max_height=4))
    points = pd.read_csv(result["plot_data_csv"])
    assert points.pos.tolist() == [100]
    assert "Points above configured plot ceiling: 1" in Path(result["log"]).read_text()


def test_autosome_count_limits_displayed_autosomes(native_vcf, tmp_path):
    result = service.run_visualization(plot_args(tmp_path, native_vcf, nauto=1))
    assert pd.read_csv(result["plot_data_csv"]).pos.tolist() == [100]


def test_allelic_shift_validates_counts_before_filtering_zero_totals(native_vcf, tmp_path):
    import pysam

    with gzip.open(native_vcf, "rt") as handle:
        invalid = handle.read().replace("AS=5,5", "AS=-1,0")
    raw = tmp_path / "counts.vcf"
    raw.write_text(invalid)
    vcf = pysam.tabix_index(str(raw), preset="vcf")
    with pytest.raises(RuntimeError, match="Manhattan plot failed"):
        service.run_visualization(plot_args(tmp_path, vcf, allelic_shift=True))
    assert "counts must be finite nonnegative integers" in (
        tmp_path / "out" / "STUDY_visualization.log"
    ).read_text()


def test_configured_plot_stays_inside_checkpoint_root(native_vcf, tmp_path):
    config = tmp_path / "run.yaml"
    config.write_text(yaml.safe_dump({"modules": {"visualization": {
        "output_file": "../external.pdf",
    }}}))
    with pytest.raises(ValueError, match="Output path pattern leaves its configured root"):
        service.run_visualization(plot_args(tmp_path, native_vcf, run_config=str(config)))
    assert not (tmp_path / "external.pdf").exists()


def test_visualization_rejects_multiple_samples(native_vcf, tmp_path):
    import pysam

    with gzip.open(native_vcf, "rt") as source:
        lines = source.read().splitlines()
    raw = tmp_path / "multisample.vcf"
    raw.write_text("\n".join(
        line + "\tSECOND" if line.startswith("#CHROM") else
        line + "\t." if not line.startswith("#") else line
        for line in lines
    ) + "\n")
    vcf = pysam.tabix_index(str(raw), preset="vcf")
    with pytest.raises(Exception, match="exactly one sample column"):
        service.run_visualization(plot_args(tmp_path, vcf))
    assert not (tmp_path / "out").exists()


def test_pipeline_help_has_all_visualization_modes():
    import sys

    result = subprocess.run(
        [sys.executable, "-m", "postgwas", "pipeline", "--modules", "visualization", "--help"],
        check=True, text=True, capture_output=True,
    )
    examples = result.stdout.split("Workflow examples", 1)[1]
    assert "--plot-type qq" in examples
    assert "--plot-type manhattan" in examples
    assert "--highlight-terms" in examples
    assert "--allelic-shift" in examples
    assert "--save-plot-data" in examples


@pytest.mark.parametrize("save", (False, True))
def test_pipeline_publishes_visualization_at_output_root_and_resumes(native_vcf, tmp_path, save):
    import sys

    output = tmp_path / "output"
    output.mkdir()
    unrelated = output / "unrelated.txt"
    unrelated.write_text("keep me")
    image = output / "STUDY_manhattan.pdf"
    command = [
        sys.executable, "-m", "postgwas", "pipeline", "--modules", "visualization",
        "--vcf", str(native_vcf), "--dataset-id", "STUDY",
        "--output-directory", str(output), "--plot-type", "manhattan",
    ]

    if save:
        command.append("--save-plot-data")
    first = subprocess.run(command, capture_output=True, text=True)
    assert first.returncode == 0, first.stdout + first.stderr
    assert image.read_bytes().startswith(b"%PDF-")
    assert "File validation" not in first.stdout
    assert "Generated-input checks" not in first.stdout
    results = first.stdout.split("Visualization results", 1)[1]
    assert re.search(r"Manhattan plotted\s+: 2\b", results)
    assert re.search(r"Manhattan excluded\s+: 1\b", results)
    assert re.search(r"Input cutoff or missing LP\s+: 1\b", results)
    assert "STUDY_manhattan.pdf" in results
    assert "Output directory" in results and str(output).split("/")[-1] in results
    assert (
        results.index("STUDY_manhattan.pdf")
        < results.index("All tasks completed successfully.")
        < results.index("Total runtime")
        < results.index("Pipeline complete.")
    )
    assert re.search(r"Total runtime\s+: (?:\d+ m \d{2}|\d+\.\d) s", results)
    screen_log = (output / "run_metadata" / "screen.log").read_text()
    assert "File validation" in screen_log and "Generated-input checks" in screen_log
    assert "Total runtime" in screen_log
    points = output / "STUDY_manhattan_points.csv.gz"
    expected = {image.name, "STUDY_visualization.log", "STUDY_manhattan.png", "STUDY_manhattan.svg"}
    if save:
        expected.add(points.name)
        assert points.read_bytes().startswith(b"\x1f\x8b")
        assert pd.read_csv(points).pos.tolist() == [100, 200]
    assert {path.name for path in output.iterdir()} == expected | {"run_metadata", unrelated.name}

    checkpoint_dir = output / "run_metadata" / "checkpoints"
    manifest = yaml.safe_load((checkpoint_dir / "01_visualization.yaml").read_text())
    assert set(manifest["outputs"]) == expected
    second = subprocess.run(command, capture_output=True, text=True)
    assert second.returncode == 0, second.stdout + second.stderr
    assert "Resumed checksum-validated checkpoint" in second.stdout
    assert "Total runtime" in second.stdout
    assert re.search(r"Manhattan excluded\s+: 1\b", second.stdout)
    assert "STUDY_manhattan.pdf" in second.stdout.split("Visualization results", 1)[1]
    (points if save else image).unlink()
    retry = subprocess.run(command, capture_output=True, text=True)
    assert retry.returncode == 0, retry.stdout + retry.stderr
    assert image.read_bytes().startswith(b"%PDF-")
    assert points.exists() == save
    assert unrelated.read_text() == "keep me"


@pytest.mark.parametrize("cutoff,displayed_peaks", [
    (None, [11.0555555556, 12.1666666667, 15.5]),
    (15, [20.9415584416, 21.3311688312, 22.5]),
    (10, [13.9743589744, 14.2307692308, 15]),
])
def test_extreme_lp_display_preserves_all_peaks(native_vcf, tmp_path, cutoff, displayed_peaks):
    import pysam

    with gzip.open(native_vcf, "rt") as handle:
        counts = handle.read().replace("20:0.3", "320:0.3").replace(".:0.4", "340:0.4")
    raw = tmp_path / "extreme.vcf"
    raw.write_text(counts + "5\t400\t5_400_A_G\tA\tG\t.\tPASS\t.\tLP:AF\t400:0.3\n")
    vcf = pysam.tabix_index(str(raw), preset="vcf")
    config = tmp_path / "extreme.yaml"
    config.write_text(yaml.safe_dump({"modules": {"visualization": {"extreme_lp_break": cutoff}}}))
    outputs = service.run_visualization(plot_args(tmp_path, vcf, run_config=str(config)))
    points = pd.read_csv(outputs["plot_data_csv"])
    assert points.raw_lp.tolist() == [3.25, 320, 340, 400]
    assert points.lp.tolist() == pytest.approx([3.25, *displayed_peaks])
    log = Path(outputs["log"]).read_text()
    if cutoff is None:
        assert "skipped empty LP interval (10, 310); largest retained LP: 400" in log
        assert "Y-axis spine gap from LP 10 to 310" in log
    else:
        assert f"Extreme LP display: compressed above {cutoff}; largest retained LP: 400" in log
        assert f"Y-axis spine gap centred at LP {cutoff}" in log
    assert "--y-axis-tick-fontsize=7.0" in log
    assert "--y-axis-title-fontsize=9.0" in log
    assert "--axis-tick-length-pt=2.0" in log
    assert "--manhattan-axis-line-width=0.3" in log
    assert "--manhattan-point-size=0.1" in log
    assert "--manhattan-point-stroke=0.4" in log
    assert "--manhattan-coding-point-size=0.28" in log


def test_plot_type_choices_are_case_insensitive():
    parser = build_parser()
    assert not hasattr(parser.parse_args([]), "plot_type")
    for spelling, expected in [("BoTh", "both"), ("QQ", "qq"), ("ManHattan", "manhattan")]:
        assert parser.parse_args(["--plot-type", spelling]).plot_type == expected
        config = load_configuration(cli_overrides={"modules.visualization.plot_type": spelling})
        assert config.modules.visualization.plot_type == expected
    with pytest.raises(SystemExit):
        parser.parse_args(["--plot-type", "other"])


@pytest.mark.parametrize("plot_type", (None, "bOtH", "qQ", "ManHattan"))
@pytest.mark.parametrize("save", (False, True))
def test_pipeline_selects_separate_plot_outputs(native_vcf, tmp_path, plot_type, save):
    import sys

    import pysam

    with gzip.open(native_vcf, "rt") as handle:
        text = handle.read().replace("3.25:0.2", "400:0.2").replace("20:0.3", "2:0.3")
    raw = tmp_path / "qq.vcf"
    raw.write_text(
        text
        + "5\t400\t5_400_A_G\tA\tG\t.\tPASS\t.\tLP:AF\t2:0.3\n"
        + "5\t500\t5_500_A_G\tA\tG\t.\tPASS\t.\tLP:AF\t0:0.3\n"
    )
    vcf = pysam.tabix_index(str(raw), preset="vcf")
    output = tmp_path / "results"
    command = [
        sys.executable, "-m", "postgwas", "pipeline", "--modules", "visualization",
        "--vcf", vcf, "--dataset-id", "STUDY", "--output-directory", str(output),
    ]
    if save:
        command.append("--save-plot-data")
    if plot_type is not None:
        command += ["--plot-type", plot_type]
    if plot_type != "qQ":
        command += ["--min-lp", "2"]
    else:
        command += ["--resume"]
    run = subprocess.run(command, capture_output=True, text=True)
    assert run.returncode == 0, run.stdout + run.stderr
    assert "Pipeline complete" in run.stdout
    if plot_type in (None, "bOtH"):
        assert re.search(r"Missing P-value\s+: 1\b", run.stdout)
        assert re.search(r"Below minimum LP\s+: 1\b", run.stdout)
        assert re.search(r"Manhattan excluded\s+: 2\b", run.stdout)
        assert re.search(r"QQ ranked\s+: 4\b", run.stdout)
    qq = output / "STUDY_qq.pdf"
    for extension in ("pdf", "png", "svg"):
        assert (output / f"STUDY_manhattan.{extension}").is_file() == (plot_type != "qQ")
        assert (output / f"STUDY_qq.{extension}").is_file() == (plot_type != "ManHattan")
        assert not (output / f"STUDY_visualization.{extension}").exists()
    if plot_type == "qQ":
        assert "--manhattan-axis-line-width" not in next(output.glob("*_visualization.log")).read_text()
    assert not list(output.glob("*.csv")) and not list(output.glob("*.tsv"))
    qq_points = output / "STUDY_qq_points.csv.gz"
    manhattan_points = output / "STUDY_manhattan_points.csv.gz"
    assert qq_points.is_file() == (save and plot_type != "ManHattan")
    assert manhattan_points.is_file() == (save and plot_type != "qQ")
    if qq_points.exists():
        points = pd.read_csv(qq_points)
        assert points["rank"].tolist() == [1, 2, 3, 4]
        assert points.observed_lp.tolist() == [400, 2, 2, 0]
        assert points.expected_lp.tolist() == pytest.approx([-math.log10(i / 5) for i in range(1, 5)])
    if plot_type is None:
        qq.unlink()
        subprocess.run(command, check=True, capture_output=True, text=True)
        assert qq.read_bytes().startswith(b"%PDF-")


@pytest.mark.parametrize("lp,diagnostic", [
    ((".", "."), "No valid association LP values remain"),
    (("-1", "."), "QQ association LP values must be finite and nonnegative"),
])
def test_qq_rejects_invalid_or_all_missing_input(native_vcf, tmp_path, lp, diagnostic):
    import pysam

    with gzip.open(native_vcf, "rt") as handle:
        text = handle.read().replace("3.25:0.2", f"{lp[0]}:0.2").replace("20:0.3", f"{lp[1]}:0.3")
    raw = tmp_path / "bad_qq.vcf"
    raw.write_text(text)
    vcf = pysam.tabix_index(str(raw), preset="vcf")
    with pytest.raises(RuntimeError, match="QQ plot failed"):
        service.run_visualization(plot_args(tmp_path, vcf, plot_type="qq"))
    assert diagnostic in (tmp_path / "out" / "STUDY_visualization.log").read_text()
    assert not (tmp_path / "out" / "STUDY_qq_points.csv.gz").exists()


def test_qq_rejects_manhattan_filter_before_analysis(native_vcf, tmp_path):
    with pytest.raises(ValueError, match="Use --plot-type manhattan or both with --min-lp"):
        service.run_visualization(plot_args(tmp_path, native_vcf, plot_type="qq", min_lp=2))
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize(
    ("options", "message"),
    [
        (["--highlight-min-lp", "5"], "Use --highlight-terms with --highlight-min-lp"),
        (["--plot-type", "qq", "--point-size", "0.08"],
         "Use --plot-type manhattan or both with --point-size"),
        (["--consequence-info-field", "BCSQ"],
         "Use --highlight-terms with --consequence-info-field"),
        (["--plot-type", "qq", "--highlight-terms", "missense"],
         "Use --plot-type manhattan or both with --highlight-terms"),
        (["--plot-type", "qq", "--consequence-info-field", "BCSQ"],
         "Use --plot-type manhattan or both with --consequence-info-field"),
    ],
)
def test_consequence_cli_options_reject_invalid_combinations(options, message):
    args = build_parser().parse_args(options)
    with pytest.raises(ValueError, match=message):
        service.resolve_plot_inputs(args)


def test_exact_highlight_terms_use_full_vcf_and_are_case_insensitive(native_vcf, tmp_path):
    import pysam

    bcftools = os.environ.get("POSTGWAS_TEST_SPLIT_VEP_BCFTOOLS")
    if not bcftools:
        pytest.skip("A split-vep-enabled bcftools is required")
    with gzip.open(native_vcf, "rt") as handle:
        content = handle.read()
    content = content.replace(
        "#CHROM\t", '##INFO=<ID=BCSQ,Number=.,Type=String,Description="Format: Consequence|gene">\n#CHROM\t',
    ).replace("AS=5,5\t", "AS=5,5;BCSQ=intron&splice_region|GENE\t")
    content += "5\t400\t5_400_A_G\tA\tG\t.\tPASS\tBCSQ=synonymous|GENE\tLP:AF\t1:0.3\n"
    raw = tmp_path / "annotated.vcf"
    raw.write_text(content)
    vcf = pysam.tabix_index(str(raw), preset="vcf")
    config = tmp_path / "tools.yaml"
    config.write_text(yaml.safe_dump({
        "modules": {"visualization": {}},
        "resources": {"executables": {"bcftools": bcftools}},
    }))
    args = plot_args(tmp_path, vcf, run_config=str(config), highlight_terms=["INTRON", "synonymous"], highlight_min_lp=0)

    result = service.run_visualization(args)
    points = pd.read_csv(result["plot_data_csv"])
    assert points["coding"].tolist() == [True, False]
    assert "AVAILABLE CONSEQUENCE TERMS: intron, splice_region, synonymous" in Path(result["log"]).read_text()

    args.highlight_terms = ["intron_variant"]
    with pytest.raises(ValueError, match="intron_variant.*Available terms: intron, splice_region, synonymous"):
        service.resolve_plot_inputs(args)



def test_coding_highlight_preset_expands_only_observed_coding_terms():
    preset = load_configuration().modules.visualization.coding_preset_terms
    observed = ("intron", "missense", "splice_donor", "synonymous", "stop_retained")
    assert service._resolve_highlight_terms(["CoDiNg"], observed, preset, "BCSQ") == [
        "synonymous", "missense", "stop_retained",
    ]
    assert service._resolve_highlight_terms(
        ["coding", "Splice_Donor", "missense"], observed, preset, "BCSQ",
    ) == ["splice_donor", "missense", "synonymous", "stop_retained"]
    with pytest.raises(ValueError, match="coding preset.*Available terms: intron"):
        service._resolve_highlight_terms(["coding"], ("intron",), preset, "BCSQ")
    with pytest.raises(ValueError, match="absent.*splice_acceptor"):
        service._resolve_highlight_terms(["coding", "splice_acceptor"], observed, preset, "BCSQ")



def test_highlight_cutoff_uses_original_lp_and_point_size_only_changes_style(native_vcf, tmp_path):
    import pysam

    bcftools = os.environ.get("POSTGWAS_TEST_SPLIT_VEP_BCFTOOLS")
    if not bcftools:
        pytest.skip("A split-vep-enabled bcftools is required")
    with gzip.open(native_vcf, "rt") as source:
        content = source.read().split("#CHROM", 1)[0]
    raw = tmp_path / "threshold.vcf"
    raw.write_text(
        content
        + '##INFO=<ID=BCSQ,Number=.,Type=String,Description="Format: Consequence|gene">\n'
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSTUDY\n"
        + "".join(
            f"5\t{pos}\t.\tA\tG\t.\tPASS\tBCSQ=missense|GENE\tLP\t{lp}\n"
            for pos, lp in enumerate((4, 5, 5.1, 8, 400), start=100)
        )
    )
    vcf = pysam.tabix_index(str(raw), preset="vcf")
    config = tmp_path / "tools.yaml"
    config.write_text(yaml.safe_dump({
        "modules": {"visualization": {}},
        "resources": {"executables": {"bcftools": bcftools}},
    }))
    args = plot_args(tmp_path, vcf, run_config=str(config), highlight_terms=["missense"])
    result = service.run_visualization(args)
    defaults = pd.read_csv(result["plot_data_csv"])
    assert defaults["coding"].tolist() == [False, False, False, True, True]

    args.highlight_min_lp = 5
    result = service.run_visualization(args)
    custom = pd.read_csv(result["plot_data_csv"])
    assert custom["coding"].tolist() == [False, True, True, True, True]
    assert custom["raw_lp"].tolist() == pytest.approx([4, 5, 5.1, 8, 400])

    args.point_size = 0.08
    result = service.run_visualization(args)
    pd.testing.assert_frame_equal(pd.read_csv(result["plot_data_csv"]), custom)
    log = Path(result["log"]).read_text()
    assert "--manhattan-point-size=0.08" in log
    assert float(log.split("--manhattan-coding-point-size=", 1)[1].split()[0]) == pytest.approx(0.224)


def test_combined_input_filter_counts_are_labelled_without_guessing(monkeypatch, tmp_path):
    blocks = []
    monkeypatch.setattr(service, "print_screen_block", blocks.append)
    image = tmp_path / "STUDY_manhattan.png"
    service.print_visualization_results(
        {"plot_png": str(image)},
        {"input": 15, "manhattan": {
            "plotted": 5, "min_lp": 2, "min_af": 0.1, "max_lp": 10,
            "query_excluded": 7, "zero_total": 0, "lp_excluded": 0,
            "outside_chromosomes": 2, "above_ceiling": 1,
        }},
        tmp_path,
    )
    result = blocks[0]
    assert re.search(r"Manhattan excluded\s+: 10\b", result)
    assert re.search(r"Input cutoff or missing LP\s+: 7\b", result)
    assert re.search(r"Outside selected chromosomes\s+: 2\b", result)
    assert re.search(r"Above maximum LP\s+: 1\b", result)
    assert "AF > 0.1 and < 0.9" in result
    assert "Manhattan PNG" in result and image.name in result
    separators = {line.index(" : ") for line in result.splitlines() if " : " in line}
    assert len(separators) == 1



@pytest.mark.parametrize(("seconds", "expected"), [(12.34, "12.3 s"), (60, "1 m 00 s"), (64.6, "1 m 04 s")])
def test_pipeline_elapsed_uses_shared_stage_format(seconds, expected):
    from postgwas.core.ui.progress import format_elapsed_time

    assert format_elapsed_time(seconds) == expected
