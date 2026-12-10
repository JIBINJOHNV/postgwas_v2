"""Native VCF finalisation keeps both builds readable and the records intact."""

from pathlib import Path
import shutil
import subprocess

import pytest

from postgwas.config import load_configuration
from postgwas.core import vcf as vcf_io
from postgwas.core.input_validation import InputValidationSession
from postgwas.modules.harmonisation import vcf_finalisation
from postgwas.modules.harmonisation.vcf_processing import _render_provenance_headers
from postgwas.modules.qc_summary.service import run_qc_assessment


def _bcftools(*arguments, **kwargs):
    return subprocess.run(["bcftools", *arguments], check=True, text=True, **kwargs)


@pytest.mark.skipif(not shutil.which("bcftools"), reason="bcftools is required")
@pytest.mark.parametrize("fail_index", [False, True])
def test_finalise_two_builds_with_native_bcftools(tmp_path, monkeypatch, fail_index):
    modules = load_configuration().modules
    config = modules.harmonisation.vcf_processing.model_dump()
    regular = [
        "##fileformat=VCFv4.2",
        "##genome_build=GRCh37",
        "##contig=<ID=1,length=1000000>",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Study ALT frequency">',
        '##INFO=<ID=EUR,Number=A,Type=Float,Description="Reference ALT frequency">',
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Study ALT frequency">',
        '##FORMAT=<ID=SI,Number=A,Type=Float,Description="Imputation quality">',
        '##FORMAT=<ID=LP,Number=A,Type=Float,Description="Minus log10 P">',
        '##FORMAT=<ID=NEF,Number=A,Type=Integer,Description="Effective sample size">',
    ]
    columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tstudy"
    record1 = "1\t100\t.\tA\tG\t.\tPASS\tAF=0.2;EUR=0.21\tAF:SI:LP:NEF\t0.2:0.9:8:1000"
    record2 = "1\t101\t.\tA\tT\t.\tPASS\tAF=0.5;EUR=0.8\tAF:SI:LP:NEF\t0.5:0.9:8:1000"
    paths = {}
    before = {}
    for build, records in (("GRCh37", [record1, record2]), ("GRCh38", [record1.replace("\tA\tG\t", "\tA\tGG\t")])):
        provenance = _render_provenance_headers(
            {"dataset_id": "study"}, vcf_config=config, input_build="GRCh37",
            output_build=build, merge_group="input_build",
        )
        header = [line if not line.startswith("##genome_build=") else f"##genome_build={build}" for line in regular]
        path = paths[build] = tmp_path / f"{build}.vcf.gz"
        contents = "\n".join([header[0], *provenance, *header[1:], columns, *records]) + "\n"
        _bcftools("view", "--no-version", "-Oz", "-o", path, "-", input=contents)
        _bcftools("index", "-t", path)
        before[build] = _bcftools("view", "-H", "-r", "1", path, capture_output=True).stdout
    qc = modules.qc_summary
    qc = qc.model_copy(update={"rules": qc.rules.model_copy(update={"maximum_af_difference": 0.15})})
    assessment = run_qc_assessment(
        vcf_path=paths["GRCh37"], output_directory=tmp_path, dataset_id="study",
        external_af_name="EUR", configuration=qc, bcftools_bin="bcftools",
        genome_build_header=config["genome_build_header"],
        supported_genome_builds=tuple(config["target_builds"]), threads=1,
    )
    assert assessment["raw"]["af_difference_above_cutoff"] == assessment["excluded_total"] == 1
    html = Path(assessment["reports"]["html"]).read_text(encoding="utf-8")
    assert "2 input = 1 passing QC rules + 1 flagged by QC rules" in html
    assert "It leaves the input VCF unchanged." in html
    assert '<details><summary>Counts by reason</summary>' in html
    assert "virtual" not in html.casefold()
    for section_id in ("overview", "rules", "comparison", "input", "settings", "outputs"):
        assert f'href="#{section_id}"' in html
        assert html.count(f'id="{section_id}"') == 1
    if fail_index:
        original = vcf_finalisation.run_checked_command

        def fail_target_index(arguments, *args, **kwargs):
            if arguments[1:3] == ["index", "--threads"] and Path(arguments[-1]).name == paths["GRCh38"].name:
                raise RuntimeError("test index failure")
            return original(arguments, *args, **kwargs)

        monkeypatch.setattr(vcf_finalisation, "run_checked_command", fail_target_index)

    arguments = dict(
        paths=paths, dataset_id="study", input_build="GRCh37",
        input_rows=5, input_snvs=4, adapter_rows=3, adapter_snvs=2,
        assessment=assessment,
        population={"status": "inconclusive", "total_records": 2, "populations": {
            "X1": {"usable_frequency_pairs": 2, "pearson_correlation": 0.8, "mean_absolute_difference": 0.1},
            "X2": {"usable_frequency_pairs": 1, "pearson_correlation": None, "mean_absolute_difference": None},
        }},
        panel="TEST_PANEL", reference_population="EUR", vcf_config=config,
        bcftools="bcftools", threads=1, logger=None,
    )
    if fail_index:
        snapshots = {path: path.read_bytes() for vcf in paths.values() for path in (vcf, Path(f"{vcf}.tbi"))}
        with pytest.raises(RuntimeError, match="test index failure"):
            vcf_finalisation.finalise_vcf_headers(**arguments)
        assert all(path.read_bytes() == data for path, data in snapshots.items())
        return

    validate = vcf_io.validate_once

    def validate_existing_inputs(paths, contract, operation, **kwargs):
        paths = tuple(paths)
        if contract.get("arguments") == ("index", "-n") and Path(paths[0]).parent != tmp_path:
            pytest.fail("A newly generated staged VCF was sent through input-validation reuse")
        return validate(paths, contract, operation, **kwargs)

    monkeypatch.setattr(vcf_io, "validate_once", validate_existing_inputs)
    with InputValidationSession():
        original_header = vcf_io.read_vcf_header(paths["GRCh37"], "bcftools")
        final = vcf_finalisation.finalise_vcf_headers(**arguments)
        published_header = vcf_io.read_vcf_header(paths["GRCh37"], "bcftools")
        assert "##postgwas_vcf_records_grch37=" not in original_header
        assert '##postgwas_vcf_records_grch37="2"' in published_header
        assert vcf_io.count_indexed_vcf_records(paths["GRCh37"], "bcftools") == 2
    assert final == {
        "GRCh37": {"records": 2, "snvs": 2, "chromosomes": 1, "indels": 0, "other": 0},
        "GRCh38": {"records": 1, "snvs": 0, "chromosomes": 1, "indels": 1, "other": 0},
    }
    for build, path in paths.items():
        lines = _bcftools("view", "--no-version", "-h", path, capture_output=True).stdout.splitlines()
        start = next(i for i, line in enumerate(lines) if line.startswith("##postgwas_"))
        assert all(line.startswith("##postgwas_") for line in lines[start:-1])
        assert lines[-1].startswith("#CHROM\t")
        assert '##postgwas_vcf_snv_records_grch38="0"' in lines
        assert '##postgwas_vcf_records_grch37="2"' in lines
        assert '##postgwas_input_snv_rows="4"' in lines
        assert _bcftools("view", "-H", "-r", "1", path, capture_output=True).stdout == before[build]
        if build == "GRCh37":
            assert '##postgwas_qc_closest_population="inconclusive"' in lines
            assert '##postgwas_qc_population_af_coverage="X1: 2 of 2 (100.00%) | X2: 1 of 2 (50.00%)"' in lines
            assert any("15 percentage points" in line for line in lines if "mismatches=" in line)
            assert lines[-2] == '##postgwas_qc_total_passed="1 of 2 (50.00%)"'
        else:
            assert not any(line.startswith("##postgwas_qc_") for line in lines)


@pytest.mark.parametrize("fail_query", [False, True])
def test_vcf_projection_publishes_only_complete_output(tmp_path, monkeypatch, fail_query):
    source = tmp_path / "study.vcf.gz"
    source.write_bytes(b"source")
    destination = tmp_path / "projection.tsv"
    destination.write_bytes(b"previous output\n")

    def query(_arguments, _purpose, *, stdout_path, append_stdout, **_kwargs):
        assert append_stdout
        assert stdout_path.read_bytes() == b"CHROM\tPOS\n"
        with stdout_path.open("ab") as handle:
            handle.write(b"1\t100\n")
        if fail_query:
            raise vcf_io.VcfQueryError("query failed after writing data")

    monkeypatch.setattr(vcf_io, "run_checked_command", query)

    def extract():
        return vcf_io.extract_vcf_table(
            source, destination, "study", {"CHROM": "%CHROM", "POS": "%POS"},
            "bcftools", delimiter="\t", io_buffer_bytes=128, validated_sample="study",
        )

    if fail_query:
        with pytest.raises(vcf_io.VcfQueryError, match="query failed"):
            extract()
        assert destination.read_bytes() == b"previous output\n"
    else:
        assert extract() == str(destination)
        assert destination.read_bytes() == b"CHROM\tPOS\n1\t100\n"
    assert set(tmp_path.iterdir()) == {source, destination}


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("minimum_lp", [None, 6.0])
@pytest.mark.parametrize("missing_pvalue_action", ["remove", "keep"])
def test_qc_optional_bounds_and_mhc_override(tmp_path, build, minimum_lp, missing_pvalue_action):
    from postgwas.modules.qc_summary.assessment import assess_variant_table

    qc = load_configuration(cli_overrides={
        "modules.qc_summary.rules.minimum_neglog10_p": minimum_lp,
        "modules.qc_summary.rules.maximum_neglog10_p": 8.0,
        "modules.qc_summary.rules.maf_max": 0.43,
        "modules.qc_summary.rules.missing_pvalue_action": missing_pvalue_action,
        "modules.qc_summary.rules.remove_mhc": True,
        "modules.qc_summary.rules.mhc_region_override.chromosome": "chr6",
        "modules.qc_summary.rules.mhc_region_override.start": 100,
        "modules.qc_summary.rules.mhc_region_override.end": 102,
    }).modules.qc_summary
    table = tmp_path / "qc.tsv"
    rows = [
        ("6", 99, "0.57", "6"),
        ("6", 100, "0.43", "8"),
        ("6", 102, "0.5", "9"),
        ("6", 103, "0.2", "5"),
        ("1", 100, "0.2", "."),
        ("1", 101, "0.005", "8"),
        ("1", 102, "0.995", "8"),
    ]
    table.write_text(
        "CHROM\tPOS\tREF\tALT\tINFO_AF\tINFO_EXTERNAL_AF\tFORMAT_AF\t"
        "FORMAT_SI\tFORMAT_LP\tFORMAT_NEF\n"
        + "".join(
            f"{chrom}\t{pos}\tA\tG\t{af}\t{af}\t{af}\t0.9\t{lp}\t1000\n"
            for chrom, pos, af, lp in rows
        ),
        encoding="utf-8",
    )
    assessment = assess_variant_table(
        table, qc, build, qc.reference_af_column, qc.vcf_fields.model_dump(),
        delimiter=qc.table.delimiter, null_values=qc.table.null_values,
    )
    rules = {
        rule["key"]: {item["key"]: item["matched_raw"] for item in rule["details"]}
        for rule in assessment["rules"]
    }
    expected_lp = {"missing": 1, "above_maximum": 1}
    if minimum_lp is not None:
        expected_lp["below_minimum"] = 1
    assert rules["significance"] == expected_lp
    assert rules["allele_frequency"]["above_maf_maximum"] == 1
    assert rules["allele_frequency"]["below_minimum"] == 1
    assert rules["allele_frequency"]["above_maximum"] == 1
    assert rules["mhc_region"]["inside_region"] == 2
    expected_passed = 2 if minimum_lp is None else 1
    if missing_pvalue_action == "keep":
        expected_passed += 1
    assert assessment["qc_passed"]["num_records"] == expected_passed


@pytest.mark.parametrize(("overrides", "message"), [
    ({"minimum_neglog10_p": 8, "maximum_neglog10_p": 6}, "--maximum-neglog10-p"),
    ({"maf_min": 0.1, "maf_max": 0.05}, "--maximum-maf"),
    ({"maf_max": 0.51}, "maf_max"),
    ({"maximum_neglog10_p": -1}, "maximum_neglog10_p"),
    ({"mhc_region_override.start": 100}, "--remove-mhc"),
    ({"remove_mhc": True, "mhc_region_override.start": 102,
      "mhc_region_override.end": 100}, "end must be greater than start"),
])
def test_qc_optional_bounds_reject_invalid_configuration(overrides, message):
    from postgwas.core.errors import ConfigurationError

    with pytest.raises(ConfigurationError, match=message):
        load_configuration(cli_overrides={
            f"modules.qc_summary.rules.{key}": value for key, value in overrides.items()
        })


def test_qc_optional_policy_defaults():
    modules = load_configuration().modules
    assert modules.qc_summary.rules.maximum_neglog10_p is None
    assert modules.qc_summary.rules.maf_max is None
    assert not modules.qc_summary.rules.remove_mhc
    assert not modules.filtering.remove_mhc


@pytest.mark.parametrize(("maximum", "expected_passed"), [(None, 2), (1.05, 1)])
def test_qc_upper_info_cutoff_is_opt_in(tmp_path, maximum, expected_passed):
    from postgwas.modules.qc_summary.assessment import assess_variant_table
    from postgwas.modules.qc_summary.reporting import render_qc_summary_html

    modules = load_configuration().modules
    assert modules.filtering.info_max is modules.qc_summary.rules.info_max is None
    qc = modules.qc_summary
    if maximum is not None:
        qc = load_configuration(cli_overrides={
            "modules.qc_summary.rules.info_max": maximum,
        }).modules.qc_summary

    table = tmp_path / "scores.tsv"
    table.write_text(
        "CHROM\tPOS\tREF\tALT\tINFO_AF\tINFO_EXTERNAL_AF\tFORMAT_AF\t"
        "FORMAT_SI\tFORMAT_LP\tFORMAT_NEF\n"
        + "".join(
            f"1\t{position}\tA\tG\t0.2\t0.2\t0.2\t{score}\t8\t1000\n"
            for position, score in enumerate(("0.6", ".", "1.05", "1.1"), 1)
        ),
        encoding="utf-8",
    )
    assessment = assess_variant_table(
        table, qc, "GRCh37", qc.reference_af_column, qc.vcf_fields.model_dump(),
        delimiter=qc.table.delimiter, null_values=qc.table.null_values,
    )
    rule = next(item for item in assessment["rules"] if item["key"] == "imputation_quality")
    details = {item["key"]: item["matched_raw"] for item in rule["details"]}
    expected_details = {"missing": 1, "below_minimum": 1}
    if maximum is not None:
        expected_details["above_maximum"] = 1
    assert details == expected_details
    assert assessment["qc_passed"]["num_records"] == expected_passed
    upper_plan = [item for item in assessment["decision_plan"]
                  if item["label"].startswith("Imputation quality above")]
    assert bool(upper_plan) is (maximum is not None)
    assert ("above the maximum" in render_qc_summary_html(assessment)) is (maximum is not None)


@pytest.mark.skipif(not shutil.which("bcftools"), reason="bcftools is required")
@pytest.mark.parametrize("index_option", ["--tbi", "--csi"])
def test_indexed_vcf_report_distinguishes_retained_chromosomes_from_header(
    tmp_path, index_option,
):
    from postgwas.core.validation_reporting import render_file_validation

    config = load_configuration()
    formatter = config.modules.formatting
    required = vcf_io.required_vcf_query_tags(formatter.vcf_fields.root.values())
    fields = [
        f'##{category}=<ID={tag},Number=1,Type=Float,Description="Fixture field">'
        for category, tag in (field.split("/", 1) for field in required)
    ]
    path = tmp_path / "study.vcf.gz"
    contents = "\n".join([
        "##fileformat=VCFv4.2",
        "##genome_build=GRCh38",
        '##postgwas_version="fixture"',
        '##postgwas_dataset_id="study"',
        '##postgwas_vcf_status="complete"',
        *[f"##contig=<ID={chromosome},length=1000>" for chromosome in (1, 2, 3)],
        *fields,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tstudy",
        "1\t10\t.\tA\tC\t.\tPASS\t.\t.\t.",
        "3\t10\t.\tG\tT\t.\tPASS\t.\t.\t.",
        "3\t20\t.\tA\tC\t.\tPASS\t.\t.\t.",
        "",
    ])
    _bcftools("view", "-Oz", "-o", path, "-", input=contents)
    _bcftools("index", index_option, path)
    with InputValidationSession() as session:
        evidence = vcf_io.validate_harmonised_indexed_vcf(path, "study", "bcftools", formatter)
        assert evidence["indexed"].variant_count == 3
        assert evidence["indexed"].contigs == ("1", "2", "3")
        stats, = [
            item.metrics["vcf_contig_record_counts"] for item in session.records
            if "vcf_contig_record_counts" in item.metrics
        ]
        assert stats == {"1": 1, "3": 2}
        screen = " ".join(render_file_validation(session.records, config).split())
        assert "Chromosome count (index) : 2" in screen
        assert "Chromosomes with variants : 1, 3" in screen
        assert "Contigs declared in VCF header : 1–3" in screen


@pytest.mark.skipif(not shutil.which("bcftools"), reason="bcftools is required")
@pytest.mark.parametrize(
    ("selection", "published"),
    [("GRCh37", {"GRCh37"}), ("GRCh38", {"GRCh38"}), ("both", {"GRCh37", "GRCh38"})],
)
def test_unannotated_build_publication_with_native_bcftools(tmp_path, selection, published):
    from postgwas.modules.harmonisation import vcf_processing
    from postgwas.modules.harmonisation.policies import default_policies
    from postgwas.modules.harmonisation.service import _resolved_harmonisation_outputs

    requires_conversion = "GRCh38" in published
    if not shutil.which("tabix"):
        pytest.skip("tabix is required")
    if requires_conversion and "liftover" not in _bcftools("plugin", "-l", capture_output=True).stdout.splitlines():
        pytest.skip("bcftools liftover plugin is required")
    config = load_configuration().modules.harmonisation
    layout = dict(config.output_layout.root)
    vcf_config = config.vcf_processing.model_dump()
    values = dict(dataset_id="study", chromosome="1", build="GRCh37", target_build="GRCh38")
    raw = tmp_path / layout["chromosome_raw_vcf"].format(**values)
    fasta = tmp_path / "source.fa"
    target = tmp_path / "target.fa"
    chain = tmp_path / "source_to_target.chain"
    fasta.write_text(">1\n" + "A" * 20 + "\n")
    if requires_conversion:
        target.write_text(">1\n" + "AAAAG" + "A" * 15 + "\n")
        chain.write_text("chain 1 1 20 + 0 20 1 20 + 0 20 1\n20\n\n")
    columns = ("AF", "AFR", "EAS", "EUR", "SAS")
    info = [f'##INFO=<ID={tag},Number=A,Type=Float,Description="ALT frequency">' for tag in columns]
    formats = [
        f'##FORMAT=<ID={tag},Number=A,Type=Float,Description="Statistic">'
        for tag in ("AF", "ES", "SE", "EZ", "LP")
    ]
    variant = "1\t5\trs1\tA\tG\t.\tPASS\t" + ";".join(f"{tag}=0.2" for tag in columns)
    vcf = "\n".join([
        "##fileformat=VCFv4.2", "##contig=<ID=1,length=20>", *info, *formats,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tstudy",
        variant + "\tAF:ES:SE:EZ:LP\t0.2:0.4:0.2:2:1.34", "",
    ])
    _bcftools("view", "-Oz", "-o", raw, "-", input=vcf)
    _bcftools("index", "-t", raw)
    policies = default_policies().with_overrides({
        "vcf.consequence_annotation_enabled": False,
        "vcf.output_builds": selection,
    })
    executables = {name: shutil.which(name) for name in ("bash", "bcftools", "tabix")}
    vcf_processing.annotate_and_liftover_vcf(
        str(tmp_path), "study", "1", str(raw), str(raw), str(fasta),
        str(target), None, str(chain), "GRCh37", 1, layout, executables,
        vcf_config, policies=policies,
    )
    transcript = (tmp_path / layout["bcftools_transcript"].format(**values)).read_text()
    assert "STEP3_CSQ" not in transcript
    assert ("STEP4_LIFTOVER" in transcript) is requires_conversion

    merged = vcf_processing.concat_vcfs_by_build(
        str(tmp_path), "study", "GRCh37", ["1"], 1, layout, executables,
        vcf_config, policies=policies,
    )
    outputs = _resolved_harmonisation_outputs(
        tmp_path, "study", "GRCh37", layout, vcf_config, policies=policies,
    )
    assert set(outputs) == published | {"gwas2vcf"}
    for build in ("GRCh37", "GRCh38"):
        final = tmp_path / layout["merged_build_vcf"].format(dataset_id="study", build=build)
        assert final.is_file() is (build in published)
        if build not in published:
            continue
        header = _bcftools("view", "-h", final, capture_output=True).stdout
        assert f"##genome_build={build}" in header
        assert "BCSQ" not in header
        assert Path(f"{final}.tbi").is_file()
        row = _bcftools(
            "query", "-f", "%REF\t%ALT[\t%AF\t%ES\t%EZ]\n", final, capture_output=True,
        ).stdout.strip().split("\t")
        assert row[:2] == (["A", "G"] if build == "GRCh37" else ["G", "A"])
        assert [float(value) for value in row[2:]] == pytest.approx(
            [0.2, 0.4, 2.0] if build == "GRCh37" else [0.8, -0.4, -2.0]
        )
    if "GRCh37" not in published:
        assert Path(merged["grch37"]) == tmp_path / layout["merged_qc_vcf"].format(**values)
