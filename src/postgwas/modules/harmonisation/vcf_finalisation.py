"""Publish grouped scientific provenance and validated counts in final VCFs."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import polars as pl

from postgwas.core.dataframes import collect_streaming
from postgwas.core.input_validation import (
    capture_preflight_file_identities,
    publish_replacement_outputs,
)
from postgwas.core.io.artifacts import publish_artifact_set
from postgwas.core.processes import run_checked_command
from postgwas.core.variant_qc import length_changing_variant, single_base_variant
from postgwas.core.vcf import count_indexed_vcf_records, extract_vcf_table
from postgwas.modules.harmonisation.vcf_processing import _vcf_metadata_line


def _variants_in_target(vcf, table, dataset_id, config, bcftools, logger):
    alleles = {key: config["concordance_fields"][key] for key in ("REF", "ALT")}
    extract_vcf_table(
        vcf, table, dataset_id, alleles, bcftools, logger=logger,
        delimiter=config["table_delimiter"], io_buffer_bytes=config["io_buffer_bytes"],
        purpose="Reading target-build alleles for variant-type accounting",
    )
    frame = pl.scan_csv(
        table, separator=config["table_delimiter"],
        schema_overrides={allele: pl.String for allele in alleles},
    )
    return collect_streaming(frame.select(
        pl.len().alias("records"),
        single_base_variant(pl.col("REF"), pl.col("ALT")).sum().alias("snvs"),
        length_changing_variant(pl.col("REF"), pl.col("ALT")).sum().alias("indels"),
    )).row(0)


def _grouped_header(header, provenance_names, addition):
    metadata, column_header = header.rstrip("\n").rsplit("\n", 1)
    if not column_header.startswith("#CHROM\t"):
        raise ValueError("Cannot group PostGWAS metadata without a VCF column header.")
    existing, standard = [], []
    for line in metadata.splitlines():
        name = line.partition("=")[0].removeprefix("##")
        (existing if name in provenance_names else standard).append(line)
    keys = [line.partition("=")[0].removeprefix("##") for line in existing]
    if set(keys) != provenance_names or len(keys) != len(provenance_names):
        raise ValueError("Final VCF is missing or repeats configured PostGWAS provenance.")
    additional_keys = [line.partition("=")[0] for line in addition]
    if len(set(additional_keys)) != len(additional_keys) or set(additional_keys) & {
        line.partition("=")[0] for line in metadata.splitlines()
    }:
        raise ValueError("Final VCF metadata names overlap existing or proposed header keys.")
    return "\n".join([*standard, *existing, *addition, column_header]) + "\n"


def _qc_header_values(assessment, population, panel, reference_population, settings, missing):
    raw = assessment["raw"]
    population_total = population.get("total_records")
    if population_total is not None and population_total != raw["num_records"]:
        raise ValueError("Population-frequency and QC assessment record totals do not match.")
    percentages = settings["percentage_decimals"]

    def proportion(count, total):
        if not total:
            return f"{count:,} of {total:,} (percentage unavailable)"
        return f"{count:,} of {total:,} ({count / total:.{percentages}%})"

    def population_values(metric, decimals, scale):
        return " | ".join(
            f"{label}={values[metric] * scale:.{decimals}f}"
            for label, values in population.get("populations", {}).items()
            if values.get(metric) is not None
        ) or missing

    comparable = raw["af_comparable"]
    cutoff = assessment["af_difference_cutoff"]
    coverage = " | ".join(
        f"{label}: {proportion(values['usable_frequency_pairs'], population['total_records'])}"
        for label, values in population.get("populations", {}).items()
    ) or missing
    mismatch = (
        f"{proportion(raw['af_difference_above_cutoff'], comparable)} variants "
        f"compared with {panel} {reference_population} exceeded an absolute "
        f"ALT-allele frequency difference of {cutoff * 100:g} percentage points."
    )
    return {
        "reference_panel": panel,
        "reference_population": reference_population,
        "closest_population": population.get("closest_population") or population["status"],
        "population_af_correlation": population_values(
            "pearson_correlation", settings["correlation_decimals"], 1,
        ),
        "population_mean_af_difference_pp": population_values(
            "mean_absolute_difference", settings["difference_decimals"], 100,
        ),
        "pass_rules": " | ".join(
            f"{rule['label']}: {rule['criterion']}" for rule in assessment["rules"]
        ),
    }, {
        "population_af_coverage": coverage,
        "reference_af_mismatches": mismatch,
        "total_passed": proportion(assessment["qc_passed"]["num_records"], raw["num_records"]),
    }


def finalise_vcf_headers(
    *, paths, dataset_id, input_build, input_rows, input_snvs, adapter_rows, adapter_snvs,
    assessment, population, panel, reference_population, vcf_config, bcftools,
    threads, logger,
):
    """Validate both staged VCFs and indexes before replacing any output."""
    paths = {build: Path(path) for build, path in paths.items()}
    source = paths[input_build]
    previous = capture_preflight_file_identities(
        (artifact for path in paths.values() for artifact in (path, Path(f"{path}.tbi"))),
        label="VCF awaiting final publication",
    )
    settings = vcf_config["final_summary"]
    provenance_names = set(vcf_config["provenance"]["headers"].values())
    counts = {}
    pairs = []
    qc, qc_counts = _qc_header_values(
        assessment, population, panel, reference_population, settings,
        vcf_config["provenance"]["missing_value"],
    )
    raw = assessment["raw"]
    source_counts = (raw["num_records"], raw["num_snps"], raw.get("num_indels"))
    if source_counts[0] != assessment["qc_passed"]["num_records"] + assessment["excluded_total"]:
        raise ValueError("Final VCF QC counts do not reconcile.")
    if not (0 <= input_snvs <= input_rows and 0 <= adapter_snvs <= adapter_rows):
        raise ValueError("Final VCF input SNV counts do not reconcile with input rows.")
    with TemporaryDirectory(dir=source.parent) as directory:
        staging = Path(directory)
        for build, path in paths.items():
            if path.is_symlink() or path.parent != source.parent:
                raise ValueError(f"Cannot finalise an unexpected VCF output path: {path}")
            count = count_indexed_vcf_records(path, bcftools, logger=logger)
            measured, snvs, indels = source_counts if build == input_build else _variants_in_target(
                path, staging / vcf_config["temporary_table_suffix"].lstrip("."),
                dataset_id, vcf_config, bcftools, logger,
            )
            if measured != count or not 0 <= snvs <= count:
                raise ValueError(f"Final {build} VCF counts do not reconcile with its index.")
            stats = run_checked_command(
                [bcftools, "index", "-s", path],
                "Reading chromosome coverage from the final VCF index", logger=logger,
            )
            chromosomes = sum(int(line.split("\t")[-1]) > 0 for line in stats.splitlines())
            counts[build] = {"records": count, "snvs": snvs, "chromosomes": chromosomes}
            if indels is not None:
                if not 0 <= indels <= count - snvs:
                    raise ValueError(f"Final {build} VCF variant types do not reconcile.")
                counts[build].update(indels=indels, other=count - snvs - indels)

        count_fields = [
            _vcf_metadata_line(settings[key], value) for key, value in (
                ("input_variant_rows", input_rows), ("input_snv_rows", input_snvs),
                ("gwas2vcf_input_rows", adapter_rows), ("gwas2vcf_input_snv_rows", adapter_snvs),
            )
        ]
        for build, metrics in counts.items():
            suffix = build.lower()
            count_fields.extend([
                _vcf_metadata_line(settings["vcf_records"].format(build=suffix), metrics["records"]),
                _vcf_metadata_line(settings["vcf_snv_records"].format(build=suffix), metrics["snvs"]),
            ])

        for build, path in paths.items():
            index = Path(f"{path}.tbi")
            if not index.is_file() or index.is_symlink() or Path(f"{path}.csi").exists():
                raise ValueError(f"Cannot replace an unexpected companion index for {path}.")
            fields = list(count_fields)
            if build == input_build:
                fields = (
                    [_vcf_metadata_line(settings[key], value) for key, value in qc.items()]
                    + fields
                    + [_vcf_metadata_line(settings[key], value) for key, value in qc_counts.items()]
                )
            header = run_checked_command(
                [bcftools, "view", "--no-version", "-h", path],
                "Reading original VCF metadata for final grouping", logger=logger,
            )
            grouped = _grouped_header(header, provenance_names, fields)
            header_path = staging / f"{path.name}.header"
            header_path.write_text(grouped, encoding="utf-8")
            staged = staging / path.name
            staged_index = Path(f"{staged}.tbi")
            run_checked_command(
                [bcftools, "reheader", "-h", header_path, "-o", staged, path],
                "Grouping final PostGWAS VCF metadata", logger=logger,
                expected_outputs=[staged],
            )
            run_checked_command(
                [bcftools, "index", "--threads", str(threads), "-t", staged],
                "Indexing the final grouped VCF", logger=logger,
                expected_outputs=[staged_index],
            )
            observed = run_checked_command(
                [bcftools, "view", "--no-version", "-h", staged],
                "Checking the final grouped VCF header", logger=logger,
            )
            index_content = sha256(staged_index.read_bytes()).digest()
            if (
                observed.rstrip("\n") != grouped.rstrip("\n")
                or count_indexed_vcf_records(staged, bcftools, logger=logger, freshly_generated=True)
                != counts[build]["records"]
                or sha256(staged_index.read_bytes()).digest() != index_content
            ):
                raise ValueError(f"Staged {build} VCF failed header or record count validation.")
            pairs.extend([(staged, path), (staged_index, index)])
        with publish_replacement_outputs(previous):
            publish_artifact_set(pairs)
    return counts
