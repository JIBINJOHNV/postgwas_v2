"""Prepare a coordinate-only annotation for the BCFtools filter streams."""

import shlex
from pathlib import Path

import polars as pl
import pysam

from postgwas.core.multiallelic import MultiallelicMode, vcf_multiallelic_sites
from postgwas.core.polars_runtime import run_in_bounded_polars_process


_VCF_ALLELE_COLUMNS = ("CHROM", "POS", "REF", "ALT")


def _select_projected_sites(projection: Path, mode: MultiallelicMode) -> pl.DataFrame:
    return vcf_multiallelic_sites(pl.scan_csv(
        projection, separator="\t", has_header=False,
        new_columns=list(_VCF_ALLELE_COLUMNS), infer_schema_length=0,
    ), mode)


def prepare_site_annotation(
    input_vcf: Path,
    directory: Path,
    mode: MultiallelicMode,
    tag: str,
    bcftools: str,
    tabix: str,
    threads: int,
    run_cmd,
    log,
) -> list[str]:
    """Return a BCFtools reader command that marks the selected VCF positions."""
    projection = directory / "alleles.tsv"
    query_format = "\t".join(f"%{column}" for column in _VCF_ALLELE_COLUMNS) + "\n"
    command = [bcftools, "query", "-f", query_format, "-o", str(projection), str(input_vcf)]
    log(shlex.join(command))
    run_cmd(command)
    sites = run_in_bounded_polars_process(
        _select_projected_sites, projection, mode, threads=threads,
    ) if projection.stat().st_size else None
    selected_count = 0 if sites is None else sites.height
    log(f"Multiallelic policy {mode} selected {selected_count:,} sites.")
    if not selected_count:
        return []

    targets = directory / "excluded_sites.tsv"
    sites.select(
        "chromosome", "position", pl.lit(1).alias(tag), pl.col("position").alias("site_pos"),
    ).sort("chromosome", "position").write_csv(
        targets, separator="\t", include_header=False,
    )
    compressed = targets.with_suffix(".tsv.gz")
    pysam.tabix_compress(str(targets), str(compressed))
    command = [tabix, "-s", "1", "-b", "2", "-e", "2", str(compressed)]
    log(shlex.join(command))
    run_cmd(command)
    header = directory / "site_annotation.hdr"
    header.write_text(
        f'##INFO=<ID={tag},Number=1,Type=Integer,Description="Selected multiallelic site">\n',
        encoding="utf-8",
    )
    return [
        bcftools, "annotate", "--no-version", "-Ou", "-a", str(compressed),
        "-h", str(header), "-c", f"CHROM,POS,INFO/{tag},~SITE_POS",
        # Annotation candidates can overlap an indel whose POS is elsewhere.
        "-i", "POS={SITE_POS}", "-k", str(input_vcf),
    ]
