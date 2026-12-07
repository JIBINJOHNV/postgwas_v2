"""Allele-resolved frequency estimation and reference QC for PRED-LD."""

from dataclasses import dataclass
from decimal import Decimal
from math import ulp
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from typing import Mapping

import polars as pl

from postgwas.config.models.modules.imputation import ImputationPalindromicAction
from postgwas.modules.harmonisation.shared.variant_columns import (
    palindromic_snp_expression,
)


@dataclass(frozen=True)
class SignedFrequencyReference:
    paths: Mapping[str, Path]
    column: str
    population: str
    maximum_difference: float
    bcftools: str
    source: str
    genome_build: str
    handoff_file: str
    handoff_af_column: str


def signed_donor_links(
    linked: pl.DataFrame, targets: pl.DataFrame,
) -> pl.DataFrame:
    """Verify TOP-LD REF-to-REF signs for the actual counted alleles."""
    target_rows = targets.select(
        pl.col("snp").alias("rsID2"), pl.col("pos").alias("target_pos"),
        pl.col("A1").alias("target_alt"), pl.col("A2").alias("target_ref"),
    )
    links = linked.join(target_rows, on="rsID2", how="inner", validate="m:1")
    expected_donor = pl.concat_str(
        pl.col("pos1").cast(pl.Int64).cast(pl.String),
        "REF1", "ALT1", separator=":",
    )
    expected_target = pl.concat_str(
        pl.col("pos2").cast(pl.Int64).cast(pl.String),
        "REF2", "ALT2", separator=":",
    )
    donor_direct = (
        (pl.col("donor_alt") == pl.col("ALT1"))
        & (pl.col("donor_ref") == pl.col("REF1"))
    )
    donor_swap = (
        (pl.col("donor_alt") == pl.col("REF1"))
        & (pl.col("donor_ref") == pl.col("ALT1"))
    )
    target_direct = (
        (pl.col("target_alt") == pl.col("ALT2"))
        & (pl.col("target_ref") == pl.col("REF2"))
    )
    target_swap = (
        (pl.col("target_alt") == pl.col("REF2"))
        & (pl.col("target_ref") == pl.col("ALT2"))
    )
    verified = (
        (pl.col("pos1") == pl.col("donor_pos"))
        & (pl.col("pos2") == pl.col("target_pos"))
        & (pl.col("Uniq_ID_1") == expected_donor)
        & (pl.col("Uniq_ID_2") == expected_target)
        & (pl.col("REF1") != pl.col("ALT1"))
        & (pl.col("REF2") != pl.col("ALT2"))
        & (donor_direct | donor_swap)
        & (target_direct | target_swap)
    ).fill_null(False)
    # Conflicting or repeated evidence for one pair must not weight a donor twice.
    verified = verified & (verified.sum().over("rsID1", "rsID2") == 1)
    valid = verified & (
        pl.col("+/-corr").is_in(["+", "-"]) & pl.col("AF").is_between(0.0, 1.0)
    ).fill_null(False)
    negative = (pl.col("+/-corr") == "-") ^ donor_swap ^ target_swap
    return links.with_columns(
        verified.alias("ld_pair_verified"),
        (verified & pl.col("+/-corr").is_in(["+", "-"]).fill_null(False))
        .alias("ld_sign_verified"),
        valid.alias("af_usable_link"),
        pl.when(valid).then(negative).alias("af_negative_link"),
        pl.when(valid).then(
            pl.when(negative).then(1 - pl.col("AF")).otherwise(pl.col("AF"))
        ).alias("af_aligned_donor"),
    )


def add_reference_frequency_qc(
    variants: pl.DataFrame, chromosome: str, reference: SignedFrequencyReference,
    *, palindromic_action: ImputationPalindromicAction, palindromic_maf_cutoff: float,
) -> pl.DataFrame:
    """Compare target ALT frequencies using exact, biallelic variant keys."""
    requested = {
        (int(pos), ref, alt)
        for pos, ref, alt in variants.select("pos", "A2", "A1").iter_rows()
    }
    frequencies: dict[tuple[int, str, str], float] = {}
    conflicting = set()
    if requested:
        with TemporaryDirectory(prefix="postgwas-imputation-af-") as staging:
            regions = Path(staging) / "positions.tsv"
            regions.write_text(
                "".join(f"{chromosome}\t{pos}\n" for pos in sorted({
                    key[0] for key in requested
                })),
                encoding="utf-8",
            )
            command = [
                reference.bcftools, "query", "-T", str(regions), "-r", chromosome, "-f",
                rf"%POS\t%REF\t%ALT\t%INFO/{reference.column}\n",
                str(reference.paths[chromosome]),
            ]
            result = subprocess.run(command, text=True, capture_output=True, check=False)
            if result.returncode:
                raise ValueError(
                    f"Cannot read {reference.paths[chromosome]}: {result.stderr.strip()}"
                )
            for line in result.stdout.splitlines():
                position, ref, alternates, values = line.split("\t")
                if values == ".":
                    continue
                for alt, value in zip(alternates.split(","), values.split(","), strict=True):
                    key = (int(position), ref, alt)
                    if key not in requested or value == ".":
                        continue
                    af = float(value)
                    if not 0 <= af <= 1:
                        conflicting.add(key)
                    elif key in frequencies and frequencies[key] != af:
                        conflicting.add(key)
                    else:
                        frequencies[key] = af
    values = []
    for pos, ref, alt in variants.select("pos", "A2", "A1").iter_rows():
        key = (int(pos), ref, alt)
        values.append(None if key in conflicting else frequencies.get(key))
    variants = variants.with_columns(
        pl.Series("af_reference", values, dtype=pl.Float64),
        pl.lit(reference.source).alias("af_reference_source"),
        pl.lit(reference.population).alias("af_reference_population"),
        pl.lit(reference.column).alias("af_reference_info_tag"),
        pl.lit(reference.genome_build).alias("af_genome_build"),
    ).with_columns(
        (pl.col("AF") - pl.col("af_reference")).abs().alias("af_reference_difference"),
    )
    variants = variants.with_columns(
        pl.when(pl.col("AF").is_null()).then(pl.lit("estimate_unavailable"))
        .when(pl.col("af_reference").is_null()).then(pl.lit("reference_unavailable"))
        # One unit of roundoff on [0, 1] keeps a nominal cutoff tie inclusive.
        .when(pl.col("af_reference_difference") > reference.maximum_difference + ulp(1.0))
        .then(pl.lit("discordant")).otherwise(pl.lit("concordant")).alias("af_qc"),
    )
    # MAF > cutoff is equivalent to an open AF interval. Form the complement
    # in decimal so the configured 0.42 cutoff gives an upper bound of 0.58.
    upper_af = float(1 - Decimal(str(palindromic_maf_cutoff)))
    exclude_palindromic = (
        pl.lit(palindromic_action == "exclude")
        & palindromic_snp_expression(pl.col("A1"), pl.col("A2"))
        & pl.col("AF").is_between(
            palindromic_maf_cutoff, upper_af, closed="none",
        )
    )
    return variants.with_columns(
        pl.when(pl.col("AF").is_null()).then(pl.lit("estimate_unavailable"))
        .when(pl.col("af_association_ld_unverified")).then(pl.lit("association_ld_unverified"))
        .when(pl.col("af_qc") == "discordant").then(pl.lit("reference_discordant"))
        .when(exclude_palindromic).then(pl.lit("palindromic_maf_above_cutoff"))
        .otherwise(pl.lit("eligible")).alias("af_harmonisation_handoff"),
    )
