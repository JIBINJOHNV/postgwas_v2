"""Same-position multiallelic site classification shared by GWAS and VCF QC."""

from typing import Literal, get_args

import polars as pl

from postgwas.core.dataframes import collect_streaming


MultiallelicMode = Literal["off", "snp-only", "indel-only", "any"]
MULTIALLELIC_MODES = get_args(MultiallelicMode)
MULTIALLELIC_SITE_TYPES = ("snp-only", "indel-only", "mixed", "other")
MULTIALLELIC_CRITERION = "Three or more distinct alleles at the same chromosome and position"


def variant_type_expression(a: pl.Expr, b: pl.Expr) -> pl.Expr:
    """Classify sequence allele pairs at their current processing stage."""
    a, b = (
        allele.cast(pl.String, strict=False).str.strip_chars().str.to_uppercase()
        for allele in (a, b)
    )
    sequence = a.str.contains(r"^[ACGT]+$") & b.str.contains(r"^[ACGT]+$")
    return (
        pl.when(~sequence.fill_null(False)).then(pl.lit("nonstandard"))
        .when((a.str.len_chars() == 1) & (b.str.len_chars() == 1) & (a != b)).then(pl.lit("snp"))
        .when(a.str.len_chars() != b.str.len_chars()).then(pl.lit("indel"))
        .otherwise(pl.lit("other"))
    )


def classify_sites(rows: pl.LazyFrame, *, split_alt: bool = False) -> pl.LazyFrame:
    """Return multiallelic coordinates and their allele-pair class."""
    # Unpivot contributes both alleles of each original summary-statistics row.
    summaries = [] if split_alt else [(pl.len() // 2).alias("rows")]
    keys = ["chromosome", "position"]
    candidates = pl.struct(keys).is_duplicated()
    if split_alt:
        candidates |= pl.col("other").str.contains(",", literal=True)
    pairs = rows.filter(candidates)
    if split_alt:
        pairs = pairs.with_columns(pl.col("other").str.split(",")).explode("other").filter(
            pl.col("other").is_not_null() & (pl.col("other") != "."),
        ).with_columns(
            [
                pl.when(pl.col(allele).str.contains(r"^[ACGTNacgtn]+$"))
                .then(pl.col(allele).str.to_uppercase())
                .otherwise(pl.col(allele)).alias(allele)
                for allele in ("effect", "other")
            ],
        )
    pairs = pairs.with_columns(
        variant_type_expression(pl.col("effect"), pl.col("other")).alias("pair_type"),
    )
    allele_columns = ["effect", "other"]
    group_columns = [*keys, "pair_type"]
    # Polars 0.20 exposes melt in place of unpivot.
    if hasattr(pairs, "unpivot"):
        alleles = pairs.unpivot(on=allele_columns, index=group_columns, value_name="allele")
    else:
        alleles = pairs.melt(value_vars=allele_columns, id_vars=group_columns, value_name="allele")
    return (
        alleles
        .group_by(keys)
        .agg(
            pl.col("allele").n_unique().alias("alleles"),
            *summaries,
            (pl.col("pair_type") == "snp").all().alias("snp_only"),
            (pl.col("pair_type") == "indel").all().alias("indel_only"),
            pl.col("pair_type").is_in(["snp", "indel"]).all().alias("snp_or_indel"),
        )
        .filter(pl.col("alleles") >= 3)
        .with_columns(
            pl.when(pl.col("snp_only")).then(pl.lit("snp-only"))
            .when(pl.col("indel_only")).then(pl.lit("indel-only"))
            .when(pl.col("snp_or_indel")).then(pl.lit("mixed"))
            .otherwise(pl.lit("other")).alias("kind"),
        )
    )


def select_sites(loci: pl.LazyFrame, mode: MultiallelicMode) -> pl.LazyFrame:
    """Select the site classes covered by the requested policy."""
    if mode not in MULTIALLELIC_MODES:
        raise ValueError(f"Invalid multiallelic site mode: {mode!r}")
    return loci if mode == "any" else loci.filter(pl.col("kind") == mode)


def vcf_multiallelic_sites(frame: pl.LazyFrame, mode: MultiallelicMode) -> pl.DataFrame:
    """Use VCF CHROM/POS and REF/ALT, including ALT lists on single records."""
    pairs = frame.select(
        pl.col("CHROM").alias("chromosome"),
        pl.col("POS").cast(pl.Int64).alias("position"),
        pl.col("REF").alias("effect"),
        pl.col("ALT").alias("other"),
    )
    return collect_streaming(select_sites(classify_sites(pairs, split_alt=True), mode))
