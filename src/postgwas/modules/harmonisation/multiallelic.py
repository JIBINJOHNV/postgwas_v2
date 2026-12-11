"""Classify multiallelic loci from reported GWAS allele pairs."""

import polars as pl

from .pvalue_stage_counts import variant_type_expression

MULTIALLELIC_SITE_TYPES = ("snp-only", "indel-only", "mixed", "other")


def multiallelic_removal(frame, chromosome, position, effect, other, mode):
    """Return a row mask and site/row counts, preserving input order.

    Only repeated coordinates can have more than two reported alleles.
    Distinct sequences are counted exactly as validated, without reference
    lookups, inferred strand equivalence or indel normalization.
    """
    counts = {kind: dict.fromkeys(("sites", "rows", "removed_rows"), 0)
              for kind in MULTIALLELIC_SITE_TYPES}
    if frame.is_empty():
        return pl.lit(False), counts

    coordinates = [chromosome, position]
    # Short temporary names live only in the projected frame.
    rows = frame.select(
        pl.col(chromosome).alias("chromosome"), pl.col(position).alias("position"),
        pl.col(effect).alias("effect"), pl.col(other).alias("other"),
    )
    keys = ["chromosome", "position"]
    repeated = rows.filter(pl.struct(keys).is_duplicated())
    if repeated.is_empty():
        return pl.lit(False), counts
    loci = (
        repeated.with_columns(variant_type_expression("effect", "other").alias("pair_type"))
        .group_by(keys)
        .agg(
            pl.concat_list("effect", "other").explode().n_unique().alias("alleles"),
            pl.len().alias("rows"),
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
    for kind, n_sites, n_rows in loci.group_by("kind").agg(pl.len(), pl.col("rows").sum()).iter_rows():
        counts[kind] = {
            "sites": n_sites, "rows": n_rows,
            "removed_rows": n_rows if mode in ("any", kind) else 0,
        }

    selected = loci if mode == "any" else loci.filter(pl.col("kind") == mode)
    if selected.is_empty():
        return pl.lit(False), counts
    selected_keys = selected.select(
        pl.struct([pl.col(key).alias(column) for key, column in zip(keys, coordinates)])
    ).to_series()
    return pl.struct(coordinates).is_in(selected_keys), counts
