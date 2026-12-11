"""Classify multiallelic loci from reported GWAS allele pairs."""

import polars as pl

from postgwas.core.dataframes import collect_streaming
from postgwas.core.multiallelic import MULTIALLELIC_SITE_TYPES, classify_sites, select_sites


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
    loci = collect_streaming(classify_sites(rows.lazy()))
    for kind, n_sites, n_rows in loci.group_by("kind").agg(pl.len(), pl.col("rows").sum()).iter_rows():
        counts[kind] = {
            "sites": n_sites, "rows": n_rows,
            "removed_rows": n_rows if mode in ("any", kind) else 0,
        }

    selected = select_sites(loci.lazy(), mode).collect()
    if selected.is_empty():
        return pl.lit(False), counts
    selected_keys = selected.select(
        pl.struct([pl.col(key).alias(column) for key, column in zip(keys, coordinates)])
    ).to_series()
    return pl.struct(coordinates).is_in(selected_keys), counts
