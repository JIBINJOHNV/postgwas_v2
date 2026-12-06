"""Scan tabular orientation frequencies in bounded Polars batches."""

from pathlib import Path
from time import perf_counter

import polars as pl

from postgwas.core.dataframes import validate_cast_retention
from postgwas.core.io.delimiters import delimiter_character, open_binary, skip_table_preamble
from postgwas.core.io.tables import _delimited_header

from .shared.variant_columns import (
    canonical_chromosome_expression, canonical_position_expression, excluded_chromosome_labels,
)


def read_study_orientation_reference(path, mapping, population, coordinates, policies, *, warn=None):
    """Validate the panel's AF range and retain all alleles at study positions."""
    started = perf_counter()
    path = Path(path).resolve()
    chromosome, position = mapping["chr"], mapping["pos"]
    columns = [chromosome, position, mapping["a2"], mapping["a1"], population]
    if delimiter_character(mapping["delimiter"]) != "\t":
        raise ValueError("Orientation reference scans require a tab-delimited table.")
    header = _delimited_header(path, "\t")
    missing = set(columns).difference(header)
    if missing:
        raise ValueError(f"Missing orientation reference columns: {', '.join(sorted(missing))}.")

    coordinates = coordinates.unique()
    projected = sorted(columns, key=header.index)
    batch_bytes = int(policies.get("strand.reference_batch_bytes"))
    excluded = excluded_chromosome_labels(policies)
    frames = []
    scanned = present = retained = 0
    with open_binary(path) as stream:
        skip_table_preamble(stream, comment_prefix="##")
        header_bytes = stream.readline()
        while block := stream.read(batch_bytes):
            # Reference TSV rows are physical lines with scalar variant fields.
            if not block.endswith(b"\n"):
                block += stream.readline()
            frame = pl.read_csv(
                header_bytes + block, separator="\t", columns=projected,
                infer_schema_length=0, raise_if_empty=False,
                null_values=list(policies.get("input.null_values")),
            )
            scanned += frame.height
            if excluded:
                frame = frame.filter(~canonical_chromosome_expression(
                    pl.col(chromosome), policies,
                ).is_in(excluded).fill_null(False))
            if not frame.height:
                continue
            present += frame.height - frame.get_column(position).null_count()
            frame = frame.with_columns(
                canonical_chromosome_expression(pl.col(chromosome), policies).alias(chromosome),
                canonical_position_expression(pl.col(position)).alias(position),
                pl.col(population).cast(pl.Float64, strict=False),
            )
            retained += frame.height - frame.get_column(position).null_count()
            value = pl.col(population)
            if frame.select((value.is_not_null() & ((value < 0) | (value > 1))).any()).item():
                raise ValueError(f"Column {population!r} contains frequencies outside 0 to 1.")
            selected = frame.join(coordinates, on=[chromosome, position], how="semi")
            if selected.height:
                frames.append(selected.select(columns))

    validate_cast_retention(present, retained, "strand reference position", warn=warn)
    reference = pl.concat(frames, rechunk=False) if frames else pl.DataFrame(schema={
        column: pl.Int64 if column == position else pl.Float64 if column == population else pl.String
        for column in columns
    })
    return reference, {
        "method": "sequential", "path": str(path), "population": population,
        "validation_scope": "AF range across the configured chromosome scope and all alleles at requested sites",
        "requested_positions": coordinates.height, "rows_read": scanned,
        "rows_selected": reference.height, "elapsed_seconds": perf_counter() - started,
    }
