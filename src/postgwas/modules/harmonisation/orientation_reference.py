"""Read the selected coordinates of a study orientation reference."""

import gzip
import struct
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import pandas as pd
import polars as pl

from postgwas.core.dataframes import validate_cast_retention
from postgwas.core.io.delimiters import delimiter_character, open_text
from postgwas.core.io.tables import _delimited_header

from .shared.variant_columns import canonical_chromosome_expression, canonical_position_expression


def _tabix_contigs(path, header, chromosome, position):
    """Read the TBI coordinate convention and contigs before trusting a query."""
    index = Path(f"{path}.tbi")
    try:
        identity = index.stat()
        if Path(f"{path}.csi").exists() or identity.st_mtime_ns < path.stat().st_mtime_ns:
            return None
        with gzip.open(index, "rb") as stream:
            magic, count, preset, chrom, start, end, _, _, names_length = struct.unpack(
                "<4s8i", stream.read(struct.calcsize("<4s8i")),
            )
            if (magic != b"TBI\x01" or preset != 0 or count <= 0 or not 0 < names_length <= identity.st_size
                    or chrom != header.index(chromosome) + 1
                    or start != header.index(position) + 1 or end not in (0, start)):
                return None
            # A table index needs one terminated name per indexed chromosome.
            contigs = stream.read(names_length).decode("utf-8").rstrip("\x00").split("\x00")
            return contigs if len(contigs) == count else None
    except (OSError, EOFError, ValueError, struct.error):
        return None


def _read_batches(handle, names, columns, coordinates, population, policies, *, indexed, warn):
    """Project the reference before retaining any rows from a batch."""
    chromosome, position = columns[:2]
    frames = []
    scanned = 0
    positions_present = positions_retained = 0
    with pd.read_csv(
        handle, sep="\t", names=names, header=None, usecols=columns, dtype=str,
        keep_default_na=False, na_values=list(policies.get("input.null_values")),
        chunksize=policies.get("strand.reference_batch_rows"),
    ) as reader:
        for batch in reader:
            frame = pl.from_pandas(batch)
            positions_present += frame.height - frame.get_column(position).null_count()
            frame = frame.with_columns(
                canonical_chromosome_expression(pl.col(chromosome), policies).alias(chromosome),
                canonical_position_expression(pl.col(position)).alias(position),
                pl.col(population).cast(pl.Float64, strict=False),
            )
            positions_retained += frame.height - frame.get_column(position).null_count()
            scanned += frame.height
            value = pl.col(population)
            if frame.select((value.is_not_null() & ((value < 0) | (value > 1))).any()).item():
                raise ValueError(f"Column {population!r} contains frequencies outside 0 to 1.")
            selected = frame.join(coordinates, on=[chromosome, position], how="semi")
            if selected.height:
                frames.append(selected.select(columns))
    if indexed and sum(frame.height for frame in frames) != scanned:
        raise ValueError("The orientation index returned rows outside the requested coordinates.")
    validate_cast_retention(positions_present, positions_retained, "strand reference position", warn=warn)
    empty = pl.DataFrame(schema={column: (
        pl.Int64 if column == position else pl.Float64 if column == population else pl.String
    ) for column in columns})
    return (pl.concat(frames, rechunk=False) if frames else empty), scanned


def read_study_orientation_reference(path, mapping, population, coordinates, policies, *, tabix=None, warn=None):
    """Select all allele records at study coordinates with bounded input batches."""
    started = perf_counter()
    path = Path(path).resolve()
    chromosome, position = mapping["chr"], mapping["pos"]
    columns = [chromosome, position, mapping["a2"], mapping["a1"], population]
    separator = mapping["delimiter"]
    if separator != "\t" and delimiter_character(separator) != "\t":
        raise ValueError("Targeted orientation reference reads require a tab-delimited table.")
    header = _delimited_header(path, "\t")
    missing = set(columns).difference(header)
    if missing:
        raise ValueError(f"Missing orientation reference columns: {', '.join(sorted(missing))}.")
    coordinates = coordinates.unique().sort([chromosome, position])
    contigs = (
        _tabix_contigs(path, header, chromosome, position)
        if tabix and coordinates.height <= policies.get("strand.reference_index_max_positions") else None
    )
    method = "sequential"
    if contigs:
        aliases = pl.DataFrame({"indexed_contig": contigs}).with_columns(
            canonical_chromosome_expression(pl.col("indexed_contig"), policies).alias(chromosome),
        )
        targets = coordinates.join(aliases, on=chromosome, how="inner").select("indexed_contig", position)
        if targets.height:
            with TemporaryDirectory(prefix="postgwas-orientation-") as directory:
                target_path = Path(directory) / "targets.tsv"
                targets.write_csv(target_path, separator="\t", include_header=False)
                result_path = Path(directory) / "reference.tsv"
                with result_path.open("wb") as output:
                    completed = subprocess.run(
                        [tabix, "-R", str(target_path), str(path)], stdout=output,
                        stderr=subprocess.PIPE, text=True, check=False,
                    )
                if completed.returncode == 0 and not completed.stderr:
                    with result_path.open(encoding="utf-8") as handle:
                        reference, scanned = _read_batches(
                            handle, header, columns, coordinates, population, policies, indexed=True, warn=warn,
                        )
                    method = "indexed"
    if method == "sequential":
        with open_text(path) as handle:
            next(line for line in handle if line.strip() and not line.startswith("##"))
            reference, scanned = _read_batches(
                handle, header, columns, coordinates, population, policies, indexed=False, warn=warn,
            )
    return reference, {
        "method": method, "path": str(path), "population": population,
        "validation_scope": "requested sites" if method == "indexed" else "sequential AF range and requested sites",
        "requested_positions": coordinates.height, "rows_read": scanned,
        "rows_selected": reference.height, "elapsed_seconds": perf_counter() - started,
    }
