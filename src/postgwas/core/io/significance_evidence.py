"""Persist sparse variant evidence shared by significance and QC reports."""

from pathlib import Path
from tempfile import NamedTemporaryFile

import polars as pl

from postgwas.core.dataframes import collect_streaming


DETAIL_BANDS = ("genome_wide", "suggestive", "nominal")
DETAIL_TYPE = "__postgwas_variant_type"
DETAIL_FLAGS = {band: f"__postgwas_{band}" for band in DETAIL_BANDS}


def write_significance_evidence(frame, path, variant_type, masks):
    """Persist sparse detail rows from an existing stage frame."""
    frame = frame.lazy()
    reserved = {DETAIL_TYPE, *DETAIL_FLAGS.values()}
    collisions = reserved.intersection(frame.schema)
    if collisions:
        raise ValueError(f"Input contains reserved P-value evidence fields: {', '.join(sorted(collisions))}")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    details = frame.with_columns(
        variant_type.alias(DETAIL_TYPE),
        *(masks[band].fill_null(False).alias(DETAIL_FLAGS[band]) for band in DETAIL_BANDS),
    ).filter(
        pl.col(DETAIL_TYPE).is_in(("snp", "indel"))
        & pl.any_horizontal(*(pl.col(name) for name in DETAIL_FLAGS.values()))
    )
    temporary = None
    try:
        with NamedTemporaryFile(dir=path.parent, delete=False) as target:
            temporary = Path(target.name)
        collect_streaming(details).write_csv(temporary, separator="\t")
        temporary.replace(path)
    finally:
        if temporary:
            temporary.unlink(missing_ok=True)
    return str(path)
