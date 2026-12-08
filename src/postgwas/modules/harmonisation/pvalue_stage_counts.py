"""Count P-value evidence at the input, adapter and merged VCF boundaries."""

from decimal import Decimal
from math import log10
from pathlib import Path
from tempfile import TemporaryDirectory

import polars as pl

from postgwas.core.dataframes import collect_streaming
from postgwas.core.ui.screen import screen_field, screen_line, screen_table
from postgwas.core.vcf import extract_vcf_table

from .p_values import _decimal_value


BANDS = ("genome_wide", "suggestive", "nominal")
STAGES = (
    ("input", "Original summary statistics"),
    ("adapter_input", "Sent to GWAS-to-VCF"),
    ("adapter_vcf", "GWAS-to-VCF output, merged"),
)


def significance_thresholds(policies):
    return {name: policies.get(f"pvalue.significance_{name}") for name in BANDS}


def significance_headers(thresholds):
    return (
        f"P ≤ {thresholds['genome_wide']:g}",
        f"P < {thresholds['suggestive']:g}",
        f"P < {thresholds['nominal']:g}",
    )


def count_pvalues(frame, column, thresholds, *, scales=("raw",), vcf=False):
    """Use numeric projections for aggregation and inspect ambiguous raw tokens exactly.

    A rounded binary64 value can change a strict comparison only at a boundary,
    or conceal the sign/positivity of an underflow. Parse only those distinct
    raw tokens with Decimal. The original column retains its type and values.
    """
    token = pl.col(column).cast(pl.String).str.strip_chars()
    values = frame.lazy().select(token.alias("token")).with_columns(
        pl.col("token").cast(pl.Float64, strict=False).alias("number"),
    )
    number = pl.col("number")
    cutoffs = tuple(thresholds[key] for key in BANDS)
    finite = number.is_finite()
    raw_edges = finite & number.is_in((0.0, 1.0, *cutoffs))
    raw_usable = finite & (number > 0) & (number <= 1) & ~raw_edges
    log_usable = finite & (number > 0)
    log_limits = tuple(-log10(cutoff) for cutoff in cutoffs)

    def total(mask, name):
        return mask.fill_null(False).sum().alias(name)

    metrics = [pl.len().alias("records")]
    if "raw" in scales:
        metrics.append(total(raw_usable, "raw_usable"))
        for name, cutoff in zip(BANDS, cutoffs):
            metrics.append(total(raw_usable & (number < cutoff), "raw_" + name))
    if "neglog10" in scales:
        metrics.append(total(log_usable, "log_usable"))
        for index, (name, limit) in enumerate(zip(BANDS, log_limits)):
            passes = number >= limit if index == 0 else number > limit
            metrics.append(total(log_usable & passes, "log_" + name))
            if vcf:
                # bcftools query renders numeric FORMAT values with six
                # significant digits. Count values at that printed boundary.
                printed = float(f"{limit:.6g}")
                metrics.append(total(log_usable & (number == printed), "ties_" + name))

    aggregate = collect_streaming(values.select(metrics)).row(0, named=True)
    records = aggregate["records"]
    result = {}
    edges = collect_streaming(values.filter(
        raw_edges if "raw" in scales else finite & (number == 0)
    ).group_by("token").len())
    boundary = [(token, _decimal_value(token), count) for token, count in edges.iter_rows()]
    if "raw" in scales:
        positive = aggregate["raw_usable"]
        counts = {name: aggregate["raw_" + name] for name in BANDS}
        zeros = {}
        exact_cutoffs = tuple(Decimal(str(value)) for value in cutoffs)
        for spelling, exact, rows in boundary:
            if exact is None or not 0 <= exact <= 1:
                continue
            if exact.is_zero():
                zeros[spelling] = rows
                continue
            positive += rows
            for index, (name, cutoff) in enumerate(zip(BANDS, exact_cutoffs)):
                if exact < cutoff or (index == 0 and exact == cutoff):
                    counts[name] += rows
        zero_count = sum(zeros.values())
        result["raw"] = {
            "records": records, **counts, "zero_p": zero_count,
            "missing_or_invalid": records - positive - zero_count,
            "field": column, "scale": "raw", "zero_spellings": dict(sorted(zeros.items())),
        }
    if "neglog10" in scales:
        valid_at_zero = sum(rows for token, exact, rows in boundary
                            if exact is not None and exact >= 0 and float(token) == 0)
        result["neglog10"] = {
            "records": records, **{name: aggregate["log_" + name] for name in BANDS},
            "zero_p": 0, "missing_or_invalid": records - aggregate["log_usable"] - valid_at_zero,
            "field": column, "scale": "neglog10",
        }
        if vcf:
            result["neglog10"]["printed_cutoff_counts"] = {
                name: aggregate["ties_" + name] for name in BANDS
            }
    return result


def merge_adapter_counts(chromosome_summaries, completed):
    """Use one successful attempt per chromosome and require full merge coverage."""
    parts = [
        (chromosome_summaries.get(chromosome, {}).get("stage_qc") or {}).get("adapter_pvalue_counts")
        for chromosome in completed
    ]
    if not parts or any(part is None for part in parts):
        return None
    return {
        **{key: sum(part[key] for part in parts) for key in COUNT_FIELDS},
        "field": ", ".join(sorted({part["field"] for part in parts})),
        "scale": "raw",
    }


COUNT_FIELDS = ("records", *BANDS, "zero_p", "missing_or_invalid")


def count_merged_vcf(path, dataset_id, config, bcftools, thresholds, expected_records, logger):
    """Query only the configured log P-value field of a validated merged VCF."""
    path = Path(path)
    field = config["concordance_fields"]["LP"]
    with TemporaryDirectory(dir=path.parent, prefix="pvalue-counts-") as temporary:
        table = Path(temporary) / ("pvalues" + config["temporary_table_suffix"])
        column = "log_p"
        extract_vcf_table(
            path, table, dataset_id, {column: field}, bcftools,
            delimiter=config["table_delimiter"], io_buffer_bytes=config["io_buffer_bytes"],
            logger=logger, purpose="Reading merged VCF P-values for significance counts",
        )
        frame = pl.scan_csv(
            table, separator=config["table_delimiter"],
            schema_overrides={column: pl.String},
            null_values=config["table_null_values"],
        )
        counts = count_pvalues(frame, column, thresholds, scales=("neglog10",), vcf=True)["neglog10"]
        counts["field"] = field
    if counts["records"] != expected_records:
        raise ValueError(f"P-value count does not reconcile with the merged VCF index for {path}.")
    return counts


def assemble_stage_counts(dataset, merges, builds, thresholds):
    """Combine saved evidence without scanning the scientific inputs again."""
    filtered_out = set(dataset.get("completed_without_variants") or [])
    counts = {
        "input": (dataset.get("study_decisions") or {}).get("input_pvalue_counts"),
        "adapter_input": merge_adapter_counts(
            dataset.get("chromosome_summaries") or {},
            [chromosome for chromosome in dataset.get("completed") or [] if chromosome not in filtered_out],
        ),
        **(merges.get("pvalue_stage_counts") or {}),
    }
    return {"thresholds": thresholds, "builds": sorted(builds),
            "stages": {key: value for key, value in counts.items() if value is not None}}


def stage_labels(audit):
    return (*STAGES, *((build, f"Final {build} VCF") for build in audit.get("builds", ())))


def render_stage_counts(dataset_id, audit):
    thresholds = audit["thresholds"]
    headers = ("Stage", "Records", *significance_headers(thresholds), "Zero P", "Missing/invalid")
    rows = []
    for key, label in stage_labels(audit):
        observed = audit["stages"].get(key) or {}
        rows.append((label, *(
            f"{observed[field]:,}" if field in observed else "—" for field in COUNT_FIELDS
        )))
    lines = [
        screen_line("analysis", f"P-value counts by stage · {dataset_id}", indent=4),
        screen_table(headers, rows, indent=6),
        screen_field("info", "How to read", "Threshold counts overlap and use positive P-values. "
                     "The original input is counted before filtering. A dash means unavailable.", indent=6),
    ]
    if any(any(stage.get("printed_cutoff_counts", {}).values()) for stage in audit["stages"].values()):
        lines.append(screen_field(
            "info", "VCF cutoff precision", "VCF counts use stored −log10(P) as displayed by bcftools. "
            "Rounding near a cutoff can change counts. Boundary counts are in the dataset log and HTML report.", indent=6,
        ))
    return "\n".join(lines)
