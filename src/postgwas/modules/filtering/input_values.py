"""Streaming validation of the numeric fields used by filtering."""

from collections import Counter
import gzip
from itertools import zip_longest
import re
from math import isfinite
from pathlib import Path

from postgwas.core.variant_qc import MAXIMUM_SUPPORTED_INFO_SCORE
from postgwas.core.vcf import declared_vcf_tag_definitions


# VCF stores numeric values as decimal literals, with optional exponents for Float.
_NUMERIC_TEXT = {
    "Integer": re.compile(r"[+-]?[0-9]+"),
    "Float": re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"),
}


def validate_filtering_input_values(
    path: Path,
    header: str,
    *,
    frequency_fields: tuple[str, ...],
    pvalue_field: str,
    score_field: str,
) -> tuple[str, ...]:
    """Validate declared fields independently of the selected QC thresholds."""
    # These are measurement domains: allele fractions, negative log P-values,
    # and the supported imputation-score domain including MaCH Rsq.
    maxima = dict.fromkeys(frequency_fields, 1.0)
    maxima[pvalue_field] = None
    maxima[score_field] = MAXIMUM_SUPPORTED_INFO_SCORE
    fields = {"INFO": {}, "FORMAT": {}}
    for category, category_fields in fields.items():
        definitions = declared_vcf_tag_definitions(header, category)
        for field, maximum in maxima.items():
            namespace, tag = field.split("/", 1)
            if namespace != category or tag not in definitions:
                continue
            definition = definitions[tag]
            number = definition.get("number")
            pattern = _NUMERIC_TEXT.get(definition.get("type"))
            if pattern is None or number not in {"1", "A"}:
                raise ValueError(
                    f"Invalid VCF declaration for {field}. Expected Float or Integer with Number=1 or A."
                )
            category_fields[tag] = (number, maximum, pattern)

    if not any(fields.values()):
        return ()

    invalid = Counter()
    first_locus = {}
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            columns = line.rstrip("\r\n").split("\t")
            if len(columns) < 8:
                raise ValueError("Input VCF contains a record with fewer than eight fixed columns.")
            alt_count = columns[4].count(",") + 1
            locus = f"{columns[0]}:{columns[1]}"
            info = (
                (tag, value)
                for tag, _, value in (entry.partition("=") for entry in columns[7].split(";"))
            )
            formats = (
                zip_longest(columns[8].split(":"), columns[9].split(":"), fillvalue=".")
                if len(columns) >= 10 else ()
            )
            for category, entries in (("INFO", info), ("FORMAT", formats)):
                values = {}
                for tag, value in entries:
                    if tag not in fields[category]:
                        continue
                    if tag in values:
                        raise ValueError(f"Duplicate {category}/{tag} in input GWAS-VCF at {locus}.")
                    values[tag] = value
                for tag, (number, maximum, pattern) in fields[category].items():
                    raw = values.get(tag, ".")
                    if raw == ".":
                        continue
                    elements = raw.split(",")
                    expected = alt_count if number == "A" else 1
                    if len(elements) != expected or any(
                        not _valid_value(value, maximum, pattern) for value in elements
                    ):
                        field = f"{category}/{tag}"
                        invalid[field] += 1
                        first_locus.setdefault(field, locus)
    if invalid:
        detail = ", ".join(
            f"{field}: {count:,} invalid record(s), first at {first_locus[field]}"
            for field, count in invalid.items()
        )
        raise ValueError(f"Invalid numeric values or cardinality in input GWAS-VCF. {detail}")
    return tuple(f"{category}/{tag}" for category, tags in fields.items() for tag in tags)


def _valid_value(value: str, maximum: float | None, pattern: re.Pattern) -> bool:
    if value == ".":
        return True
    if not pattern.fullmatch(value):
        return False
    number = float(value)
    return isfinite(number) and number >= 0 and (maximum is None or number <= maximum)
