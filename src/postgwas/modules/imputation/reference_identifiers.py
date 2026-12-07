"""Inspect the identifier field consumed by PRED-LD's TOP-LD lookup."""

from collections import Counter
import csv
from itertools import islice
import re

from postgwas.core.input_validation import record_file_validation, validate_once
from postgwas.core.io.delimiters import open_text
from postgwas.core.variant_identifiers import identifier_template_parts, render_identifier


def inspect_top_ld_identifier_type(path, chromosome, policy, sample_rows):
    """Identify the convention in a bounded sample of a chromosome annotation."""
    # These CSV field names are part of the bundled engine's TOP-LD protocol.
    columns = ("rsID", "Position", "REF", "ALT")
    template = identifier_template_parts(policy.unique_id_template)
    rsid = re.compile(policy.rsid_pattern)
    label = "PRED-LD TOP-LD variant identifiers"
    checks = ("sampled identifier convention",)

    def inspect():
        counts = Counter()
        try:
            with open_text(path) as handle:
                rows = csv.DictReader(handle)
                missing = set(columns).difference(rows.fieldnames or ())
                if missing:
                    raise ValueError("missing columns %s" % ", ".join(sorted(missing)))
                for row in islice(rows, sample_rows):
                    identifier, position, reference, alternate = (
                        row[name] or "" for name in columns
                    )
                    if not (
                        position.isascii() and position.isdecimal()
                        and int(position) > 0 and reference and alternate
                    ):
                        counts["invalid"] += 1
                        continue
                    if rsid.fullmatch(identifier):
                        counts["rsid"] += 1
                    elif identifier == render_identifier(template, {
                        "chromosome": chromosome,
                        "position": int(position),
                        "reference_allele": reference,
                        "alternate_allele": alternate,
                    }):
                        counts["unique"] += 1
                    else:
                        counts["unsupported"] += 1
            if len(counts) != 1 or not ({"rsid", "unique"} & counts.keys()):
                details = ", ".join(
                    "%s=%d" % item for item in sorted(counts.items())
                ) or "no data rows"
                raise ValueError(
                    "expected one identifier convention matching rsIDs or the configured "
                    "chromosome-position-REF-ALT template; sampled " + details
                )
        except (OSError, ValueError, csv.Error) as exc:
            message = "Cannot establish the PRED-LD identifier convention in %s: %s" % (
                path, exc,
            )
            record_file_validation(
                path, label, checks=checks, status="failed", message=message,
            )
            raise ValueError(message) from exc

        identifier_type, inspected = next(iter(counts.items()))
        record_file_validation(
            path, label, checks=checks,
            metrics={"identifier_type": identifier_type, "sampled_rows": inspected},
            message="The identifier check is limited to the sampled annotation rows.",
        )
        return identifier_type

    return validate_once((path,), {
        "validator": "top_ld_identifier_sample",
        "chromosome": chromosome,
        "rsid_pattern": policy.rsid_pattern,
        "unique_id_template": policy.unique_id_template,
        "sample_rows": sample_rows,
    }, inspect, error_type=ValueError)
