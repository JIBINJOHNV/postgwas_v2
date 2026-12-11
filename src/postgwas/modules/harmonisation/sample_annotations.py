"""Attach sample-sheet annotations before study-wide value checks."""

from collections import defaultdict

import polars as pl

from .shared.allele_join import allele_oriented_left_join, unused_column_name
from .shared.variant_columns import read_reference_variant_table


def attach_sample_annotations(frame, sample, resources, *, eaf_mapping, info_mapping, policies, logger):
    """Read each staged table once and attach values to the original study alleles."""
    roles = {}
    if sample.get("eaffile") is not None:
        roles["eaf"] = (sample["eaffile"], sample["eafcolumn"], eaf_mapping, "eaf_col")
    if sample.get("info_source") == "external":
        roles["info"] = (sample["infofile"], sample["infocolumn"], info_mapping, "imp_info_col")
    if not roles:
        return frame, sample, {}

    study_keys = {key: sample[f"{key}_col"] for key in ("chr", "pos", "ea", "oa")}
    matches = {}
    work_sample = dict(sample)
    for role, (file, column, _, working_key) in roles.items():
        work_sample[working_key] = unused_column_name(f"__postgwas_sample_{role}", frame)
        matches[role] = {"file": str(file), "column": column}
    if "eaf" in roles:
        work_sample["sample_eaf_other_allele_col"] = unused_column_name("__postgwas_sample_other_eaf", frame)
    if "info" in roles:
        work_sample["info_source"] = "internal"

    buckets = defaultdict(list)
    for chromosome, paths in resources.items():
        buckets[tuple(paths[f"user_{role}_file"] for role in roles)].append(str(chromosome))

    order = unused_column_name("__postgwas_sample_annotation_order", frame)
    numbered = frame.with_row_index(order)
    chunks = []
    for paths, chromosomes in buckets.items():
        chunk = numbered.filter(pl.col(study_keys["chr"]).cast(pl.Utf8).is_in(chromosomes))
        projections = {}
        for (role, (_, column, mapping, working_key)), path in zip(roles.items(), paths):
            projection = (str(path), tuple(sorted(mapping.items())))
            projections.setdefault(projection, []).append((role, column, working_key, mapping))

        for (path, _), columns in projections.items():
            reference, _ = read_reference_variant_table(
                path, columns[0][3], policies, value_columns=[item[1] for item in columns],
                description="sample-sheet annotation file",
            )
            for role, column, working_key, mapping in columns:
                frequency = role == "eaf"
                join_options = {
                    "reference_columns": {key: mapping[ref_key] for key, ref_key in
                                          zip(("chr", "pos", "ea", "oa"), ("chr", "pos", "a1", "a2"))},
                    "policies": policies,
                    "value_column": column,
                    "duplicate_exact_action": policies.get("external_reference.exact_duplicate_action"),
                    "duplicate_non_identical_action": policies.get("external_reference.non_identical_duplicate_action"),
                    "screen_frequency": False,
                    "warn": logger.warn,
                    "reference_label": f"sample-sheet {role.upper()} file {path}",
                }
                chunk, orientation, stats = allele_oriented_left_join(
                    chunk, reference, study_columns=study_keys, output_column=work_sample[working_key],
                    orientations=policies.get("eaf.match_orientations") if frequency else ("direct", "swap"),
                    swapped_value="one_minus" if frequency else "same",
                    prefer_non_null_value=not frequency, require_complete_frequency_site=frequency, **join_options,
                )
                chunk = chunk.drop(orientation)
                if frequency:
                    # Cache an explicitly reported ALT frequency for the other
                    # allele of this exact pair. No second file read or 1-EAF.
                    reversed_keys = {**study_keys, "ea": study_keys["oa"], "oa": study_keys["ea"]}
                    chunk, orientation, _ = allele_oriented_left_join(
                        chunk, reference, study_columns=reversed_keys, orientations=("direct",),
                        output_column=work_sample["sample_eaf_other_allele_col"], **{**join_options, "warn": None},
                    )
                    chunk = chunk.drop(orientation)
                for key in ("direct_key_matches", "swapped_key_matches", "unmatched_rows", "missing_values",
                            "reference_duplicate_groups", "reference_non_identical_duplicate_groups"):
                    record = matches[role]
                    record[key] = record.get(key, 0) + int(stats.get(key) or 0)
        chunks.append(chunk)
    result = pl.concat(chunks).sort(order).drop(order)
    if result.height != frame.height:
        raise RuntimeError("Sample-sheet annotation matching changed the study row count.")
    return result, work_sample, matches
