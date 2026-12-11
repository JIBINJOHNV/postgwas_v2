"""GCTA-COJO selection handoff and paper-style physical locus grouping."""

from __future__ import annotations

import argparse
from pathlib import Path
import re
from typing import Any, Mapping

import polars as pl

from postgwas.core.contracts import RunContext
from postgwas.core.io.reports import (
    write_delimited_report,
    write_text_lines_report,
)
from postgwas.core.paths import configured_output_path
from postgwas.modules.gcta_cojo.parallel import chromosome_parallel_slct_requested
from postgwas.modules.locus_analysis.common import (
    LDClumpingError,
    chromosome_sort_key,
    normalise_chromosome,
)


COJO_LOCUS_BASE_COLUMNS = (
    "COJO_locus",
    "Chr",
    "start",
    "end",
    "span_bp",
    "index_SNP",
    "index_bp",
    "selected_signals",
    "selected_signal_ids",
)

COJO_SIGNAL_GROUPING_COLUMNS = (
    "COJO_locus",
    "is_locus_index",
    "locus_start",
    "locus_end",
    "distance_to_previous_signal_bp",
)


def _one_column_identifiers(path: str | Path, delimiter_pattern: str) -> set[str]:
    pattern = re.compile(delimiter_pattern)
    identifiers: set[str] = set()
    with Path(path).expanduser().resolve().open(
        "r", encoding="utf-8", errors="replace",
    ) as handle:
        for line_number, raw in enumerate(handle, 1):
            if not raw.strip():
                continue
            fields = pattern.split(raw.strip())
            if len(fields) != 1 or not fields[0]:
                raise LDClumpingError(
                    "COJO exclusion list line %d must contain exactly one SNP "
                    "identifier: %s" % (line_number, path)
                )
            identifiers.add(fields[0])
    return identifiers


def prepare_cojo_exclusion_list(
    *,
    reference_prefix: str | Path,
    destination: str | Path,
    ld_module,
    cojo_module,
) -> dict[str, Any]:
    """Create the exact GCTA exclusion list, including configured MHC removal."""
    configured = set()
    if cojo_module.inputs.exclude_snps is not None:
        configured = _one_column_identifiers(
            cojo_module.inputs.exclude_snps,
            cojo_module.input_validation.table_delimiter_pattern,
        )

    mhc_identifiers: set[str] = set()
    if ld_module.remove_mhc:
        bim_suffixes = [
            suffix for suffix in cojo_module.reference.required_extensions
            if suffix.lower() == ".bim"
        ]
        if len(bim_suffixes) != 1:
            raise LDClumpingError(
                "modules.gcta_cojo.reference.required_extensions must contain "
                "exactly one .bim suffix."
            )
        bim_path = Path(str(reference_prefix) + bim_suffixes[0])
        roles = {
            name: index
            for index, name in enumerate(cojo_module.reference.bim_columns)
        }
        required_roles = {"chromosome", "variant_id", "position"}
        if not required_roles.issubset(roles):
            raise LDClumpingError(
                "The configured COJO BIM schema must define chromosome, "
                "variant_id, and position roles."
            )
        region = ld_module.mhc_regions[ld_module.genome_build]
        pattern = re.compile(cojo_module.reference.table_delimiter_pattern)
        with bim_path.open("r", encoding="utf-8", errors="replace") as handle:
            for line_number, raw in enumerate(handle, 1):
                if not raw.strip():
                    continue
                fields = pattern.split(raw.strip())
                if len(fields) != len(roles):
                    raise LDClumpingError(
                        "PLINK BIM line %d has %d fields; expected %d: %s"
                        % (line_number, len(fields), len(roles), bim_path)
                    )
                try:
                    position = int(fields[roles["position"]])
                except ValueError as exc:
                    raise LDClumpingError(
                        "PLINK BIM position is not an integer at line %d: %s"
                        % (line_number, bim_path)
                    ) from exc
                if (
                    normalise_chromosome(fields[roles["chromosome"]])
                    == normalise_chromosome(region.chromosome)
                    and region.start <= position <= region.end
                ):
                    mhc_identifiers.add(fields[roles["variant_id"]])
    combined = configured | mhc_identifiers
    output_path = None
    if combined:
        output_path = write_text_lines_report(sorted(combined), destination)
    return {
        "path": None if output_path is None else str(output_path),
        "configured_exclusions": len(configured),
        "mhc_exclusions": len(mhc_identifiers),
        "combined_exclusions": len(combined),
    }


def _resolved_pvalue_columns(cojo_module) -> tuple[str, str]:
    schema = cojo_module.results.schemas["slct"]
    suffix = (
        cojo_module.results.genomic_control_p_value_suffix
        if cojo_module.analysis.genomic_control
        else ""
    )
    return (
        schema.marginal_p_value_column + suffix,
        schema.model_p_value_column + suffix,
    )


def _locus_columns(marginal_p: str, joint_p: str) -> tuple[str, ...]:
    """Preserve GCTA's exact p-value labels, including genomic control."""
    return (
        *COJO_LOCUS_BASE_COLUMNS[:7],
        "index_%s" % marginal_p,
        "index_%s" % joint_p,
        *COJO_LOCUS_BASE_COLUMNS[7:],
    )


def _index_sort_key(row: Mapping[str, Any], cojo_module):
    schema = cojo_module.results.schemas["slct"]
    marginal_p, joint_p = _resolved_pvalue_columns(cojo_module)
    if row["_index_policy"] == "joint":
        p_column = joint_p
        effect_column = schema.model_effect_column
        se_column = schema.model_standard_error_column
    else:
        p_column = marginal_p
        effect_column = schema.marginal_effect_column
        se_column = schema.marginal_standard_error_column
    z_score = abs(float(row[effect_column]) / float(row[se_column]))
    return (
        float(row[p_column]),
        -z_score,
        int(row[schema.position_column]),
        str(row[schema.identifier_column]),
    )


def _report_table(
    records: list[dict[str, Any]],
    columns: list[str],
    *,
    output_file: str | Path,
    aliases: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    aliases = dict(aliases or {})
    display_columns = [aliases.get(column, column) for column in columns]
    rows = [
        tuple(record.get(aliases.get(column, column)) for column in columns)
        for record in records
    ]
    return {
        "columns": display_columns,
        "rows": rows,
        "total_rows": len(records),
        "output_file": str(output_file),
    }


def group_cojo_selected_signals(
    *,
    normalized_result: str | Path,
    selected_signals_path: str | Path,
    loci_path: str | Path,
    ld_module,
    cojo_module,
) -> dict[str, Any]:
    """Group all GCTA-selected signals by consecutive physical separation."""
    if cojo_module.mode != "slct":
        raise LDClumpingError(
            "LD-clumping method cojo-slct requires modules.gcta_cojo.mode=slct."
        )
    try:
        frame = pl.read_csv(
            normalized_result,
            separator=cojo_module.results.normalized_delimiter,
            null_values=cojo_module.results.null_values,
            infer_schema_length=cojo_module.results.infer_schema_length,
        )
    except (OSError, pl.exceptions.PolarsError) as exc:
        raise LDClumpingError(
            "Cannot read normalized GCTA-COJO result %s: %s"
            % (normalized_result, exc)
        ) from exc

    schema = cojo_module.results.schemas["slct"]
    required = list(schema.required_columns) + [
        cojo_module.results.estimation_status_column,
    ]
    suffix = (
        cojo_module.results.genomic_control_p_value_suffix
        if cojo_module.analysis.genomic_control
        else ""
    )
    required = [
        column + suffix
        if suffix and column in {
            schema.marginal_p_value_column,
            schema.model_p_value_column,
        }
        else column
        for column in required
    ]
    missing = [column for column in required if column not in frame.columns]
    if missing:
        raise LDClumpingError(
            "Normalized GCTA-COJO result is missing required columns: %s"
            % ", ".join(missing)
        )

    chromosome_column = schema.chromosome_column
    position_column = schema.position_column
    identifier_column = schema.identifier_column
    records = frame.select(required).to_dicts()
    for record in records:
        record[chromosome_column] = normalise_chromosome(
            record[chromosome_column]
        )
        record[position_column] = int(record[position_column])
    records.sort(key=lambda row: (
        chromosome_sort_key(row[chromosome_column]),
        row[position_column],
        str(row[identifier_column]),
    ))

    if ld_module.remove_mhc:
        region = ld_module.mhc_regions[ld_module.genome_build]
        retained = [
            row for row in records
            if not (
                row[chromosome_column] == normalise_chromosome(region.chromosome)
                and region.start <= row[position_column] <= region.end
            )
        ]
        if len(retained) != len(records):
            raise LDClumpingError(
                "GCTA selected %d signal(s) inside the configured MHC despite "
                "the validated exclusion list; COJO locus reporting stopped."
                % (len(records) - len(retained))
            )

    grouped: list[list[dict[str, Any]]] = []
    previous = None
    for record in records:
        if (
            previous is None
            or record[chromosome_column] != previous[chromosome_column]
            or record[position_column] - previous[position_column]
            > ld_module.cojo.merge_distance_bp
        ):
            grouped.append([])
        grouped[-1].append(record)
        previous = record

    marginal_p, joint_p = _resolved_pvalue_columns(cojo_module)
    marginal_locus_p = "index_%s" % marginal_p
    joint_locus_p = "index_%s" % joint_p
    locus_columns = _locus_columns(marginal_p, joint_p)
    signal_records: list[dict[str, Any]] = []
    locus_records: list[dict[str, Any]] = []
    for locus_number, members in enumerate(grouped, 1):
        locus_id = locus_number
        start = min(row[position_column] for row in members)
        end = max(row[position_column] for row in members)
        ranked = []
        for row in members:
            ranked_row = dict(row)
            ranked_row["_index_policy"] = ld_module.cojo.index_pvalue
            ranked.append(ranked_row)
        index = min(ranked, key=lambda row: _index_sort_key(row, cojo_module))
        index_id = index[identifier_column]
        previous_position = None
        member_ids = []
        for member in members:
            member_ids.append(str(member[identifier_column]))
            signal_records.append({
                "COJO_locus": locus_id,
                "is_locus_index": member[identifier_column] == index_id,
                "locus_start": start,
                "locus_end": end,
                "distance_to_previous_signal_bp": (
                    None
                    if previous_position is None
                    else member[position_column] - previous_position
                ),
                **member,
            })
            previous_position = member[position_column]
        locus_records.append({
            "COJO_locus": locus_id,
            "Chr": members[0][chromosome_column],
            "start": start,
            "end": end,
            "span_bp": end - start,
            "index_SNP": index_id,
            "index_bp": index[position_column],
            marginal_locus_p: index[marginal_p],
            joint_locus_p: index[joint_p],
            "selected_signals": len(members),
            "selected_signal_ids": ",".join(member_ids),
        })

    signal_columns = list(COJO_SIGNAL_GROUPING_COLUMNS) + required
    write_delimited_report(
        signal_records,
        selected_signals_path,
        fieldnames=signal_columns,
        delimiter=ld_module.table.delimiter,
        null_value=ld_module.table.null_values[0],
    )
    write_delimited_report(
        locus_records,
        loci_path,
        fieldnames=locus_columns,
        delimiter=ld_module.table.delimiter,
        null_value=ld_module.table.null_values[0],
    )

    report_columns = ld_module.reporting.result_table_columns
    aliases = {
        schema.marginal_p_value_column: marginal_p,
        schema.model_p_value_column: joint_p,
    }
    return {
        "status": "completed",
        "selected_signals": len(signal_records),
        "genomic_loci": len(locus_records),
        "merge_distance_bp": ld_module.cojo.merge_distance_bp,
        "index_pvalue": ld_module.cojo.index_pvalue,
        "selected_signals_file": str(selected_signals_path),
        "loci_file": str(loci_path),
        "output_files": {
            "selected_signals": str(selected_signals_path),
            "loci": str(loci_path),
        },
        "_report_tables": {
            "cojo_loci": _report_table(
                locus_records,
                report_columns["cojo_loci"],
                output_file=loci_path,
                aliases={
                    "index_p": marginal_locus_p,
                    "index_pJ": joint_locus_p,
                },
            ),
            "cojo_selected_signals": _report_table(
                signal_records,
                report_columns["cojo_selected_signals"],
                output_file=selected_signals_path,
                aliases=aliases,
            ),
        },
    }


def run_cojo_loci(args, preflight, *, ctx, step) -> dict[str, Any]:
    """Reuse the canonical GCTA input, run selection, and group the resulting signals."""
    configuration = preflight.configuration
    module = configuration.modules.locus_analysis
    cojo_module = configuration.modules.gcta_cojo
    chromosome_parallel_requested = (
        chromosome_parallel_slct_requested(cojo_module)
    )
    step.observed(
        "cojo_execution_setup",
        strategy=(
            "chromosome_parallel_after_memory_pilot"
            if chromosome_parallel_requested
            else "single_gcta_process"
        ),
        total_thread_budget=configuration.execution.threads,
        threads_per_gcta_process=(
            cojo_module.chromosome_execution.threads_per_worker
            if chromosome_parallel_requested
            else configuration.execution.threads
        ),
        simultaneous_gcta_processes=(
            "resolve_after_memory_pilot"
            if chromosome_parallel_requested
            else 1
        ),
    )
    from postgwas.modules.formatting.contracts import required_formats
    from postgwas.modules.formatting.service import run_formatter_direct
    from postgwas.modules.gcta_cojo.service import run_gcta_cojo_direct

    values = {
        "dataset_id": preflight.dataset_id,
        "population": module.population.value,
    }
    subordinate_dataset_id = module.cojo.subordinate_dataset_id.format(
        **values,
    )
    formatter_directory = configured_output_path(
        preflight.output_directory,
        module.output_layout.cojo_formatter_directory,
        error_type=LDClumpingError,
        **values,
    )
    cojo_directory = configured_output_path(
        preflight.output_directory,
        module.output_layout.cojo_root_directory,
        error_type=LDClumpingError,
        **values,
    )
    selected_signals_path = configured_output_path(
        preflight.output_directory,
        module.output_layout.cojo_selected_signals,
        error_type=LDClumpingError,
        **values,
    )
    loci_path = configured_output_path(
        preflight.output_directory,
        module.output_layout.cojo_loci,
        error_type=LDClumpingError,
        **values,
    )
    exclusion_path = configured_output_path(
        preflight.output_directory,
        module.output_layout.cojo_excluded_variants,
        error_type=LDClumpingError,
        **values,
    )

    formatter_result = None
    if ctx is not None:
        formatter_result = (
            (ctx.get("formatter") or {}).get("gcta_gene")
        )
    formatter_configuration = configuration.model_copy(deep=True)
    formatter_configuration.run.output_directory = formatter_directory
    formatter_configuration.run.dataset_id = subordinate_dataset_id
    formatter_module = formatter_configuration.modules.formatting
    formatter_module.runtime = formatter_module.runtime.model_copy(update={
        "resolved_config_file": (
            module.cojo.formatter_resolved_config_file
        ),
        "completion_manifest_file": (
            module.cojo.formatter_completion_manifest_file
        ),
    })
    formatter_module.formats = required_formats(
        formatter_module, modules=("gcta_cojo",),
    )
    target_types = dict(
        getattr(args, "variant_id_types", None)
        or formatter_module.variant_identifiers.target_types
    )
    formatter_module.variant_identifiers = (
        formatter_module.variant_identifiers.model_copy(update={
            "target_types": target_types,
        })
    )
    if formatter_result is None:
        formatter_args = argparse.Namespace(**vars(args))
        formatter_args.vcf = str(preflight.vcf)
        formatter_result = run_formatter_direct(
            formatter_args,
            configuration=formatter_configuration,
            emit_terminal_summary=False,
        )["gcta_gene"]
    summary_file = formatter_result.get(
        "summary_statistics_input_file"
    )
    if not summary_file:
        raise LDClumpingError(
            "The canonical formatter did not return the GCTA .ma "
            "artifact required by cojo-slct."
        )

    cojo_configuration = formatter_configuration.model_copy(deep=True)
    cojo_configuration.run.output_directory = cojo_directory
    cojo_module = cojo_configuration.modules.gcta_cojo
    cojo_module.output_layout = cojo_module.output_layout.model_copy(
        update={
            "resolved_config_file": module.cojo.gcta_resolved_config_file,
        }
    )
    exclusion = prepare_cojo_exclusion_list(
        reference_prefix=preflight.cojo_reference_prefix,
        destination=exclusion_path,
        ld_module=module,
        cojo_module=cojo_module,
    )
    if exclusion["path"] is not None:
        cojo_module.inputs = cojo_module.inputs.model_copy(update={
            "exclude_snps": exclusion["path"],
        })
    cojo_args = argparse.Namespace(**vars(args))
    cojo_args.gcta_cojo_input_file = str(summary_file)
    cojo_args.variant_id_observations = getattr(
        args, "variant_id_observations", {},
    )
    cojo_context = RunContext({
        "formatter": {"gcta_gene": formatter_result},
    })
    gcta_result = run_gcta_cojo_direct(
        cojo_args,
        cojo_context,
        configuration=cojo_configuration,
        emit_terminal_summary=False,
        reference_validation=preflight.cojo_reference_validation,
        parallel_slct_output_contract=(
            module.cojo.parallel_output_contract
        ),
    )
    normalized = gcta_result.artifacts["normalized_results"].path
    cojo_result = group_cojo_selected_signals(
        normalized_result=normalized,
        selected_signals_path=selected_signals_path,
        loci_path=loci_path,
        ld_module=module,
        cojo_module=cojo_module,
    )
    cojo_result.update({
        "summary_variants": gcta_result.metrics.get(
            "summary_variants"
        ),
        "reference_overlap_variants": gcta_result.metrics.get(
            "reference_overlap_variants"
        ),
        "reference_overlap_fraction": gcta_result.metrics.get(
            "reference_overlap_fraction"
        ),
        "reference_missing_variants": gcta_result.metrics.get(
            "reference_missing_variants"
        ),
        "reference_allele_mismatch_variants": (
            gcta_result.metrics.get(
                "reference_allele_mismatch_variants"
            )
        ),
        "reference_samples": gcta_result.metrics.get(
            "reference_samples"
        ),
        "reference_sample_size_warning_threshold": (
            cojo_module.input_validation.reference_sample_size_warning_threshold
        ),
        "configured_exclusion_membership": (
            (gcta_result.metrics.get("snp_lists") or {}).get("exclude")
        ),
        "gcta_version": gcta_result.metrics.get("gcta_version"),
        "execution_strategy": gcta_result.metrics.get(
            "execution_strategy"
        ),
        "parallel_output_contract": gcta_result.metrics.get(
            "parallel_output_contract"
        ),
        "conditional_reconstruction_status": (
            gcta_result.metrics.get(
                "conditional_reconstruction_status"
            )
        ),
        "gcta_model_window_kb": cojo_module.analysis.window_kb,
        "gcta_significance_threshold": (
            cojo_module.analysis.significance_threshold
        ),
        "gcta_collinearity_cutoff": (
            cojo_module.analysis.collinearity_cutoff
        ),
        "gcta_frequency_difference_max": (
            cojo_module.analysis.frequency_difference_max
        ),
        "gcta_reference_maf_min": (
            cojo_module.analysis.reference_maf_min
        ),
        "gcta_chromosome": cojo_module.analysis.chromosome,
        "gcta_command": gcta_result.metrics.get("command"),
        "warnings": list(gcta_result.warnings),
        "exclusions": exclusion,
        "formatter_output": str(summary_file),
        "cojo_output_directory": str(cojo_directory),
        "reference_prefix": str(preflight.cojo_reference_prefix),
    })
    cojo_result["output_files"].update({
        "formatter_ma": str(summary_file),
    })
    if exclusion["path"] is not None:
        cojo_result["output_files"]["excluded_variants"] = (
            exclusion["path"]
        )
    for name, artifact in gcta_result.artifacts.items():
        output_name = (
            name if name.startswith("gcta_") else "gcta_%s" % name
        )
        cojo_result["output_files"][output_name] = str(artifact.path)
    return cojo_result


__all__ = [
    "COJO_LOCUS_BASE_COLUMNS",
    "COJO_SIGNAL_GROUPING_COLUMNS",
    "group_cojo_selected_signals",
    "prepare_cojo_exclusion_list",
    "run_cojo_loci",
]
