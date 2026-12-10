"""Fast, aggregated validation of chromosome-specific harmonisation resources.

Shared validators check the configured build/chromosome inventory before study
interpretation, then its exact resolved resources during dataset preparation.
Successful unchanged structural checks are reused within the invocation.
"""

from __future__ import annotations

import csv
import os
from dataclasses import asdict
from pathlib import Path
from typing import Any, Mapping, Sequence

from postgwas.core.values import chromosome_sort_key
from postgwas.core.input_validation import (
    validate_once, record_file_validation, capture_preflight_file_identities,
    require_unchanged_preflight_files, PreflightFileIdentity,
)
from postgwas.modules.harmonisation.shared.allele_join import prepare_reference_values
from postgwas.modules.harmonisation.shared.variant_columns import (
    read_reference_variant_table,
    retained_chromosome_scope,
)
from postgwas.modules.harmonisation.shared.statistics import frequency_maf_screen
from .policies import consequence_annotation_enabled, requires_liftover
from .shared.csq_contigs import (
    CSQ_PREFIX_CONFIG_KEY, resolve_csq_prefixes, csq_contig_lookup, csq_target_contig,
)
from postgwas.core.io.delimiters import open_text, resolve_delimiter
from postgwas.core.processes import run_checked_command
from postgwas.core.vcf import annotation_vcf_fields, declared_vcf_tag_definitions
from postgwas.core.validation_reporting import register_file_validation_bundle


_RESOURCE_LABELS = {
    "default_eaf_file": "default allele-frequency table",
    "default_comparison_af_file": "comparison allele-frequency VCF",
    "user_eaf_file": "external allele-frequency table",
    "user_info_file": "external INFO table",
    "dbsnp_file": "dbSNP VCF",
    "genome_fasta_file": "source-build FASTA",
    "target_fasta": "target-build FASTA",
    "annot_path": "gene annotation GFF",
    "chain_file": "liftover chain",
}

_ALWAYS_REQUIRED_KEYS = (
    "default_comparison_af_file",
    "dbsnp_file",
    "genome_fasta_file",
    "target_fasta",
    "annot_path",
    "chain_file",
)

_RESOURCE_FORMATS = {
    "default_eaf_file": "AF table", "default_comparison_af_file": "VCF",
    "user_eaf_file": "AF table", "user_info_file": "INFO table",
    "dbsnp_file": "VCF", "genome_fasta_file": "FASTA", "target_fasta": "FASTA",
    "annot_path": "GFF", "chain_file": "chain",
}


def register_resource_summaries(resource_maps, keys, *, patterns=None, roles=None):
    """Bind display purposes to explicit resource keys, never filename guesses."""
    for key in dict.fromkeys(keys):
        paths = list(dict.fromkeys(str(resources[key]) for resources in resource_maps.values() if resources.get(key)))
        if not paths:
            continue
        names = list(dict.fromkeys(Path(path).name for path in paths))
        pattern = (patterns or {}).get(key) or (", ".join(names) if len(names) <= 2 else "%s (+%d filenames; audit)" % (names[0], len(names) - 1))
        role = (roles or {}).get(key) or _RESOURCE_LABELS[key]
        column_key = {"default_eaf_file": "default_eaf_reference_column",
            "default_comparison_af_file": "default_comparison_af_column",
            "user_eaf_file": "user_eaf_column", "user_info_file": "user_info_column"}.get(key)
        columns = list(dict.fromkeys(str(resources[column_key]) for resources in resource_maps.values()
            if column_key and resources.get(column_key)))
        file_format = _RESOURCE_FORMATS[key] + ("; column " + ", ".join(columns) if columns else "")
        register_file_validation_bundle(paths, role, (), covered_checks=(),
            table=(Path(str(pattern)).name, file_format))


class ResourcePreflightError(RuntimeError):
    """One or more resolved chromosome resources cannot support the run."""

    def __init__(self, issues: Sequence[Mapping[str, Any]]):
        self.issues = [dict(issue) for issue in issues]
        super().__init__(format_resource_preflight_issues(self.issues))


def _add_issue(
    issues: dict[tuple[str, str, str], set[str]],
    chromosome: str,
    resource: str,
    path: str | Path | None,
    problem: str,
) -> None:
    key = (resource, "not resolved" if path is None else str(path), problem)
    issues.setdefault(key, set()).add(str(chromosome))
    if path is not None:
        record_file_validation(
            path, resource, checks=("reference structure",), status="failed",
            message=problem, metrics={"chromosome": str(chromosome)},
        )


def _issue_records(
    issues: Mapping[tuple[str, str, str], set[str]],
) -> list[dict[str, Any]]:
    records = []
    for (resource, path, problem), chromosomes in issues.items():
        records.append({
            "resource": resource,
            "path": path,
            "problem": problem,
            "chromosomes": sorted(chromosomes, key=chromosome_sort_key),
        })
    return sorted(
        records,
        key=lambda item: (
            chromosome_sort_key(item["chromosomes"][0]),
            item["resource"],
            item["path"],
        ),
    )


def format_resource_preflight_issues(issues: Sequence[Mapping[str, Any]]) -> str:
    """Render every resource problem without hiding later chromosomes."""
    lines = [
        "Harmonisation resource preflight found %d problem%s:"
        % (len(issues), "" if len(issues) == 1 else "s")
    ]
    for issue in issues:
        chromosomes = ", ".join(str(value) for value in issue["chromosomes"])
        lines.extend([
            "- %s (chromosome%s %s)"
            % (
                issue["resource"],
                "" if len(issue["chromosomes"]) == 1 else "s",
                chromosomes,
            ),
            "  Path: %s" % issue["path"],
            "  Problem: %s" % issue["problem"],
        ])
    return "\n".join(lines)


def _basic_file_problem(path: str | Path) -> str | None:
    candidate = Path(path)
    try:
        if not candidate.is_file():
            return "file does not exist or is not a regular file"
        if candidate.stat().st_size <= 0:
            return "file is empty"
    except OSError as exc:
        return "file metadata cannot be read: %s" % exc
    return None


def _index_path(path: Path, suffixes: Sequence[str]) -> Path | None:
    for suffix in suffixes:
        candidate = Path(str(path) + suffix)
        if _basic_file_problem(candidate) is None:
            return candidate
    return None


def _run(arguments: Sequence[str], purpose: str, logger=None) -> str:
    command = [str(value) for value in arguments]
    record_file_validation(
        command[-1], "Harmonisation reference", checks=("command invocation",),
        metrics={"command": command, "purpose": purpose},
    )
    if logger is not None and hasattr(logger, "record"):
        logger.record("INPUT", "external_command", purpose=purpose, command=command)
    return run_checked_command(
        command,
        purpose,
        logger=None,
        error_type=RuntimeError,
    )


def _vcf_index_state(
    path: Path, bcftools: str, logger=None,
) -> tuple[dict[str, int | None], str | None]:
    index = _index_path(path, (".tbi", ".csi"))
    if index is None:
        return {}, (
            "BGZF VCF index is missing or empty; create a non-empty %s.tbi or "
            "%s.csi index before rerunning" % (path, path)
        )
    try:
        output = _run(
            (bcftools, "index", "--stats", str(path)),
            "inspect harmonisation reference VCF index",
            logger=logger,
        )
    except RuntimeError as exc:
        return {}, "VCF or its index is unreadable: %s" % exc
    contigs = {}
    for line in output.splitlines():
        if not line.strip():
            continue
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) < 3 or not fields[0].strip():
            return {}, "the VCF index produced a malformed contig-statistics line"
        try:
            records = None if fields[2] == "." else int(fields[2])
        except ValueError:
            return {}, "the VCF index produced a non-integer record count"
        contigs[fields[0].strip()] = records
    if not contigs:
        return {}, "the VCF index reports no contigs"
    return contigs, None


def _vcf_info_definitions(
    path: Path, bcftools: str, logger=None,
) -> tuple[dict[str, dict[str, str]], str | None]:
    try:
        header = _run(
            (bcftools, "view", "--header-only", str(path)),
            "inspect harmonisation reference VCF header",
            logger=logger,
        )
    except RuntimeError as exc:
        return {}, "VCF header is unreadable: %s" % exc
    try:
        return declared_vcf_tag_definitions(header, "INFO"), None
    except ValueError as exc:
        return {}, "VCF header is ambiguous: %s" % exc


def _fasta_index_state(path: Path) -> tuple[set[str], str | None]:
    index = Path(str(path) + ".fai")
    problem = _basic_file_problem(index)
    if problem is not None:
        return set(), (
            "FASTA index %s is unavailable: %s; create a valid .fai index "
            "before rerunning"
            % (index, problem)
        )
    contigs = set()
    try:
        with index.open("r", encoding="utf-8", errors="replace") as handle:
            for line_number, raw in enumerate(handle, start=1):
                fields = raw.rstrip("\r\n").split("\t")
                if len(fields) < 5 or not fields[0]:
                    return set(), (
                        "FASTA index has a malformed line at %d" % line_number
                    )
                try:
                    length = int(fields[1])
                    int(fields[2])
                    int(fields[3])
                    int(fields[4])
                except ValueError:
                    return set(), (
                        "FASTA index has non-integer metadata at line %d"
                        % line_number
                    )
                if length <= 0:
                    return set(), (
                        "FASTA index reports a non-positive sequence length at line %d"
                        % line_number
                    )
                if fields[0] in contigs:
                    return set(), "FASTA index repeats chromosome label %r" % fields[0]
                contigs.add(fields[0])
    except OSError as exc:
        return set(), "FASTA index cannot be read: %s" % exc
    if not contigs:
        return set(), "FASTA index contains no sequences"
    return contigs, None


def _table_header(
    path: Path,
    configured_delimiter: str,
    policies,
) -> tuple[set[str], str | None]:
    try:
        detected = resolve_delimiter(
            path,
            configured_delimiter,
            candidates=list(policies.get("input.delimiter_candidates")),
            minimum_columns=int(policies.get("input.delimiter_min_columns")),
            maximum_columns=int(policies.get("input.delimiter_max_columns")),
            sample_lines=int(policies.get("input.delimiter_sample_rows")),
        )
        with open_text(path) as handle:
            records = []
            for line in handle:
                if not line.strip() or line.startswith("##"):
                    continue
                records.append(line.rstrip("\r\n"))
                if len(records) == 2:
                    break
        if not records:
            return set(), "table has no readable header"
        if len(records) == 1:
            return set(), "table contains a header but no data rows"
        header = records[0]
        if detected.value == " ":
            columns = header.split()
        else:
            columns = next(csv.reader([header], delimiter=detected.value))
    except (OSError, UnicodeError, ValueError, csv.Error) as exc:
        return set(), "table header cannot be read: %s" % exc
    if not columns or any(not str(column).strip() for column in columns):
        return set(), "table header is empty or contains an unnamed column"
    normalized = [str(column).strip() for column in columns]
    duplicates = sorted({column for column in normalized if normalized.count(column) > 1})
    if duplicates:
        return set(), "table header contains duplicate columns: %s" % ", ".join(
            duplicates
        )
    return set(normalized), None


def _gff_contig_state(path: Path) -> tuple[set[str], str | None]:
    """Stream every feature row once; directives alone do not prove coverage."""
    contigs = set()
    try:
        with open_text(path) as handle:
            for line_number, raw in enumerate(handle, start=1):
                line = raw.strip()
                if not line:
                    continue
                if line == "##FASTA":
                    break
                if line.startswith("#"):
                    continue
                fields = raw.rstrip("\r\n").split("\t")
                if len(fields) != 9:
                    return set(), "GFF data row %d does not contain exactly 9 columns" % line_number
                if not fields[0] or any(character.isspace() for character in fields[0]):
                    return set(), "GFF data row %d has an empty or invalid chromosome label" % line_number
                start, end = int(fields[3]), int(fields[4])
                if start <= 0 or end < start:
                    return set(), "GFF data row %d has invalid 1-based start/end coordinates" % line_number
                contigs.add(fields[0])
    except (OSError, EOFError, UnicodeError, ValueError) as exc:
        return set(), "GFF file cannot be read: %s" % exc
    if not contigs:
        return set(), "GFF file contains no data records"
    return contigs, None


def _chain_mapping_state(
    path: Path,
) -> tuple[dict[str, set[str]], str | None]:
    """Read source-to-target contig names from UCSC chain headers once."""
    mappings: dict[str, set[str]] = {}
    try:
        with open_text(path) as handle:
            for line_number, raw in enumerate(handle, start=1):
                line = raw.strip()
                if not line or line.startswith("#") or not line.startswith("chain"):
                    continue
                fields = line.split()
                if fields[0] != "chain" or len(fields) != 13:
                    return {}, (
                        "chain header at line %d is not a valid 13-field UCSC "
                        "chain record" % line_number
                    )
                mappings.setdefault(fields[2], set()).add(fields[7])
    except (OSError, UnicodeError, ValueError) as exc:
        return {}, "chain file cannot be read: %s" % exc
    if not mappings:
        return {}, "chain file contains no chain headers"
    return mappings, None


def _mapping_columns(
    mapping: Mapping[str, Any], value_column: Any,
) -> tuple[set[str], str | None]:
    keys = ("chr", "pos", "a1", "a2", "delimiter")
    missing_keys = [key for key in keys if not str(mapping.get(key, "")).strip()]
    if missing_keys:
        return set(), "reference mapping is missing: %s" % ", ".join(missing_keys)
    if value_column is None or not str(value_column).strip():
        return set(), "the configured value column is missing"
    structural = {
        str(mapping["chr"]),
        str(mapping["pos"]),
        str(mapping["a1"]),
        str(mapping["a2"]),
    }
    value = str(value_column)
    if value in structural:
        return set(), (
            "the configured value column %r is also a structural coordinate/allele "
            "column" % value
        )
    return structural | {value}, None


def _read_resource_once(paths, contract, operation):
    """Cache only successful read-only checks, including companion files."""
    def check():
        result, problem = operation()
        if problem is not None:
            raise ValueError(problem)
        record_file_validation(paths[0], "Harmonisation reference", checks=(contract[0],))
        return result
    try:
        return validate_once(paths, contract, check), None
    except (OSError, ValueError, RuntimeError) as exc:
        return {}, str(exc)


def resource_preflight_file_paths(resource_maps, *, include_alternate_indexes=False):
    """Include the actual reference files and their index dependencies."""
    paths = set()
    for resources in resource_maps.values():
        for key in _RESOURCE_LABELS:
            value = resources.get(key)
            if value is None:
                continue
            path = Path(value)
            paths.add(path)
            if key in ("default_eaf_file", "default_comparison_af_file", "dbsnp_file"):
                if key == "default_eaf_file":
                    path = path.resolve()
                suffixes = (".tbi", ".csi")
                if include_alternate_indexes:
                    paths.update(
                        index for suffix in suffixes
                        if (index := _index_path(path, (suffix,))) is not None
                    )
                else:
                    index = _index_path(path, suffixes)
                    if index is not None:
                        paths.add(index)
            elif key in ("genome_fasta_file", "target_fasta"):
                paths.add(Path(str(path) + ".fai"))
                if include_alternate_indexes:
                    index = _index_path(path, (".gzi",))
                    if index is not None:
                        paths.add(index)
    return sorted(paths)


def _external_frequency_screen(path, column, mapping, policies):
    """Same normalized, deduplicated raw column as the external AF join."""
    def check():
        raw, _delimiter = read_reference_variant_table(
            path, mapping, policies, value_columns=[column],
        )
        normalized, _duplicates, _rows = prepare_reference_values(
            raw,
            {"chr": mapping["chr"], "pos": mapping["pos"], "ea": mapping["a1"], "oa": mapping["a2"]},
            column, policies,
            exact_action=str(policies.get("external_reference.exact_duplicate_action")),
            non_identical_action=str(policies.get("external_reference.non_identical_duplicate_action")),
            label="external frequency reference",
        )
        return frequency_maf_screen(normalized, column, float(policies.get("eaf.maf_decision_cutoff")))

    return validate_once(
        [path], ("harmonisation.external_frequency_screen", column, dict(mapping), policies.resolved_dict()), check,
    )


def validate_harmonisation_resource_maps(
    resource_maps: Mapping[str, Mapping[str, Any]],
    *,
    grch_version: str,
    bcftools: str,
    vcf_config: Mapping[str, Any],
    default_eaf_colmap: Mapping[str, Any],
    external_eaf_colmap: Mapping[str, Any],
    external_info_colmap: Mapping[str, Any],
    policies,
    require_default_eaf: bool,
    logger=None,
    resource_keys: Sequence[str] | None = None,
    validate_frequency_semantics: bool = True,
    resource_patterns: Mapping[str, str] | None = None,
    resource_roles: Mapping[str, str] | None = None,
    summarise_resources: bool = True,
) -> dict[str, Any]:
    """Validate every resolved resource and return serialisable provenance."""
    resource_maps = {
        chromosome: resource_maps[chromosome]
        for chromosome in retained_chromosome_scope(resource_maps, policies)
    }
    annotation_enabled = consequence_annotation_enabled(policies)
    csq_prefixes = resolve_csq_prefixes(vcf_config, grch_version) if annotation_enabled else {}
    csq_names = {}
    issues: dict[tuple[str, str, str], set[str]] = {}
    file_cache: dict[str, str | None] = {}
    identities = {}
    vcf_cache: dict[str, tuple[dict[str, int | None], str | None]] = {}
    vcf_header_cache: dict[
        str, tuple[dict[str, dict[str, str]], str | None]
    ] = {}
    fasta_cache: dict[str, tuple[set[str], str | None]] = {}
    table_cache: dict[tuple[str, str, tuple[str, ...]], str | None] = {}
    gff_cache: dict[str, tuple[set[str], str | None]] = {}
    chain_cache: dict[str, tuple[dict[str, set[str]], str | None]] = {}

    expected_info_tags = {
        field.split("/", 1)[1]
        for field in annotation_vcf_fields(
            vcf_config["external_frequency_columns"], "INFO",
        )
    }
    required_keys = list(_ALWAYS_REQUIRED_KEYS if resource_keys is None else resource_keys)
    if not annotation_enabled:
        required_keys = [key for key in required_keys if key != "annot_path"]
    if not requires_liftover(policies, grch_version):
        required_keys = [key for key in required_keys if key not in ("target_fasta", "chain_file")]
    if require_default_eaf and resource_keys is None:
        required_keys.insert(0, "default_eaf_file")

    for chromosome, resources in resource_maps.items():
        active_keys = list(required_keys)
        for optional_key in ("user_eaf_file", "user_info_file"):
            if resources.get(optional_key) is not None:
                active_keys.append(optional_key)

        for key in active_keys:
            label = _RESOURCE_LABELS[key]
            raw_path = resources.get(key)
            if raw_path is None:
                _add_issue(
                    issues, chromosome, label, None,
                    "resource path was not resolved",
                )
                continue
            path = Path(str(raw_path))
            if str(path) not in file_cache:
                file_cache[str(path)] = _basic_file_problem(path)
            problem = file_cache[str(path)]
            if problem is not None:
                _add_issue(issues, chromosome, label, path, problem)
                continue

            for dependency in resource_preflight_file_paths({chromosome: {key: path}}):
                if dependency not in identities and _basic_file_problem(dependency) is None:
                    try:
                        identity = capture_preflight_file_identities([dependency])[0]
                        identities.setdefault(identity.path, identity)
                    except (OSError, RuntimeError) as exc:
                        _add_issue(issues, chromosome, label, dependency, str(exc))

            if key in ("default_comparison_af_file", "dbsnp_file"):
                if str(path) not in vcf_cache:
                    index = _index_path(path, (".tbi", ".csi"))
                    vcf_cache[str(path)] = _read_resource_once(
                        [path, *([index] if index is not None else [])],
                        ("harmonisation.vcf_index", bcftools),
                        lambda: _vcf_index_state(path, bcftools, logger=logger),
                    )
                contigs, problem = vcf_cache[str(path)]
                if problem is not None:
                    _add_issue(issues, chromosome, label, path, problem)
                elif str(chromosome) not in contigs:
                    _add_issue(
                        issues, chromosome, label, path,
                        "indexed contigs do not include the exact chromosome label %r; "
                        "bcftools allele annotation requires matching chromosome names"
                        % str(chromosome),
                    )
                elif contigs[str(chromosome)] == 0:
                    _add_issue(
                        issues, chromosome, label, path,
                        "the indexed chromosome contains zero VCF records",
                    )
                if key == "default_comparison_af_file":
                    if str(path) not in vcf_header_cache:
                        vcf_header_cache[str(path)] = _read_resource_once(
                            [path], ("harmonisation.vcf_header", bcftools),
                            lambda: _vcf_info_definitions(path, bcftools, logger=logger),
                        )
                    definitions, header_problem = vcf_header_cache[str(path)]
                    if header_problem is not None:
                        _add_issue(issues, chromosome, label, path, header_problem)
                    else:
                        missing = sorted(expected_info_tags - set(definitions))
                        if missing:
                            _add_issue(
                                issues, chromosome, label, path,
                                "VCF header is missing configured INFO tag%s: %s"
                                % ("" if len(missing) == 1 else "s", ", ".join(missing)),
                            )
                        invalid = sorted(
                            tag for tag in expected_info_tags.intersection(definitions)
                            if definitions[tag].get("type") != "Float"
                            or definitions[tag].get("number") != "A"
                        )
                        if invalid:
                            details = ", ".join(
                                "%s(Number=%s,Type=%s)" % (
                                    tag,
                                    definitions[tag].get("number", "missing"),
                                    definitions[tag].get("type", "missing"),
                                )
                                for tag in invalid
                            )
                            _add_issue(
                                issues, chromosome, label, path,
                                "configured frequency INFO tags must be alternate-"
                                "allele values (Number=A, Type=Float): %s"
                                % details,
                            )

            elif key in ("genome_fasta_file", "target_fasta"):
                if str(path) not in fasta_cache:
                    fasta_cache[str(path)] = _read_resource_once(
                        [path, Path(str(path) + ".fai")], ("harmonisation.fasta_index",),
                        lambda: _fasta_index_state(path),
                    )
                contigs, problem = fasta_cache[str(path)]
                if problem is not None:
                    _add_issue(issues, chromosome, label, path, problem)
                elif key == "genome_fasta_file" and str(chromosome) not in contigs:
                    _add_issue(
                        issues, chromosome, label, path,
                        "FASTA index does not include the exact chromosome label %r"
                        % str(chromosome),
                    )

            elif key in ("default_eaf_file", "user_eaf_file", "user_info_file"):
                if key == "default_eaf_file":
                    mapping = default_eaf_colmap
                    value_column = resources.get("default_eaf_reference_column")
                elif key == "user_eaf_file":
                    mapping = external_eaf_colmap
                    value_column = resources.get("user_eaf_column")
                else:
                    mapping = external_info_colmap
                    value_column = resources.get("user_info_column")
                required_columns, mapping_problem = _mapping_columns(
                    mapping, value_column,
                )
                if mapping_problem is not None:
                    _add_issue(issues, chromosome, label, path, mapping_problem)
                    continue
                cache_key = (
                    str(path), str(mapping["delimiter"]),
                    tuple(sorted(required_columns)),
                )
                if cache_key not in table_cache:
                    columns, header_problem = _read_resource_once(
                        [path], ("harmonisation.table_header", str(mapping["delimiter"]), policies.resolved_dict()),
                        lambda: _table_header(path, str(mapping["delimiter"]), policies),
                    )
                    if header_problem is not None:
                        table_cache[cache_key] = header_problem
                    else:
                        missing = sorted(required_columns - columns)
                        table_cache[cache_key] = (
                            None if not missing else
                            "table header is missing configured column%s: %s"
                            % ("" if len(missing) == 1 else "s", ", ".join(missing))
                        )
                problem = table_cache[cache_key]
                if problem is not None:
                    _add_issue(issues, chromosome, label, path, problem)

            elif key == "annot_path":
                if str(path) not in gff_cache:
                    gff_cache[str(path)] = _read_resource_once(
                        [path], ("harmonisation.gff_feature_contigs",), lambda: _gff_contig_state(path),
                    )
                _contigs, problem = gff_cache[str(path)]
                if problem is not None:
                    _add_issue(issues, chromosome, label, path, problem)
            elif key == "chain_file":
                if str(path) not in chain_cache:
                    chain_cache[str(path)] = _read_resource_once(
                        [path], ("harmonisation.chain_mapping",), lambda: _chain_mapping_state(path),
                    )
                _mappings, problem = chain_cache[str(path)]
                if problem is not None:
                    _add_issue(issues, chromosome, label, path, problem)

        # Mapping checks stay outside the cached raw scans: a different build
        # or prefix policy must never reuse an earlier compatibility decision.
        gff_path = resources.get("annot_path")
        fasta_path = resources.get("genome_fasta_file")
        gff_state = gff_cache.get(str(gff_path))
        fasta_state = fasta_cache.get(str(fasta_path))
        if gff_state and fasta_state and gff_state[1] is None and fasta_state[1] is None:
            names = {"vcf": str(chromosome)}
            for role, state, path, label in (
                ("gff", gff_state, gff_path, _RESOURCE_LABELS["annot_path"]),
                ("fasta", fasta_state, fasta_path, _RESOURCE_LABELS["genome_fasta_file"]),
            ):
                try:
                    csq_contig_lookup(state[0], csq_prefixes[role], role)
                    expected = csq_target_contig(str(chromosome), csq_prefixes, role)
                    if expected not in state[0]:
                        raise ValueError(
                            "CSQ expects chromosome %r for VCF chromosome %r, but it "
                            "is absent from this resource" % (expected, str(chromosome))
                        )
                    names[role] = expected
                except ValueError as exc:
                    _add_issue(
                        issues, chromosome, label, path,
                        "%s. Check %s.%s (%s prefix %r)."
                        % (exc, CSQ_PREFIX_CONFIG_KEY, grch_version, role, csq_prefixes[role]),
                    )
            csq_names[str(chromosome)] = names

        chain_path = resources.get("chain_file")
        target_fasta_path = resources.get("target_fasta")
        if chain_path is not None and target_fasta_path is not None:
            chain_state = chain_cache.get(str(chain_path))
            target_fasta_state = fasta_cache.get(str(target_fasta_path))
            if (
                chain_state is not None
                and chain_state[1] is None
                and target_fasta_state is not None
                and target_fasta_state[1] is None
            ):
                target_labels = chain_state[0].get(str(chromosome), set())
                if not target_labels:
                    _add_issue(
                        issues, chromosome, _RESOURCE_LABELS["chain_file"],
                        chain_path,
                        "chain file has no mapping from source chromosome label %r"
                        % str(chromosome),
                    )
                elif not target_labels.intersection(target_fasta_state[0]):
                    _add_issue(
                        issues, chromosome, _RESOURCE_LABELS["target_fasta"],
                        target_fasta_path,
                        "FASTA index contains none of the target contig labels "
                        "mapped by the chain for source chromosome %r: %s"
                        % (str(chromosome), ", ".join(sorted(target_labels))),
                    )

    # File identity alone is not an error. A MAF-like source cannot validate
    # itself, even via another path, symlink, hard link or population column.
    for chromosome, resources in resource_maps.items():
        if not validate_frequency_semantics:
            break
        external = resources.get("user_eaf_file")
        reference = resources.get("default_eaf_file")
        if external is None or reference is None:
            continue
        try:
            if not os.path.samefile(external, reference):
                continue
            column = resources.get("user_eaf_column")
            required, problem = _mapping_columns(external_eaf_colmap, column)
            if problem is not None:
                continue
            cache_key = (str(external), str(external_eaf_colmap["delimiter"]), tuple(sorted(required)))
            if cache_key not in table_cache or table_cache[cache_key] is not None:
                continue
            screen = _external_frequency_screen(external, column, external_eaf_colmap, policies)
            if screen["maf_like"]:
                raise ValueError(
                    "External AF column %r is MAF-like: %.2f%% of %d usable frequencies are at or below 0.5 "
                    "(cutoff %.2f%%). external_eaf_file and modules.harmonisation.default_eaf.source "
                    "resolve to the same file, so this source cannot independently validate itself. "
                    "Configure an independent default_eaf.source with compatible build, alleles and population."
                    % (column, 100 * screen["low_fraction_of_usable"], screen["usable"], 100 * screen["decision_cutoff"])
                )
            record_file_validation(external, "External allele-frequency source", checks=("independent reference when MAF-like",), metrics=screen)
        except Exception as exc:
            _add_issue(issues, chromosome, "external/default AF compatibility", external, str(exc))
            record_file_validation(external, "External allele-frequency source", status="failed", message=str(exc))

    if summarise_resources:
        register_resource_summaries(resource_maps, [*required_keys, "user_eaf_file", "user_info_file"],
            patterns=resource_patterns, roles=resource_roles)
    records = _issue_records(issues)
    if records:
        raise ResourcePreflightError(records)

    require_unchanged_preflight_files(identities.values())
    return {
        "status": "passed",
        "consequence_annotation_naming": {
            "source_build": grch_version, "prefixes": csq_prefixes,
            "chromosomes": csq_names,
        },
        "file_identities": [{**asdict(value), "path": str(value.path)} for value in identities.values()],
        "chromosomes": sorted(resource_maps, key=chromosome_sort_key),
        "require_default_eaf": bool(require_default_eaf),
        "unique_resource_files_checked": len(file_cache),
        "indexed_vcfs_checked": len(vcf_cache),
        "frequency_vcf_headers_checked": len(vcf_header_cache),
        "fasta_indexes_checked": len(fasta_cache),
        "table_headers_checked": len(table_cache),
        "structured_text_files_checked": len(gff_cache) + len(chain_cache),
        "resources_by_chromosome": {
            str(chromosome): dict(resources)
            for chromosome, resources in resource_maps.items()
        },
    }


def preflight_resource_identities(summary):
    """Restore invocation-local identities from serialisable resource evidence."""
    return tuple(PreflightFileIdentity(**{**item, "path": Path(item["path"])})
                 for item in summary["file_identities"])


def recheck_preflighted_resource_map(
    chromosome: str,
    resources: Mapping[str, Any],
    *,
    require_default_eaf: bool,
    liftover_enabled: bool = True,
    annotation_enabled: bool = True,
) -> None:
    """Cheap worker-side guard against resources disappearing after preflight."""
    issues: dict[tuple[str, str, str], set[str]] = {}
    active_keys = [key for key in _ALWAYS_REQUIRED_KEYS
                   if liftover_enabled or key not in ("target_fasta", "chain_file")]
    if not annotation_enabled:
        active_keys.remove("annot_path")
    if require_default_eaf:
        active_keys.insert(0, "default_eaf_file")
    active_keys.extend(
        key for key in ("user_eaf_file", "user_info_file")
        if resources.get(key) is not None
    )
    for key in active_keys:
        path = resources.get(key)
        if path is None:
            _add_issue(
                issues, chromosome, _RESOURCE_LABELS[key], None,
                "resource path was not resolved",
            )
            continue
        problem = _basic_file_problem(path)
        if problem is not None:
            _add_issue(issues, chromosome, _RESOURCE_LABELS[key], path, problem)
            continue
        if key in ("default_comparison_af_file", "dbsnp_file") and _index_path(
            Path(path), (".tbi", ".csi"),
        ) is None:
            _add_issue(
                issues, chromosome, _RESOURCE_LABELS[key], path,
                "VCF index disappeared after dataset preflight",
            )
        if key in ("genome_fasta_file", "target_fasta") and _basic_file_problem(
            Path(str(path) + ".fai")
        ) is not None:
            _add_issue(
                issues, chromosome, _RESOURCE_LABELS[key], path,
                "FASTA index disappeared after dataset preflight",
            )
    records = _issue_records(issues)
    if records:
        raise ResourcePreflightError(records)


__all__ = [
    "ResourcePreflightError",
    "format_resource_preflight_issues",
    "recheck_preflighted_resource_map",
    "validate_harmonisation_resource_maps",
]
