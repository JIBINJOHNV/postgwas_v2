"""Resolve canonical visualization settings and validate inputs and plotted outputs."""
from __future__ import annotations

from contextlib import ExitStack
import csv
import gzip
import json
import math
import os
import re
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory, TemporaryFile

from postgwas.config import load_run_configuration_for_module
from postgwas.config.cli_overrides import explicit_overrides
from postgwas.core.paths import configured_output_path, require_nonempty_file, resolve_executable
from postgwas.core.input_validation import validate_once
from postgwas.core.vcf import declared_vcf_tag_definitions, validate_indexed_vcf
from postgwas.core.ui import SUMMARY_CARD_LABEL_WIDTH, print_screen_block, screen_field, screen_line

_SHARED_PLOT_OPTIONS = {
    "plot_type": "plot_type", "width": "width", "height": "height", "fontsize": "font_size",
}
_MANHATTAN_OPTIONS = {
    "nauto": "autosome_count", "min_af": "minimum_af",
    "min_lp": "minimum_neglog10_p", "loglog_pval": "loglog_pvalue",
    "max_height": "maximum_height",
    "spacing": "chromosome_spacing",
    "allelic_shift": "allelic_shift",
    "point_size": "manhattan_point_size_override",
}
_CONSEQUENCE_OPTIONS = {
    "consequence_info_field": "consequence_info_field",
    "highlight_terms": "coding_terms",
    "highlight_min_lp": "highlight_min_lp",
}
_PLOT_OPTIONS = {**_SHARED_PLOT_OPTIONS, **_MANHATTAN_OPTIONS}


def resolve_plot_inputs(args):
    """Share the read-only direct/pipeline boundary without creating outputs."""
    overrides = explicit_overrides(args, {
        **_PLOT_OPTIONS, **_CONSEQUENCE_OPTIONS, "save_plot_data": "save_plot_data",
        "threads": "execution.threads", "memory_gb": "execution.memory_gb",
    })
    if "coding_terms" in overrides:
        overrides["flag_coding"] = True
    configuration = load_run_configuration_for_module(
        "visualization", getattr(args, "run_config", None),
        module_overrides=overrides,
    )
    module = configuration.modules.visualization
    if module.plot_type == "qq":
        flags = ", ".join(
            "--" + name.replace("_", "-")
            for name in (*_MANHATTAN_OPTIONS, *_CONSEQUENCE_OPTIONS)
            if hasattr(args, name)
        )
        if flags:
            raise ValueError(f"Use --plot-type manhattan or both with {flags}")
    if not module.flag_coding:
        flags = ", ".join(
            "--" + name.replace("_", "-")
            for name in ("consequence_info_field", "highlight_min_lp") if hasattr(args, name)
        )
        if flags:
            raise ValueError(f"Use --highlight-terms with {flags}")
    bcftools = resolve_executable(configuration.resources.executables.bcftools, "bcftools")
    rscript = resolve_executable(configuration.resources.executables.rscript, "Rscript")
    script = require_nonempty_file(Path(__file__).parent / "resources" / "assoc_plot.R", "visualization R adapter")
    required = ["INFO/" + module.allelic_shift_field if module.allelic_shift else "FORMAT/" + module.pvalue_field]
    if module.plot_type != "qq" and module.minimum_af > 0:
        required.append("FORMAT/" + module.frequency_field)
    contract = configuration.modules.formatting.input_contract
    indexed = validate_indexed_vcf(
        args.vcf, args.dataset_id, bcftools,
        genome_build_header="##" + contract.genome_build_metadata,
        supported_genome_builds=contract.supported_genome_builds,
        required_fields=required,
        provenance_headers=contract.provenance_headers.model_dump(),
        expected_genome_build=getattr(args, "genome_build", None),
    )
    for field in required:
        category, tag = field.split("/", 1)
        definition = declared_vcf_tag_definitions(indexed.header, category)[tag]
        # One LP/AF per association; AS is the two-count binomial input.
        expected_numbers = {"2"} if field == "INFO/" + module.allelic_shift_field else {"1", "A"}
        if definition.get("number") not in expected_numbers or definition.get("type") not in {"Float", "Integer"}:
            raise ValueError("%s must be numeric with Number in %s" % (field, sorted(expected_numbers)))
    try:
        runtime = validate_once(
            (rscript, script),
            {"validator": "visualization_r_runtime", "environment": {
                key: os.environ.get(key) for key in (
                    "R_HOME", "R_LIBS", "R_LIBS_USER", "R_LIBS_SITE",
                    "R_PROFILE", "R_PROFILE_USER", "R_ENVIRON", "R_ENVIRON_USER",
                )
            }},
            lambda: subprocess.run(
                [rscript, str(script), "--check-runtime"], stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT, text=True, check=True,
            ).stdout.strip(),
        )
    except subprocess.CalledProcessError as exc:
        raise RuntimeError("Visualization R runtime check failed; verify the configured Rscript and compatible R libraries: %s" % exc.stdout) from exc
    observed_terms = ()
    if module.plot_type != "qq" and module.flag_coding:
        info_tags = declared_vcf_tag_definitions(indexed.header, "INFO")
        if module.consequence_info_field not in info_tags:
            raise ValueError(
                f"Cannot highlight consequences. VCF has no INFO/{module.consequence_info_field} annotation. "
                f"Declared INFO tags: {', '.join(sorted(info_tags)) or 'none'}."
            )
        try:
            columns = validate_once(
                (bcftools, indexed.vcf),
                {"validator": "visualization_consequence_header",
                 "annotation": module.consequence_info_field,
                 "plugins": os.environ.get("BCFTOOLS_PLUGINS")},
                lambda: subprocess.run(
                    [bcftools, "+split-vep", str(indexed.vcf), "--annotation", module.consequence_info_field, "--list"],
                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True,
                ).stdout,
            )
        except subprocess.CalledProcessError as exc:
            raise RuntimeError("Coding highlighting requires a working bcftools split-vep plugin and structured consequence header: %s" % exc.stderr) from exc
        if module.consequence_field not in columns.split():
            raise ValueError("Configured consequence field is absent from the split-vep annotation header: %s" % module.consequence_field)
        if "coding_terms" in overrides:
            observed_terms = validate_once(
                (bcftools, indexed.vcf, *(entry[0] for entry in indexed.index_identities)),
                {"validator": "visualization_consequence_inventory",
                 "annotation": module.consequence_info_field, "field": module.consequence_field,
                 "plugins": os.environ.get("BCFTOOLS_PLUGINS")},
                lambda: _observed_consequence_terms(indexed, module),
            )
            module.coding_terms = _resolve_highlight_terms(
                module.coding_terms, observed_terms, module.coding_preset_terms,
                module.consequence_info_field,
            )
    return configuration, indexed, rscript, runtime, observed_terms


def _resolve_highlight_terms(requested, observed, coding_preset, info_tag):
    observed_by_name = {term.lower(): term for term in observed}
    explicit = {term.lower(): term for term in requested if term.lower() != "coding"}
    missing = explicit.keys() - observed_by_name.keys()
    if missing:
        raise ValueError(
            f"Cannot highlight terms absent from INFO/{info_tag}: "
            f"{', '.join(explicit[key] for key in explicit if key in missing)}. "
            f"Available terms: {', '.join(observed) or 'none'}."
        )
    selected = dict.fromkeys(explicit)
    if any(term.lower() == "coding" for term in requested):
        coding = [term.lower() for term in coding_preset if term.lower() in observed_by_name]
        if not coding:
            raise ValueError(
                f"Cannot highlight the coding preset. INFO/{info_tag} has no matching terms. "
                f"Available terms: {', '.join(observed) or 'none'}."
            )
        selected.update(dict.fromkeys(coding))
    return [observed_by_name[key] for key in selected]


def _observed_consequence_terms(indexed, module):
    """Read the full VCF consequence vocabulary without retaining per-variant data."""
    command = [
        indexed.bcftools, "+split-vep", "--annotation", module.consequence_info_field,
        "--format", f"%{module.consequence_field}\\n", str(indexed.vcf),
    ]
    terms = set()
    with TemporaryFile() as errors, subprocess.Popen(
        command, stdout=subprocess.PIPE, stderr=errors, text=True,
    ) as process:
        for line in process.stdout:
            for value in re.split(r"[,\s&]+", line.strip()):
                term = value.lstrip("*")
                if term and term != ".":
                    terms.add(term)
        if process.wait():
            errors.seek(max(0, errors.tell() - 4096))
            raise RuntimeError(
                f"Could not list consequences from INFO/{module.consequence_info_field}: "
                f"{errors.read().decode(errors='replace').strip()}"
            )
    return tuple(sorted(terms, key=lambda term: (term.lower(), term)))


def _validate_plot_image(path, file_format):
    require_nonempty_file(path, f"Visualization {file_format.upper()} plot")
    with path.open("rb") as plot:
        # File signatures are format protocol invariants.
        if file_format == "svg":
            header = plot.read(8192)
            plot.seek(max(0, path.stat().st_size - 8192))
            valid = b"<svg" in header and plot.read().rstrip().endswith(b"</svg>")
        elif file_format == "pdf":
            valid = plot.read(5) == b"%PDF-"
        else:
            valid = plot.read(8) == b"\x89PNG\r\n\x1a\n"
    if not valid:
        raise ValueError(f"Visualization output is not a valid {file_format.upper()} file")


def _validate_manhattan_audit(path, input_records):
    coordinate_fields = ("pos", "raw_lp", "lp", "chrompos")
    required_fields = {"chrom", "source_chrom", *coordinate_fields}
    with gzip.open(require_nonempty_file(path, "Manhattan point audit"), "rt",
                   encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        if not required_fields.issubset(reader.fieldnames or ()):
            raise ValueError("Missing required Manhattan point audit columns")
        rows = 0
        for rows, row in enumerate(reader, 1):
            if None in row or None in row.values() or not row["chrom"] or not row["source_chrom"]:
                raise ValueError("Incomplete Manhattan point audit record")
            values = [float(row[key]) for key in coordinate_fields]
            if not all(math.isfinite(value) and value >= 0 for value in values) or values[0] < 1:
                raise ValueError("Invalid coordinate or association statistic in Manhattan point audit")
    if not rows or rows > input_records:
        raise ValueError("Manhattan point count is empty or exceeds the input record count")
    return rows


def _validate_qq_audit(path, input_records):
    with gzip.open(require_nonempty_file(path, "QQ point audit"), "rt",
                   encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle)
        if next(reader, None) != ["rank", "expected_lp", "observed_lp"]:
            raise ValueError("Unexpected QQ point audit columns")
        count = 0
        inferred_total = None
        previous = math.inf
        for count, (rank, expected, observed) in enumerate(reader, 1):
            expected, observed = float(expected), float(observed)
            if (int(rank) != count or not math.isfinite(expected) or expected < 0
                    or not 0 <= observed <= previous or not math.isfinite(observed)):
                raise ValueError("Invalid rank or LP ordering in QQ point audit")
            if inferred_total is None:
                if expected > math.log10(input_records + 1) + 1e-12:
                    raise ValueError("QQ point audit exceeds input record count")
                inferred_total = round(10 ** expected) - 1
            if not math.isclose(expected, math.log10((inferred_total + 1) / count), abs_tol=1e-12):
                raise ValueError("Invalid expected LP in QQ point audit")
            previous = observed
    if not count or count != inferred_total or count > input_records:
        raise ValueError("QQ point count is empty, exceeds the input count or disagrees with its ranks")
    return count


def _manhattan_exclusions(path, plotted_records, input_records):
    keys = ("query_excluded", "zero_total", "lp_excluded", "outside_chromosomes", "above_ceiling")
    with require_nonempty_file(path, "Manhattan exclusion audit").open(newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != list(keys):
            raise ValueError("Unexpected Manhattan exclusion audit columns")
        row = next(reader, None)
        if row is None or next(reader, None) is not None:
            raise ValueError("Expected one Manhattan exclusion audit record")
        counts = {key: int(row[key]) for key in keys}
    if min(counts.values()) < 0 or sum(counts.values()) + plotted_records != input_records:
        raise ValueError("Manhattan plotted and excluded counts do not reconcile with the input")
    return counts


def print_visualization_results(outputs, summary, output_directory):
    """Print saved results after pipeline progress and before final success."""
    field_style = {"indent": 6, "label_width": SUMMARY_CARD_LABEL_WIDTH}
    lines = ["", screen_line("success", "Visualization results", indent=2)]

    def field(kind, label, value, *, path_value=False):
        lines.append(screen_field(kind, label, value, path_value=path_value, **field_style))

    if summary:
        field("count", "Input VCF records", f"{summary['input']:,}")
    if manhattan := summary.get("manhattan"):
        input_records = summary["input"]
        minimum_lp = manhattan["min_lp"]
        query_excluded = manhattan["query_excluded"]
        field("count", "Manhattan plotted", f"{manhattan['plotted']:,}")
        field("count", "Manhattan excluded", f"{input_records - manhattan['plotted']:,}")
        minimum_af = manhattan["min_af"]
        ceiling = manhattan["max_lp"]
        criteria = f"−log₁₀(P) ≥ {minimum_lp:g}"
        if minimum_af:
            criteria += f"; AF > {minimum_af:g} and < {1 - minimum_af:g}"
        if ceiling is not None:
            criteria += f"; −log₁₀(P) ≤ {ceiling:g}"
        field("info", "Manhattan cutoffs", criteria)
        if query_excluded:
            label = "Input cutoff or missing LP"
            if not minimum_af and minimum_lp > 0 and "qq" in summary:
                missing_lp = input_records - summary["qq"]["ranked"]
                if missing_lp <= query_excluded and not manhattan["lp_excluded"]:
                    field("count", "Missing P-value", f"{missing_lp:,}")
                    query_excluded -= missing_lp
                    label = "Below minimum LP"
            field("count", label, f"{query_excluded:,}")
        for key, label in (
            ("zero_total", "Zero allele counts"),
            ("lp_excluded", "Missing LP or below cut"),
            ("outside_chromosomes", "Outside selected chromosomes"),
            ("above_ceiling", "Above maximum LP"),
        ):
            if manhattan[key]:
                field("count", label, f"{manhattan[key]:,}")
    if qq := summary.get("qq"):
        field("count", "QQ ranked", f"{qq['ranked']:,}")
        field("count", "QQ missing P-value", f"{summary['input'] - qq['ranked']:,}")

    field("info", "Output directory", str(output_directory), path_value=True)
    file_labels = {"log": "Visualization log", "plot_data_csv": "Manhattan point data", "qq_points": "QQ point data"}
    for key, path in outputs.items():
        label = file_labels.get(key)
        if label is None:
            plot = "QQ" if key.startswith("qq_") else "Manhattan"
            label = f"{plot} {Path(path).suffix[1:].upper()}"
        field("info", label, path, path_value=True)
    print_screen_block("\n".join(lines))


def run_visualization(args, *, summary=None):
    """Render checked plots and publish compressed point data when requested."""
    configuration, indexed, rscript, runtime, observed_terms = resolve_plot_inputs(args)
    module = configuration.modules.visualization
    file_format = module.file_format
    image_formats = dict.fromkeys((file_format, *module.additional_plot_formats))
    patterns = {"log": module.log_file}
    point_patterns = {}
    images = {}
    for plot_type in ("manhattan", "qq"):
        if module.plot_type not in ("both", plot_type):
            continue
        if plot_type == "qq":
            pattern = module.qq_output_file
            point_patterns["qq_points"] = module.qq_points_file
        else:
            pattern = module.output_file
            point_patterns["plot_data_csv"] = module.plot_data_csv_file
        primary = configured_output_path(
            args.output_directory, pattern, reject_symlinks=True,
            dataset_id=args.dataset_id, file_format=file_format,
        )
        images.update({
            (plot_type, kind): primary if kind == file_format else primary.with_suffix(f".{kind}")
            for kind in image_formats
        })
    if module.save_plot_data:
        patterns.update(point_patterns)
    paths = {
        key: configured_output_path(
            args.output_directory, pattern, reject_symlinks=True, dataset_id=args.dataset_id,
        )
        for key, pattern in patterns.items()
    }
    destinations = {*images.values(), *paths.values()}
    inputs = {indexed.vcf, *(entry[0] for entry in indexed.index_identities)}
    if len(destinations) != len(images) + len(paths) or destinations & inputs:
        raise ValueError("Visualization plots, log, audits, input VCF and index paths must be distinct")
    if any(path.is_symlink() for path in images.values()):
        raise ValueError("Refusing a symlinked visualization image destination")
    script = Path(__file__).parent / "resources" / "assoc_plot.R"
    options = {
        "vcf": indexed.vcf, "genome": indexed.genome_build,
        "bcftools": indexed.bcftools,
        "threads": configuration.execution.threads,
        "significance": module.significance_threshold, "suggestive": module.suggestive_threshold,
        "single-height": module.single_chromosome_height, "genome-height": module.genomewide_height,
        "dpi": module.png_dpi, "lp-field": module.pvalue_field,
        "af-field": module.frequency_field, "as-field": module.allelic_shift_field,
        "consequence-field": module.consequence_field,
        "consequence-info-field": module.consequence_info_field,
        "coding-terms": ",".join(module.coding_terms),
        "chromosome-label-policy": module.chromosome_label_policy,
        "chromosome-prefix": module.chromosome_prefix,
        "axis-label-rows": module.axis_label_rows,
        "axis-label-angle": module.axis_label_angle,
        "axis-label-fontsize": module.axis_label_font_size,
        "y-axis-tick-fontsize": module.y_axis_tick_font_size,
        "y-axis-title-fontsize": module.y_axis_title_font_size,
        "axis-tick-length-pt": module.axis_tick_length_pt,
        "extreme-lp-threshold": module.extreme_lp_threshold,
        "extreme-lp-break": module.extreme_lp_break,
        "extreme-lp-gap-fraction": module.extreme_lp_gap_fraction,
        "extreme-upper-scale-ratio": module.extreme_upper_scale_ratio,
        "caption-fontsize": module.caption_font_size,
        "caption-template": module.caption_template,
        "input-records": indexed.variant_count,
        "qq-height": module.qq_height,
        "qq-render-max-points": module.qq_render_max_points,
        "qq-point-color": module.qq_point_color,
        "qq-reference-color": module.qq_reference_color,
        "qq-point-size": module.qq_point_size,
        "qq-reference-line-width": module.qq_reference_line_width,
    }
    if module.plot_type != "qq":
        size = module.manhattan_point_size_override or module.manhattan_point_size
        scale = size / module.manhattan_point_size
        options.update({
            "manhattan-axis-line-width": module.manhattan_axis_line_width,
            "manhattan-point-size": size,
            "manhattan-point-stroke": module.manhattan_point_stroke * scale,
            "manhattan-coding-point-size": module.manhattan_coding_point_size * scale,
            "highlight-min-lp": module.effective_highlight_min_lp if module.flag_coding else None,
        })
    options.update({key.replace("_", "-"): getattr(module, value) for key, value in _PLOT_OPTIONS.items() if key not in {"allelic_shift", "point_size"}})
    for path in destinations:
        path.parent.mkdir(parents=True, exist_ok=True)
    title = {"both": "Manhattan and QQ plots", "manhattan": "Manhattan plot", "qq": "QQ plot"}[module.plot_type]
    print_screen_block(screen_line("analysis", f"Generating {title}", indent=6))
    metrics = {"input": indexed.variant_count}
    with ExitStack() as stack:
        log = stack.enter_context(paths["log"].open("w", encoding="utf-8"))
        image_options = {
            (plot_type, kind): f"qq-{kind}" if plot_type == "qq" else kind
            for plot_type, kind in images
        }
        artifacts = {image_options[key]: path for key, path in images.items()}
        artifacts.update({key.replace("_", "-"): path for key, path in paths.items() if key != "log"})
        staging = {
            parent: Path(stack.enter_context(TemporaryDirectory(dir=parent)))
            for parent in dict.fromkeys(path.parent for path in artifacts.values())
        }
        staged = {key: staging[path.parent] / path.name for key, path in artifacts.items()}
        if not module.save_plot_data or "plot_data_csv" in point_patterns:
            temporary_audits = Path(stack.enter_context(
                TemporaryDirectory(dir=Path(args.output_directory).expanduser())
            ))
            if not module.save_plot_data:
                staged.update({
                    key.replace("_", "-"): temporary_audits / f"{key}.csv.gz"
                    for key in point_patterns
                })
            if "plot-data-csv" in staged:
                counts_path = temporary_audits / "manhattan-counts.csv"
                options["manhattan-counts"] = counts_path
        options.update(staged)
        command = [rscript, str(require_nonempty_file(script, "visualization R adapter"))]
        command.extend("--%s=%s" % (key, value) for key, value in options.items() if value is not None)
        if module.allelic_shift:
            command.append("--as")
        if module.plot_type != "qq" and module.flag_coding:
            command.append("--csq")
        if observed_terms:
            command.append("--exact-highlight-terms")
            log.write("AVAILABLE CONSEQUENCE TERMS: " + ", ".join(observed_terms) + "\n")
        log.write("RESOLVED CONFIGURATION:\n" + json.dumps(module.model_dump(mode="json"), indent=2) + "\n")
        log.write("INPUT RECORDS: %s\nCOMMAND: %s\n" % (indexed.variant_count, shlex.join(command)))
        log.write("RUNTIME: %s\n" % runtime)
        log.write("DESTINATIONS:\n" + "\n".join(f"{key}: {path}" for key, path in artifacts.items()) + "\n")
        log.flush()
        try:
            subprocess.run(command, stdout=log, stderr=log, text=True, check=True)
            for key, option in image_options.items():
                _validate_plot_image(staged[option], key[1])
            if "plot-data-csv" in staged:
                rows = _validate_manhattan_audit(staged["plot-data-csv"], indexed.variant_count)
                exclusions = _manhattan_exclusions(counts_path, rows, indexed.variant_count)
                metrics["manhattan"] = {
                    **exclusions, "plotted": rows, "min_lp": module.minimum_neglog10_p,
                    "min_af": module.minimum_af, "max_lp": module.maximum_height,
                }
                log.write("MANHATTAN EXCLUSIONS: " + json.dumps(exclusions, sort_keys=True) + "\n")
                log.write("VALIDATED: %s plotted records; %s excluded by configured filters or missing LP.\n" % (
                    rows, indexed.variant_count - rows,
                ))
            if "qq-points" in staged:
                rows = _validate_qq_audit(staged["qq-points"], indexed.variant_count)
                metrics["qq"] = {"ranked": rows}
            for key, destination in artifacts.items():
                staged[key].replace(destination)
        except Exception as exc:
            log.write("FAILED: %s\n" % exc)
            raise RuntimeError(f"{title} failed; see {paths['log']}: {exc}") from exc
    if summary is not None:
        summary.update(metrics)
    return {
        ("qq_plot" if plot_type == "qq" else "plot") + (f"_{kind}" if kind != file_format else ""): str(path)
        for (plot_type, kind), path in images.items()
    } | {key: str(value) for key, value in paths.items()}
