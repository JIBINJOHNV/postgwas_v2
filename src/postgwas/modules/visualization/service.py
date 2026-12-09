"""Resolve canonical visualization settings and validate inputs and plotted outputs."""
from __future__ import annotations

from contextlib import ExitStack
import csv
from itertools import zip_longest
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory

from postgwas.config import load_run_configuration_for_module
from postgwas.config.cli_overrides import explicit_overrides
from postgwas.core.paths import configured_output_path, require_nonempty_file, resolve_executable
from postgwas.core.input_validation import validate_once
from postgwas.core.vcf import declared_vcf_tag_definitions, validate_indexed_vcf
from postgwas.core.ui import print_screen_block, screen_field, screen_line

_SHARED_PLOT_OPTIONS = {
    "plot_type": "plot_type", "width": "width", "height": "height", "fontsize": "font_size",
}
_MANHATTAN_OPTIONS = {
    "nauto": "autosome_count", "min_af": "minimum_af",
    "min_lp": "minimum_neglog10_p", "loglog_pval": "loglog_pvalue",
    "max_height": "maximum_height",
    "spacing": "chromosome_spacing",
    "allelic_shift": "allelic_shift", "csq": "flag_coding",
}
_PLOT_OPTIONS = {**_SHARED_PLOT_OPTIONS, **_MANHATTAN_OPTIONS}


def _plot_output_path(args, module):
    requested_root = Path(args.output_directory).expanduser().absolute()
    root = requested_root.resolve()
    explicit = getattr(args, module.file_format, None)
    if not explicit:
        return configured_output_path(
            root, module.qq_output_file if module.plot_type == "qq" else module.output_file,
            reject_symlinks=True,
            dataset_id=args.dataset_id, file_format=module.file_format,
        )

    path = Path(explicit).expanduser()
    try:
        relative = path
        if path.is_absolute():
            base = requested_root if path.is_relative_to(requested_root) else root
            relative = path.relative_to(base)
        output = configured_output_path(root, "{image}", image=relative, reject_symlinks=True)
        if output == root:
            raise ValueError("the path names the output directory itself")
    except ValueError as exc:
        raise ValueError(
            f"--{module.file_format} must name an image inside the visualization output directory "
            f"{root}: {exc}"
        ) from exc
    return output


def resolve_plot_inputs(args):
    """Share the read-only direct/pipeline boundary without creating outputs."""
    overrides = explicit_overrides(args, {
        **_PLOT_OPTIONS, "threads": "execution.threads", "memory_gb": "execution.memory_gb",
    })
    if getattr(args, "pdf", None) and getattr(args, "png", None):
        raise ValueError("--pdf and --png are mutually exclusive")
    if getattr(args, "pdf", None) or getattr(args, "png", None):
        overrides["file_format"] = "png" if getattr(args, "png", None) else "pdf"
    configuration = load_run_configuration_for_module(
        "visualization", getattr(args, "run_config", None),
        module_overrides=overrides,
    )
    module = configuration.modules.visualization
    if module.plot_type == "qq":
        flags = ", ".join(
            "--" + name.replace("_", "-")
            for name, key in _MANHATTAN_OPTIONS.items() if key in overrides
        )
        if flags:
            raise ValueError(f"Use --plot-type manhattan or both with {flags}")
    if getattr(args, module.file_format, None):
        _plot_output_path(args, module)
    bcftools = resolve_executable(configuration.resources.executables.bcftools, "bcftools")
    rscript = resolve_executable(configuration.resources.executables.rscript, "Rscript")
    script = require_nonempty_file(Path(__file__).parent / "resources" / "assoc_plot.R", "visualization R adapter")
    required = ["INFO/" + module.allelic_shift_field if module.allelic_shift else "FORMAT/" + module.pvalue_field]
    if module.plot_type != "qq" and module.minimum_af > 0:
        required.append("FORMAT/" + module.frequency_field)
    if module.plot_type != "qq" and module.flag_coding:
        required.append("INFO/" + module.consequence_info_field)
    contract = configuration.modules.formatting.input_contract
    indexed = validate_indexed_vcf(
        args.vcf, args.dataset_id, bcftools,
        genome_build_header="##" + contract.genome_build_metadata,
        supported_genome_builds=contract.supported_genome_builds,
        required_fields=required,
        provenance_headers=contract.provenance_headers.model_dump(),
        expected_genome_build=getattr(args, "genome_build", None),
    )
    pheno = getattr(args, "pheno", None)
    if pheno and pheno != indexed.sample:
        raise ValueError("--pheno %r does not match the VCF sample %r" % (pheno, indexed.sample))
    for field in required:
        category, tag = field.split("/", 1)
        definition = declared_vcf_tag_definitions(indexed.header, category)[tag]
        if field == "INFO/" + module.consequence_info_field:
            continue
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
    if module.plot_type != "qq" and module.flag_coding:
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
    return configuration, indexed, rscript, runtime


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


def _validate_point_audits(tsv, csv_path, input_records):
    with (
        require_nonempty_file(tsv, "Manhattan TSV audit").open(newline="") as tsv_handle,
        require_nonempty_file(csv_path, "Manhattan CSV audit").open(newline="") as csv_handle,
    ):
        tabular = csv.DictReader(tsv_handle, delimiter="\t")
        comma_separated = csv.DictReader(csv_handle)
        if tabular.fieldnames != comma_separated.fieldnames:
            raise ValueError("Manhattan CSV and TSV point audit headers differ")
        rows = 0
        for row, csv_row in zip_longest(tabular, comma_separated):
            if row != csv_row:
                raise ValueError("Manhattan CSV and TSV point audit records differ")
            values = [float(row[key]) for key in ("pos", "raw_lp", "lp", "chrompos")]
            if not all(math.isfinite(value) and value >= 0 for value in values) or values[0] < 1:
                raise ValueError("Invalid coordinate or association statistic in Manhattan point audit")
            rows += 1
    if not rows or rows > input_records:
        raise ValueError("Manhattan point count is empty or exceeds the input record count")
    return rows


def _validate_qq_audit(path, input_records):
    with require_nonempty_file(path, "QQ point audit").open(newline="") as handle:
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


def run_visualization(args):
    """Render a checked plot and retain the exact point data and command."""
    configuration, indexed, rscript, runtime = resolve_plot_inputs(args)
    module = configuration.modules.visualization
    file_format = module.file_format
    output = _plot_output_path(args, module)
    image_formats = dict.fromkeys((file_format, *module.additional_plot_formats))
    patterns = {"log": module.log_file}
    images = {}
    for plot_type in ("manhattan", "qq"):
        if module.plot_type not in ("both", plot_type):
            continue
        if plot_type == "qq":
            primary = output if module.plot_type == "qq" else configured_output_path(
                args.output_directory, module.qq_output_file, reject_symlinks=True,
                dataset_id=args.dataset_id, file_format=file_format,
            )
            patterns["qq_points"] = module.qq_points_file
        else:
            primary = output
            patterns.update(plot_data=module.plot_data_file, plot_data_csv=module.plot_data_csv_file)
        images.update({
            (plot_type, kind): primary if kind == file_format else primary.with_suffix(f".{kind}")
            for kind in image_formats
        })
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
        "pheno": indexed.sample, "bcftools": indexed.bcftools,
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
    options.update({key.replace("_", "-"): getattr(module, value) for key, value in _PLOT_OPTIONS.items() if key not in {"allelic_shift", "csq"}})
    for path in destinations:
        path.parent.mkdir(parents=True, exist_ok=True)
    title = {"both": "Manhattan and QQ plots", "manhattan": "Manhattan plot", "qq": "QQ plot"}[module.plot_type]
    print_screen_block("\n".join((
        screen_line("analysis", f"Generating {title}"),
        screen_field("info", "Plot", output, path_value=True),
        screen_field("genetic", "Genome build", indexed.genome_build),
        screen_field("info", "Sample", indexed.sample),
    )))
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
        options.update(staged)
        command = [rscript, str(require_nonempty_file(script, "visualization R adapter"))]
        command.extend("--%s=%s" % (key, value) for key, value in options.items() if value is not None)
        if module.allelic_shift:
            command.append("--as")
        if module.plot_type != "qq" and module.flag_coding:
            command.append("--csq")
        log.write("RESOLVED CONFIGURATION:\n" + json.dumps(module.model_dump(mode="json"), indent=2) + "\n")
        log.write("INPUT RECORDS: %s\nCOMMAND: %s\n" % (indexed.variant_count, shlex.join(command)))
        log.write("RUNTIME: %s\n" % runtime)
        log.write("DESTINATIONS:\n" + "\n".join(f"{key}: {path}" for key, path in artifacts.items()) + "\n")
        log.flush()
        try:
            subprocess.run(command, stdout=log, stderr=log, text=True, check=True)
            for key, option in image_options.items():
                _validate_plot_image(staged[option], key[1])
            fields = []
            if "plot-data" in staged:
                rows = _validate_point_audits(
                    staged["plot-data"], staged["plot-data-csv"], indexed.variant_count,
                )
                log.write("VALIDATED: %s plotted records; %s excluded by configured filters or missing LP.\n" % (
                    rows, indexed.variant_count - rows,
                ))
                fields.append(screen_field("count", "Manhattan records", f"{rows:,}"))
            if "qq-points" in staged:
                rows = _validate_qq_audit(staged["qq-points"], indexed.variant_count)
                fields.append(screen_field("count", "QQ ranked records", f"{rows:,}"))
            for key, destination in artifacts.items():
                staged[key].replace(destination)
        except Exception as exc:
            log.write("FAILED: %s\n" % exc)
            raise RuntimeError(f"{title} failed; see {paths['log']}: {exc}") from exc
    print_screen_block("\n".join((screen_line("success", f"Validated {title}"), *fields)))
    return {
        ("qq_plot" if plot_type == "qq" else "plot") + (f"_{kind}" if kind != file_format else ""): str(path)
        for (plot_type, kind), path in images.items()
    } | {key: str(value) for key, value in paths.items()}
