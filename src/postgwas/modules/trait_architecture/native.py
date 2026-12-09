"""Shared execution and checkpoint handoff for native trait methods."""

import argparse
from math import isfinite
from pathlib import Path
import subprocess

from postgwas.config.loader import load_configuration
from postgwas.core.input_validation import (
    capture_preflight_file_identities, require_unchanged_preflight_files,
)
from postgwas.core.io.reports import write_yaml_report
from postgwas.core.paths import configured_output_path, require_nonempty_file, resolve_executable
from postgwas.core.preflight import pipeline_preflight_evidence


def reference_parser(title, *options):
    parser = argparse.ArgumentParser(add_help=False)
    group = parser.add_argument_group(title)
    for flag, value_type, help_text in options:
        group.add_argument(flag, type=value_type, default=argparse.SUPPRESS, help=help_text)
    return parser


def settings_for(args, method):
    config = load_configuration(getattr(args, "run_config", None))
    settings = getattr(config.modules.trait_architecture, method)
    overrides = {
        key: getattr(args, f"{method}_{key}")
        for key in type(settings).model_fields if hasattr(args, f"{method}_{key}")
    }
    return config, settings.model_copy(update=overrides)


def evidence_for(method, evidence, executable, reference_files, **values):
    executable = resolve_executable(executable, method)
    paths = (Path(executable), *reference_files)
    return pipeline_preflight_evidence(
        method, evidence,
        resources={"executable": executable, "identities": capture_preflight_file_identities(paths), **values},
        checkpoint_inputs=paths,
    )


def finite(value, name):
    number = float(value)
    if not isfinite(number):
        raise ValueError(f"{name} is nonfinite in native output.")
    return number


def run_native(args, ctx, method, target, result_key, analyze):
    from postgwas.pipeline.runners import setup_subdir

    preflight = ctx.validation(method)
    if preflight is None:
        raise RuntimeError(f"{method} requires completed pipeline resource validation.")
    resources = preflight.resources
    require_unchanged_preflight_files(resources["identities"], label=method)
    summary = require_nonempty_file(ctx["formatter"][target][result_key], "Formatted GWAS")
    root = setup_subdir(args, method)
    try:
        output = Path(args.output_directory).resolve()
        layout = load_configuration(getattr(args, "run_config", None)).modules.trait_architecture
        values = {"dataset_id": args.dataset_id, "method": method}
        prefix = configured_output_path(output, layout.native_output_prefix, **values)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        log = configured_output_path(output, layout.native_log_file, **values)
        log.parent.mkdir(parents=True, exist_ok=True)
        with log.open("w", encoding="utf-8") as stream:
            def invoke(command):
                import shlex

                print(shlex.join(map(str, command)), file=stream, flush=True)
                subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)

            try:
                estimates = analyze(resources, summary, prefix, invoke)
            except (OSError, ValueError, subprocess.CalledProcessError) as exc:
                raise RuntimeError(f"{method} failed. See {log}. {exc}") from exc
        summary_path = configured_output_path(output, layout.native_summary_file, **values)
        result_path = write_yaml_report(estimates, summary_path)
        result = {"summary": estimates, "summary_yaml": str(result_path), "log_file": str(log)}
        ctx[method] = result
        return result
    finally:
        args.output_directory = root
