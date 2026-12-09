"""Run the GCTA gene tests against the same validated pipeline input."""

from argparse import Namespace
from dataclasses import replace
from pathlib import Path

from postgwas.core.contracts import ModuleResult
from postgwas.modules.gcta_gene.service import (
    run_gcta_gene_direct,
    validate_pipeline_gcta_input,
)


def run_gcta_methods(args, ctx, resources, methods):
    """Reuse the common input contract and isolate each native result."""
    stage_directory = Path(args.output_directory)
    configuration = resources.configuration
    module = configuration.modules.gcta_gene
    formatter = ctx.get("formatter", {}).get("gcta_gene", {})
    input_file = (
        getattr(args, "gcta_input_file", None) or module.input_file
        or formatter.get("summary_statistics_input_file")
    )
    if not input_file:
        raise ValueError("Formatter did not return the required GCTA .ma input artifact.")
    # The gene-based tests have the same .ma, allele-match and analysis-scope
    # contract. Each method still runs the native command and validates its outputs.
    ctx.publish_validation("gcta_gene_input", validate_pipeline_gcta_input(
        input_file, configuration, pipeline_resources=resources,
    ))
    results = {}
    for method in methods:
        method_args = Namespace(**vars(args))
        method_args.output_directory = stage_directory / method
        module_config = module.model_copy(update={"method": method})
        modules = configuration.modules.model_copy(update={"gcta_gene": module_config})
        method_resources = replace(
            resources, configuration=configuration.model_copy(update={"modules": modules}),
        )
        results[method] = run_gcta_gene_direct(
            method_args, ctx, pipeline_resources=method_resources,
        )
    result = ModuleResult(
        "gcta_gene",
        artifacts={
            f"{method}.{name}": artifact
            for method, value in results.items() for name, artifact in value.artifacts.items()
        },
        metrics={method: value.metrics for method, value in results.items()},
        warnings=tuple(warning for value in results.values() for warning in value.warnings),
    )
    ctx.publish(result)
    return result
