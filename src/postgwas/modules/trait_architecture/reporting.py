"""Publish a single HTML report from method outputs and formatter metadata."""

from os.path import relpath
from pathlib import Path

import yaml

from postgwas.config.loader import load_configuration
from postgwas.core.io.reports import write_html_report
from postgwas.core.paths import configured_output_path
from postgwas.modules.ldsc.reporting import render_trait_html
from postgwas.modules.trait_architecture.cli import resolve_methods


_MIXER_LABELS = {
    "native_snp_heritability": "SNP heritability (MiXeR native scale)",
    "polygenicity_pi": "Polygenicity π (proportion)",
    "estimated_causal_variants": "Estimated total variants with non-zero effects",
    "variants_explaining_90_percent_h2": "Variants explaining 90% of SNP heritability",
    "discoverability_sig2_beta": "Discoverability (variance of non-zero effects)",
    "formatter_input_variants": "Variants read by the formatter",
    "formatted_variants": "Variants exported for MiXeR",
    "reference_compatible_variants": "Reference-compatible SNPs",
    "fit_tag_variants_mean": "Mean SNPs per fit",
    "fit_tag_variants_minimum": "Minimum SNPs per fit",
    "fit_tag_variants_maximum": "Maximum SNPs per fit",
    "variants_analysed": "Full-data test SNPs",
    "mixture_vs_infinitesimal_delta_aic": "ΔAIC (positive favours the mixture model)",
    "mixture_vs_infinitesimal_delta_bic": "ΔBIC (positive favours the mixture model)",
}


def _mixer_sections(result):
    path = Path(result["univariate"]["summary_yaml"])
    summary = yaml.safe_load(path.read_text(encoding="utf-8"))
    return {
        "Univariate MiXeR": summary["architecture"],
        "MiXeR execution": summary["run"],
        "MiXeR variant accounting": summary["input_qc"],
        "MiXeR model fit": summary["model_fit"],
        "MiXeR diagnostics": summary["diagnostics"],
        "MiXeR model checks": summary["quality"],
    }


def run_report(args, ctx):
    """Build the report after all selected method checkpoints are validated."""
    from postgwas.pipeline.runners import setup_subdir

    configuration = load_configuration(getattr(args, "run_config", None))
    choices = getattr(args, "trait_architecture_methods", ())
    methods = resolve_methods(("--method", *choices) if choices else (), configuration)
    root = setup_subdir(args, "trait_architecture")
    try:
        output = Path(args.output_directory).resolve()
        dataset = str(args.dataset_id)
        sections = {}
        csv_link = None
        if "ldsc" in methods:
            ldsc = ctx["heritability"]
            csv_path = Path(ldsc["csv_summary"])
            csv_link = relpath(csv_path, output)
            sections.update(ldsc["report_sections"])
            sections["Input and output files"] = {
                label: relpath(csv_path.parent / path, output) if path else None
                for label, path in sections["Input and output files"].items()
            }
        files = sections.setdefault("Input and output files", {})
        if "mixer" in methods:
            mixer = ctx["mixer"]
            sections.update(_mixer_sections(mixer))
            benchmark = getattr(configuration.modules.trait_architecture, "mixer_benchmark", None)
            if benchmark is not None and benchmark.dataset_id == dataset:
                sections["Published MiXeR benchmark"] = {
                    "Variants explaining 90% of SNP heritability": (
                        f"{benchmark.variants_explaining_90_percent_h2:,}"
                    ),
                    "Published SD": benchmark.sd,
                    "Citation": benchmark.citation,
                }
            univariate = mixer["univariate"]
            for label, key in (
                ("MiXeR summary (YAML)", "summary_yaml"),
                ("MiXeR summary (TSV)", "summary_tsv"),
                ("MiXeR native combined fit", "fit"),
                ("MiXeR native combined test", "test"),
            ):
                files[label] = relpath(univariate[key], output)
        for method, label in (("hdl", "HDL"), ("sumher", "SumHer"), ("sbayess", "SBayesS")):
            if method in methods:
                result = ctx[method]
                sections[label] = result["summary"]
                files[f"{label} summary (YAML)"] = relpath(result["summary_yaml"], output)
                files[f"{label} native log"] = relpath(result["log_file"], output)
        sections["Shared formatter"] = {
            target: f"{result['rows_in']:,} records read, {result['rows_out']:,} exported"
            for target, result in ctx["formatter"].items()
            if target in methods
            or (target == "mixer" and {"hdl", "sumher"}.intersection(methods))
            or (target == "gcta_gene" and "sbayess" in methods)
        }
        for target in sections["Shared formatter"]:
            files[f"{target} formatter log"] = relpath(ctx["formatter"][target]["log_file"], output)
        path = configured_output_path(
            output, configuration.modules.trait_architecture.html_report_file,
            error_type=ValueError, dataset_id=dataset,
        )
        write_html_report(render_trait_html(
            dataset, sections, csv_link, title="Trait Architecture report", compare_methods=True,
            field_labels=_MIXER_LABELS,
        ), path)
        result = {"html_report": str(path)}
        ctx["trait_architecture"] = result
        return result
    finally:
        args.output_directory = root
