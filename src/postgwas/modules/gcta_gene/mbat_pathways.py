"""Execute and validate GCTA mBAT-combo against a prepared pathway SNP list."""

from pathlib import Path
from tempfile import TemporaryDirectory

from postgwas.core.contracts import Artifact, ModuleResult
from postgwas.core.paths import configured_output_path
from postgwas.core.processes import run_checked_command
from postgwas.core.snp_sets import open_fastbat_set_memberships
from postgwas.modules.gcta_gene.adapters import build_gcta_command
from postgwas.modules.gcta_gene.errors import GctaGeneError
from postgwas.modules.gcta_gene.results import add_multiple_testing_results, validate_raw_gcta_results


def validate_pathway_membership(result, set_list, settings):
    """Verify that every native result describes a supplied pathway and valid SNP count."""
    variants_by_set = {}
    with open_fastbat_set_memberships(set_list, error_type=GctaGeneError) as (_, events):
        count = 0
        for name, variant in events:
            if variant is None:
                variants_by_set[name] = count
                count = 0
            else:
                count += 1
    identifiers = settings.result_schema.identifier_columns[0]
    tested = set()
    for name, snps in result.frame.select(identifiers, settings.snp_count_column).iter_rows():
        identifier = str(name)
        if identifier not in variants_by_set:
            raise GctaGeneError(f"mBAT-combo returned an unknown pathway: {identifier!r}.")
        if not isinstance(snps, int) or not 1 <= snps <= variants_by_set[identifier]:
            raise GctaGeneError(f"mBAT-combo returned an invalid SNP count for pathway {identifier!r}.")
        tested.add(identifier)
    return len(variants_by_set), sorted(variants_by_set.keys() - tested)


def run_pathway_mbat(
    configuration, output, source, reference_prefix, set_list, resources, logger,
    *, exclude_variants_file=None, dry_run=False,
):
    """Run a set test with the same formatted study and scope as pathway fastBAT."""
    module = configuration.modules.gcta_gene
    settings = configuration.modules.gene_set_association.mbat_combo
    destination = configured_output_path(
        output, settings.output_directory, error_type=GctaGeneError, reject_symlinks=True,
    )
    if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
        raise GctaGeneError(
            f"Pathway mBAT-combo output already exists at {destination}. "
            "Use a new output directory or review the existing files."
        )

    with TemporaryDirectory(dir=output) as temporary:
        staged = Path(temporary) / destination.name
        staged.mkdir()
        raw = staged / settings.raw_result
        command = build_gcta_command(
            resources.executable, source, reference_prefix, set_list,
            staged / settings.output_prefix, configuration.execution.threads, module,
            exclude_variants_file=exclude_variants_file, mbat_set=True,
        )
        run_checked_command(
            command, "mBAT-combo pathway association", logger=logger,
            error_type=GctaGeneError,
            timeout_seconds=configuration.execution.timeout_seconds,
            expected_outputs=(raw,), dry_run=dry_run,
        )
        if dry_run:
            return ModuleResult("gcta_gene", metrics={"method": "mbat_combo", "dry_run": True})
        validated = validate_raw_gcta_results(raw, module, schema=settings.result_schema)
        supplied, omitted = validate_pathway_membership(validated, set_list, settings)
        normalized = staged / settings.normalized_result
        metrics = add_multiple_testing_results(validated, normalized, module)
        staged.replace(destination)

    metadata = {
        "method": "mbat_combo", "gcta_version": resources.version,
        "dataset_id": configuration.run.dataset_id, "genome_build": module.genome_build,
        "reference_population": module.reference.population, "effect_allele": "A1=ALT",
    }
    metrics.update(
        method="mbat_combo", input_sets=supplied, omitted_sets=omitted,
        normalized_result=str(destination / settings.normalized_result),
    )
    logger.record(
        "COMPLETED", "mbat_combo_pathway_association",
        set_list=str(set_list), version=resources.version, **metrics,
    )
    warnings = ()
    if omitted:
        warning = f"mBAT-combo returned no result for {len(omitted)} supplied pathways. See the analysis log for their IDs."
        logger.warn(warning)
        warnings = (warning,)
    return ModuleResult(
        "gcta_gene",
        artifacts={
            "raw_results": Artifact("gcta_pathway_mbat_raw", destination / settings.raw_result, metadata),
            "normalized_results": Artifact(
                "gcta_pathway_mbat_results", destination / settings.normalized_result, metadata,
            ),
            "native_outputs": Artifact("gcta_pathway_mbat_outputs", destination, metadata),
        },
        metrics=metrics,
        warnings=warnings,
    )
