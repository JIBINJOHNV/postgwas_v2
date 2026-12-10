"""Adapt shared positional MAGMA annotations to the GCTA pathway converter."""

from postgwas.core.gene_coordinates import GeneCoordinate, expand_gene_interval
from postgwas.core.preflight import PreflightLogBuffer
from postgwas.modules.gcta_gene.pathway_sets import (
    GeneInterval, ResourcePreparationError, _normalize_chromosome,
)
from postgwas.modules.magma.analysis import parse_gene_set_file, resolve_gene_set_identifiers
from postgwas.modules.magma.annotations import read_gene_locations, select_alternate_gene_locations
from postgwas.modules.magma.service import _resolved_configuration as resolve_magma_configuration


def resolve_shared_intervals(args, coordinates, gmt, conversion, symmetric_window_kb):
    """Reuse MAGMA's ID decision, then apply the fastBAT gene-window contract."""
    magma = resolve_magma_configuration(args).modules.magma
    definition = magma.mapping.definitions["positional"]
    minimum = definition.minimum_gene_id_overlap_fraction or magma.gene_sets.minimum_gene_id_overlap_fraction
    pathways = parse_gene_set_file(gmt, magma, PreflightLogBuffer(), input_format="gmt")
    _, _, resolution = resolve_gene_set_identifiers(
        coordinates, pathways, minimum, magma, allow_alternate_reference_ids=True,
    )
    locations = read_gene_locations(coordinates, magma)
    if resolution["identifier_source"] == "alternate_gene_id":
        selected, _ = select_alternate_gene_locations(locations, magma)
        rows = (GeneCoordinate(*row[:5]) for row in selected)
    else:
        rows = (GeneCoordinate(identifier, *fields) for identifier, fields in locations.items())
    upstream = getattr(args, "window_upstream", symmetric_window_kb)
    downstream = getattr(args, "window_downstream", symmetric_window_kb)
    intervals = {}
    for gene in rows:
        chromosome = _normalize_chromosome(gene.chromosome, conversion.chromosome_label_policy)
        if chromosome not in conversion.allowed_chromosomes:
            raise ResourcePreparationError(
                "Shared gene %s has disallowed chromosome %s." % (gene.gene, chromosome)
            )
        start, end = expand_gene_interval(
            gene, upstream_bp=upstream * 1000, downstream_bp=downstream * 1000,
        )
        intervals[gene.gene] = GeneInterval(chromosome, start, end, gene.gene)
    return intervals, {
        "upstream_kb": upstream,
        "downstream_kb": downstream,
        "identifier_resolution": resolution,
    }


def scope_shared_intervals(intervals, scope):
    """Apply GCTA scope to the strand-expanded intervals used for SNP mapping."""
    excluded_chromosomes = set(scope["exclude_chromosomes"])
    chromosome_genes = {
        name for name, interval in intervals.items()
        if interval.chromosome in excluded_chromosomes
    }
    region = scope["mhc_region"]
    mhc_genes = set()
    if scope["exclude_mhc_genes"]:
        mhc_genes = {
            name for name, interval in intervals.items()
            if name not in chromosome_genes and interval.chromosome == region["chromosome"]
            and interval.start <= region["end"] and interval.end >= region["start"]
        }
    excluded = chromosome_genes | mhc_genes
    return excluded, {
        "input_genes": len(intervals),
        "retained_genes": len(intervals) - len(excluded),
        "excluded_genes": len(excluded),
        "excluded_chromosome_genes": len(chromosome_genes),
        "excluded_mhc_genes": len(mhc_genes),
        "retained_gene_chromosomes": sorted({
            interval.chromosome for name, interval in intervals.items() if name not in excluded
        }),
        "mhc_gene_interval_definition": "gene_coordinates_plus_configured_window",
    }
