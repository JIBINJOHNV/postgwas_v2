import pytest

from postgwas.core.gene_coordinates import GeneCoordinate, expand_gene_interval


@pytest.mark.parametrize(
    ("strand", "expected"),
    [("+", (1, 25)), ("-", (3, 55))],
)
def test_directional_gene_window_respects_strand_and_chromosome_start(strand, expected):
    gene = GeneCoordinate("gene", "1", 8, 20, strand)
    assert expand_gene_interval(gene, upstream_bp=35, downstream_bp=5) == expected


def test_strand_is_required_for_directional_window():
    with pytest.raises(ValueError, match="strand"):
        expand_gene_interval(GeneCoordinate("gene", "1", 8, 20), upstream_bp=1, downstream_bp=0)


def test_shared_intervals_reuse_alternate_ids_and_windows(tmp_path):
    from argparse import Namespace

    from postgwas.config.loader import load_configuration
    from postgwas.modules.gcta_gene.shared_pathways import resolve_shared_intervals

    coordinates = tmp_path / "genes.loc"
    coordinates.write_text("22 1 5000 6000 - GENE\n11 1 8000 8500 + GENE\n")
    pathways = tmp_path / "pathways.gmt"
    pathways.write_text("SET\tdescription\tGENE\n")
    args = Namespace(
        _pipeline_requested_modules=("gene_set_association",),
        reference_population="EUR", genome_build="GRCh37",
        gene_location_file=str(coordinates), gene_set_file=str(pathways),
        window_upstream=2, window_downstream=1,
    )
    settings = load_configuration().modules.gcta_gene.set_annotation.conversion
    intervals, evidence = resolve_shared_intervals(args, coordinates, pathways, settings, 50)
    assert evidence["identifier_resolution"]["identifier_source"] == "alternate_gene_id"
    assert (intervals["GENE"].start, intervals["GENE"].end) == (4000, 8000)


@pytest.mark.parametrize(
    ("method", "expected"),
    [("magma", ("magma",)), ("fastbat", ("gcta_gene",)), ("all", ("magma", "gcta_gene"))],
)
def test_method_selection_expands_to_only_the_requested_backends(method, expected):
    from postgwas.config.loader import load_configuration
    from postgwas.modules.gene_set_association.cli import method_dependencies

    arguments = ("--modules", "gene_set_association", "--method", method)
    assert method_dependencies(arguments, load_configuration()) == {"gene_set_association": expected}


def test_mhc_filter_uses_the_same_expanded_coordinates_as_variant_mapping():
    from postgwas.modules.gcta_gene.pathway_sets import GeneInterval
    from postgwas.modules.gcta_gene.shared_pathways import scope_shared_intervals

    intervals = {
        "touching": GeneInterval("6", 12, 20, "touching"),
        "outside": GeneInterval("6", 21, 29, "outside"),
        "excluded_chr": GeneInterval("X", 12, 20, "excluded_chr"),
    }
    scope = {
        "exclude_chromosomes": ["X"],
        "exclude_mhc_genes": True,
        "mhc_region": {"chromosome": "6", "start": 10, "end": 20},
    }
    excluded, metrics = scope_shared_intervals(intervals, scope)
    assert excluded == {"touching", "excluded_chr"}
    assert metrics["excluded_mhc_genes"] == 1
    assert metrics["retained_genes"] == 1


def test_pathway_methods_share_one_gcta_backend():
    from postgwas.config.loader import load_configuration
    from postgwas.modules.gene_set_association.cli import method_dependencies, resolve_methods

    arguments = ("--modules", "gene_set_association", "--method", "fastbat", "mbat_combo")
    configuration = load_configuration()
    assert resolve_methods(arguments, configuration) == ("fastbat", "mbat_combo")
    assert method_dependencies(arguments, configuration) == {"gene_set_association": ("gcta_gene",)}


def test_mbat_pathway_results_preserve_set_ids_and_validate_snp_counts(tmp_path):
    from postgwas.config.loader import load_configuration
    from postgwas.modules.gcta_gene.errors import GctaGeneError
    from postgwas.modules.gcta_gene.mbat_pathways import validate_pathway_membership
    from postgwas.modules.gcta_gene.results import validate_raw_gcta_results

    configuration = load_configuration()
    settings = configuration.modules.gene_set_association.mbat_combo
    sets = tmp_path / "pathways.set"
    sets.write_text("001\nrs1\nrs2\nEND\nNA\nrs3\nEND\n")
    raw = tmp_path / "pathways.set.assoc.mbat"
    header = "Set\tNo.SNPs\tP_mBATcombo\tP_mBAT\tP_fastBAT\n"
    raw.write_text(header + "001\t2\t0.01\t0.005\t0.02\n")
    results = validate_raw_gcta_results(raw, configuration.modules.gcta_gene, schema=settings.result_schema)
    assert validate_pathway_membership(results, sets, settings) == (2, ["NA"])

    raw.write_text(header + "NA\t1\t0.01\t0.005\t0.02\n")
    results = validate_raw_gcta_results(raw, configuration.modules.gcta_gene, schema=settings.result_schema)
    assert validate_pathway_membership(results, sets, settings) == (2, ["001"])

    raw.write_text(header + "001\t3\t0.01\t0.005\t0.02\n")
    results = validate_raw_gcta_results(raw, configuration.modules.gcta_gene, schema=settings.result_schema)
    with pytest.raises(GctaGeneError, match="invalid SNP count"):
        validate_pathway_membership(results, sets, settings)
