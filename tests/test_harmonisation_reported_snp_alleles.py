"""Native SNP inversion follows the study allele set, not panel multiplicity."""

import polars as pl
import pytest

from postgwas.modules.harmonisation import strand
from postgwas.modules.harmonisation.policies import default_policies
from postgwas.modules.harmonisation.rejects import SOURCE_INPUT_ROW_COLUMN

MAPPING = {"chr": "CHROM", "pos": "POS", "a1": "ALT", "a2": "REF", "delimiter": "tab"}
COLUMNS = {"chr_col": "CHR", "pos_col": "POS", "ea_col": "EA", "oa_col": "OA",
           "eaf_col": "AF", "beta_or_col": "BETA", "imp_z_col": "Z"}
DECISION = {"eaf_is_maf": False, "effect_type": "beta", "strand": "forward",
            "eaf_selected_source": "study_supplied", "eaf_reference_validation": {"status": "not_required"}}


def panel(tmp_path):
    path = tmp_path / "panel.tsv"
    path.write_text("CHROM\tPOS\tREF\tALT\tAF\n1\t10\tA\tG\t.25\n1\t10\tA\tC\t.15\n")
    return str(path)


def study(ea=("A",), oa=("G",), af=(.70,)):
    return pl.DataFrame({"CHR": ["1"] * len(ea), "POS": [10] * len(ea), "EA": ea, "OA": oa,
                         "AF": af, "BETA": [.2] * len(ea), "Z": [2.] * len(ea)})


@pytest.mark.parametrize("ea,oa", [("A", "G"), ("T", "C")])
def test_reported_two_allele_snp_survives_multiallelic_panel_with_native_frequency(tmp_path, ea, oa):
    source = study((ea,), (oa,))
    result, qc, _ = strand.harmonise_strand_orientation("1", source, dict(COLUMNS), panel(tmp_path), "AF",
        MAPPING, study_decision=DECISION, policies=default_policies())
    assert result.height == 1
    assert result["EA"].to_list() == ["G"]
    assert result["OA"].to_list() == ["A"]
    assert result["AF"].to_list() == pytest.approx([.30])
    assert result["BETA"].to_list() == [-.2]
    assert result["Z"].to_list() == [-2.]
    assert result[strand.REFERENCE_AF_COLUMN].to_list() == [.25]
    assert qc["native_reported_biallelic_snp_swaps"] == 1
    assert qc["native_multiallelic_eaf_swap_unsupported"] == 0
    assert source["AF"].to_list() == [.70]
    assert not any(name.startswith("__") for name in result.columns)


def test_repeated_and_reordered_pair_does_not_invent_a_third_study_allele(tmp_path):
    result, qc, _ = strand.harmonise_strand_orientation("1", study(("A", "G", "A"), ("G", "A", "G"), (.7, .3, .7)),
        dict(COLUMNS), panel(tmp_path), "AF", MAPPING, study_decision=DECISION, policies=default_policies())
    assert result.height == 3
    assert result["AF"].to_list() == pytest.approx([.3, .3, .3])
    assert qc["native_reported_biallelic_snp_swaps"] == 2


@pytest.mark.parametrize("ea,oa,af", [
    (("A", "G", "C"), ("G", "A", "A"), (.6, .25, .15)),
    (("A", "G", "C", "T"), ("G", "A", "A", "A"), (.5, .25, .15, .1)),
    (("A", "AT"), ("G", "A"), (.7, .1)),
])
def test_true_multiallelic_or_mixed_study_does_not_guess_specific_alt_frequency(tmp_path, ea, oa, af):
    result, qc, _ = strand.harmonise_strand_orientation("1", study(ea, oa, af), dict(COLUMNS), panel(tmp_path), "AF",
        MAPPING, study_decision=DECISION, policies=default_policies())
    assert qc["native_multiallelic_eaf_swap_unsupported"] == qc["multiallelic_effect_orientation_unsupported"] == 0
    assert qc["swapped_eaf_retained_missing"] == 1
    swapped = result.filter(pl.col(strand.STRAND_ACTION_COLUMN) == "forward_swapped")
    assert swapped["AF"].to_list() == [None]
    assert swapped["BETA"].to_list() == [-.2]
    assert swapped["Z"].to_list() == [-2.]


def test_existing_strict_policy_can_reproduce_previous_rejection(tmp_path):
    policies = default_policies().with_overrides({"strand.native_frequency_swap": "reference_biallelic_only"})
    result, qc, _ = strand.harmonise_strand_orientation("1", study(), dict(COLUMNS), panel(tmp_path), "AF",
        MAPPING, study_decision=DECISION, policies=policies)
    assert result.is_empty()
    assert qc["native_multiallelic_eaf_swap_unsupported"] == 1


def test_prepared_native_frequency_path_rescues_without_rereading_reference(tmp_path, monkeypatch):
    from test_harmonisation_frequency_diagnostic_candidates import _native_multiallelic_swap_fixture
    parts, raw, source, columns, selected, prepared = _native_multiallelic_swap_fixture(tmp_path)
    monkeypatch.setattr(strand, "_load_reference", lambda *args, **kw: pytest.fail("prepared reference reread"))
    result, qc, _ = strand.harmonise_strand_orientation("1", prepared.filter(pl.col("CHR") == "1"),
        dict(columns), parts[3]["1"]["default_eaf_file"], "AF", MAPPING, study_decision=selected, policies=parts[4])
    assert result.height == 600
    assert result["INPUT_AF"].to_list() == pytest.approx([.65, .67, .69, .71, .73, .75, .77, .79, .81, .83] * 60)
    assert result["BETA"].to_list() == [-.2] * 600
    assert qc["native_reported_biallelic_snp_swaps"] == 600
    assert qc["reference_matches_reused"] is True
    assert prepared["INPUT_AF"].equals(source["INPUT_AF"])


def test_reported_membership_survives_missing_association_row_at_read_gate(tmp_path):
    from postgwas.config import load_configuration
    from postgwas.modules.harmonisation.summary_statistics_io import read_summary_statistics
    source = tmp_path / "study.tsv"
    source.write_text("CHR\tPOS\tEA\tOA\tAF\tBETA\tP\n1\t10\tA\tG\t.70\t.2\t1e-8\n1\t10\tC\tA\t.1\tNA\tNA\n")
    columns = dict(COLUMNS, gwas_outputname="study", imp_z_col=None, pval_col="P")
    policies = default_policies().with_overrides({"columns.mandatory": ["chr", "pos", "ea", "oa", "beta", "pval"]})
    result = read_summary_statistics(str(source), str(tmp_path / "out"), columns,
        dict(load_configuration().modules.harmonisation.output_layout.root), "\t", policies=policies)
    frame, original = result[:2]
    assert frame.height == 1
    assert original.height == 2
    oriented, qc, _ = strand.harmonise_strand_orientation("1", frame, result[4], panel(tmp_path), "AF", MAPPING,
        study_decision=DECISION, policies=policies)
    assert oriented["AF"].to_list() == [None]
    assert oriented["BETA"].to_list() == [-.2]
    assert qc["swapped_eaf_retained_missing"] == 1
    assert source.read_text().count("\n") == 3


@pytest.mark.parametrize("rows,want", [
    ([("chr01", "10.0", " a ", "g")], [2]),
    ([("1", "10", "A", "G"), ("1", "10", "G", "A")], [2, 2]),
    ([("1", "10", "A", "G"), ("1", "10", "C", "A")], [3, 3]),
    ([("1", "10", "G", "A"), ("1", "10", "C", "A"), ("1", "10", "T", "A")], [4, 4, 4]),
    ([("1", "10", "A", "G"), ("1", "10", "AT", "A")], [0, 0]),
    ([("1", "10", "A", "G"), ("1", "10", None, "A")], [0, 0]),
    ([("1", "10.7", "A", "G")], [0]),
    ([("1", "10", "A", "A")], [0]),
    ([("1", "10", "A", "*")], [0]),
    ([("1", "10", "A", "G"), ("2", "10", "C", "A")], [2, 2]),
])
def test_reported_snp_membership_uses_normalized_full_site_and_keeps_input_order(rows, want):
    from postgwas.modules.harmonisation.shared.allele_join import annotate_study_snp_alleles, STUDY_SNP_ALLELE_COUNT_COLUMN
    source = pl.DataFrame(rows, schema=["CHR", "POS", "EA", "OA"], orient="row")
    result = annotate_study_snp_alleles(source, COLUMNS, default_policies())
    assert result[STUDY_SNP_ALLELE_COUNT_COLUMN].to_list() == want
    assert result.select(source.columns).equals(source)


def test_reported_membership_works_with_configured_combined_coordinate():
    from postgwas.modules.harmonisation.shared.allele_join import annotate_study_snp_alleles, STUDY_SNP_ALLELE_COUNT_COLUMN
    source = pl.DataFrame({"CP": ["chr1:10_A_G", "1:10_C_A"], "EA": ["A", "C"], "OA": ["G", "A"]})
    result = annotate_study_snp_alleles(source, dict(COLUMNS, chr_col=None, pos_col=None, chr_pos_col="CP"), default_policies())
    assert result[STUDY_SNP_ALLELE_COUNT_COLUMN].to_list() == [3, 3]


def test_recovered_native_snp_reaches_actual_vcf_without_second_flip(tmp_path, monkeypatch):
    import sys
    import pysam
    from postgwas.modules.harmonisation.cli import _engine_defaults
    from postgwas.config import load_configuration
    from postgwas.modules.harmonisation.gwas2vcf_export import export_gwas2vcf_input
    from postgwas.modules.harmonisation.adapters.gwas2vcf.main import main as convert
    source = study().with_columns(pl.lit(.1).alias("SE"), pl.lit(.0455).alias("P"),
        pl.lit(1000).alias("N"), pl.lit(1000).alias("NEFF"), pl.lit("1:10:A:G").alias("ID"))
    columns = dict(COLUMNS, beta_col="BETA", se_col="SE", pval_col="P", ncontrol_col="N", neff_col="NEFF", snp_id_col="ID")
    oriented, _, columns = strand.harmonise_strand_orientation("1", source, columns, panel(tmp_path), "AF", MAPPING,
        study_decision=DECISION, policies=default_policies())
    defaults = _engine_defaults(load_configuration())
    export_gwas2vcf_input(oriented, columns, str(tmp_path), "study", "1", "GRCh37", defaults["output_layout"], defaults["gwas2vcf_input"])
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">1\nAAAAAAAAAAAAAAAAAAAA\n")
    pysam.faidx(str(fasta))
    monkeypatch.setattr(sys, "argv", ["gwas2vcf", "--data", str(tmp_path / "study_chr1_vcf_input.tsv"),
        "--json", str(tmp_path / "study_chr1.dict"), "--ref", str(fasta), "--out", str(tmp_path / "study.vcf"), "--id", "STUDY"])
    convert()
    with pysam.VariantFile(str(tmp_path / "study.vcf.gz")) as vcf:
        records = list(vcf)
        assert len(records) == 1
        record = records[0]
        assert (record.chrom, record.pos, record.ref, record.alts) == ("1", 10, "A", ("G",))
        assert record.samples["STUDY"]["AF"] == pytest.approx((.3,))
        assert record.samples["STUDY"]["ES"] == pytest.approx((-.2,))
        assert record.samples["STUDY"]["EZ"] == pytest.approx((-2.,))
        assert record.samples["STUDY"]["SE"] == pytest.approx((.1,))


def test_combined_coordinate_aliases_use_existing_chromosome_mapping():
    from postgwas.modules.harmonisation.shared.allele_join import annotate_study_snp_alleles, STUDY_SNP_ALLELE_COUNT_COLUMN
    source = pl.DataFrame({"CP": ["ARM-ONE:10", "chr1:10"], "EA": ["A", "C"], "OA": ["G", "A"]})
    policy = default_policies().with_overrides({"chromosome.rename_map": {"ARM-ONE": "1"}})
    result = annotate_study_snp_alleles(source, dict(COLUMNS, chr_col=None, pos_col=None, chr_pos_col="CP"), policy)
    assert result[STUDY_SNP_ALLELE_COUNT_COLUMN].to_list() == [3, 3]


def test_mutated_reported_site_evidence_invalidates_prepared_matches(tmp_path):
    from test_harmonisation_frequency_diagnostic_candidates import _native_multiallelic_swap_fixture
    from postgwas.modules.harmonisation.shared.allele_join import STUDY_SNP_ALLELE_COUNT_COLUMN
    parts, _, _, columns, selected, prepared = _native_multiallelic_swap_fixture(tmp_path)
    changed = prepared.filter(pl.col("CHR") == "1").with_columns(pl.lit(2, dtype=pl.UInt8).alias(STUDY_SNP_ALLELE_COUNT_COLUMN))
    # A semantic change in the internal evidence must invalidate original row binding.
    changed = changed.with_columns(pl.when(pl.col("POS") == 100).then(3).otherwise(2).cast(pl.UInt8).alias(STUDY_SNP_ALLELE_COUNT_COLUMN))
    with pytest.raises(strand.StrandOrientationError, match="Study rows changed"):
        strand.harmonise_strand_orientation("1", changed, dict(columns), parts[3]["1"]["default_eaf_file"], "AF",
            MAPPING, study_decision=selected, policies=parts[4])


@pytest.mark.parametrize("consensus,want", [("unresolved", ["C"]), ("forward", ["T", "C"])])
def test_true_study_multiallelic_palindrome_cannot_use_one_minus_as_competing_eaf(tmp_path, consensus, want):
    # Study T=.1, C=.8, A=.1. Both A/T orientations have frequency .1;
    # pretending the other allele has frequency .9 falsely establishes strand.
    reference = tmp_path / "palindrome.tsv"
    reference.write_text("CHROM\tPOS\tREF\tALT\tAF\n1\t10\tA\tT\t.1\n1\t10\tA\tC\t.8\n")
    frame = study(("T", "C"), ("A", "A"), (.1, .8))
    result, qc, _ = strand.harmonise_strand_orientation("1", frame, dict(COLUMNS), str(reference), "AF", MAPPING,
        study_decision=dict(DECISION, strand=consensus), policies=default_policies())
    assert result["EA"].to_list() == want
    assert qc["palindromic_orientation_unavailable"] == (1 if consensus == "unresolved" else 0)


@pytest.mark.parametrize("source", ["native", "external", "replacement", "undeclared"])
@pytest.mark.parametrize("native_policy", ["reported_snp_alleles", "reference_biallelic_only"])
@pytest.mark.parametrize("four_alleles", [False, True])
def test_multiallelic_effect_orientation_guard_is_independent_of_frequency_source(tmp_path, source, native_policy, four_alleles):
    frame = (study(("A", "G", "C", "T"), ("G", "A", "A", "A"), (.5, .25, .15, .1)) if four_alleles
             else study(("A", "G", "C"), ("G", "A", "A"), (.6, .25, .15))).with_row_index(SOURCE_INPUT_ROW_COLUMN)
    reference = panel(tmp_path)
    if four_alleles:
        with open(reference, "a") as handle:
            handle.write("1\t10\tA\tT\t.1\n")
    columns = dict(COLUMNS)
    decision = dict(DECISION)
    if source == "external":
        frame = frame.drop("AF")
        columns["eaf_col"] = None
        decision.update(eaf_is_maf=None, eaf_selected_source="external_eaf", eaf_reference_validation={"status": "not_applicable"})
    elif source == "replacement":
        decision.update(eaf_is_maf=True, eaf_selected_source="replacement_reference", eaf_reference_validation={"status": "replacement_selected"})
    elif source == "undeclared":
        decision.pop("eaf_selected_source")
    pol = default_policies().with_overrides({
        "strand.native_frequency_swap": native_policy, "strand.multiallelic_action": "reject",
    })
    result, qc, _ = strand.harmonise_strand_orientation("1", frame, columns, reference, "AF", MAPPING,
        study_decision=decision, policies=pol)
    assert result[SOURCE_INPUT_ROW_COLUMN].to_list() == ([1, 2, 3] if four_alleles else [1, 2])
    assert result["BETA"].to_list() == ([.2, .2, .2] if four_alleles else [.2, .2])
    assert result["Z"].to_list() == ([2., 2., 2.] if four_alleles else [2., 2.])
    assert qc["multiallelic_effect_orientation_unsupported"] == 1


def test_missing_study_af_does_not_hide_third_allele_removed_at_read_gate(tmp_path):
    from postgwas.config import load_configuration
    from postgwas.modules.harmonisation.summary_statistics_io import read_summary_statistics
    source = tmp_path / "no_af.tsv"
    source.write_text("CHR\tPOS\tEA\tOA\tBETA\tP\n1\t10\tA\tG\t.2\t1e-8\n1\t10\tC\tA\tNA\tNA\n")
    columns = dict(COLUMNS, eaf_col=None, imp_z_col=None, pval_col="P", gwas_outputname="study")
    pol = default_policies().with_overrides({
        "columns.mandatory": ["chr", "pos", "ea", "oa", "beta", "pval"],
        "strand.multiallelic_action": "reject",
    })
    prepared = read_summary_statistics(str(source), str(tmp_path / "out"), columns,
        dict(load_configuration().modules.harmonisation.output_layout.root), "\t", policies=pol)
    assert prepared[0].height == 1
    result, qc, _ = strand.harmonise_strand_orientation("1", prepared[0], prepared[4], panel(tmp_path), "AF", MAPPING,
        study_decision=dict(DECISION, eaf_is_maf=None, eaf_selected_source="external_eaf"), policies=pol)
    assert result.is_empty()
    assert qc["multiallelic_effect_orientation_unsupported"] == 1


def test_multiallelic_unmatched_retention_preserves_original_association(tmp_path):
    reference = tmp_path / "unmatched.tsv"
    reference.write_text("CHROM\tPOS\tREF\tALT\tAF\n1\t20\tA\tG\t.2\n")
    frame = study(("A", "G", "C"), ("G", "A", "A"), (.6, .25, .15)).drop("AF")
    pol = default_policies().with_overrides({"strand.unmatched_action": "retain"})
    result, qc, _ = strand.harmonise_strand_orientation("1", frame, dict(COLUMNS, eaf_col=None), str(reference), "AF", MAPPING,
        study_decision=dict(DECISION, eaf_is_maf=None, eaf_selected_source="external_eaf"), policies=pol,
        defer_reference_to_converter=True)
    assert result["EA"].to_list() == frame["EA"].to_list()
    assert result["OA"].to_list() == frame["OA"].to_list()
    assert result["BETA"].to_list() == frame["BETA"].to_list()
    assert result[strand.STRAND_ACTION_COLUMN].to_list() == ["reference_unmatched_retained"] * 3
    assert qc["multiallelic_effect_orientation_unsupported"] == 0


def test_orientation_summary_counts_unsupported_multiallelic_rows(tmp_path):
    from postgwas.modules.harmonisation.qc_reporting import summarise_strand_orientation
    frame = study(("A", "G", "C"), ("G", "A", "A"), (.6, .25, .15))
    _, qc, _ = strand.harmonise_strand_orientation("1", frame, dict(COLUMNS), panel(tmp_path), "AF", MAPPING,
        study_decision=DECISION, policies=default_policies().with_overrides({"strand.multiallelic_action": "reject"}))
    dataset = {"completed": ["1"], "chromosomes": {"1": {}},
        "chromosome_summaries": {"1": {"stage_qc": {"eaf_qc": {"strand_orientation": qc}}}}}
    summary = summarise_strand_orientation(dataset)
    assert summary["status"] == "success"
    assert summary["removed_total"] == 1
    assert summary["accounting_balanced"] is True


@pytest.mark.parametrize("same_source", [False, True])
@pytest.mark.parametrize("strict", [False, True])
def test_prepared_external_af_preserves_site_evidence_and_applies_swap_policy(tmp_path, same_source, strict):
    from test_harmonisation_external_af_preflight import fixture, validate, adopt
    def add_study_allele(source, default, external):
        for path in dict.fromkeys((default, external)):
            with path.open("a") as handle:
                handle.write("1\t100\tA\tG\t.1\n")
        extra = source.head(1).with_columns(pl.lit(1200, dtype=pl.UInt32).alias(SOURCE_INPUT_ROW_COLUMN),
            pl.lit("G").alias("EA"), pl.lit("A").alias("OA"))
        return pl.concat([source, extra])
    parts = fixture(tmp_path, study_swap=True, same=same_source,
        values=[.1, .2, .3, .7, .8, .9] * 200, modify=add_study_allele,
        policies={"strand.multiallelic_action": "reject"} if strict else None)
    decisions = validate(parts)
    assert decisions["eaf_external_validation"]["status"] == "passed"
    result, qc, columns = adopt(parts, decisions, "1")
    assert result.height == (600 if strict else 601)
    swapped = result.filter(pl.col(SOURCE_INPUT_ROW_COLUMN) == 0)
    assert swapped["BETA"].to_list() == ([] if strict else [-.2])
    if not strict:
        assert swapped[columns["eaf_col"]].to_list() == pytest.approx([.1])
    extra = result.filter(pl.col(SOURCE_INPUT_ROW_COLUMN) == 1200)
    assert extra["BETA"].to_list() == [.2]
    assert extra[columns["eaf_col"]].to_list() == pytest.approx([.1])
    assert qc["strand_orientation"]["multiallelic_effect_orientation_unsupported"] == int(strict)
    assert qc["strand_orientation"]["multiallelic_pairwise_effect_swaps"] == int(not strict)
    assert qc["strand_orientation"]["reference_matches_reused"] is True


def test_prepared_replacement_af_supports_an_already_oriented_pair(tmp_path):
    from postgwas.config import load_configuration
    from postgwas.modules.harmonisation import allele_frequency as af
    from postgwas.modules.harmonisation.shared.runtime import NullStepContext
    from postgwas.modules.harmonisation.study_properties import _decide_eaf_is_maf
    from test_harmonisation_external_af_preflight import fixture
    def add_study_allele(source, default, external):
        for path in (default, external):
            with path.open("a") as handle:
                handle.writelines("%s\t%d\tA\tG\t.1\n" % (1 + i % 2, 100 + i) for i in range(1200))
        extra = source.head(1).with_columns(pl.lit(1200, dtype=pl.UInt32).alias(SOURCE_INPUT_ROW_COLUMN),
            pl.lit("G").alias("EA"), pl.lit("A").alias("OA"))
        return pl.concat([source, extra])
    raw = [.05 + i % 20 / 100 for i in range(1200)]
    parts = fixture(tmp_path, study_swap=True, values=raw, modify=add_study_allele)
    source = parts[0].with_columns(pl.Series("INPUT_AF", [.15 + i % 20 / 100 for i in range(1200)] + [.1]))
    columns = dict(parts[1], eaf_col="INPUT_AF")
    decisions = {"strand": "forward", "effect_type": "beta"}
    _decide_eaf_is_maf(source, columns, parts[4], NullStepContext(), decisions, {})
    decisions, work = af.validate_study_allele_frequency(source, columns, decisions, parts[3], MAPPING, policies=parts[4],
        eaf_replacement_file=parts[3]["1"]["user_eaf_file"], eaf_replacement_column="AF")
    assert decisions["eaf_selected_source"] == "replacement_reference"
    decisions["eaf_replacement"]["resolved_files"] = {c: r["user_eaf_file"] for c, r in parts[3].items()}
    for c, path in parts[5].paths.items():
        work.filter(pl.col("CHR") == c).write_parquet(path)
    decisions = af.validate_replacement_allele_frequency(parts[5], columns, decisions, parts[3], MAPPING, policies=parts[4])
    result, qc, selected = af.harmonise_allele_frequency("1", pl.read_parquet(parts[5].paths["1"]), dict(columns),
        dict(load_configuration().modules.harmonisation.output_layout.root), "\t", eaffile=parts[3]["1"]["user_eaf_file"],
        external_eaf_colmap=MAPPING, default_eaf_file=parts[3]["1"]["default_eaf_file"], default_eaf_column="AF",
        default_eaf_colmap=MAPPING, policies=parts[4], study_decision=decisions)
    assert result.height == 601
    swapped = result.filter(pl.col(SOURCE_INPUT_ROW_COLUMN) == 0)
    assert swapped["BETA"].to_list() == [-.2]
    assert swapped[selected["eaf_col"]].to_list() == pytest.approx([.05])
    extra = result.filter(pl.col(SOURCE_INPUT_ROW_COLUMN) == 1200)
    assert extra["BETA"].to_list() == [.2]
    assert extra[selected["eaf_col"]].to_list() == pytest.approx([.1])
    assert qc["strand_orientation"]["multiallelic_pairwise_effect_swaps"] == 1
    assert source["INPUT_AF"].to_list()[-1] == .1


@pytest.mark.parametrize("source", ["native", "external", "replacement"])
def test_multiallelic_fail_policy_preserves_original_rejection_values(tmp_path, source):
    from postgwas.modules.harmonisation.rejects import RejectCollector
    frame = study(("A", "G", "C"), ("G", "A", "A"), (.6, .25, .15)).with_row_index(SOURCE_INPUT_ROW_COLUMN)
    columns = dict(COLUMNS)
    decision = dict(DECISION)
    if source == "external":
        frame = frame.drop("AF")
        columns["eaf_col"] = None
        decision.update(eaf_is_maf=None, eaf_selected_source="external_eaf")
    elif source == "replacement":
        decision.update(eaf_is_maf=True, eaf_selected_source="replacement_reference")
    rejects = RejectCollector(frame, None, str(tmp_path / "rejected.tsv"), "\t", compress=False)
    with pytest.raises(strand.StrandOrientationError, match="unsupported multiallelic effect"):
        strand.harmonise_strand_orientation("1", frame, columns, panel(tmp_path), "AF", MAPPING,
            study_decision=decision, policies=default_policies().with_overrides({"strand.multiallelic_action": "fail"}), rejects=rejects)
    assert rejects.counts() == {"multiallelic_effect_orientation_unsupported": 1}
    assert rejects.frame()["BETA"].cast(pl.Float64).to_list() == [.2]
    assert rejects.frame()["Z"].cast(pl.Float64).to_list() == [2.]
    if source != "external":
        assert rejects.frame()["AF"].cast(pl.Float64).to_list() == [.6]


def test_ambiguous_reference_cannot_authorize_strand_equivalent_pair_collapse(tmp_path):
    reference = tmp_path / "ambiguous.tsv"
    reference.write_text("CHROM\tPOS\tREF\tALT\tAF\n1\t10\tA\tG\t.3\n1\t10\tT\tC\t.3\n")
    frame = study(("A", "C"), ("G", "T"), (.7, .3)).drop("AF")
    result, qc, _ = strand.harmonise_strand_orientation("1", frame, dict(COLUMNS, eaf_col=None), str(reference), "AF", MAPPING,
        study_decision=dict(DECISION, eaf_is_maf=None, eaf_selected_source="external_eaf"), policies=default_policies())
    assert result.is_empty()
    assert qc["reference_ambiguous"] == 2


def test_older_prepared_orientation_contract_requires_restart(tmp_path):
    from copy import deepcopy
    from test_harmonisation_frequency_diagnostic_candidates import _native_multiallelic_swap_fixture
    parts, _, _, columns, decisions, prepared = _native_multiallelic_swap_fixture(tmp_path)
    decisions = deepcopy(decisions)
    decisions["eaf_prepared_references"]["1"]["contract"].pop("effect_orientation_contract")
    with pytest.raises(strand.StrandOrientationError, match="settings changed; restart"):
        strand.harmonise_strand_orientation("1", prepared.filter(pl.col("CHR") == "1"), dict(columns),
            parts[3]["1"]["default_eaf_file"], "AF", MAPPING, study_decision=decisions, policies=parts[4])


def test_asd_indel_uses_supplied_alt_eaf_instead_of_alfa(tmp_path):
    from postgwas.modules.harmonisation.sample_annotations import attach_sample_annotations
    from postgwas.modules.harmonisation.shared.runtime import NullStepContext

    # chr1:66292955 in the ASD run. The ALFA ALT frequency differs
    # from the 1000 Genomes EUR frequency selected in the sample sheet.
    supplied = tmp_path / "1000G.tsv"
    supplied.write_text("CHROM\tPOS\tREF\tALT\tAF\n1\t66292955\tC\tCA\t.1252\n1\t66292955\tC\tCAA\t0\n")
    reference = tmp_path / "ALFA.tsv"
    reference.write_text("CHROM\tPOS\tREF\tALT\tAF\n1\t66292955\tC\tCA\t.0711792\n1\t66292955\tC\tCAA\t0\n")
    source = study(("C",), ("CA",)).drop("AF").with_columns(pl.lit(66292955, dtype=pl.Int64).alias("POS"))
    columns = dict(COLUMNS, eaf_col=None, eaffile=str(supplied), eafcolumn="AF")
    policies = default_policies()
    attached, columns, _ = attach_sample_annotations(
        source, columns, {"1": {"user_eaf_file": str(supplied)}}, eaf_mapping=MAPPING,
        info_mapping={}, policies=policies, logger=NullStepContext(),
    )
    result, qc, _ = strand.harmonise_strand_orientation(
        "1", attached, columns, str(reference), "AF", MAPPING, study_decision=DECISION, policies=policies,
    )
    assert result.select("EA", "OA", "BETA", "Z").row(0) == ("CA", "C", -.2, -2.)
    assert result[columns["eaf_col"]].to_list() == pytest.approx([.1252])
    assert result[strand.REFERENCE_AF_COLUMN].to_list() == pytest.approx([.0711792])
    assert qc["swapped_eaf_from_supplied_allele"] == 1
    assert qc["native_multiallelic_eaf_swap_unsupported"] == 0


def test_unresolved_asd_indel_pairs_remain_distinct_after_orientation():
    from postgwas.modules.harmonisation.summary_statistics_io import resolve_duplicate_variants

    frame = pl.DataFrame({
        "CHR": ["1", "1"], "POS": [3389004, 3389004], "EA": ["G", "GCC"], "OA": ["GC", "GC"],
        "BETA": [-.035596, .041602], "SE": [.0269, .0468], "P": [.186, .3746],
        "strand_action": ["reference_ambiguous_retained", "reference_unmatched_retained"],
    })
    kept, report, stats = resolve_duplicate_variants(frame, dict(COLUMNS, se_col="SE", pval_col="P"), reference_aligned=True)
    assert kept.equals(frame)
    assert report.is_empty()
    assert stats["rows_removed"] == 0
