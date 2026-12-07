"""Single source of truth for the PostGWAS 'workflow at a glance' figure.

Every box, its description, its internal tool mentions (each individually
linked), and every connecting arrow are defined here ONCE. generate.py reads
this file to produce both the static PNG (for the README) and the
interactive, link-annotated HTML (for docs/assets/postgwas-workflow.html) --
so the image and its links can never drift apart.
"""

GH_BLOB = "https://github.com/JIBINJOHNV/postgwas_v2/blob/main/"


def wiki(path):
    return GH_BLOB + path


# Color groups (fill, edge, text) -- kept close to the current figure so the
# restyle reads as a cleanup, not an unrelated redesign.
WHITE = dict(fill="#ffffff", edge="#4b5563", text="#1f2937", title="#111827")
SETUP = dict(fill="#ffffff", edge="#4b5563", text="#1f2937", title="#111827")
BLUE = dict(fill="#eaf1fb", edge="#205d88", text="#1f3a52", title="#14456b")
GREEN = dict(fill="#e9f5ee", edge="#1f7a52", text="#1f3a2d", title="#15573a")
GRAY = dict(fill="#f3f4f6", edge="#6b7280", text="#374151", title="#1f2937")

LINK_COLOR = "#205d88"  # same accent used for hover/focus in the HTML CSS

BOXES = [
    # --- Setup / harmonisation / QC row ---
    # No step numbers: with "Prepare the references" folded into "Run
    # harmonisation" below, this is a 3-box linear flow (left to right),
    # not a numbered checklist of independent prerequisites.
    dict(id="sample_sheet", x=2, y=111, w=49, h=13, style=SETUP,
         title="Prepare the sample sheet",
         href=wiki("docs/wiki/harmonisation/sample-sheet.md"),
         desc=["Map study files and columns.", "Verify the study metadata."]),
    # Absorbs what the separate "Prepare the references" box used to say:
    # assembling the harmonisation reference tree (FASTA, dbSNP, AF
    # sources, chain files) is part of this step, not a separate one.
    dict(id="harmonisation", x=55, y=111, w=49, h=13, style=SETUP,
         title="Run harmonisation",
         href=wiki("docs/wiki/harmonisation/run-harmonisation.md#command-examples"),
         desc=["Assemble the harmonisation references,",
               "then produce indexed GRCh37/38 VCFs."],
         tools=["bcftools", "tabix"]),
    # QC assessment now sits in this row too, directly after harmonisation,
    # rather than a row below it.
    dict(id="qc_assessment", x=109, y=111, w=49, h=13, style=GREEN,
         title="QC assessment",
         href=wiki("docs/wiki/modules/qc-summary.md"),
         desc=["Review harmonisation outputs and VCF QC.",
               "Match the indexed VCF to your reference build."],
         tools=["bcftools"]),

    # --- Imputation loop / Visualization ---
    # QC assessment moved up into the row above, so this row now has a
    # free column (x=109, directly under QC) that "Variant filtering"
    # below connects straight through.
    dict(id="imputation", x=2, y=89, w=49, h=17, style=BLUE,
         title="Optional GWAS summary-statistics\nimputation",
         href=wiki("docs/wiki/modules/imputation.md"),
         desc=["Impute with PRED-LD → Re-harmonise",
               "Send the new VCF back for QC review."],
         bold_desc_line=0),
    dict(id="visualization", x=58, y=89, w=44, h=17, style=GREEN,
         title="Visualization",
         href=wiki("docs/wiki/modules/manhattan.md#direct-mode"),
         desc=["Manhattan plot"]),

    # --- Variant filtering: directly under QC assessment, one row down,
    # through the free column left by QC's move above ---
    dict(id="filtering", x=109, y=64, w=49, h=17, style=GREEN,
         title="Variant filtering (optional)",
         href=wiki("docs/wiki/modules/filtering.md#filtering-options"),
         desc=["Apply explicit MAF / INFO / significance /",
               "variant-type / MHC rules; writes a new VCF."],
         tools=["bcftools", "tabix"]),

    # --- Downstream bar ---
    dict(id="downstream", x=2, y=52, w=156, h=9, style=BLUE,
         title="Downstream analysis branches",
         href=wiki("docs/wiki/core/pipeline-workflow.md#select-final-analyses"),
         desc=["Choose one or more analyses using the reviewed (and optionally filtered) VCF."],
         center=True),

    # --- 5 branch boxes ---
    dict(id="heritability", x=2, y=32, w=29.6, h=17, style=WHITE,
         title="Heritability and\npolygenicity",
         href=None,
         desc=[],
         tools=[("LDSC", wiki("docs/wiki/modules/ldsc.md#pipeline-mode")),
                ("MiXeR", wiki("docs/wiki/modules/mixer.md#pipeline-mode"))],
         tools_label=""),
    dict(id="geneset", x=33.6, y=32, w=29.6, h=17, style=WHITE,
         title="Gene-set and pathway\nanalysis",
         href=None, desc=[],
         tools=[("GCTA fastBAT", wiki("docs/wiki/modules/gcta-gene.md#pathway-fastbat-from-a-gmt-1")),
                ("MAGMA", wiki("docs/wiki/modules/magma.md#positional-gene-and-gene-set-association")),
                ("GSA-MiXeR", wiki("docs/wiki/modules/mixer.md#gsa-gene-set-analysis-1")),
                ("mBAT-combo*", "https://github.com/JianYang-Lab/GCTA/blob/master/main/option.cpp#L978-L989")],
         tools_label=""),
    dict(id="geneassoc", x=65.2, y=32, w=29.6, h=17, style=WHITE,
         title="Gene association\ntesting",
         href=None, desc=[],
         tools=[("MAGMA", wiki("docs/wiki/getting-started/quick-start.md#5-run-magma-in-pipeline-mode")),
                ("GCTA", wiki("docs/wiki/modules/gcta-gene.md#gene-based-fastbat-1"))],
         tools_label=""),
    dict(id="variantlocus", x=96.8, y=32, w=29.6, h=17, style=WHITE,
         title="Variant and locus\nanalysis",
         href=None, desc=[],
         tools=[("GCTA-COJO", wiki("docs/modules/gcta_cojo/README.md#pipeline-mode")),
                ("LD clumping", wiki("docs/wiki/modules/ld-clumping.md#pipeline-mode"))],
         tools_label=""),
    dict(id="celltype", x=128.4, y=32, w=29.6, h=17, style=WHITE,
         title="Cell-type analysis",
         href=wiki("docs/wiki/modules/single-cell.md#pipeline-mode"),
         desc=[],
         tools=[("MAGMA cell typing", wiki("docs/wiki/modules/single-cell.md#magma-cell-typing-1")),
                ("scDRS", wiki("docs/wiki/modules/single-cell.md#scdrs")),
                ("LDSC-SEG", wiki("docs/wiki/modules/single-cell.md#ldsc-cell-typing"))],
         tools_label=""),

    # --- Row of 4: pathway enrichment / gene prioritisation / magmacovar / fine-mapping ---
    dict(id="pathway_enrichment", x=2, y=12, w=38, h=18, style=GRAY,
         title="Pathway enrichment",
         href=wiki("docs/wiki/modules/pathway-enrichment.md#what-the-analysis-does"),
         desc=["Selected human gene symbols.", "Standalone follow-up."],
         tools=[("OmniPath", wiki("docs/wiki/modules/pathway-enrichment.md#what-the-analysis-does")),
                ("DSigDB/WebGestaltR", wiki("docs/wiki/modules/pathway-enrichment.md#what-the-analysis-does")),
                ("BioGRID", wiki("docs/wiki/modules/pathway-enrichment.md#what-the-analysis-does")),
                ("DAVID", wiki("docs/wiki/modules/pathway-enrichment.md#what-the-analysis-does")),
                ("DGIdb", wiki("docs/wiki/modules/pathway-enrichment.md#what-the-analysis-does")),
                ("Enrichr", wiki("docs/wiki/modules/pathway-enrichment.md#what-the-analysis-does")),
                ("g:Profiler", wiki("docs/wiki/modules/pathway-enrichment.md#what-the-analysis-does")),
                ("ToppGene", wiki("docs/wiki/modules/pathway-enrichment.md#what-the-analysis-does")),
                ("STRINGdb", wiki("docs/wiki/modules/pathway-enrichment.md#what-the-analysis-does"))],
         tools_label=""),
    dict(id="gene_prioritisation", x=42, y=12, w=38, h=16, style=WHITE,
         title="Gene prioritisation",
         href=wiki("docs/wiki/modules/pops.md"),
         desc=[],
         tools=[("PoPS", wiki("docs/wiki/modules/pops.md#pipeline-mode")),
                ("K-POPS", wiki("docs/modules/kpops.md#pipeline-mode"))],
         tools_label=""),
    dict(id="magmacovar", x=82, y=12, w=36, h=16, style=BLUE,
         title="MAGMAcovar",
         href=wiki("docs/wiki/modules/magmacovar.md#pipeline-mode"),
         desc=["Gene-property analysis."]),
    dict(id="finemapping", x=120, y=12, w=38, h=16, style=GREEN,
         title="Fine-mapping",
         href=wiki("docs/wiki/modules/fine-mapping.md#pipeline-mode"),
         desc=[],
         tools=[("SuSiE-RSS", wiki("docs/wiki/modules/fine-mapping.md#standard-clumping-followed-by-susie-rss")),
                ("FINEMAP", wiki("docs/wiki/modules/fine-mapping.md#standard-clumping-followed-by-finemap"))],
         tools_label=""),

    # --- Final bar ---
    dict(id="caldera_flames", x=2, y=0, w=156, h=10, style=WHITE,
         title="", href=None, desc=[], center=True, title_fontsize=15,
         title_rich=[("CALDERA", wiki("docs/modules/caldera.md#pipeline-mode")),
                     (" and ", None),
                     ("FLAMES", wiki("docs/wiki/modules/flames.md#pipeline-mode"))]),
]

# Every arrow is one of four shapes -- see generate.py's WAYPOINT_BUILDERS.
# "direct" (a straight line, no bend at all) is used for EVERY connection
# that has a clear line of sight between the two boxes; a bend is only
# introduced where a direct line is genuinely not possible:
#   straight -- two boxes already sharing a row or a column: a direct line
#               between the facing edges.
#   direct   -- two boxes offset in both x and y, with nothing between them:
#               a single straight line from box edge to box edge (no bend).
#   elbow    -- two boxes in different rows, not column-aligned, with
#               something in the way of a direct line: out of the near
#               edge, one bend partway across the gap (bend_frac), into
#               the near edge of the other box.
#   arch     -- two boxes in the SAME row with something between them, so
#               neither "straight" nor "direct" is possible: a staple that
#               clears everything else in that row, over the top
#               (side="top") or under the bottom (side="bottom").
ARROWS = [
    # A plain left-to-right flow along the top row: "Prepare the references"
    # is gone (folded into "Run harmonisation"'s own description), so each
    # box now has a single direct same-row neighbour -- no arch needed.
    dict(src="sample_sheet", dst="harmonisation", style="straight"),
    dict(src="harmonisation", dst="qc_assessment", style="straight"),
    # QC assessment is now in the row ABOVE imputation/visualization, not
    # beside them, so this feedback loop crosses rows rather than running
    # within one. Each leg is an elbow: out of QC's bottom edge, one bend
    # in the gap between the two rows, into imputation's top edge. The two
    # legs bend at different heights (110 and 107, within the 106-111 gap)
    # so their short drop-stubs never cross the other leg's horizontal run.
    dict(src="qc_assessment", dst="imputation", label="VCF for imputation",
         style="elbow", src_x=120, dst_x=15, bend_frac=0.2),
    dict(src="imputation", dst="qc_assessment", label="Re-harmonised VCF",
         style="elbow", src_x=40, dst_x=130, bend_frac=0.2, bold=True),
    # Same idea for QC's other optional branch into this row. dst_x=65 is
    # deliberately clear of the "Re-harmonised VCF" label (centred ~x=85) so
    # this connector's own drop-stub isn't hidden behind that label's
    # background; it still crosses that label's horizontal track once, in
    # open space away from the text -- an ordinary, legible wire-crossing.
    dict(src="qc_assessment", dst="visualization", style="elbow",
         src_x=145, dst_x=65, bend_frac=0.5),
    # QC assessment and "Variant filtering" are no longer adjacent rows --
    # Imputation/Visualization sit between them -- but "Variant filtering"
    # is directly below QC assessment's own column, which that row leaves
    # free, so this is still a plain vertical line straight through the gap.
    dict(src="qc_assessment", dst="filtering", label="optional", style="straight"),
    # (No separate QC-assessment -> downstream arrow: filtering sits
    # directly beneath QC assessment in the same column, so that arrow would
    # only ever be drawn underneath -- and hidden by -- the filtering box.
    # The downstream bar's own description already states the VCF it
    # receives is "optionally filtered".)
    dict(src="filtering", dst="downstream", style="straight"),
    dict(src="geneset", dst="pathway_enrichment", style="direct", dashed=True),
    dict(src="geneassoc", dst="gene_prioritisation", style="direct", dashed=True),
    dict(src="geneassoc", dst="magmacovar", style="direct"),
    dict(src="variantlocus", dst="finemapping", label="Standard clumping loci", style="direct", bold=True),
    dict(src="gene_prioritisation", dst="caldera_flames", label="PoPS scores", style="straight", bold=True),
    dict(src="magmacovar", dst="caldera_flames", label="Gene-property results", style="straight", bold=True),
    dict(src="finemapping", dst="caldera_flames", label="Credible sets", style="straight", bold=True),
]

FOOTNOTE = [
    "* GCTA mBAT-combo tests pathway SNP sets in native GCTA. PostGWAS exposes its gene-based mode.",
    "Each analysis also requires its own compatible references and resources.",
]

CANVAS_W = 160
CANVAS_H = 124
