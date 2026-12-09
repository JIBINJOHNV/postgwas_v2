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
    # --- Setup / harmonisation row ---
    # Rows 1-2 match the structure already published in the README's own
    # "Workflow at a Glance" figure (github.com/.../tree/main#analysis-modules):
    # three setup steps, then imputation / QC+filtering / visualization as
    # one row, keeping the imputation feedback loop and QC+filtering within
    # a single row rather than crossing rows. No step-number badges: these
    # three flow left to right with single arrows already showing the
    # order, so a 1/2/3 checklist would be redundant with the arrows.
    dict(id="sample_sheet", x=2, y=111, w=49, h=13, style=SETUP,
         title="Prepare the sample sheet",
         href=wiki("docs/wiki/harmonisation/sample-sheet.md"),
         desc=["Map study files and columns.", "Verify the study metadata."]),
    dict(id="references", x=55, y=111, w=49, h=13, style=SETUP,
         title="Prepare the references",
         href=wiki("docs/wiki/getting-started/resource-setup.md#harmonisation-resource-tree"),
         desc=["Assemble the harmonisation references",
               "and required indexes."]),
    dict(id="harmonisation", x=109, y=111, w=49, h=13, style=SETUP,
         title="Run harmonisation",
         href=wiki("docs/wiki/harmonisation/run-harmonisation.md#command-examples"),
         desc=["Produce indexed GRCh37 and",
               "GRCh38 GWAS-VCFs."]),

    # --- Imputation / QC+filtering / Visualization row ---
    dict(id="imputation", x=2, y=89, w=49, h=17, style=BLUE,
         title="Optional GWAS summary-statistics\nimputation",
         href=wiki("docs/wiki/modules/imputation.md"),
         desc=["Impute with PRED-LD → Re-harmonise",
               "Send the new VCF back for QC review."],
         bold_desc_line=0),
    dict(id="qc_filter", x=65, y=89, w=49, h=17, style=GREEN,
         title="QC and variant filtering",
         href=wiki("docs/wiki/modules/qc-summary.md"),
         desc=["Review harmonisation outputs and VCF QC.",
               "Match the indexed VCF to your reference build.",
               "Apply variant filters if needed."]),
    # Smaller than its row neighbours: just a title, no description, so it
    # doesn't need their width. Right-aligned with row 1's right edge (158).
    dict(id="visualization", x=123, y=89, w=35, h=17, style=GREEN,
         title="Visualization",
         href=wiki("docs/wiki/modules/visualization.md#pipeline-mode"),
         desc=[]),

    # --- Downstream bar ---
    dict(id="downstream", x=2, y=72, w=156, h=9, style=BLUE,
         title="Downstream analysis branches",
         href=wiki("docs/wiki/core/pipeline-workflow.md#select-final-analyses"),
         desc=["Choose one or more analyses using the reviewed (and optionally filtered) VCF."],
         center=True),

    # --- 5 branch boxes ---
    dict(id="heritability", x=2, y=52, w=29.6, h=17, style=WHITE,
         title="Heritability and\npolygenicity",
         href=None,
         desc=[],
         tools=[("LDSC", wiki("docs/wiki/modules/ldsc.md#pipeline-mode")),
                ("MiXeR", wiki("docs/wiki/modules/mixer.md#pipeline-mode"))],
         tools_label=""),
    dict(id="geneset", x=33.6, y=52, w=29.6, h=17, style=WHITE,
         title="Gene-set and pathway\nanalysis",
         href=None, desc=[],
         tools=[("GCTA fastBAT", wiki("docs/wiki/modules/gcta-gene.md#pathway-fastbat-from-a-gmt-1")),
                ("MAGMA", wiki("docs/wiki/modules/magma.md#positional-gene-and-gene-set-association")),
                ("GSA-MiXeR", wiki("docs/wiki/modules/mixer.md#gsa-gene-set-analysis-1")),
                ("mBAT-combo*", "https://github.com/JianYang-Lab/GCTA/blob/master/main/option.cpp#L978-L989")],
         tools_label=""),
    dict(id="geneassoc", x=65.2, y=52, w=29.6, h=17, style=WHITE,
         title="Gene association\ntesting",
         href=None, desc=[],
         tools=[("MAGMA", wiki("docs/wiki/getting-started/quick-start.md#5-run-magma-in-pipeline-mode")),
                ("GCTA", wiki("docs/wiki/modules/gcta-gene.md#gene-based-fastbat-1"))],
         tools_label=""),
    dict(id="variantlocus", x=96.8, y=52, w=29.6, h=17, style=WHITE,
         title="Variant and locus\nanalysis",
         href=None, desc=[],
         tools=[("GCTA-COJO", wiki("docs/wiki/modules/gcta-cojo.md#pipeline-mode")),
                ("LD clumping", wiki("docs/wiki/modules/ld-clumping.md#pipeline-mode"))],
         tools_label=""),
    dict(id="celltype", x=128.4, y=52, w=29.6, h=17, style=WHITE,
         title="Cell-type analysis",
         href=wiki("docs/wiki/modules/single-cell.md#pipeline-mode"),
         desc=[],
         tools=[("MAGMA cell typing", wiki("docs/wiki/modules/single-cell.md#magma-cell-typing-1")),
                ("scDRS", wiki("docs/wiki/modules/single-cell.md#scdrs")),
                ("LDSC-SEG", wiki("docs/wiki/modules/single-cell.md#ldsc-cell-typing"))],
         tools_label=""),

    # --- Row of 4: pathway enrichment / gene prioritisation / magmacovar / fine-mapping ---
    # pathway_enrichment carries far more content (9 tool links) than its
    # row neighbours and genuinely needs more room for it. Rather than
    # fighting that by shrinking it to match, it keeps its row's standard
    # width and simply extends further down -- its top edge lines up with
    # the other three boxes, but its bottom edge drops all the way to the
    # final bar's own bottom (y=20), reusing the column space that opens
    # up once caldera_flames (below) no longer spans the full row.
    dict(id="pathway_enrichment", x=2, y=20, w=38, h=28, style=GRAY,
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
    dict(id="gene_prioritisation", x=42, y=32, w=38, h=16, style=WHITE,
         title="Gene prioritisation",
         href=wiki("docs/wiki/modules/pops.md"),
         desc=[],
         tools=[("PoPS", wiki("docs/wiki/modules/pops.md#pipeline-mode")),
                ("K-POPS", wiki("docs/wiki/modules/kpops.md#pipeline-mode"))],
         tools_label=""),
    dict(id="magmacovar", x=82, y=32, w=36, h=16, style=BLUE,
         title="MAGMAcovar",
         href=wiki("docs/wiki/modules/magmacovar.md#pipeline-mode"),
         desc=["Gene-property analysis."]),
    dict(id="finemapping", x=120, y=32, w=38, h=16, style=GREEN,
         title="Fine-mapping",
         href=wiki("docs/wiki/modules/fine-mapping.md#pipeline-mode"),
         desc=[],
         tools=[("SuSiE-RSS", wiki("docs/wiki/modules/fine-mapping.md#standard-clumping-followed-by-susie-rss")),
                ("FINEMAP", wiki("docs/wiki/modules/fine-mapping.md#standard-clumping-followed-by-finemap"))],
         tools_label=""),

    # --- Final bar ---
    # Spans gene_prioritisation through finemapping -- the three boxes
    # still above it -- but no longer reaches under pathway_enrichment's
    # column, since that box now fills that space itself.
    dict(id="caldera_flames", x=42, y=20, w=116, h=10, style=WHITE,
         title="", href=None, desc=[], center=True, title_fontsize=13,
         title_rich=[("CALDERA", wiki("docs/wiki/modules/caldera.md#pipeline-mode")),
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
    # A plain left-to-right flow along the three numbered setup boxes.
    dict(src="sample_sheet", dst="references", style="straight"),
    dict(src="references", dst="harmonisation", style="straight"),
    # harmonisation (row 1, rightmost) feeds qc_filter (row 2, middle): an
    # elbow, since the two aren't column-aligned. src_x/dst_x sit on the
    # side nearer each other (harmonisation's left-of-center, qc_filter's
    # right-of-center), clear of every other connector in both rows.
    dict(src="harmonisation", dst="qc_filter", style="elbow",
         src_x=120, dst_x=105, bend_frac=0.5),
    # The imputation feedback loop: two straight same-row lines connecting
    # the boxes' facing edges directly (qc_filter now sits far enough to
    # the right of imputation -- 14 units of gap, not 4 -- for this to read
    # cleanly), one each direction, offset a little above and below the
    # row's vertical middle so the two read as parallel lines rather than
    # one.
    dict(src="qc_filter", dst="imputation", label="VCF for imputation",
         style="straight", y=99.5),
    dict(src="imputation", dst="qc_filter", label="Re-harmonised VCF",
         style="straight", y=95.5, bold=True),
    # qc_filter -> Manhattan plots: same row, straight line to the right.
    dict(src="qc_filter", dst="visualization", style="straight"),
    dict(src="qc_filter", dst="downstream", style="straight"),
    # Pathway enrichment's input is a selected gene list, so its two feeds
    # are the two boxes that actually produce gene-level results: PoPS
    # scores (gene_prioritisation, right next to it -- a direct line, the
    # gap between them is clear) and significant genes from gene-based
    # testing (geneassoc, dashed since it's the secondary/optional feed --
    # an elbow, since a direct line from geneassoc would cut through
    # gene_prioritisation's box; it bends in the gap between rows 4 and 5,
    # well clear of every box, then drops into pathway_enrichment's top).
    dict(src="gene_prioritisation", dst="pathway_enrichment", style="direct"),
    dict(src="geneassoc", dst="pathway_enrichment", style="elbow", dashed=True,
         src_x=67, dst_x=15, bend_frac=0.5),
    dict(src="geneassoc", dst="gene_prioritisation", style="direct", dashed=True),
    dict(src="geneassoc", dst="magmacovar", style="direct"),
    dict(src="variantlocus", dst="finemapping", label="Standard clumping loci", style="direct", bold=True),
    # gene_prioritisation, magmacovar and finemapping are all directly
    # above caldera_flames again now that it spans their columns: a plain
    # straight line down from each, same as the figure's very first
    # version of this row.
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
