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
    # --- Setup row ---
    dict(id="sample_sheet", x=2, y=111, w=49, h=13, style=SETUP, number=1,
         title="Prepare the sample sheet",
         href=wiki("docs/wiki/harmonisation/sample-sheet.md"),
         desc=["Map study files and columns.", "Verify the study metadata."]),
    dict(id="references", x=55, y=111, w=49, h=13, style=SETUP, number=2,
         title="Prepare the references",
         href=wiki("docs/wiki/getting-started/resource-setup.md#harmonisation-resource-tree"),
         desc=["Assemble the harmonisation", "references and required indexes."]),
    dict(id="harmonisation", x=109, y=111, w=49, h=13, style=SETUP, number=3,
         title="Run harmonisation",
         href=wiki("docs/wiki/harmonisation/run-harmonisation.md#command-examples"),
         desc=["Produce indexed GRCh37 and", "GRCh38 GWAS-VCFs."],
         tools=["bcftools", "tabix"]),

    # --- Imputation loop / Visualization / QC assessment ---
    # QC assessment sits directly under "Run harmonisation" (same column),
    # so that connection is a plain vertical line; Visualization takes QC's
    # old (middle) spot. The extra gap below this row (vs. the original
    # layout) gives the imputation feedback loop room to run the full width
    # beneath all three boxes without crowding "Variant filtering"'s arrow.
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
    dict(id="qc_assessment", x=109, y=89, w=49, h=17, style=GREEN,
         title="QC assessment",
         href=wiki("docs/wiki/modules/qc-summary.md"),
         desc=["Review harmonisation outputs and VCF QC.",
               "Match the indexed VCF to your reference build."],
         tools=["bcftools"]),

    # --- Variant filtering: directly under QC assessment (same column) ---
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
#   elbow    -- (not currently used, but kept for a future case) two boxes
#               in different rows, not column-aligned, with something in
#               the way of a direct line: out of the near edge, one bend
#               halfway across the gap, into the near edge of the other box.
#   arch     -- two boxes in the SAME row with something between them, so
#               neither "straight" nor "direct" is possible: a staple that
#               clears everything else in that row, over the top
#               (side="top") or under the bottom (side="bottom").
ARROWS = [
    # "Prepare the references" sits directly between these two boxes in the
    # same row, so a direct line would run straight through it -- arch is
    # the only option that does not cross another box.
    dict(src="sample_sheet", dst="harmonisation", style="arch", side="top", offset=4),
    dict(src="references", dst="harmonisation", style="straight"),
    # "Run harmonisation" and "QC assessment" are now in the same column
    # (QC sits directly beneath it), so this is a plain vertical line.
    dict(src="harmonisation", dst="qc_assessment", style="straight"),
    # This feedback pair's two labels ("VCF for imputation" /
    # "Re-harmonised VCF") are each wider than the gap between the boxes
    # (~15 data units of text), so they are routed through the blank band
    # beneath the whole row rather than drawn direct. QC assessment is now
    # the rightmost box in its row, so the loop spans the full row width.
    # The two tracks are nested (like parentheses) rather than overlapping:
    # the outer one (wider span, offset=6) fully contains the inner one
    # (offset=3), so neither track's drop-stub crosses the other's
    # horizontal run. Both QC-side anchors (116, 148) stay left of x=155 --
    # the "optional" filtering arrow's own anchor -- so neither loop track
    # crosses it either.
    dict(src="qc_assessment", dst="imputation", label="VCF for imputation",
         style="arch", side="bottom", offset=6, src_x=148, dst_x=10),
    dict(src="imputation", dst="qc_assessment", label="Re-harmonised VCF",
         style="arch", side="bottom", offset=3, src_x=38, dst_x=116, bold=True),
    # Visualization is now to QC assessment's left in the same row.
    dict(src="qc_assessment", dst="visualization", style="straight"),
    # Anchored at x=155 (QC assessment's right edge, under "Run
    # harmonisation"'s own right half) so it stays clear of both imputation
    # loop anchors (112, 140) above -- the fix for the three-way congestion
    # this region used to have.
    dict(src="qc_assessment", dst="filtering", label="optional", style="straight", x=155),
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
