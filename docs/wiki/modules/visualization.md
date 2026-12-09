# Visualization

<a id="visualization-plots"></a>

<a id="purpose"></a>

The visualization module creates Manhattan and quantile–quantile (QQ) plots from
a harmonised GWAS-VCF. The Manhattan plot supports consequence highlighting
and an allelic-shift analysis.

<a id="when-to-use-it"></a>

Use it for visual QC and presentation after harmonisation or filtering. A plot
is exploratory evidence and does not replace formal multiple-testing analysis.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
  - [Command syntax](#command-syntax)
    - [Association plot](#association-plot)
    - [Consequence-highlighted associations](#consequence-highlighted-associations)
    - [Allelic-shift associations](#allelic-shift-associations)
  - [Pipeline mode](#pipeline-mode)
    - [Association plot](#association-plot-1)
    - [Consequence-highlighted associations](#consequence-highlighted-associations-1)
    - [Allelic-shift associations](#allelic-shift-associations-1)
- [CLI options](#cli-options)
- [Outputs](#outputs)
  - [QC and logs](#qc-and-logs)
- [Next steps](#next-steps)
  - [Interpretation](#interpretation)
  - [Common problems](#common-problems)
  - [Limitations](#limitations)
  - [What the analysis does](#what-the-analysis-does)
  - [Processing steps](#processing-steps)
  - [Scientific references](#scientific-references)

## Input requirements

An indexed single-sample PostGWAS-harmonised GWAS-VCF with a supported genome-build declaration;
R with compatible optparse, data.table and ggplot2 packages, PNG and Cairo
SVG support for the default image formats, `bcftools`, and
the required dataset ID/output directory. LP must be numeric Number=1 or
Number=A for biallelic records. Coding highlighting additionally requires
structured CSQ annotations and a working split-vep plugin. The module reads the declared genome build. The VCF must contain exactly one sample, which visualization uses automatically.

Allelic-shift mode replaces the association-LP input with the configured
two-count `INFO/AS` field (`Number=2`, numeric header type). Counts must be
finite, nonnegative integers. The two counts must describe the intended allelic
comparison; they are not reconstructed from ordinary GWAS beta, SE or EAF.
Zero-total counts are not plotted. `--min-af` must remain zero in this mode.

The harmonisation module's final indexed VCF supplies the build, provenance,
sample and association LP required for standard plotting. A nonzero
`--min-af` also requires FORMAT/AF values. Standard harmonisation does not
add CSQ or two-count INFO/AS annotations.

## Command examples

<a id="command"></a>

### Command syntax

```text
postgwas pipeline --modules visualization --vcf PATH --dataset-id NAME --output-directory PATH [options]
```

### Pipeline mode

The pipeline passes its current validated VCF to the plotting step; it does
not create missing CSQ or allelic-count annotations.

#### Separate Manhattan and QQ plots

The default `--plot-type both` produces both figures. Values are
case-insensitive. Select `--plot-type qq` or `--plot-type manhattan` to
generate one figure.

```console
postgwas pipeline \
  --modules visualization \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results/visualization_pipeline
```

#### QQ plot only

```console
postgwas pipeline \
  --modules visualization \
  --plot-type qq \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results/qq_pipeline
```

#### Manhattan plot only

```console
postgwas pipeline \
  --modules visualization \
  --plot-type manhattan \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results/manhattan_pipeline
```

#### Consequence-highlighted associations

```console
postgwas pipeline \
  --modules visualization \
  --vcf STUDY_GRCh37_bcsq.vcf.gz \
  --highlight-terms coding \
  --dataset-id STUDY \
  --output-directory results/visualization_csq_pipeline
```

Use `--highlight-terms missense` to highlight a specific consequence.
Highlighting is off by default. Supply `--highlight-terms` to turn it on.
The default annotation is `INFO/BCSQ`, which harmonisation writes.
Use `--consequence-info-field CSQ` when the input uses `INFO/CSQ` instead.

`--highlight-terms coding` expands to the configured
`modules.visualization.coding_preset_terms` present in the VCF. The preset covers
coding-sequence consequences, including synonymous, missense, frameshift,
in-frame and start/stop codon changes. It uses consequence labels from
[bcftools/csq](https://github.com/samtools/bcftools/blob/develop/csq.c) and
[Ensembl VEP](https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html).
Add `splice_acceptor splice_donor` alongside `coding` to include those splice
consequences, or replace `coding` with an explicit list to use a custom set.

Explicit `--highlight-terms` values match complete, case-insensitive
consequence names. Separate multiple terms with spaces. A term can describe
any consequence present in the selected annotation, such as `intron` or
`synonymous` in a bcftools-annotated VCF. The pipeline checks the full VCF and
lists the observed terms if any requested term is absent. The Manhattan filters
still determine whether a matching variant appears in the plot. The CSV
retains the highlight indicator in its `coding` column.

Highlights also require genome-wide significance by default
(`P ≤ 5 × 10⁻⁸`). Set `--highlight-min-lp 5` to highlight matching points at
`P ≤ 1 × 10⁻⁵`, or use `--highlight-min-lp 0` to highlight every matching
point that passes the plot filters. The cutoff uses the original
`−log₁₀(P)` before any axis compression. Use `--point-size 0.08` to make
Manhattan dots smaller. Highlighted dots scale proportionally.

#### Allelic-shift associations

```console
postgwas pipeline \
  --modules visualization \
  --plot-type manhattan \
  --vcf STUDY_GRCh37_allelic_counts.vcf.gz \
  --allelic-shift \
  --min-af 0 \
  --dataset-id STUDY \
  --output-directory results/allelic_shift_pipeline
```

## CLI options

Run `postgwas pipeline --modules visualization --help` for workflow-specific
options and required inputs.

<a id="parameters"></a>

```console
postgwas config export --pipeline visualization --style full --output visualization.yaml
```

The canonical `modules.visualization` YAML supplies 22 autosomes, minimum AF 0,
minimum LP 2, log-log switch at LP 10, chromosome spacing
20, width 7 inches, and font size 12; height and maximum plot height are unset.
Explicit CLI options override run YAML and packaged YAML. The validated single
VCF sample is used; missing or ambiguous metadata fails instead of being guessed.
Use `--plot-type` to choose the figures. By default each selected figure is saved
as PDF, PNG, and SVG. The output stem uses `--dataset-id`; the sample used for
plotting comes from the VCF. Use `file_format` and `additional_plot_formats` in
the run YAML to configure the primary and companion formats.
The images and module log are saved directly in the output directory.
Use `--save-plot-data` to keep the compressed point tables. Resume checks
the outputs retained by the selected run settings.
`--nauto N` selects autosomes 1 through N and retains X, with exclusions
recorded in the log. `--max-height` excludes points above the ceiling in raw
LP units, before display transformation. The point audits
count records within the selected range. A range with zero points fails.
The multi-chromosome axis spans the first through last displayed chromosome.
Chromosome labels share one baseline and read vertically from top to bottom
by default. X-axis tick labels use 6 pt, Y-axis tick labels use 7 pt, and the
Y-axis title uses 9 pt. Tick marks are 2 pt long. Adjust
`axis_label_angle`, `axis_label_font_size`, `y_axis_tick_font_size`,
`y_axis_title_font_size`, and `axis_tick_length_pt` in YAML.
For Manhattan plots, `manhattan_axis_line_width` controls both axes and ticks,
including the broken-axis marks. `manhattan_point_size`,
`manhattan_point_stroke`, and `manhattan_coding_point_size` control variant markers.
The guide can omit overlapping labels on very narrow plots while preserving
genomic positions. `axis_label_rows` can explicitly request staggered rows.
The figure has no caption by default. Set `caption_template` in YAML to add one. Remove the former `--cyto-ratio` option or
`modules.visualization.cytoband_ratio` YAML key from older commands or run files.

When the largest retained LP reaches `extreme_lp_threshold` (default 100),
the default `extreme_lp_break: null` looks for the largest empty interval below
the extreme peaks. The interval must span at least `extreme_lp_gap_fraction`
(default 0.15) of the observed LP range. Its endpoints are rounded inward.
The figure labels both limits with ticks and draws a slash starting at each end
of the interrupted Y-axis. The axis title remains −log₁₀(P-value). The two sections have separate linear scales, and the CSV
and TSV retain every plotted variant and its original LP.

If the data have no qualifying gap, the plot uses the ordinary log-log
display. Set `extreme_lp_break` to a numeric LP to select a fixed compression
point without skipping a raw-value interval. Set `extreme_lp_threshold: null`
to use the usual log-log display at any range.

## Outputs

The Manhattan figures default to `<dataset>_manhattan.pdf`,
`<dataset>_manhattan.png`, and `<dataset>_manhattan.svg`. The QQ figures
use the same formats with the `<dataset>_qq` stem. The module log is
`<dataset>_visualization.log`.

PostGWAS validates the point data before completing the stage and discards
the temporary tables by default. To retain them, add `--save-plot-data`:

```console
postgwas pipeline \
  --modules visualization \
  --plot-type both \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results/visualization_pipeline \
  --save-plot-data
```

The optional export is one gzip-compressed CSV per selected plot.
`<dataset>_manhattan_points.csv.gz` contains the displayed variants, including
the original and displayed LP and genomic coordinates.
`<dataset>_qq_points.csv.gz` contains all ranked P-values, including ranks
omitted from the rendered figure. Image destinations and compressed table
patterns are configurable in YAML.

The final screen summary shows the saved files with their full paths,
the plotted and excluded record counts, and the applied cutoffs. Where LP and
allele-frequency filters run together, exclusions at that query step are
reported as one count. QQ ranks exclude missing P-values only.

### QC and logs

Check resolved settings, exact command, sample/build, R/package versions,
retained/excluded counts and validation results. Failed or empty queries cannot be
reported as completed plots. Verify chromosome labels and association peaks visually.

## Next steps

### Interpretation

LP is `-log10(P)`. The minimum LP option hides weaker associations; it does not
change the underlying VCF. Above threshold t (default 10), plotted LP is
`t * log10(LP) / log10(t)`; t must exceed one. Reference lines and the ceiling use
the same transformation, and the caption identifies log-log spacing. CSQ
highlighting retains unannotated sites as unhighlighted points. Allelic-shift
mode uses a symmetric exact two-sided binomial probability, capped at one.

### Common problems

Missing R packages, wrong phenotype/sample name, VCF without queried fields,
build mismatch, or writing to an unwritable image directory.

### Limitations

Only chromosomes 1–22 and X are supported by the bundled assembly lengths.
The configured `strip_prefix` label policy removes a leading `chr` for plotting,
records affected rows, and preserves the original label in the audit; `exact`
disallows this normalization. Unsupported M/MT and multiallelic plotted records
fail for Manhattan. Allelic-shift mode requires `--plot-type manhattan` and
cannot be combined with the AF filter.

### QQ plot interpretation

QQ ranks all valid biallelic association LP values in the current VCF. Missing
LP is counted and excluded. Invalid LP and multiallelic records fail. Manhattan
settings such as `--min-lp`, `--min-af`, and the plot ceiling apply only to
Manhattan. Any upstream VCF filtering determines the input to both figures.
The QQ X-axis uses expected −log₁₀(P), calculated as −log₁₀(i / (n + 1))
for rank i among n variants, and the Y-axis uses the original LP. The diagonal
shows the uniform-null reference. For large inputs the figure uses a
deterministic set of log-spaced ranks, with the rendered count in the log.
The CSV retains the full ranked distribution. The default style uses blue
points, a thin red null line, and the shared visualization axis font sizes.
The point colour, reference colour and stroke size are configurable in YAML.

### What the analysis does

PostGWAS validates the single VCF sample, constructs the bundled R plotting command,
applies AF and LP display thresholds, optionally marks CSQ or allelic-shift
annotations, and writes the selected Manhattan and QQ figures, point audits and R transcript.

### Processing steps

Resolve configuration, validate indexed VCF metadata and the actual R package
stack, query configured fields, validate biallelic point data and assembly
coordinates where applicable, render the selected formats, and verify images and point audits.
Chromosome offsets are named by assembly chromosome, preserving positions when
intermediate chromosomes are absent. The first headerless query record is retained.

### Scientific references

- [Turner (2018), GWAS QQ and Manhattan plots](https://doi.org/10.21105/joss.00731)
- [GWAS-VCF specification](https://pmc.ncbi.nlm.nih.gov/articles/PMC7805039/)
- [bcftools query](https://samtools.github.io/bcftools/bcftools.html#query)
- [ggplot2 chromosome-axis guide](https://ggplot2.tidyverse.org/reference/guide_axis.html)
- [R SVG device](https://stat.ethz.ch/R-manual/R-devel/library/grDevices/html/cairo.html)
- [ggplot2 coordinate limits](https://ggplot2.tidyverse.org/reference/coord_cartesian.html)
- [split-vep keep-sites behavior](https://samtools.github.io/bcftools/howtos/plugin.split-vep.html)
- [UCSC GRCh37 chromosome lengths](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes)
- [Christophersen et al. (2017), Manhattan plot with a Y-axis break, Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5585859/#F2)

- [Published QQ colour example, PLOS ONE Figure 5](https://doi.org/10.1371/journal.pone.0109330.g005)
