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
  - [Inputs and dataset selection](#inputs-and-dataset-selection)
  - [Plot selection and point data](#plot-selection-and-point-data)
  - [Manhattan variant scope and thresholds](#manhattan-variant-scope-and-thresholds)
  - [Consequence highlighting](#consequence-highlighting)
  - [Figure dimensions and appearance](#figure-dimensions-and-appearance)
  - [Run controls and compute](#run-controls-and-compute)
  - [Additional pipeline stages](#additional-pipeline-stages)
  - [YAML settings and defaults](#yaml-settings-and-defaults)
- [Outputs](#outputs)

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

Run `postgwas pipeline --modules visualization --help` for the options in
your installed version. Explicit CLI settings override the corresponding run
YAML values. Omitted settings use the resolved configuration.

<a id="parameters"></a>

### Inputs and dataset selection

| Option | What it does |
| --- | --- |
| `--modules visualization` | Selects Visualization as a pipeline target. The `--modules` option also accepts additional compatible targets. |
| `--vcf PATH` | Required. Reads an indexed, single-sample PostGWAS-harmonised GWAS-VCF. The VCF sample supplies the plotted statistics. |
| `--dataset-id NAME` | Required. Sets the output file stem. Use ASCII letters, digits, underscores, and hyphens. |
| `--output-directory PATH` | Required. Writes plots, logs, and any retained point tables to this directory. |
| `--run-config PATH` | Loads run settings and reference paths from YAML. |
| `-h`, `--help` | Prints the contextual options and exits. |

### Plot selection and point data

| Option | What it does |
| --- | --- |
| `--plot-type TYPE` | Selects `both`, `qq`, or `manhattan`. Matching is case-insensitive. The default is `both`. Each selected plot is saved as PDF, PNG, and SVG by default. |
| `--save-plot-data` | Saves a gzip-compressed point CSV for each selected plot. The default is off. |
| `--allelic-shift` | Tests the two allele counts in the configured INFO tag, `AS` by default, for imbalance. The default is off. See the [allelic-shift input example](#allelic-shift-associations). |

### Manhattan variant scope and thresholds

Use the following settings with `--plot-type manhattan` or `both`.

| Option | What it does |
| --- | --- |
| `--nauto N` | Plots autosomes 1 through N and chromosome X. The default is 22. The log records chromosome exclusions. |
| `--min-af AF` | When positive, retains points with AF strictly between the cutoff and its complement. The default is 0, which disables this filter. |
| `--min-lp LP` | Sets the minimum original −log₁₀(P) for Manhattan points. The default is 2. |
| `--max-height VALUE` | Sets a ceiling in original −log₁₀(P) units before the display transformation. Points above it are excluded. The default is unset. A selected range with zero points fails. |
| `--loglog-pval LP` | Sets the −log₁₀(P) transition to log-log display. The default is 10. |

### Consequence highlighting

| Option | What it does |
| --- | --- |
| `--highlight-terms TERM [TERM ...]` | Highlights Manhattan points in red. Use `coding` for the coding preset or list consequence terms such as `missense synonymous`. Term matching ignores case. Highlighting is off by default. |
| `--consequence-info-field TAG` | Selects the INFO tag read for `--highlight-terms`. The default is `BCSQ`. |
| `--highlight-min-lp VALUE` | Sets the minimum original −log₁₀(P) for red highlighting. Requires `--highlight-terms`. The default follows the genome-wide significance threshold, approximately 7.30103 at P = 5 × 10⁻⁸. |

### Figure dimensions and appearance

| Option | What it does |
| --- | --- |
| `--width INCHES` | Sets plot width. The default is 7 inches. |
| `--height INCHES` | Overrides the plot height. When unset, the corresponding plot-specific YAML default applies. |
| `--fontsize POINTS` | Sets the base font size. The default is 12 pt. Individual axis elements have separate YAML settings. |
| `--point-size SIZE` | Sets Manhattan dot size. Highlighted dots scale proportionally. The default is 0.1. |
| `--spacing VALUE` | Sets spacing between chromosomes in the Manhattan plot. The default is 20. |

### Run controls and compute

| Option | What it does |
| --- | --- |
| `--resume` | Reuses validated stage outputs and continues from the first incomplete stage. Enabled by default. |
| `--overwrite` | Restarts the analysis and replaces recorded PostGWAS-owned outputs under the checkpoint policy. Off by default. |
| `--hide-screen` | Suppresses terminal output while saving the screen log. Off by default. |
| `--threads N` | Sets the pipeline CPU-thread budget. The default is resolved automatically. |
| `--memory-gb GB` | Sets the pipeline memory budget in GB. The default is based on available physical memory. |
| `--seed N` | Sets the seed for randomized pipeline operations. The packaged default is 10. |

### Additional pipeline stages

| Option | What it does |
| --- | --- |
| `--apply-filter` | Adds quality-control filtering before downstream analyses. See the [Filtering guide](filtering.md). |
| `--apply-imputation` | Adds summary-statistics imputation before downstream analyses. See the [Imputation guide](imputation.md). |
| `--apply-visualization` | Adds Visualization when running another pipeline target. When `visualization` is already selected, the planner runs it once. |

### YAML settings and defaults

```console
postgwas config export --pipeline visualization --style full --output visualization.yaml
```

Use `file_format` and `additional_plot_formats` in `modules.visualization`
to change the primary and companion formats. The selected figures and module
log are saved directly in the output directory. Resume validates the outputs
retained by the selected settings.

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

This example creates both plots for dataset `STUDY` and keeps both point
tables. It uses the packaged PDF, PNG, and SVG formats.

```console
postgwas pipeline \
  --modules visualization \
  --plot-type both \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results/visualization_pipeline \
  --save-plot-data
```

```text
results/visualization_pipeline/
├── STUDY_manhattan.pdf
├── STUDY_manhattan.png
├── STUDY_manhattan.svg
├── STUDY_manhattan_points.csv.gz
├── STUDY_qq.pdf
├── STUDY_qq.png
├── STUDY_qq.svg
├── STUDY_qq_points.csv.gz
├── STUDY_visualization.log
└── run_metadata/
    ├── input_validation.yaml
    ├── screen.log
    └── checkpoints/
        ├── 01_visualization.yaml
        └── checkpoint_events.log
```

| File | What it contains |
| --- | --- |
| `STUDY_manhattan.pdf`, `STUDY_manhattan.png`, `STUDY_manhattan.svg` | The same Manhattan plot in PDF, raster PNG, and editable SVG. It shows association strength by genomic position. |
| `STUDY_manhattan_points.csv.gz` | The displayed variants with genomic coordinates and original and displayed −log₁₀(P). Requires `--save-plot-data`. |
| `STUDY_qq.pdf`, `STUDY_qq.png`, `STUDY_qq.svg` | The same QQ plot in PDF, raster PNG, and editable SVG. It compares the observed and expected −log₁₀(P) distributions. |
| `STUDY_qq_points.csv.gz` | The complete ranked QQ data, including expected and observed −log₁₀(P) and ranks omitted from the rendered figure. Requires `--save-plot-data`. |
| `STUDY_visualization.log` | The plotting command, resolved options, and diagnostics from the Visualization stage. |
| `run_metadata/input_validation.yaml` | Pipeline input and resource validation outcomes. |
| `run_metadata/screen.log` | The pipeline screen transcript, including the output paths and final plotting counts. |
| `run_metadata/checkpoints/01_visualization.yaml` | Stage completion record with input and output fingerprints used for resume. The prefix reflects the stage position. |
| `run_metadata/checkpoints/checkpoint_events.log` | Checkpoint decisions, including whether the stage was run or reused. |

Select `--plot-type manhattan` or `--plot-type qq` to keep only that plot
family. Omit `--save-plot-data` to skip the two compressed tables. Output
names and formats can be configured under `modules.visualization` in the run
YAML.
