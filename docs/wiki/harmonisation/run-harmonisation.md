# Run harmonisation

Use `postgwas harmonisation` to turn raw GWAS summary statistics into
reference-aligned GWAS-VCFs. The command reads the studies in your sample
sheet, checks their declared columns and statistics, determines their genome
build, and harmonises variants against the reference data. In the final
GWAS-VCF, the alternate allele (`ALT`) is the effect allele. Effect sizes and
reported effect-allele frequencies refer to `ALT`.

Harmonisation runs as a standalone command. Use its output VCF for
[downstream analyses](../core/pipeline-workflow.md) after reviewing the
harmonisation results.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
  - [Run every study using the defaults](#run-every-study-using-the-defaults)
  - [Select reference panels and validate the result](#select-reference-panels-and-validate-the-result)
  - [Tune zero-P recovery and raw-P output](#tune-zero-p-recovery-and-raw-p-output)
  - [Exclude chromosome X from a run](#exclude-chromosome-x-from-a-run)
  - [Exclude indels from a run](#exclude-indels-from-a-run)
  - [Exclude multiallelic sites from a run](#exclude-multiallelic-sites-from-a-run)
  - [Exclude a genomic region](#exclude-a-genomic-region)
  - [Exclude palindromic SNPs from a run](#exclude-palindromic-snps-from-a-run)
  - [Overwrite previous results and run unattended](#overwrite-previous-results-and-run-unattended)
  - [Assign a fixed INFO value when none is available](#assign-a-fixed-info-value-when-none-is-available)
  - [Use a replacement frequency table when the input may be MAF](#use-a-replacement-frequency-table-when-the-input-may-be-maf)
- [Allele-frequency references](#allele-frequency-references)
- [CLI options](#cli-options)
  - [Inputs and dataset selection](#inputs-and-dataset-selection)
  - [Liftover](#liftover)
  - [Variant scope](#variant-scope)
  - [Run controls](#run-controls)
  - [Allele-frequency reference panels](#allele-frequency-reference-panels)
  - [Strand alignment and allele-frequency checks](#strand-alignment-and-allele-frequency-checks)
  - [Effect-allele frequency handling](#effect-allele-frequency-handling)
  - [Imputation quality](#imputation-quality)
  - [P-value recovery and output](#p-value-recovery-and-output)
  - [Outputs and validation](#outputs-and-validation)
- [Outputs](#outputs)
- [Next steps](#next-steps)

[Edit a YAML configuration](../../modules/harmonisation/configuration.md#create-a-run-configuration)

## Input requirements

- A [reviewed sample sheet](sample-sheet.md) and the GWAS files it lists.
  Each dataset needs an initial EAF source and an INFO source. Inline EAF takes precedence when both inline and external EAF are configured.
  [Choose the EAF and INFO fields](sample-sheet.md#which-eaf-and-info-fields-to-fill-in).
  When no INFO source is available, supply an
  [explicit fixed INFO value](sample-sheet.md#when-info-is-unavailable).
- The [harmonisation reference directory](references.md),
  including build-check tables, chromosome FASTA and dbSNP files, frequency
  panels, gene annotation, liftover chains, and the required indexes.
- The [installed software](../getting-started/installation.md), including
  `bcftools`, `tabix`, and the configured `bcftools liftover` plugin.
  [Verify the local installation](../getting-started/installation.md#verify-the-local-installation).

The examples use absolute paths. Replace them with paths on your machine
or with paths visible inside your container.

## Command examples

### Run every study using the defaults

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation
```

This command uses ALFA EUR independently for orientation and comparison. It
chooses threads and memory automatically and resumes from validated checkpoints.
The replacement EAF table is unset and optional input-to-VCF concordance is off.

| Setting | Behavior by default |
| --- | --- |
| Unmatched or ambiguous alleles | Eligible rows are forwarded to GWAS-to-VCF for REF matching against the genome FASTA. |
| Multiallelic SNP effect swaps | `assume-pairwise` permits a uniquely oriented swap with an approved external ALT-frequency source. |
| EAF | Missing values stay missing. Values of 0 or 1 are kept when the required effect statistics are available. After alignment, an absolute study–reference AF difference above 0.20 is logged as a warning. |
| INFO | Missing values stay missing. Finite out-of-range scores are preserved and logged under the resolved INFO policy. |

See [strand alignment](#strand-alignment-and-allele-matching),
[allele-frequency settings](#allele-frequency-settings-and-cutoffs), and
[imputation quality](#imputation-quality-info) for the options and safeguards.

### Select reference panels and validate the result

This example selects the `height` row and uses ALFA EUR for both
[reference panels](#allele-frequency-references). Choose a reference
population that is comparable to the GWAS population. A poor match can
affect frequency-based orientation evidence and post-merge comparisons.

The expanded command shows how to set the strand, EAF, INFO and P-value
policies together. Supply both replacement-table options if you have a
[separate ALT-frequency table for MAF replacement](#use-a-replacement-frequency-table-when-the-input-may-be-maf).
Adjust the [thread and memory budgets](#computing-resources) for your machine.
The command keeps the raw merged GWAS-to-VCF intermediate after successful
finalisation and uses `--validate` to compare the input study with its
same-build final VCF. The comparison reports a mismatch count and the individual
records. The output directory is separate from the default run.
[Read the concordance results](outputs-and-qc.md#optional-concordance-validation).

```console
postgwas config export \
  --module harmonisation \
  --scope common \
  --style full \
  --output /project/harmonisation.yaml

postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --dataset-id height \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation-custom \
  --run-config /project/harmonisation.yaml \
  --orientation-af-source ALFA \
  --orientation-af-column EUR \
  --comparison-af-source ALFA \
  --comparison-af-column EUR \
  --eaf-replacement-file '/project/references/replacement/{build}/panel_chr{chromosome}.tsv.gz' \
  --eaf-replacement-column EUR \
  --strand-mode auto \
  --strand-unmatched-action retain \
  --strand-ambiguous-action retain \
  --strand-multiallelic-action assume-pairwise \
  --strand-palindromic-conflict-action retain \
  --strand-af-tolerance 0.20 \
  --strand-af-discordance-action warn \
  --strand-palindromic-af-discordance-action warn \
  --eaf-missing-action retain \
  --eaf-missing-fallback none \
  --eaf-degenerate-action keep \
  --info-missing-action keep \
  --info-out-of-range-action keep \
  --zero-p-action recover \
  --z-p-tolerance-log10 1.0 \
  --zero-p-min-agreement-percent 95 \
  --raw-p-output-action floor \
  --raw-p-floor 1e-307 \
  --threads 8 \
  --memory-gb 32 \
  --seed 10 \
  --keep_gwas2vcf_intermediate \
  --validate \
  --resume
```

Omit `--dataset-id height` to apply these settings to every study. If you
have no replacement table, omit both replacement-table options.
The default INFO policy preserves finite out-of-range scores and logs them.

**Related options**

Add these options when you want to change the variants assessed, the VCFs
published, or how the run is executed.

| Goal | What to add |
| --- | --- |
| Restrict the input variants | Use [`--exclude-chr-x`](#exclude-chromosome-x-from-a-run) for chromosome X or [`--remove-indels`](#exclude-indels-from-a-run) for insertions and deletions. |
| Filter reported multiallelic sites | Use [`--remove-multiallelic [VALUE]`](#exclude-multiallelic-sites-from-a-run). The flag alone selects `any`. Use `snp-only` or `indel-only` for a narrower filter. The default is `off`. |
| Filter palindromic SNPs | Use [`--remove-palindromic` and `--palindromic-maf-min FLOAT`](#exclude-palindromic-snps-from-a-run). With removal enabled, missing EAF also triggers removal. The default MAF cutoff is 0.40. Use 0 to remove all palindromic SNPs. |
| Exclude an input-build interval | Use [`--remove-mhc`](#exclude-a-genomic-region). Add `--mhc-chrom`, `--mhc-start`, and `--mhc-end` to change the chromosome and inclusive bounds. |
| Choose what liftover publishes | Use [`--liftover-swap exclude`](#liftover) to exclude successfully lifted records with swapped or added reference alleles. The default is `keep`. Use [`--no-liftover`](#liftover) to publish only the input build. |
| Choose the VCF build and annotations | Use [`--output-builds BUILD`](#liftover) with `GRCh37`, `GRCh38`, or `both`. Add [`--no-consequence-annotation`](#liftover) to omit `INFO/BCSQ`. When using `--validate`, include the study's input build among the published VCFs. |
| Assign INFO when the study has no INFO source | Use [`--fixed-info VALUE`](#assign-a-fixed-info-value-when-none-is-available) when the sample sheet supplies neither an inline INFO column nor an external INFO file and column. |
| Restart or run quietly | Use [`--overwrite`](#overwrite-previous-results-and-run-unattended) in place of `--resume` to restart covered outputs. Add `--hide-screen` to suppress terminal progress while keeping the saved log. |

The orientation panel supports allele matching and EAF checks. The comparison
panel supplies the population frequencies used in the VCF comparison.
`--validate` answers a separate question by checking whether values in the
original GWAS agree with those in the same-build harmonised VCF after
accounting for allele orientation. The [CLI options](#cli-options) list the
accepted values and defaults.

### Tune zero-P recovery and raw-P output

A raw P value of `0` can result from underflow or rounding in the software
that produced the GWAS file. A small positive value such as `1e-320` can
still be represented in Float64, with reduced precision in the subnormal
range. Check the study metadata for its reporting limit. The
[GWAS Catalog summary-statistics format](https://www.ebi.ac.uk/gwas/docs/summary-statistics-format/)
asks submitters to document P-value precision when a raw P value is zero.

PostGWAS can estimate a two-sided P value for a reported zero when the
study supplies usable statistics and the agreement checks support recovery.
The raw-P compatibility table has a separate output policy for small
positive values.
[Reported zero P values](../../modules/harmonisation/configuration.md#reported-raw-p--0) ·
[Raw P-value compatibility output](../../modules/harmonisation/configuration.md#raw-p-value-compatibility-output)

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --dataset-id height \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation \
  --zero-p-action recover \
  --z-p-tolerance-log10 1.0 \
  --zero-p-min-agreement-percent 95 \
  --raw-p-output-action floor \
  --raw-p-floor 1e-307
```

- `--zero-p-action recover` — what to do with a reported `P = 0`. `recover`
  reconstructs a two-sided P from the study's Z-score or beta/SE, provided
  the study passes the agreement gate below, then caps the result at a
  configured −log₁₀(P) ceiling — a separate, YAML-only policy
  (`pvalue.clip_low`, packaged at `1e-307`). `reject` drops the variant.
  `force-cap` assigns the same ceiling to each reported zero that reaches
  this step, bypassing the agreement gate. The assigned value is a
  placeholder. Standard-error checks and other variant QC still apply.
  [Recovery and placeholder policies](../../modules/harmonisation/configuration.md#reported-raw-p--0).
- `--z-p-tolerance-log10 1.0` — how closely a reported P and its Z-implied P
  must agree to count as "agreeing," for the gate below. `1.0` on the
  −log₁₀(P) scale accepts up to a tenfold difference between the two. This
  same tolerance also sets the threshold for a separate, chromosome-level
  Z/P concordance check that runs on every other eligible variant with both
  Z and P (excluding rows the zero-P policy already handled) — raising it to
  make zero-P recovery easier also loosens that separate check.
- `--zero-p-min-agreement-percent 95` — the agreement gate itself: recovery
  requires at least this share of valid positive-P rows to agree with their
  Z-implied values within the tolerance above. Rows with no usable comparison
  remain in the denominator. Recovery requires sufficient evidence overall
  and in the strongest applicable P-value band, with support for the
  statistic used and the magnitude of the estimate.
  [Agreement and recovery requirements](../../modules/harmonisation/configuration.md#reported-raw-p--0).
- `--raw-p-output-action floor` — separately from recovery, how very small
  *positive* (non-zero) P-values — including a recovered or force-capped
  value, once expressed on the raw-P scale — get written into the raw-P
  compatibility table. `floor` raises anything below `--raw-p-floor` up to
  that floor. `preserve` writes the canonical decimal value used by the
  converter. This setting affects only the compatibility column. The
  harmonised values used for GWAS-VCF conversion are unchanged.
- `--raw-p-floor 1e-307` — the floor value `floor` mode uses.
  Use a positive probability below 1 whose half remains in the normal
  Float64 range. The lower bound is about `4.45e-308`.
  [Floor limits and output examples](../../modules/harmonisation/configuration.md#raw-p-value-compatibility-output).

Start from these values and adjust them for your study. See
[Reported zero P values and raw P-value output](#reported-zero-p-values-and-raw-p-value-output)
for the full option reference.

See [Create and edit `harmonisation.yaml`](../../modules/harmonisation/configuration.md#create-a-run-configuration)
when you want to save either example's settings or change an option
available only in YAML.

### Exclude chromosome X from a run

Ploidy and dosage coding differ between the pseudoautosomal and
non-pseudoautosomal regions of chromosome X. A pooled EAF and effective
sample size alone cannot recover sex-specific information for Z-only effect
reconstruction. [Chromosome X and Z-based recovery](../../modules/harmonisation/configuration.md#effect-scale-before-z-based-recovery).

Use `--exclude-chr-x` when your downstream analysis excludes X or your
references lack X-specific resources. PostGWAS excludes chromosome X before
study-wide QC and decisions, counts the excluded rows, and skips requirements
for X-specific reference files.
[Review the exclusion evidence](outputs-and-qc.md#rejections-and-duplicate-evidence).

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --dataset-id height \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation \
  --exclude-chr-x
```

### Exclude indels from a run

Indels go through normal harmonisation by default. Add `--remove-indels` to
exclude rows with unequal effect- and other-allele lengths after allele
validation. For example, A/AT is excluded and AC/GT continues. The setting
applies to both output builds.

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation \
  --remove-indels
```

### Exclude multiallelic sites from a run

`--remove-multiallelic` removes all rows at a chromosome and position where
the validated GWAS reports three or more distinct effect or other allele
sequences. A repeated or reversed pair still represents two alleles. The
filter uses the GWAS allele columns and runs before optional indel removal.
Evaluate each chromosome and position independently. Mixed SNP and indel
sites are included in `any`.

| Value | Sites removed |
|---|---|
| `off` (default) | None |
| `snp-only` | Every reported pair at the site is a SNP |
| `indel-only` | Every reported pair at the site is an indel |
| `any` | Every multiallelic site, including mixed and other sequence pairs |

Use `--remove-multiallelic` alone for `any`, or pass a value such as
`--remove-multiallelic snp-only`. The pre-VCF report shows detected sites
and removed rows by type, including when the filter is off.

### Exclude a genomic region

Use `--remove-mhc` to exclude chromosome 6 positions 25,000,000 through
35,000,000 by default. The position bounds are one-based and inclusive in
the study's input genome build. Region exclusion is off by default. To
exclude a different region, provide its chromosome and bounds.

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation \
  --remove-mhc \
  --mhc-chrom 8 \
  --mhc-start 7000000 \
  --mhc-end 12000000
```

The filter runs in Dataset Step 03 after coordinate and allele validation.
The rejection report records the excluded rows and interval. Removed rows
are absent from both output builds.

### Exclude palindromic SNPs from a run

Use `--remove-palindromic` to exclude palindromic SNPs with missing working
EAF or MAF at or above the cutoff. The cutoff defaults to 0.40 when enabled. The example below
uses 0.42, which also removes palindromic SNPs with working EAF between 0.42
and 0.58, inclusive.

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation \
  --remove-palindromic \
  --palindromic-maf-min 0.42
```

The filter runs at the end of Chromosome Step 04 using the working EAF from
the selected source, including an approved external EAF file. Set the cutoff to
`0` to remove every palindromic SNP still present at that step, including SNPs
with missing EAF. The exclusion applies to both VCF builds.

### Overwrite previous results and run unattended

By default, PostGWAS reuses work only after validating its checkpoints.
Use `--overwrite` when you intend to replace the previous outputs covered
by the overwrite policy and start again. Add `--hide-screen` to suppress
terminal progress while retaining the screen log.
[Checkpoint audit](../core/logging-and-reproducibility.md#global-checkpoint-audit) ·
[Run-control options](#inputs-outputs-and-run-control).

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation \
  --overwrite \
  --hide-screen
```

### Assign a fixed INFO value when none is available

Imputation quality (INFO) tells downstream analyses how reliably each
variant was imputed, and some files have no way to supply it — a directly
genotyped study, or summary statistics released without per-variant quality
metadata, may lack a study INFO column. If you also lack a suitable
external INFO source, leave the INFO mappings blank and supply
`--fixed-info` only when a constant is appropriate for your analysis.
PostGWAS records the value as user-assigned.
[When INFO is unavailable](sample-sheet.md#when-info-is-unavailable).

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --dataset-id height \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation \
  --fixed-info 0.90
```

### Use a replacement frequency table when the input may be MAF

A frequency column labelled EAF can contain minor-allele frequencies (MAF).
This matters because the effect and frequency fields in
[GWAS-SSF](https://www.ebi.ac.uk/gwas/docs/summary-statistics-format/) and
[GWAS-VCF](https://github.com/MRCIEU/gwas-vcf-specification) are defined
relative to a named allele.

PostGWAS first screens the initial study or external frequency source for a
MAF-like distribution. If the screen flags the input, PostGWAS uses the
[orientation panel](#allele-frequency-references) to distinguish MAF from
EAF. When the initial source is an external table, this check requires a
separate reference file. Using a different population column from the same
physical file still leaves the check without independent reference evidence.
[Initially selected external AF](../../modules/harmonisation/eaf_replacement.md#initially-selected-external-af-when-study-af-is-absent).

When the evidence supports MAF, an explicitly supplied replacement must pass
its own screen and consistency checks before adoption. If no usable
replacement is available, the dataset stops. Replacement frequencies are
reference-derived EAF.
[Replacement decisions and validation](../../modules/harmonisation/eaf_replacement.md#whole-study-replacement-validation).

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --dataset-id height \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation \
  --eaf-replacement-file '/project/references/replacement/{build}/panel_chr{chromosome}.tsv.gz' \
  --eaf-replacement-column EUR
```

The replacement file can also be a single table. Quote a path with
`{build}` or `{chromosome}` so PostGWAS can expand those placeholders. The
expanded path must point to an existing file for the study build and, where
specified, the chromosome. The value column must contain the frequency of
the allele declared by `external_eaf_mapping.effect_allele`, which is
`ALT` by default.
[File layouts and build placeholders](sample-sheet.md#external-frequency-and-info-files).

## Allele-frequency references

The two panel selectors serve different steps. They are independent, and both
default to **ALFA EUR** when you use the packaged settings.

| Reference | What it does | Available source names |
| --- | --- | --- |
| Orientation table | Supports allele orientation and checks whether the selected study frequency behaves like EAF or MAF. | `ALFA`, `wgs_ukb`, `panukb`, `1000G`, `fingen` |
| Comparison VCF | Supplies population-frequency annotations for the output VCF and reference frequencies for comparison. | `ALFA`, `1000G` |

Select the panel with `--orientation-af-source` or `--comparison-af-source`.
Then give the exact population column or VCF INFO field using the corresponding
column option. For example, `--comparison-af-source ALFA --comparison-af-column EUR`
selects the ALFA comparison VCF and its `EUR` field. Pass the reference
root to `--resource-directory`. The standard layout resolves the GRCh37
chromosome 1 files to these paths:

```text
/project/references/harmonisation/GRCh37/default_af/tab_files/GRCh37_ALFA_freq_chr1.tsv.gz
/project/references/harmonisation/GRCh37/external_af/vcf_files/GRCh37_ALFA_freq_chr1.vcf.gz
```

Keep the index alongside each comparison VCF. Choose panels with the build,
alleles, and population coverage appropriate for the GWAS. The sample sheet
still supplies the study's initial allele-frequency source. The optional
`study_population` column records a user declaration for the HTML population
review and does not select reference resources. For ALFA downloads
and preparation, see [Acquire harmonisation source data](../getting-started/resource-setup.md#acquire-harmonisation-source-data).
For custom file locations under the resource root, see
[Configure reference file paths](../../modules/harmonisation/configuration.md#configure-reference-file-paths).

**Why the orientation table is required.** EAF refers to the effect allele.
At a biallelic site, EAF equals MAF when the effect allele is the less
frequent allele, or when both allele frequencies are 0.5. PostGWAS compares
the study frequency and its complement (`1 − EAF`) with the aligned
reference frequency to assess the reported allele direction. This can also
support the orientation of palindromic SNVs (A/T or C/G), where the unordered
allele pair is the same after strand complementation and the study's base
letters alone cannot determine the orientation.

When more than 95% of usable input frequencies are at or below 0.5 under
the packaged settings, PostGWAS flags the input as MAF-like and uses the
orientation panel to evaluate that interpretation.
[Possible allele-orientation results](processing-order.md#possible-allele-orientation-results) ·
[How PostGWAS distinguishes EAF and MAF](../../modules/harmonisation/eaf_replacement.md)

**Why the comparison panel is required.** PostGWAS annotates each chromosome
VCF with the chosen population's allele frequency before the chromosomes are
merged, then, once the merge is complete, compares that annotation with the
study's own harmonised frequency at the same variants — optionally against
more than one configured population field at once. This is a descriptive
compatibility check, not ancestry inference: it never filters variants,
changes a declared population, or feeds back into orientation, which is
selected independently. A variant whose frequency disagrees with a chosen
population is worth reviewing, but disagreement can also reflect a genuine
difference between the GWAS study's population and the comparison panel's
population, not only a residual strand, allele, or input error. See
[Frequency QC](outputs-and-qc.md#frequency-qc) for how to read the result.

## CLI options

Run `postgwas harmonisation --help` to see the options in your installed
version. Explicit CLI settings take precedence over the corresponding YAML
values.

<a id="inputs-outputs-and-run-control"></a>

### Inputs and dataset selection

| Option | What it does |
| --- | --- |
| `--sample-sheet PATH` | Required. Reads the reviewed CSV or TSV. |
| `--dataset-id ID` | Runs only the row with this exact ID. Omit it to run all rows. |
| `--resource-directory PATH` | Sets the reference root. Required unless `resources.root` is set in the run YAML. |
| `--output-directory PATH` | Sets the destination for results, logs, and the resolved configuration. The packaged default is `results`. |
| `--run-config PATH` | Loads a YAML file for this run. See [Create a run configuration](../../modules/harmonisation/configuration.md#create-a-run-configuration). |
| `-h`, `--help` | Prints command help. |

Save shared settings in a YAML file and load them with `--run-config`; a
flag passed alongside it always overrides the matching YAML value for that
run:

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation \
  --run-config /project/configs/harmonisation.yaml \
  --dataset-id height
```

See [Create a run configuration](../../modules/harmonisation/configuration.md#create-a-run-configuration)
for what the file can hold.

<a id="chromosome-scope"></a>

### Liftover

| Option | What it does | Default |
| --- | --- | --- |
| `--liftover-swap {keep,exclude}` | Keep or exclude successfully lifted records with swapped or added reference alleles. | `keep` |
| `--no-liftover` | Write only the indexed input-build VCF. An explicit request for the other build or for both requires liftover. | Liftover enabled |
| `--output-builds BUILD` | Publish final indexed GWAS-VCFs for `GRCh37`, `GRCh38`, or `both`. A single build matching the input skips liftover for that study. | `both` |
| `--no-consequence-annotation` | Skip BCFtools functional consequence annotation. The VCF omits `INFO/BCSQ` and the run does not require a gene-annotation GFF. Reference-allele normalisation, dbSNP IDs, and allele-frequency processing still run. | Consequence annotation enabled |

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation-source \
  --no-liftover
```

Publish just GRCh38 without functional consequence annotation.

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation-grch38 \
  --output-builds GRCh38 \
  --no-consequence-annotation
```

A GRCh37 study in the sheet still needs liftover resources to produce GRCh38.
PostGWAS uses a temporary GRCh37 merge for source-build QC in that case and
removes it after successful validation. The separate `--validate` concordance
workflow requires delivery of the input build. The YAML keys are
`modules.harmonisation.policies.vcf.output_builds` and
`modules.harmonisation.policies.vcf.consequence_annotation_enabled`.

### Variant scope

| Option | What it does |
| --- | --- |
| `--exclude-chr-x` | Excludes chromosome X before study-wide QC and decisions. Excluded rows are counted, and X-specific references are no longer required for this run. See [Rejections and duplicate evidence](outputs-and-qc.md#rejections-and-duplicate-evidence). |
| `--remove-multiallelic [VALUE]` | Excludes sites with three or more GWAS-reported alleles. Default is `off`. The flag alone selects `any`. |
| `--remove-indels` | Excludes rows with unequal allele lengths in Dataset Step 03. Default is off. |
| `--remove-mhc` | Enables interval exclusion in Dataset Step 03. Default is off. |
| `--mhc-chrom CHROM` | Sets the chromosome for interval exclusion. Default is `6`. |
| `--mhc-start POSITION` | Sets the one-based inclusive start in the input build. Default is `25000000`. |
| `--mhc-end POSITION` | Sets the one-based inclusive end in the input build. Default is `35000000`. |
| `--remove-palindromic` | Removes palindromic SNPs with missing working EAF or MAF at or above the cutoff in Chromosome Step 04. Default is off. |
| `--palindromic-maf-min FLOAT` | Sets the inclusive minimum MAF for `--remove-palindromic`. Default is `0.40`. Valid values range from `0` to `0.50`. Use `0` to remove all remaining palindromic SNPs. |

<a id="computing-resources"></a>

### Run controls

| Option | What it does |
| --- | --- |
| `--threads N` | Sets the total CPU-thread budget across concurrent tasks. The default is resolved from the host. |
| `--memory-gb GB` | Sets the run's memory budget in GB. The automatic default uses up to 90% of available physical memory. |
| `--seed N` | Sets the seed used by randomized steps. Reuse it when reproducing a run. |
| `--resume` | Reuses completed work after validating its checkpoint. Enabled by default. Mutually exclusive with `--overwrite` as command-line flags — pass at most one. |
| `--overwrite` | Starts again and replaces previous run outputs covered by the overwrite policy. Mutually exclusive with `--resume` as command-line flags — pass at most one. In the run YAML, set `run.overwrite` to `true` to restart and replace the covered outputs, even when `run.resume` is `true`. |
| `--hide-screen` | Hides PostGWAS progress in the terminal and keeps the saved screen log. See [Two output audiences](../core/logging-and-reproducibility.md#two-output-audiences). |

### Allele-frequency reference panels

| Option | What it does |
| --- | --- |
| `--orientation-af-source SOURCE` | Selects the named tabular orientation panel. Choices: `ALFA` (default), `wgs_ukb`, `panukb`, `1000G`, `fingen`. |
| `--orientation-af-column COLUMN` | Selects its ALT-frequency column, such as `EUR`, `AFR`, or `EAS` — whichever columns the chosen source's files provide. Default `EUR`. |
| `--comparison-af-source SOURCE` | Selects the named comparison VCF panel. Choices: `ALFA` (default), `1000G`. |
| `--comparison-af-column COLUMN` | Selects its ALT-frequency INFO field, such as `EUR`, `AFR`, or `EAS`. Default `EUR`. |

<a id="frequency-and-info-options"></a>

<a id="strand-alignment-and-allele-matching"></a>

### Strand alignment and allele-frequency checks

| Option | What it does |
| --- | --- |
| `--strand-mode VALUE` | Set how PostGWAS determines the study's strand. `auto` infers strand by matching informative SNPs to the reference file. `reference_aligned` declares that the study already uses the reference strand. Default `auto`. |
| `--strand-unmatched-action ACTION` | No compatible panel allele pair. Choices `retain`, `reject`, and `fail`. Default `retain` forwards eligible rows to GWAS-to-VCF for REF matching. |
| `--strand-ambiguous-action ACTION` | Choices `retain`, `reject`, and `fail`. Default `retain` forwards eligible non-palindromic rows to GWAS-to-VCF in their reported allele order. |
| `--strand-multiallelic-action ACTION` | Choices `assume-pairwise`, `reject`, and `fail`. Default `assume-pairwise` permits a uniquely oriented effect swap with an approved external ALT-frequency source. |
| `--strand-palindromic-conflict-action ACTION` | When study-wide strand consensus and decisive internal EAF disagree, `retain` (default) forwards the reported allele order and effects to GWAS-to-VCF, `reject` excludes the SNP, and `retain-consensus` applies the consensus orientation. |
| `--strand-af-tolerance FLOAT` | Maximum absolute difference between the aligned study and reference frequencies for the same allele. Range 0 to 1. Default 0.20. |
| `--strand-af-discordance-action ACTION` | Final frequency discrepancy for an aligned non-palindromic variant. Choices `warn`, `reject`, and `fail`. Default `warn`. |
| `--strand-palindromic-af-discordance-action ACTION` | Final frequency discrepancy for an aligned palindromic SNP. Choices `warn`, `reject`, and `fail`. Default `warn`. |

The pairwise action assumes the reported effect compares the two listed
alleles and can be reversed. It permits a
uniquely oriented swap when EAF comes from an approved external source.
The effect and frequency must refer to the same ALT allele. A native
frequency at a multiallelic site still follows the strand safeguard.
Set `--strand-multiallelic-action reject` when the study model does not
support that assumption. For palindromic conflicts, the log records the
competing orientations and the selected policy. The converter checks REF
compatibility for forwarded rows, and final QC still applies.

<a id="allele-frequency-settings-and-cutoffs"></a>

### Effect-allele frequency handling

| Option | What it does |
| --- | --- |
| `--eaf-missing-action ACTION` | Export policy for missing EAF. Choices `retain`, `reject`, and `fail`. Default `retain`. |
| `--eaf-missing-fallback SOURCE` | Backup for missing EAF. Choices `none` and `orientation-panel`. Default `none`. |
| `--eaf-degenerate-action ACTION` | EAF exactly zero or one. Choices `keep`, `null`, `reject`, and `fail`. Default `keep`. Effect recovery from Z still requires usable EAF. |
| `--eaf-replacement-file PATH` | Supplies the replacement frequency table or path template for an input supported as MAF by the reference comparison. No default — omit it to leave replacement off. |
| `--eaf-replacement-column COLUMN` | Names the frequency column in that replacement table. Supply it with the file option. No default. |

The optional orientation-panel fallback records filled rows in the
missing-EAF audit. Frequency concordance checks against that same panel
cannot independently validate a panel-derived value.

During strand alignment, the [YAML policy registry](policies.md#complete-harmonisation-policy-registry)
lists the frequency cutoffs used to resolve ambiguous palindromic SNPs.
After orientation is resolved, `--strand-af-tolerance` flags an absolute
frequency difference greater than the configured threshold. The default
of `0.20` means 20 percentage points. See the
[post-merge QC assessment](processing-order.md#post-merge-step-4--qc-assessment)
for the frequency rules applied to the annotated VCF.

<a id="imputation-quality-info"></a>

### Imputation quality

| Option | What it does |
| --- | --- |
| `--info-out-of-range-action ACTION` | Finite INFO outside the accepted range. Choices `keep`, `null`, `reject`, and `fail`. Default `keep` preserves the value and logs a warning. |
| `--info-missing-action ACTION` | Missing INFO after range checks. Choices `keep`, `reject`, and `fail`. Default `keep`. |
| `--fixed-info VALUE` | Assigns one INFO value from 0 to 1 to variants in datasets with neither study nor external INFO. The run records it as user-assigned. No default — omit it unless the dataset needs it. See [When INFO is unavailable](sample-sheet.md#when-info-is-unavailable) for when to use it. |

To record these settings explicitly in a run with a reviewed sample sheet
and an approved external ALT-frequency source, use:

```bash
postgwas harmonisation \
  --sample-sheet studies.csv \
  --resource-directory reference/harmonisation \
  --output-directory results/harmonisation \
  --strand-ambiguous-action retain \
  --strand-multiallelic-action assume-pairwise \
  --strand-palindromic-conflict-action retain \
  --info-out-of-range-action keep
```

<a id="reported-zero-p-values-and-raw-p-value-output"></a>

### P-value recovery and output

| Option | What it does |
| --- | --- |
| `--zero-p-action ACTION` | Handles reported raw P = 0. Choices: `recover` (default) uses supplied Z or beta and SE when the study's agreement checks support recovery, then caps the result at a configured −log₁₀(P) ceiling (YAML-only policy `pvalue.clip_low`, packaged at `1e-307`). `reject` drops those variants. `force-cap` assigns the same ceiling as a placeholder to each reported zero that reaches the zero-P step, bypassing the agreement gate. Standard-error checks and other variant QC still apply. |
| `--z-p-tolerance-log10 LP` | Sets the largest allowed difference between reported and Z-based −log₁₀(P) for a pair to agree. Default `1.0`. A difference of 1 means a tenfold difference in P. This same tolerance also sets the separate, chromosome-level Z/P concordance check (`validation.z_pval_concordance`, `warn` by default), run on every other eligible variant with both Z and P — it excludes rows the zero-P policy already handled. |
| `--zero-p-min-agreement-percent PERCENT` | Sets the required agreement percentage for recovery. Default `95`. Enter a number greater than 0 and at most 100. The denominator includes valid positive P rows even when they lack usable Z. The study and the relevant strong-signal band are checked. |
| `--raw-p-output-action ACTION` | Controls the raw-P compatibility table. Choices: `floor` (default) raises very small positive P values up to `--raw-p-floor`. `preserve` writes the canonical decimal values through unchanged. The internal harmonised values and GWAS-VCF conversion are unaffected either way. |
| `--raw-p-floor P` | Sets the cutoff for `floor` mode. Default `1e-307`. Must be below 1 and at least twice the smallest normal Float64 value (about `4.45e-308`). See [raw P-value compatibility output](../../modules/harmonisation/configuration.md#raw-p-value-compatibility-output). |

### Outputs and validation

| Option | What it does |
| --- | --- |
| `--keep_gwas2vcf_intermediate` | Keeps the merged raw converter VCF and its index after successful validation. The final build-specific VCFs are retained either way. |
| `--validate` | Compares each original study with its same-build final VCF and reports the findings. The concordance verdict is separate from the harmonisation outcome. Off by default. See [concordance validation](outputs-and-qc.md#optional-concordance-validation). |

## Outputs

For each successful dataset, PostGWAS writes indexed GRCh37 and GRCh38
GWAS-VCFs, QC reports, variant rejection evidence, logs, and a run manifest.
The VCFs may contain different numbers of variants because harmonisation
and build conversion can remove records. The QC assessment reports which
variants pass or are flagged by its rules. Flagged variants remain in the
delivered VCFs. Start with the run summary, review the dataset status and
rejected variants, then choose the VCF that matches your downstream references. [Review outputs and QC](outputs-and-qc.md#what-to-review-before-downstream-use)

## Next steps

The [processing guide](processing-order.md) explains the sequence and where
each decision is recorded. The [troubleshooting guide](../help/troubleshooting.md)
covers sample-sheet, resource, and execution errors. See
[scientific references](../reference/scientific-references.md) for the
methods and formats used by PostGWAS.
