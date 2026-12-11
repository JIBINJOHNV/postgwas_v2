# How Harmonisation Processes Your Data

PostGWAS takes a study's raw GWAS summary-statistics table and produces
allele-aligned, build-resolved GWAS-VCFs with QC and rejection evidence.

Each study is prepared and processed before the next study starts. The guide
lists the **8 study steps**, **16 chromosome steps**, and **5 post-merge
steps** in execution order. It also shows the decisions that can stop a
chromosome, stop a study, or allow a row to continue.

## On this page

- [Key terms](#key-terms)
- [What goes in and what comes out](#what-goes-in-and-what-comes-out)
- [The complete sequence at a glance](#the-complete-sequence-at-a-glance)
- [How your data is represented at each hand-off](#how-your-data-is-represented-at-each-hand-off)
- [Visual workflow](#visual-workflow)
- [Where each part happens](#where-each-part-happens)
- [Stage 1 — Check the run before reading the large file](#stage-1--check-the-run-before-reading-the-large-file)
- [Stage 2 — Prepare the complete dataset](#stage-2--prepare-the-complete-dataset)
  - [Dataset step 1 — Check configuration, header and build resources](#dataset-step-1--check-configuration-header-and-build-resources)
  - [Dataset step 2 — Confirm the file header and input readability](#dataset-step-2--confirm-the-file-header-and-input-readability)
  - [Dataset step 3 — Read and clean the study](#dataset-step-3--read-and-clean-the-study)
  - [Dataset step 4 — Check the parsed values](#dataset-step-4--check-the-parsed-values)
  - [Chromosome-X reconstruction guard](#chromosome-x-reconstruction-guard)
  - [Dataset step 5 — Determine the genome build](#dataset-step-5--determine-the-genome-build)
  - [Dataset step 6 — Determine strand policy and consensus](#dataset-step-6--determine-strand-policy-and-consensus)
  - [Dataset step 7 — Determine statistic types](#dataset-step-7--determine-statistic-types)
  - [Exact resource preflight](#exact-resource-preflight)
  - [Dataset step 8 — Split by chromosome](#dataset-step-8--split-by-chromosome)
- [Stage 3 — Process every chromosome](#stage-3--process-every-chromosome)
  - [Chromosome step 1 — Load the partition](#chromosome-step-1--load-the-partition)
  - [Chromosome step 2 — Find the reference files](#chromosome-step-2--find-the-reference-files)
  - [Chromosome step 3 — Put effects on the BETA scale](#chromosome-step-3--put-effects-on-the-beta-scale)
  - [Chromosome step 4 — Orient alleles and obtain EAF](#chromosome-step-4--orient-alleles-and-obtain-eaf)
  - [Chromosome step 5 — Calculate sample size](#chromosome-step-5--calculate-sample-size)
  - [Chromosome step 6 — Recover BETA or SE from Z when needed](#chromosome-step-6--recover-beta-or-se-from-z-when-needed)
  - [Chromosome step 7 — Harmonise P values](#chromosome-step-7--harmonise-p-values)
  - [Chromosome step 8 — Derive a still-missing SE](#chromosome-step-8--derive-a-still-missing-se)
  - [Chromosome step 9 — Produce the final Z score](#chromosome-step-9--produce-the-final-z-score)
  - [Chromosome step 10 — Check statistical agreement](#chromosome-step-10--check-statistical-agreement)
  - [Chromosome step 11 — Obtain INFO](#chromosome-step-11--obtain-info)
  - [Chromosome step 12 — Complete variant identifiers](#chromosome-step-12--complete-variant-identifiers)
  - [Chromosome step 13 — Check required output fields](#chromosome-step-13--check-required-output-fields)
  - [Chromosome step 14 — Export adapter input](#chromosome-step-14--export-adapter-input)
  - [Chromosome step 15 — GWAS-to-VCF conversion](#chromosome-step-15--gwas-to-vcf-conversion)
  - [Chromosome step 16 — Normalize, annotate, and lift over](#chromosome-step-16--normalize-annotate-and-lift-over)
  - [A simple allele-swapping example](#a-simple-allele-swapping-example)
  - [Possible allele-orientation results](#possible-allele-orientation-results)
  - [How missing effect statistics are completed](#how-missing-effect-statistics-are-completed)
- [Stage 4 — Handle chromosome failures and reconcile rows](#stage-4--handle-chromosome-failures-and-reconcile-rows)
- [Stage 5 — Merge chromosome results and run final QC](#stage-5--merge-chromosome-results-and-run-final-qc)
  - [Post-merge step 1 — Merge chromosome VCFs](#post-merge-step-1--merge-chromosome-vcfs)
  - [Post-merge step 2 — Compare population frequencies](#post-merge-step-2--compare-population-frequencies)
  - [Post-merge step 3 — Combine side files and clean up](#post-merge-step-3--combine-side-files-and-clean-up)
  - [Post-merge step 4 — QC assessment](#post-merge-step-4--qc-assessment)
  - [Post-merge step 5 — Finish the dataset](#post-merge-step-5--finish-the-dataset)
- [Stage 6 — Optional input-to-VCF validation](#stage-6--optional-input-to-vcf-validation)
- [Stage 7 — Finalize the multi-dataset run summary](#stage-7--finalize-the-multi-dataset-run-summary)
- [What can happen to one input row?](#what-can-happen-to-one-input-row)
- [What should the user check before downstream analysis?](#what-should-the-user-check-before-downstream-analysis)
- [Related pages](#related-pages)

## Key terms

| Term | Plain meaning |
|---|---|
| Effect allele | The allele to which BETA, OR, Z, and EAF refer. |
| Other allele | The second allele in the study file. |
| EAF | Frequency of the effect allele. For a supported two-allele contrast, it becomes `1 − EAF` when effect and other alleles are swapped; at a multiallelic site, `1 − EAF` is the combined frequency of every other allele, not one partner allele. |
| MAF | Frequency of the less common allele. It is not necessarily tied to the reported effect allele. |
| INFO | Variant-level imputation-quality score. |
| Neff | Effective sample size, especially for an unbalanced case-control study. |
| REF/ALT | The reference and alternate alleles in a genome-build reference or VCF. |

PostGWAS retains autosomes 1–22 and chromosome X. Before filtering, PLINK 23
is normalized to X, PLINK 25/XY/PAR1/PAR2 to X, PLINK 24 to Y, and PLINK 26/M
to MT. Consequently, pseudo-autosomal variants represented by PLINK code 25
remain on the GRCh X contig, while Y, MT, scaffolds and alternative contigs are
removed and counted. Ordinary Y variants are never relabelled as X. This follows
the [PLINK chromosome-code convention](https://www.cog-genomics.org/plink/2.0/filter)
and [PLINK PAR/VCF behavior](https://www.cog-genomics.org/plink/2.0/data).

The tabular `default_eaf` panel supports allele orientation and MAF/EAF
confirmation. The separate indexed `comparison_af` VCF supplies final VCF
population annotations and frequency QC. Neither silently replaces a missing
study EAF.

## What goes in and what comes out

| You supply | Where it is declared |
|---|---|
| One raw summary-statistics table per dataset | `input_file` in the sample sheet |
| The meaning of each of its columns | the remaining sample-sheet columns |
| A reference-resource tree for the study's genome build | `--resource-directory` or `resources.root` |
| Optional policy overrides | `--run-config` and command-line flags |

| PostGWAS produces | Purpose |
|---|---|
| One merged GWAS-VCF per configured build, bgzipped and indexed | the input to downstream analyses that consume a GWAS-VCF |
| Raw GWAS-to-VCF adapter output — an intermediate, removed by default after successful post-merge finalization | audit of the conversion step |
| A rejected-variant file and rejection counts by processing step and reason, with input-stage and chromosome columns | which rows were rejected and why, when rejection reporting is enabled |
| A field-completeness table | post-parse missingness, configured recovery, and post-recovery final-gate evidence |
| QC reports, an EAF/MAF audit, and a population-frequency comparison | evidence to review before choosing downstream filters and analyses |
| A run manifest, resolved configuration, command, and logs | reproducibility |
| One row per dataset in `harmonisation_run_report.csv` | status of every dataset in the run |

A single command drives all of it:

```console
postgwas harmonisation \
  --sample-sheet studies.csv \
  --run-config harmonisation.yaml \
  --resource-directory /absolute/path/to/resources \
  --output-directory results
```

The command first prints a run-level preparation block with the sample sheet,
number of selected datasets, resource directory, output directory, and current
preflight stage. Per-dataset resolved settings follow it; the analysis-start
message is printed only when harmonisation is ready to read that dataset.

While a dataset runs, the subordinate progress display follows the validated
boundaries described below: eight dataset stages, completed chromosomes out of
the observed chromosome total, and five post-merge stages. Parallel chromosome
workers never write to the terminal themselves; the parent advances the shared
counter only after receiving a worker result. The counter reaches 100% only
after every chromosome output and all row-accounting checks required by the
resolved rejection policy validate. Failed chromosomes leave it below 100%
while the configured retry policy is applied. `logging.show_progress` controls
this subordinate detail; the mandatory top-level operation progress and
durable screen transcript remain available.

## The complete sequence at a glance

Stage 1 runs once. Stages 2–5 run for each selected dataset, followed by
stage 6 if enabled. Stage 7 closes the batch. A failed dataset can stop
before the later stages.

| Stage | Runs | What it achieves |
|---|---|---|
| [1. Run preflight](#stage-1--check-the-run-before-reading-the-large-file) | once per command | Reject an unusable command before reading a large file. |
| [2. Dataset preparation](#stage-2--prepare-the-complete-dataset) | once per dataset | Clean the study and make the decisions every chromosome must share. |
| [3. Chromosome processing](#stage-3--process-every-chromosome) | once per chromosome | Harmonise individual variants and build chromosome VCFs. |
| [4. Failure handling and row reconciliation](#stage-4--handle-chromosome-failures-and-reconcile-rows) | once per dataset | Retry, account for every input row, and write rejection provenance. |
| [5. Merge and final QC](#stage-5--merge-chromosome-results-and-run-final-qc) | once per dataset | Concatenate, annotate, assess, and finish the dataset. |
| [6. Optional input-to-VCF validation](#stage-6--optional-input-to-vcf-validation) | if enabled | Compare the original input with the same-build merged VCF. |
| [7. Run summary](#stage-7--finalize-the-multi-dataset-run-summary) | once per command | Record the outcome of every dataset. |

The logs use the same step numbers. Some log labels are shorter than the
headings below.

| Stage | Log label | What happens |
|---|---|---|
| 2 | [Dataset step 1](#dataset-step-1--check-configuration-header-and-build-resources) | Check configuration, header mappings and build resources together. |
| 2 | [Dataset step 2](#dataset-step-2--confirm-the-file-header-and-input-readability) | Confirm the completed header check, then inspect the input stream and count data rows. |
| 2 | [Dataset step 3](#dataset-step-3--read-and-clean-the-study) | Read the study, apply explicit X exclusion, then clean and reject unusable retained rows. |
| 2 | [Dataset step 4](#dataset-step-4--check-the-parsed-values) | Check parsed values and plan missing sample sizes. |
| — | [Chromosome-X reconstruction guard](#chromosome-x-reconstruction-guard) | Stop before further dataset work when X would require assumption-based Z-only BETA/SE reconstruction. |
| 2 | [Dataset step 5](#dataset-step-5--determine-the-genome-build) | Determine the genome build from the data. |
| 2 | [Dataset step 6](#dataset-step-6--determine-strand-policy-and-consensus) | Determine strand policy and consensus. |
| 2 | [Dataset step 7](#dataset-step-7--determine-statistic-types) | Determine effect, SE, P-value, and frequency types. |
| — | [Exact resource preflight](#exact-resource-preflight) | Verify every per-chromosome resource for the inferred build. |
| 2 | [Dataset step 8](#dataset-step-8--split-by-chromosome) | Split retained study rows and any shared user EAF/INFO table into per-chromosome work files. |
| 3 | [Chromosome step 1](#chromosome-step-1--load-the-partition) | Load the chromosome partition. |
| 3 | [Chromosome step 2](#chromosome-step-2--find-the-reference-files) | Recheck the chromosome resources already validated during preparation. |
| 3 | [Chromosome step 3](#chromosome-step-3--put-effects-on-the-beta-scale) | Put effects on the BETA scale. |
| 3 | [Chromosome step 4](#chromosome-step-4--orient-alleles-and-obtain-eaf) | Match alleles to the orientation panel, obtain EAF, apply optional palindromic SNP filtering, and carry eligible unresolved rows forward for the converter. |
| 3 | [Chromosome step 5](#chromosome-step-5--calculate-sample-size) | Calculate sample size or effective sample size. |
| 3 | [Chromosome step 6](#chromosome-step-6--recover-beta-or-se-from-z-when-needed) | Recover BETA or SE from Z where possible. |
| 3 | [Chromosome step 7](#chromosome-step-7--harmonise-p-values) | Harmonise P values. |
| 3 | [Chromosome step 8](#chromosome-step-8--derive-a-still-missing-se) | Derive a still-missing SE from BETA and P. |
| 3 | [Chromosome step 9](#chromosome-step-9--produce-the-final-z-score) | Produce the final Z score. |
| 3 | [Chromosome step 10](#chromosome-step-10--check-statistical-agreement) | Check that BETA, SE, Z, and P agree. |
| 3 | [Chromosome step 11](#chromosome-step-11--obtain-info) | Obtain INFO. |
| 3 | [Chromosome step 12](#chromosome-step-12--complete-variant-identifiers) | Complete variant identifiers. |
| 3 | [Chromosome step 13](#chromosome-step-13--check-required-output-fields) | Check required output fields and reconcile row counts. |
| 3 | [Chromosome step 14](#chromosome-step-14--export-adapter-input) | Export the adapter input table. |
| 3 | [Chromosome step 15](#chromosome-step-15--gwas-to-vcf-conversion) | Check REF against the genome FASTA with the bundled GWAS-to-VCF adapter and write the first indexed VCF. |
| 3 | [Chromosome step 16](#chromosome-step-16--normalize-annotate-and-lift-over) | Normalize, annotate, and lift over with bcftools. |
| 5 | [Post-merge step 1](#post-merge-step-1--merge-chromosome-vcfs) | Merge chromosome VCFs. |
| 5 | [Post-merge step 2](#post-merge-step-2--compare-population-frequencies) | Compare population frequencies. |
| 5 | [Post-merge step 3](#post-merge-step-3--combine-side-files-and-clean-up) | Combine side files and clean up. |
| 5 | [Post-merge step 4](#post-merge-step-4--qc-assessment) | Assess the unfiltered, annotated input-build VCF. |
| 5 | [Post-merge step 5](#post-merge-step-5--finish-the-dataset) | Validate promised outputs and finish the dataset. |

## How your data is represented at each hand-off

Following the data itself is often the fastest way to understand the order. Each
row below is a real hand-off; the representation changes only where shown.

| After | Your data is | Held as |
|---|---|---|
| [Stage 1](#stage-1--check-the-run-before-reading-the-large-file) | still untouched on disk | your original file |
| [Dataset step 3](#dataset-step-3--read-and-clean-the-study) | one cleaned in-memory table with a stable source-row number | Polars table + raw snapshot for rejections |
| [Dataset step 7](#dataset-step-7--determine-statistic-types) | the same table, plus study-wide decisions recorded once | table + resolved metadata |
| [Dataset step 8](#dataset-step-8--split-by-chromosome) | retained study rows plus projected shared user EAF/INFO fields | per-chromosome partitions |
| [Chromosome step 13](#chromosome-step-13--check-required-output-fields) | rows that meet the required-field rules, including eligible rows still awaiting the converter's REF check | per-chromosome table |
| [Chromosome step 14](#chromosome-step-14--export-adapter-input) | a TSV plus a JSON column mapping the adapter understands | adapter input |
| [Chromosome step 15](#chromosome-step-15--gwas-to-vcf-conversion) | a first VCF in the study's input build, with effects expressed relative to ALT | indexed per-chromosome VCF |
| [Chromosome step 16](#chromosome-step-16--normalize-annotate-and-lift-over) | a normalized, dbSNP- and AF-annotated VCF with optional consequences and liftover | per-chromosome VCFs for selected builds and source QC |
| [Post-merge step 1](#post-merge-step-1--merge-chromosome-vcfs) | one whole-genome VCF per build | merged, bgzipped, indexed VCF |
| [Post-merge step 5](#post-merge-step-5--finish-the-dataset) | a validated, QC-assessed deliverable | the file downstream modules consume |

The rejected rows leave this chain at the step that rejected them and are
written separately with their original values. They never rejoin the retained
path.

## Visual workflow

The diagram shows the main execution branches. The step list above gives the
exact order within each stage.

![PostGWAS harmonisation flowchart with study preparation, chromosome processing, decisions, and finalization](harmonisation-processing-order.svg)

- **Orientation panel (chromosome step 4):** Checks the study's allele pair.
  Eligible ambiguous or unmatched rows can continue under the default
  `retain` policies. Palindromic and multiallelic safeguards still apply.
- **Genome FASTA (chromosome step 15):** GWAS-to-VCF checks the proposed
  REF sequence and can try the swapped assignment. A rejected row leaves the
  processing path. A row retained for FASTA checking still has to pass the
  intervening steps.
- **Chromosome failure:** Retry only failed chromosomes in the chromosome
  retry rounds. After retries, the default blocks the merge if a chromosome
  remains failed. Explicit partial-output policy can merge completed
  chromosomes.
- **After merge:** QC assesses the unfiltered VCF. Optional input-to-VCF
  concordance is a separate check against the original input.

## Where each part happens

| Level | How often? | Main purpose |
|---|---:|---|
| Run preflight | Once per command | Check the sample sheet, resource root, configuration, and software. |
| Exact resource preflight | Once per study | Check every resource needed by the inferred build and observed chromosomes. |
| Dataset preparation | Once per study | Clean the input and make decisions shared by all chromosomes. |
| Chromosome processing | Once per chromosome | Harmonise individual variants and create chromosome VCFs. |
| Dataset finalization | Once after chromosome work | Merge VCFs, assess QC, and write final status. |
| Concordance validation | When enabled | Compare the original input with the same-build merged VCF. |

## Stage 1 — Check the run before reading the large file

**In:** your command, sample sheet, and configuration.
**Out:** a validated run context, or a stop before any large file is read.

PostGWAS performs these checks first:

1. Combine packaged defaults, optional run YAML, and explicit CLI options. CLI
   options have highest priority.
2. Read and validate the sample sheet. If `--dataset-id` is supplied,
   select only that dataset.
3. Resolve the INFO source. Priority is internal INFO, then external INFO, then
   the explicit `--fixed-info` value when neither file-based source exists.
   With no usable INFO source, the run stops.
4. Check the resource root, output directory, required executables, and the
   configured bcftools liftover plugin. Save the resolved configuration and start
   the canonical logs.
5. Validate the common expected resource paths for every build and chromosome in
   `resource_preflight` (defaults: GRCh37, GRCh38 and 1–22). This uses configured
   resource declarations; it does not infer the study build. Check file
   availability, headers, indexes and structural compatibility before preparation.
6. Save the initial preflight CSV. Invalid sheet declarations or shared setup
   failures stop the batch. Otherwise initialize the run summary with `NOT_RUN`
   rows. For each dataset, write its metadata, check active external EAF/INFO
   resources, prepare its input and immediately execute the full pipeline using
   that preparation. Its summary changes to `RUNNING` when its turn starts.
   Record the outcome and continue to the next dataset where allowed. Shared
   setup or reporting errors stop the batch. Complete required output validation
   before reporting a dataset as `OK`.
7. Track shared reference identities after startup and track study inputs when
   each study starts. Changed contents or an unstable input prevent a completed
   checkpoint.

If initial configuration, sheet or shared-setup validation fails, chromosome
analysis has not started. Dataset checks run only in that dataset's turn.

## Stage 2 — Prepare the complete dataset

**In:** the raw summary-statistics table for one dataset.
**Out:** one work file per chromosome, plus study-wide decisions that every
chromosome will reuse.

These eight steps run once on the complete study.

#### Dataset step 1 — Check configuration, header and build resources

PostGWAS
collects independent failures in column mappings, alternative inputs, EAF/INFO
sources, sample-size declarations, file headers and required build-check files.
The full study file is not read yet.

#### Dataset step 2 — Confirm the file header and input readability

It records
that every configured column was checked in the previous step, without
rereading the header. A single complete stream inspection counts the data
rows for later accounting. Any confirmed read or decompression failure stops
that dataset immediately with the input path, native reason and repair
guidance; other sample-sheet entries continue. Optional last-line warnings
remain separate from confirmed read failures.

#### Dataset step 3 — Read and clean the study

**Topics:** column mappings, chromosome scope, input missingness, coordinates,
numeric fields, allele checks, INFO aggregation, duplicates, and row counts.

Polars reads the study table;
the sample-sheet mappings select its raw scientific inputs. Empty mappings
never trigger header-based selection. Before scientific processing, the
reader rejects raw headers beginning with `__` or named exactly `_pval_safe`,
including names padded with whitespace. These names belong to internal
working values and provenance; the error identifies which input columns to
rename. PostGWAS then assigns a stable source-row number and preserves the
raw values for rejection provenance. It then, in order:

- resolves chromosome identity from the configured separate or combined
  coordinate fields using the shared normalization and rename map, and,
  when `chromosome.exclude_x` is true, excludes canonical X immediately.
  Under packaged policies this includes `X`, `chrX`, `23`, `25`, `XY`,
  `PAR1`, and `PAR2`. Original rows remain in the audit with the distinct
  `chromosome_excluded_by_user` reason; an X-only dataset stops here;
- reports post-parse missingness for every configured study column, then
  rejects rows missing a read-stage mandatory value or every value in a
  mandatory alternative group such as BETA-or-Z;
- uses an explicitly mapped combined coordinate such as `1:100000` only to
  derive missing coordinate mappings. If both chromosome and position are
  mapped, the combined column is unused. If just one is mapped, it is retained
  and the other is generated in an unused column. Usable disagreement between
  the retained coordinate and the combined source stops the dataset after
  canonical normalization. A supplied header that is absent is an invalid
  mapping; null cells in a mapped column keep the existing rejection policy;
- normalizes chromosome labels and alleles, and accepts a position only when
  it resolves to a finite whole-number coordinate (`100`, `100.0`, and `1e2`
  all mean position 100; a fractional value is never truncated);
- rejects missing, malformed, non-integral, non-finite, zero, negative, or
  otherwise sub-minimum coordinates as `invalid_position` under the packaged
  1-based minimum;
- removes chromosomes outside the configured analysis scope under the
  separate `unsupported_chromosome` reason; the packaged scope retains only
  chromosomes 1–22 and X;
- converts configured scientific columns to numeric types while keeping
  identifiers as strings; configured missing tokens such as `.` become null,
  and an unparseable scalar numeric cell becomes null without forcing the
  complete column to remain text;
- rejects missing or non-standard alleles after their canonical uppercase
  representation has been established;
- when `--remove-mhc` is enabled, excludes validated rows whose input-build
  chromosome and position fall in the configured inclusive interval. The
  default is chromosome 6 positions 25,000,000 to 35,000,000. The chromosome
  and both bounds can be overridden. The audit records these rows as
  `region_excluded_by_user`. Study-wide decisions use the rows that remain;
- records GWAS-reported multiallelic sites and applies `--remove-multiallelic`
  before indel removal, using validated chromosome, position and allele pairs;
- when `--remove-indels` is enabled, excludes rows whose validated effect
  and other alleles differ in length. Exclusions are recorded as
  `indel_excluded_by_user` before duplicate checks and apply to both VCF builds;
- when a selected internal INFO column contains values separated by
  `info.multi_value_delimiter`, applies the schema-validated unweighted
  `median` or `mean` aggregation—or stops under `fail`—and records
  invalid-token handling before duplicate ranking; cohort-size weighting is
  never guessed because the input has no aligned cohort-level N vector;
- identifies variants by chromosome, minimally represented position, and
  normalized unordered allele pair; shared trailing and leading VCF padding
  is removed only in private key columns, while original coordinates and
  alleles remain unchanged and no reference-based left-alignment is done;
  records groups containing both effect/other-allele orders as deferred
  until step 04 and applies the configured deterministic quality ranking,
  including the resulting scalar INFO, only to scientifically consistent
  same-orientation duplicates.

The reported input counts are explicitly measured after missing-token
parsing, after explicit chromosome exclusion and before numeric normalization.
They therefore do not claim that
a later numeric conversion has already succeeded. The configured
`output_layout.field_completeness` TSV and the run manifest distinguish
each field's input column, selected alternative source, recovery step, and
final-gate action. After chromosome processing, the same TSV is updated
with final-gate missing counts and explicit assessed-versus-expected
chromosome coverage. The packaged `reject` action uses sequential
attribution in `final_check.require` order; `keep` counts are labelled as
independent and potentially overlapping, while `fail` is labelled as
fail-fast. EAF, SE, INFO, SNP, and effective N are not falsely presented as
mandatory at read time merely because downstream output may need or assess
them.

The input ledger is fail-closed and disjoint: variants read must equal rows
removed by explicit chromosome exclusion, read-stage mandatory values,
invalid coordinates, unsupported chromosomes, unusable alleles, user-excluded regions and indels, and
duplicates, plus rows ready for
harmonisation. PostGWAS stops if those counts do not reconcile. Coordinate
and chromosome-scope validation runs once; it is not repeated after numeric
normalization because the canonical chromosome and position columns are
preserved through that conversion.

One **Input validation** section combines dataset identity, the effective
field mappings and selected external/fixed sources, missing/conversion
counts, and this removal ledger. It uses established file references, or
the exact declared path/template when no file reference exists. It does not
repeat a separate verbose sample-sheet listing. Full resolved configuration
and structured field evidence remain available in the audit outputs.
Missingness and conversion retain their own labelled denominators; field
missing counts are not added together as removed rows.

Chromosome normalization is not study-only. The exact same resolved
`chromosome.strip_chr_prefix`, `chromosome.strip_leading_zero`, and
`chromosome.rename_map` policies are reused for every build, strand,
external EAF, external INFO and concordance reference before keys are
compared or deduplicated. For example, study `X` matches reference `23`
under the packaged map, while study `1` matches reference `01`.

Excluded X rows do not enter missingness or allele/statistic validation,
duplicates, build inference, strand consensus, study-property or frequency
decisions, partitions, workers, or final variants. Malformed scientific cells
only on excluded rows cannot fail retained-row QC. Readability, header,
structural, and mapping checks still apply to the source table.

Selected per-variant sample counts use `sample_size.fractional_count_action`.
The default `round` converts to the nearest whole number, with exact half
ties away from zero: `100.9` becomes `101`, `1,000.9` becomes `1001`, and
`100.5` becomes `101`. `fail` refuses fractional provided counts instead.
This input normalization happens before duplicate ranking. Per-column
conversion evidence records the resolved action and number of rounded cells
in the log, completeness report and HTML report; source files and source-row
snapshots preserve the original values. Nonnumeric, nonfinite and
out-of-range supplied counts fail rather than being imputed as missing.
Zero and negative rounded counts still reach the existing count-rejection
rule. Fixed sample-sheet counts, calculated Neff and missing-value imputation
rounding retain their existing contracts. Selected count columns remain text
during the initial read even when schema inference is enabled. Integer
tokens use native integer parsing; decimal/scientific tokens use exact
[Decimal rounding](https://docs.python.org/3/library/decimal.html#decimal.ROUND_HALF_UP),
so Float64 cannot erase a fraction or change which integer is nearest.

#### Dataset step 4 — Check the parsed values

PostGWAS verifies that the
mapped columns contain usable data. It measures missing sample-size values
across the whole study. If mean or median filling is configured, one
dataset-wide fill value is calculated here and reused by every chromosome.
Too much missing sample size stops the dataset.

#### Chromosome-X reconstruction guard

After step 4 and before build inference, PostGWAS checks whether chromosome X
would need effect reconstruction from Z alone. The default
`effect_from_z.x_chromosome_z_only_action: fail` stops that dataset. Supply BETA
or SE, or use `--exclude-chr-x` for an autosomal analysis.

The explicit `allow_autosomal_assumption` policy uses the autosomal variance
assumption on X and records a warning. Pooled EAF and Neff cannot establish
X coding, sex composition, or pseudo-autosomal status. Recovery from a
supplied BETA or SE follows the usual rules.

#### Dataset step 5 — Determine the genome build

Study coordinates and
alleles are compared with the configured GRCh37 and GRCh38 build-check
files. Automatic inference requires both strong agreement among positions
present in either reference and coverage of at least
`build.min_reference_match_fraction` (default 0.10) of the winning build's
unique reference markers on normalized chromosomes present in the study.
Input-wide coverage is logged but is not a decision threshold because the
build-check files are representative marker panels. Thus chromosome-specific
input is judged against its chromosome-specific marker panel, while an
unsupported assembly, incompatible chromosome convention, or corrupt
reference cannot win from a small matching subset. Zero, weak, or ambiguous
evidence reaches the same actionable Ambiguous-build failure unless an
explicit compatible build setting resolves it.

#### Dataset step 6 — Determine strand policy and consensus

With
`strand.mode: auto`, informative non-palindromic SNV matches across the
complete study are counted as forward or reverse-complement. Palindromic and
ambiguous matches do not vote. At least 1,000 informative variants and a 99%
dominant direction are required by default. With
`strand.mode: reference_aligned`, PostGWAS records the explicit declaration
instead of inferring consensus, but chromosome rows must still match direct
or swapped reference REF/ALT.

#### Dataset step 7 — Determine statistic types

**Topics:** BETA/OR, SE scale, signed Z, P-value scale, Z–P agreement, and
initial EAF/MAF evidence. External and replacement AF approval finishes in
step 8.

PostGWAS decides or verifies:

- BETA versus odds ratio;
- for odds ratios, log-odds SE, raw OR-scale SE, or exponentiated log-odds SE;
- complete-study BETA/signed-Z direction agreement for rows that need SE recovery;
- raw P versus negative-log10 P (other logarithmic representations are refused); and
- EAF-like versus MAF-like frequency distribution.

The **Study-wide Z–P agreement** card compares usable original P-values with
the two-sided normal probability implied by the study Z. When Z is unavailable,
the check can use the study effect and SE on their resolved scales. The
diagnostic is skipped for a configured one-sided run. It runs after declared
or inferred scales are resolved and before chromosome processing replaces
reported raw zeros. The check excludes raw zeros and counts them separately.
A `−log10(P)` input of zero represents `P=1` and remains eligible.

The screen shows all comparable positive P-values and three configurable
groups based on reported `LP = −log10(P)`. The defaults are `LP ≥ 200`,
`LP > 250`, and `LP > 280`. The dataset log, manifest and HTML report retain
denominators, disagreement rates, and the sizes of the gaps. The diagnostic
uses `validation.z_pval_tolerance_log10`. An empty or small group is labelled
explicitly. The check does not reconstruct P-values or alter input rows.

Selected A is the native frequency or initially external AF merged onto GWAS
rows in original listed GWAS-EA direction. The common screen pools usable
counts across GWAS rows before diagnostic exclusions. Raw panel-only rows do
not contribute. Only a share strictly above `eaf.maf_decision_cutoff` (default
0.95) at or below 0.5 is MAF-like; zero usable values stop. Non-MAF-like A
skips the MAF-versus-EAF classification comparison. MAF-like A uses independent
default AF for the same original GWAS effect allele and the retained dual
rules. Diagnostic folding is `min(f,1-f)`, with raw f retained for the profile
gates. Independently resolved multiallelic status alone does not exclude a
diagnostic pair; orientation, palindrome and validity safeguards still apply.

A native column retained as EAF also receives a study-wide allele-direction
check after step 7. PostGWAS pools matched non-palindromic SNPs from the
selected orientation panel and compares the reported frequencies and
`1 − EAF` with the reference frequencies of the original study effect
alleles. The configured overlap, correlation, error, and error-margin
rules determine the outcome. A conclusive other-allele diagnosis stops
the dataset with the mapped column identified. Inconclusive or skipped
evidence leaves study EAF unavailable for palindrome orientation.

**Frequency comparison and replacement**

- Reference comparison uses the AF of the same original study effect allele.
  MAF comparison uses `min(f, 1 − f)`. Correlations retain their sign.
  Negative EAF correlation alone neither establishes MAF nor authorizes an
  allele-frequency inversion.
- A replacement frequency source is eligible only when the configured MAF
  comparison supports replacement. The supplied frequency is kept as
  provenance. The replacement must have usable values, pass its own MAF-like
  screen, and pass the separate consistency check. A failed replacement
  stops preparation.
- The report distinguishes **supplied frequency**, **reference comparison**,
  and **replacement validation**. Counts of unresolved preparation matches
  are separate from final variant-removal counts.

**P-value and declaration checks**

- Finite numeric values are the denominator for the study-wide negative-P
  check. With the packaged 0.1% limit, any negative values at or below the
  limit produce a warning. Exceeding it stops the dataset before chromosome
  processing.
- Explicit study declarations are compared with the evidence. The study
  report records inferred or declared scales and planned transformations.
  Declaration conflicts and fatal warnings are reported when detected.

#### Exact resource preflight

After resolving the study properties, PostGWAS resolves
the source and target build resources for every chromosome actually present in
the study, then checks all problems in one pass:

- required files must exist, be regular files, and be non-empty;
- comparison-AF and dbSNP VCF indexes must be present and readable, and their
  exact chromosome labels must match the study with at least one indexed record;
- the comparison-AF VCF header must define every configured INFO frequency tag
  as an alternate-allele value (`Type=Float`, `Number=A`);
- the source FASTA index must contain the study chromosome label, while target
  FASTA contigs must match the target labels declared by the liftover chain;
- default EAF and configured external EAF/INFO table headers must contain their
  mapped chromosome, position, allele, and value columns, without duplicates,
  and the table must contain data rows; and
- GFF and liftover-chain files must contain a readable record of the expected
  format.

Shared files are checked once. If anything is missing or incompatible,
PostGWAS reports the complete grouped list and starts no chromosome worker.
The resolved per-chromosome resource paths and successful check counts are
stored in the dataset log and run manifest.

The index checks follow the
[bcftools annotation/index requirements](https://samtools.github.io/bcftools/bcftools)
and the standard
[FASTA `.fai` index format](https://www.htslib.org/doc/faidx.html).

#### Dataset step 8 — Split by chromosome

**Topics:** Parquet partitions, external source staging, frequency approval,
INFO metric type, and worker budgets.

1. **Check work-file paths.** Fail before writing if staging would overwrite a
   study or reference input, a work file, or a source-row snapshot.
2. **Write chromosome partitions.** Write typed Parquet work rows and their
   preserved original rows, one chromosome at a time. Verify row counts,
   schema, and the chromosome set.
3. **Stage shared EAF and INFO references.** Partition a shared all-chromosome
   table for a multi-chromosome study. Use individual template files or a
   single-chromosome input directly. Shared compatible EAF and INFO columns
   can be projected in one read.
4. **Approve the frequency source.** Prepare bounded allele matches for the
   selected source. Check initial external AF and stage and validate an
   explicit replacement when required. For native EAF, retain the
   whole-study direction check used for palindromic eligibility. Save
   the approved source and prepared matches for chromosome step 4.
5. **Resolve the INFO metric type.** Use the selected source and recorded
   evidence to distinguish standard INFO from MaCH Rsq where applicable.
   Apply metric-specific value handling in chromosome step 11.
6. **Set worker budgets and report the study decisions.** Verify the scope
   and feasible CPU and memory budget before starting workers. The terminal
   shows aggregate preparation progress and the pooled decision. Detailed
   per-chromosome EAF preparation notices go to the file log. If preparation
   fails, the report shows the failed check and any evidence already
   collected.

At this point PostGWAS has prepared chromosome tables. VCF creation starts
in chromosome step 15.

## Stage 3 — Process every chromosome

**In:** one chromosome work file plus that chromosome's reference resources.
**Out:** a normalized, annotated, lifted-over VCF for that chromosome in both
configured builds.

Chromosomes may run in parallel, but the following sixteen steps always occur
in this order inside each chromosome.

Each worker uses the validated mappings. Generated and external values get
distinct working columns, so source statistics remain available for auditing.
See [Authoritative input mappings](sample-sheet.md#authoritative-input-mappings).

#### Chromosome step 1 — Load the partition

Read the typed Parquet rows with
their validated schema and connect them to the raw source snapshot used for
rejected output. No text re-parse or schema inference occurs here.

#### Chromosome step 2 — Find the reference files

Reuse this chromosome's
already preflighted frequency panel, optional external EAF/INFO, dbSNP,
source and target FASTA, annotation file, and liftover chain. A lightweight
existence/index recheck protects against a file being removed between
dataset preflight and worker startup; the worker does not repeat the full
schema and bcftools validation.

#### Chromosome step 3 — Put effects on the BETA scale

A beta remains beta.
An odds ratio becomes `BETA = ln(OR)`. A raw OR-scale SE becomes `SE/OR`;
exponentiated log-odds SE becomes `ln(SE)` in a separate working column,
preserving the source. Both conversions occur before allele swapping:
after conversion, swapping negates BETA while leaving log-odds SE unchanged.

#### Chromosome step 4 — Orient alleles and obtain EAF

**Topics:** panel matching, swaps, multiallelic and palindromic safeguards,
unresolved rows, EAF source, duplicate checks, and AF discordance.

PostGWAS looks for a compatible allele pair in the chromosome's orientation
panel using chromosome, position, and alleles. At a multiallelic position, the
allele pair must also match.
In automatic mode, SNVs test forward, forward-swapped, reverse-complement,
and reverse-complement-swapped forms. Reference-aligned mode and all indels
test direct and swapped allele order. VCF normalization follows later in the
chromosome workflow. An ordinary
non-palindromic variant follows its unique row-level match. A palindromic
variant can use the native AF as orientation evidence only when the prior
study-wide alignment check supports the reported effect allele.


The reader captures reported SNP allele membership before mandatory-value
and duplicate filtering for **every frequency source**, including absent
native AF and later replacement AF. Repeated/reordered pairs count once.
Complete opposite-strand pair sets such as A/G plus C/T are also recorded;
automatic mode treats them as one physical SNP only with a unique
reference-supported alignment. Letters on different strands are not counted
as distinct biological alleles merely because their spellings differ.
Palindromic or reference-ambiguous pairs cannot use this exemption.

With `strand.native_frequency_swap: reported_snp_alleles` (default), a
supported two-allele study contrast uses native `1-EAF` on a unique effect
swap even if the reference population lists another allele. This is a
study-contrast assumption, not proof that unreported biological alleles are
absent. No allele-model input column is required. Mixed SNP/indel sites and
unsupported pairs are not rescued; indel rules are unchanged. The alternative
`reference_biallelic_only` retains the previous native reference-site
frequency restriction; it cannot disable the effect-model safeguard below.

After supported strand alignment, study sites with more than two SNP alleles
cannot undergo an unestablished effect swap for **any** native, external,
replacement or library-declared frequency source. The rejection
`multiallelic_effect_orientation_unsupported` preserves the original values.
An applicable `fail` policy also stops the chromosome. Known multiallelic SNPs without a verified orientation
remain subject to this safeguard when the unmatched or ambiguous policy is `retain`.
The default `strand.multiallelic_action: assume-pairwise` permits a uniquely
oriented swap with an approved external EAF source. The external lookup uses
the aligned allele pair, and the chromosome log counts the assumed swaps.
Use `reject` when the study model does not establish a reversible pairwise contrast.
Unswapped, uniquely oriented per-allele associations keep their own effects
and supplied/approved frequencies, subject to normal QC. A true multiallelic
study palindrome cannot use a fictitious `1-EAF` competitor in automatic
mode; study-wide consensus is required. External population AF is not
independent evidence of the missing study strand or association model.

Reference REF AF remains `1-sum(all ALT AFs)` only for complete, compatible
reference components. Native study AF is never silently replaced. Older
prepared orientation proofs are invalidated by the updated protocol;
recorded study-allele evidence remains bound to original input rows.
These decisions follow [GWAS-SSF](https://www.ebi.ac.uk/gwas/docs/summary-statistics-format/),
the [VCF AF specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf),
and [multiallelic regression semantics](https://www.cog-genomics.org/plink/2.0/assoc).

A palindromic A/T or C/G SNP first follows strong whole-study consensus. When consensus is
mixed, unresolved, or insufficient, an internal EAF tied to the study effect
allele may resolve the row only when both frequencies are outside the
configured ambiguity interval (0.40–0.60 inclusive by default). The best
orientation must differ from the reference by at most 0.10 and have an
absolute frequency error at least 0.20 smaller than each competing
orientation by default. When decisive internal EAF and strong strand consensus
select different orientations, `--strand-palindromic-conflict-action` chooses
what happens next.

| Conflict action | Step 04 result |
| --- | --- |
| `retain` (default) | Forward the original allele order, effect and EAF to GWAS-to-VCF. The audit records `palindromic_conflict_forwarded`. |
| `reject` | Exclude the SNP and record `palindromic_frequency_conflict`. |
| `retain-consensus` | Apply the consensus orientation, including any effect and EAF swap, and record the decision. |

An explicit `--strand-ambiguous-action fail` still stops the chromosome. The
converter's FASTA check tests REF compatibility for forwarded rows. It cannot
establish the original effect strand of a palindromic SNP. The final QC
assessment still applies.

For the following two outcomes, Step 04 applies the configured policy.
Both policies default to `retain` for eligible rows.

| Orientation-panel outcome | What `retain` does |
| --- | --- |
| No compatible allele pair | Carry the eligible row forward in study allele order. Strong reverse consensus can justify complementing eligible SNV alleles while preserving the effect direction. The audit records `reference_unmatched_retained` or `reference_unmatched_retained_reverse_complement`. |
| Multiple non-palindromic orientations | Carry the eligible row forward in its reported allele order. The audit records `reference_ambiguous_retained`. |

For either outcome, `reject` records a variant rejection and `fail` stops
the chromosome. In automatic mode, an unmatched palindromic SNP still needs
strong study-wide strand consensus to proceed. Forwarded rows lack an aligned
orientation-panel AF. Their genome FASTA check happens at [chromosome step 15](#chromosome-step-15--gwas-to-vcf-conversion)
because the bundled converter assigns the VCF REF and ALT alleles there.

PostGWAS then validates the selected internal EAF. When no internal EAF
column was selected, it matches the configured external EAF by allele. An external
EAF file is a dataset-level alternative source; it does not row-wise fill
null values in a selected study EAF column. Workers reuse the saved global
source approval and prepared row/key assignments without repeating MAF-like
screening or semantic default-reference comparisons. A global pass does not
override the chromosome's usable external-frequency coverage requirement
(default 0.80), identity checks, missing/invalid-value policies or final QC.
Allele swaps apply the accepted frequency transformation once; frozen A is
retained as provenance when B supplies working EAF. The output continues to
follow the [GWAS-SSF EAF definition](https://www.ebi.ac.uk/gwas/docs/summary-statistics-format).

When initially supplied EAF comes from a separate source, Step 8 can scan the
orientation reference in batches. It checks frequency range across the
configured chromosome scope and retains every reference allele at study
positions for orientation. The external EAF source still supplies its own
raw frequency screen. A reused orientation and EAF source retains full-table
preparation, as do strict reference duplicate policies. Reports give the
actual read method and the scope of its duplicate counts. The file audit
includes scan measurements when the reader records them.

A palindromic frequency from an independent external EAF file cannot orient
the study beta. After automatic consensus/internal study EAF or an explicit
reference-aligned declaration has selected the study direction, PostGWAS
uses the external mapping's declared REF and ALT/effect-allele columns.
Direct matches use the listed ALT frequency and swapped matches use `1-AF`.
The panel never changes `strand_action`, BETA, or Z; missing upstream
orientation is rejected.

After panel matching and EAF assignment, PostGWAS repeats duplicate
validation using chromosome, position, and the working allele pair. This
catches input rows such as A/G and T/C that were distinct before strand
resolution but now identify the same variant. Forwarded rows still go through
this check. Conflicting allele orders within the same duplicate group can
remove the whole group before conversion. Exact agreement
permits the configured deterministic survivor; a very small configured
relative tolerance prevents transformation roundoff from creating a false
numeric disagreement. Conflicting aligned statistics remove the complete
group. The original rows, step-04 reason and
per-chromosome duplicate report are retained. With the canonical duplicate
key, different ALT alleles remain separate. Shared VCF padding is ignored in
the key, but unnormalised indels are not left-aligned or merged through a
reverse-complement key.

After orientation and EAF selection, PostGWAS compares the final aligned
EAF with the frequency of the same allele in the orientation reference.
Both frequencies must be available and aligned. A variant is discordant
when the absolute difference is greater than `strand.af_tolerance`
(default 0.20). The default action is `warn` for both non-palindromic variants
and palindromic SNPs. Both policies accept `warn` to retain
the variant and log the discrepancy, `reject` to exclude it, or `fail` to
stop chromosome processing.

At the end of Step 04, `--remove-palindromic` optionally excludes A/T and C/G
SNPs using the final working EAF. The default cutoff is MAF 0.40 when removal
is enabled. For a positive minimum MAF `t`, PostGWAS removes palindromic SNPs
with missing working EAF or working EAF in the inclusive interval from `t`
to `1 − t`. The working
EAF can come from the study column, an approved external or replacement file,
or an explicitly enabled orientation-panel fallback. Set `--palindromic-maf-min 0` to
remove every palindromic SNP still present in Step 04, including rows without
EAF. The filter runs before Step 05 and GWAS-to-VCF, so excluded rows are
absent from both output builds. If the filter removes the last row on a
chromosome, PostGWAS records the exclusions and skips Steps 05–16 for that
chromosome. If no chromosome has variants to export, the dataset stops after
writing rejection and QC evidence.

| Rejection step | Reason in the rejection file | What triggers it |
| --- | --- | --- |
| `04 strand_orientation` | `reference_unmatched` | No compatible allele pair is found in the orientation panel and the unmatched policy is `reject`. |
| `04 strand_orientation` | `reference_ambiguous` | Multiple non-palindromic orientations remain possible in the orientation panel and the ambiguous policy is `reject`. |
| `04 strand_orientation` | `palindromic_orientation_unavailable` | The evidence needed to orient the palindromic SNP is unavailable. |
| `04 strand_orientation` | `palindromic_ambiguous` | The frequency evidence does not clearly favour one strand. |
| `04 strand_orientation` | `palindromic_frequency_discordant` | Both candidate orientations exceed the allowed frequency difference for resolving the strand. |
| `04 strand_orientation` | `palindromic_frequency_conflict` | Study-wide consensus and decisive internal EAF support different orientations and the conflict policy is `reject`. |
| `04 strand_orientation` | `multiallelic_effect_orientation_unsupported`, `native_multiallelic_eaf_swap_unsupported` | The evidence does not support an effect-allele orientation or a native EAF swap at a multiallelic site, respectively. |
| `04 eaf_harmonisation` | `af_discordant` | The final aligned frequency difference exceeds the tolerance and the applicable `strand.af_discordance_action` or `strand.palindromic_af_discordance_action` is `reject`. |
| `04 eaf_harmonisation` | `eaf_out_of_range` | The EAF is non-finite or outside 0–1 and `eaf.out_of_range` is `reject`. |
| `04 eaf_harmonisation` | `eaf_degenerate` | The EAF equals 0 or 1 and `eaf.degenerate` is `reject`. |
| `04 eaf_harmonisation` | `palindromic_excluded_by_user` | The enabled filter removes the palindromic SNP at the selected cutoff. The rejection detail records the cutoff and working EAF and its source. |

See the [validation and policy reference](policies.md) for all available
actions and their defaults.

#### Chromosome step 5 — Calculate sample size

Case-control studies use
cases and controls to calculate
`Neff = 4 / (1/Ncase + 1/Ncontrol)`. Quantitative studies use total analyzed
N and cannot enter the case-control formula. The whole-study missing-value
plan is applied consistently.

#### Chromosome step 6 — Recover BETA or SE from Z when needed

Supplied BETA
and SE are kept. Missing values may be reconstructed from Z, EAF, and Neff
when scientifically possible. For Z-only reconstruction, EAF must be inside
`(0,1)`, the effective-variance proxy `2*EAF*(1-EAF)*Neff` must meet its
configured floor, and the full denominator must be finite and positive.
When this calculation requires EAF, a missing value or an EAF of 0 or 1 can
trigger rejection as `eaf_null` or `eaf_degenerate`, respectively.
See the decision table below.

#### Chromosome step 7 — Harmonise P values

Apply the study-wide P-value
representation and leave one canonical raw p-value column named by
`pvalue.output_column` (packaged default `PVAL`). Count missing, invalid,
corrected, or exactly zero values. Before conversion it records whether each
source value is missing, non-finite, or negative. After either representation
has produced the canonical raw P value, one shared gate rejects genuine
missing values as `pval_null` and applies `pvalue.out_of_range` to invalid
values. A negative `-log10(p)` value is masked during conversion and can
never become `p=1`. The exact source token and natural-log
probability are retained privately, so positive raw values below Float64
and large valid negative-log10 values are not collapsed to a configured
floor. No canonical negative-log10 column is created here: the GWAS-to-VCF
adapter consumes raw P text and creates FORMAT/LP only while writing the
final VCF.

#### Chromosome step 8 — Derive a still-missing SE

If SE was neither supplied
nor recovered from Z, derive it from BETA and P using the configured tail
assumption. The inverse normal calculation uses `ln(P)` with
`scipy.special.ndtri_exp`, so probabilities below Float64 retain their
correct Z and SE. The packaged GWAS default is two-sided. A literal reported
`p = 0` without SE or usable Z fails by default because zero is
underflow/censoring, not an exact probability.

#### Chromosome step 9 — Produce the final Z score

Keep a supplied Z. For missing values, calculate `Z = BETA / SE` only where BETA and SE are finite and
`SE > 0`. There is no configurable SE cutoff. A finite negative BETA is valid,
and a valid zero BETA gives `Z = 0`. Unusable calculation inputs leave Z empty;
a non-finite calculated Z is handled by the existing Z-validity gate in the
next step. Partial backfill requires a finite quotient. Malformed supplied Z
still follows Z validation. Step 9 records the recovery count and removes
no row. Recovered values do not count as independent BETA/SE–Z checks.

#### Chromosome step 10 — Check statistical agreement

Apply the six
basic SE, BETA, and Z checks; handle SE-from-clipped-p-value provenance;
check `Z ≈ BETA / SE`; compare Z with the harmonised P value under the
two-sided normal model, using the configured tolerance; and apply the
per-chromosome rejection-fraction guard. The Z–P check is skipped for a
one-sided setting because the source tail direction is unspecified.
The shipped settings warn when this
step alone removes more than 20% of the variants that entered it and fail
the chromosome when it removes more than 95%. Rejections from other steps
are not included in either fraction.

#### Chromosome step 11 — Obtain INFO

Use internal INFO first, otherwise
external allele-matched INFO, otherwise the explicitly requested fixed INFO.
The default row policies keep missing INFO as missing and preserve finite
out-of-range scores with a warning. Standard-INFO rounding overshoot within the
configured tolerance is still rescaled. A fixed value is
clearly logged as user-assigned rather than measured. External values receive
an unused destination; QC records their source file and source column, the
resolved study destination, and the actual matching counts.

#### Chromosome step 12 — Complete variant identifiers

Preserve and
normalize a supplied study ID. Fill missing IDs with a deterministic
chromosome-position-allele ID. If no ID is selected, create an unused output
column and update only the ID mapping, preserving every original field.
Record the destination and generated, filled, rewritten and remaining-missing
counts. A selected ID header that is absent fails rather than triggering
generation. dbSNP IDs are assigned later by exact CHROM, POS, REF, and ALT matching.

#### Chromosome step 13 — Check required output fields

Confirm that every
required column exists and that required row values are present. A completely
absent required column fails rather than being skipped. Under the default
EAF policy, a variant with missing EAF can proceed to VCF export. Set
`eaf.missing_action: reject` to exclude it as `final_missing_eaf`. Other
required fields follow `final_check.on_missing`.

Before export, PostGWAS verifies:

```text
rows read − rows rejected = rows ready for export
```

An imbalance stops the chromosome because a row was lost or counted twice.

#### Chromosome step 14 — Export adapter input

Write the harmonised table,
JSON column mapping, counts, and summaries required by GWAS-to-VCF. The
final TSV column, `strand_action`, records the Step 04 action for each
exported row, including rows carried forward for REF matching. The positional
JSON mapping omits this audit column, so GWAS-to-VCF reads the TSV without
using `strand_action`.

#### Chromosome step 15 — GWAS-to-VCF conversion

Run the bundled GWAS-to-VCF adapter (`gwas2vcf`) in the resolved input build.

1. The adapter starts with the exported other allele as REF and the exported
   effect allele as ALT. It reads as many reference bases as the length of the
   proposed REF, starting at the variant position.
2. If REF matches the FASTA, the adapter keeps the assignment. If REF
   mismatches, it swaps the alleles and tries again. A successful swap negates
   BETA and any supplied Z, changes EAF to `1 − EAF` when available, and keeps
   SE and P. A first match ends the search.
3. If neither assignment matches, the adapter skips the row. A FASTA access
   failure stops conversion and is reported separately.
4. The adapter normalizes records when both alleles contain more than one
   base, then writes the chromosome VCF.
5. PostGWAS requires the VCF and index and checks that the indexed record count
   equals the number of rows exported in Step 14. Any difference stops
   chromosome processing before Step 16. The adapter transcript and
   chromosome log record the conversion and its counts.

For example, if the FASTA starts with `CT` and the exported alleles are
`EA=CT` and `OA=C`, the adapter accepts `REF=C, ALT=CT`. The proposed
`REF=C` matches the first base. A proposed `REF=CT` would span that base and
the next one, but the adapter has already accepted the first assignment.

#### Chromosome step 16 — Normalize, annotate, and lift over

bcftools:

1. normalizes against the input-build FASTA and splits multiallelic records;
2. removes exact duplicate records and clears temporary record IDs;
3. adds dbSNP IDs using exact allele matching and fills remaining IDs with
   the configured coordinate-allele form;
4. adds configured population AF fields using exact allele matching;
5. adds per-record consequence annotations with `bcftools csq --local-csq`;
6. reads the annotated VCF header and validates the configured study AF,
   ES, and EZ fields plus the population AF fields discovered from the
   annotation columns;
7. lifts records to the opposite build while explicitly correcting every
   validated ALT-dependent frequency and signed-effect field;
8. counts swapped and reference-added records, then either excludes them
   under `--liftover-swap exclude` or retains them by default under `keep`; and
9. normalizes and splits target-build records, globally sorts them, removes
   exact duplicates, then compresses, indexes, and counts the final VCF.

With `--no-consequence-annotation`, Step 16 uses the indexed reference-frequency
VCF as its source for merge and any requested liftover. With `--no-liftover` or
when the selected output build matches the input, Step 16 ends after preparing
the source VCF. `--output-builds` selects which build merges are delivered.
A target-only run keeps the source merge temporarily for source-build QC.
Only the indexed input-build VCF is merged and published. Liftover counts
are not applicable.

Non-lifted records are saved when liftover runs. Plugin rejections follow the configured
warning/failure thresholds. Policy exclusions, normalization changes, and
duplicates are reported separately, and a required target VCF with zero
surviving variants always fails.

GWAS-VCF study samples hold association statistics, without individual
genotypes or phase. Consequence annotation therefore uses the fixed
`--local-csq` mode: each record is evaluated separately, without inferring
`GT`, phase, or joint haplotypes. `-s -` alone changes sample handling but
does not select local prediction; see the
[bcftools CSQ manual](https://samtools.github.io/bcftools/bcftools.html#csq)
and [sample-handling implementation](https://github.com/samtools/bcftools/blob/1.23/csq.c#L681-L696).
The [primary methods paper](https://doi.org/10.1093/bioinformatics/btx100)
explains why known phase can change the combined consequence of nearby
variants. These per-record GWAS annotations cannot establish that combined
effect. This mode is a scientific requirement, not a selectable policy.

### A simple allele-swapping example

Assume one input row contains:

| Field | Study value |
|---|---:|
| Effect allele | A |
| Other allele | G |
| OR | 1.50 |
| EAF | 0.70 |

The chromosome reference says `REF=A` and `ALT=G`. The study effect allele is
therefore the reference allele, but PostGWAS writes the association relative to
ALT. This is a `forward_swapped` variant.

The ordered transformations are:

1. Convert OR before swapping: `ln(1.50) = +0.405`.
2. Set effect allele to G and other allele to A.
3. Negate the effect: `BETA = −0.405`.
4. Invert the frequency: `EAF = 1 − 0.70 = 0.30`.
5. Negate a supplied Z score. Keep a log-odds SE unchanged.

The direction changed because the reported allele changed. The biological
association did not change.

### Possible allele-orientation results

| Result | What PostGWAS does |
|---|---|
| Forward | Keep the direction. |
| Forward swapped | Swap alleles; negate BETA/Z; use `1 − EAF` when the native two-allele contrast is supported, or obtain EAF for the aligned allele from the approved external source. |
| Reverse complement | Complement alleles; keep the effect direction. |
| Reverse complement swapped | Complement and swap; negate BETA/Z; use `1 − EAF` when the native two-allele contrast is supported, or obtain EAF for the aligned allele from the approved external source. |
| Palindromic resolved by consensus | Use strong full-study non-palindromic strand consensus when the available evidence agrees or the conflict policy explicitly selects consensus. |
| Palindromic resolved by internal EAF | With no strong consensus, require study and reference AF outside the configured ambiguity interval plus one candidate passing the configured maximum-difference and error-margin rules. |
| Palindromic consensus/frequency conflict | Forward as reported by default, reject, or apply the study-wide consensus using `--strand-palindromic-conflict-action`. |
| Palindromic orientation unavailable | Reject or fail because automatic mode has neither strong consensus nor usable internal study EAF. |
| Palindromic frequency discordant | Reject or fail because both study-EAF candidates exceed the configured reference-AF difference. |
| Palindromic ambiguous | Reject or fail because near-half or non-unique internal study-EAF evidence leaves no safe orientation. |
| Reference-aligned palindrome | Check the direct and swapped allele orders on the declared strand. Apply the unmatched policy when the panel has no compatible pair. |
| External palindromic EAF aligned | Use the external mapping's declared ALT AF after upstream orientation; do not change study beta, Z, or `strand_action`. |
| Reference ambiguous | Forward eligible non-palindromic rows to GWAS-to-VCF by default. Use `reject` to exclude them or `fail` to stop the chromosome. |
| Reference unmatched | Forward eligible rows to GWAS-to-VCF by default. Orientation-panel AF is unavailable. Use `reject` to exclude them or `fail` to stop the chromosome. |
| Unmatched palindrome without strong consensus | Reject or fail as orientation unavailable; `retain` never guesses its study effect direction from FASTA alone. |

### How missing effect statistics are completed

| Values available after effect conversion | Action |
|---|---|
| BETA and a complete SE column | Keep both. Z is kept if supplied, otherwise calculated later. |
| BETA and a partially missing SE column | Preserve every finite SE; for null or non-finite cells require BETA and signed Z to agree in direction, calculate positive `SE = abs(BETA / Z)`, then use BETA and P as the configured fallback. |
| BETA and Z, but no SE | Require BETA and signed Z to agree in direction, then calculate positive `SE = abs(BETA / Z)`. Opposite signs, or zero BETA with non-zero Z, are rejected by default as `beta_z_sign_discordant`. |
| Z and SE, but no BETA | Calculate `BETA = Z × SE`. |
| Z only | Validate EAF, the configured effective-variance floor, and the finite positive denominator; then estimate standardized BETA and SE using Z, EAF, and Neff. |
| BETA and P, but no SE or Z | Derive SE from BETA and P, then calculate Z. |
| Neither BETA nor Z | Fail because an effect cannot be reconstructed. |

The Z-only calculation produces a standardized effect estimate. It depends on
correct EAF and sample-size assumptions. EAF from a population reference rather
than the measured study sample may make the approximation less accurate. The
default proxy floor is `2*EAF*(1-EAF)*Neff >= 1`; it is a configurable
reconstruction safeguard, not an exact minor-allele-count definition or a
general filter applied to supplied GWAS effects.

Null cells inside an otherwise supplied SE column are first recovered exactly
from sign-consistent BETA and a usable signed Z score. Dataset step 07 checks
that relationship once across the complete study before chromosome fan-out.
Only comparable missing-SE rows enter the denominator, so missing or unusable
statistics and populated study SE cells cannot hide systematic discordance.
The packaged `effect_from_z.max_beta_z_sign_mismatch_fraction: 0.01` allows an
exactly 1% discordant fraction to proceed to row rejection; a strictly larger
fraction stops the dataset before chromosome processing and reports the count,
fraction, columns and configured limit on screen and in the canonical log.

At or below that limit, the packaged
`effect_from_z.beta_z_sign_mismatch: reject` removes and records each row for
which no positive SE can satisfy both supplied statistics. The reject reason is
`beta_z_sign_discordant`, and per-chromosome screen summaries report the count.
The explicit `fail` action remains stricter and stops on any discordant row.
This check applies where SE is null or non-finite and preserves every finite
study SE. The packaged
`pvalue.derive_partial_missing_se: true` then applies the configured normal-tail
calculation to eligible cells still unresolved. Both steps preserve finite
study and Z-derived SEs. Setting the policy to `false` disables only the
p-based fallback and leaves unresolved cells for
`validation.se_invalid`. Literal input `p=0` remains governed separately by
`pvalue.zero_missing_se` for any retained zero-P row with absent or null SE. An unresolved non-finite SE follows effect-statistics validation.
Literal raw zeros are handled in the preceding P-value step according to
`pvalue.zero_action`. [Reported zero P configuration](../../modules/harmonisation/configuration.md#reported-raw-p--0)

In `recover` mode, `zero_p_unsupported_magnitude` means the agreement checks
passed, but the candidate export LP exceeds the largest LP validated by agreeing
original positive P values for the applicable band and statistic source. `zero_p_test_unsupported`
means the configured test is unsupported by the two-sided recovery procedure.
These reasons are distinct from too few comparable pairs, low agreement, and
row-specific problems such as missing or conflicting statistics.

## Stage 4 — Handle chromosome failures and reconcile rows

**In:** the per-chromosome results, complete or failed.
**Out:** a decided dataset status and one combined rejection file whose row count
is proven against the input.

1. **Retry failed chromosomes.** Keep completed results and retry failed
   chromosomes within the configured limit. Respect cleanup and
   no-progress retry policies.
2. **Decide whether the merge can proceed.** A remaining failure stops
   the dataset by default. When partial output is explicitly enabled and
   at least one chromosome completed, merge the completed chromosomes and
   record `PARTIAL`.
3. **Combine rejection evidence.** When requested, stream the input and
   chromosome rejection shards into one file and write counts by reason
   and chromosome. Failure to publish required evidence stops finalization.
4. **Reconcile rows.** With rejection accounting enabled, verify that
   parsed rows equal recorded rejects, exported chromosome rows, and any
   surviving rows left unprocessed by failed chromosomes. An `OK` dataset
   has no unprocessed rows. A failed chromosome's unprocessed rows have
   no variant-level rejection reason.
5. **Finalize frequency provenance.** Use the recorded study approval and
   completed chromosome results. Incomplete coverage cannot establish final
   EAF adoption.

## Stage 5 — Merge chromosome results and run final QC

**In:** the per-chromosome VCFs.
**Out:** the merged GWAS-VCFs that downstream modules consume, with QC evidence
and a final status.

These five steps run once after chromosome processing.

#### Post-merge step 1 — Merge chromosome VCFs

Validate every expected VCF
and index, create a missing index when possible, and concatenate required
input-build, target-build, and raw adapter groups. Missing inputs, invalid
files, failed merges, or missing indexes count as failures. Merges are
retried, and required merge failure stops the dataset by default. Validated
inputs are ordered by `chromosome.allowed_after_split` before concatenation;
build grouping comes from the resolved build pair and configured output
layout, never from build-like text in the dataset ID. In the same streaming
merge command, PostGWAS adds and verifies the initial `postgwas_*` VCF
provenance: input and output directories, exact resource paths, source and
output builds, strand/EAF/INFO sources, effect/SE/Z/P transformations,
sample-size derivation, VCF fields, and the VCF creation timestamp. This
metadata reuses already resolved decisions and adds no variant scan.
Population-frequency similarity and QC-assessment fields are not known yet at
this point; they are added separately once those later steps complete
(post-merge step 5).

#### Post-merge step 2 — Compare population frequencies

Query the unfiltered, annotated,
concatenated input-build VCF once — the same merged VCF step 1 produced, not
the separate raw GWAS-to-VCF adapter intermediate. For each configured population,
report missingness, Pearson correlation, mean absolute AF difference, and
mean absolute difference after `1-AF`. A sufficiently strong negative
correlation plus a close and materially improved inverted error is reported
as `frequency_inversion_suspected` and fails the dataset instead of being
reduced to an ordinary inconclusive population result.
Report the closest population and warn when it conflicts with the selected
population or an external EAF/INFO filename token.

#### Post-merge step 3 — Combine side files and clean up

Merge adapter
summaries and mappings for exactly the chromosomes recorded as completed,
archive adapter inputs, compress configured outputs, and remove only
intermediates whose required result was successfully created. Each
chromosome summary is checked against the canonical adapter-audit schema,
successful export status, and the independently reconciled chromosome row
count. The dataset summary is then written atomically with one header. It is
not reopened and rewritten during QC preparation, so a failed final write
cannot truncate the previous validated audit.

When an adapter archive from an earlier run shares a filename with a
current input, PostGWAS reports the collision and builds a new archive from
the current TSV. It checks that the new archive decompresses to the same
bytes, then replaces the old file and removes the uncompressed TSV. This
uses temporary space for one chromosome archive at a time and does not
prompt for overwrite confirmation.

#### Post-merge step 4 — QC assessment

One extraction calculates
metrics from the same unfiltered, annotated input-build VCF and evaluates the
configured P-value, MAF, INFO, AF difference, variant-type, palindromic,
and MHC checks that are active. Study and reference AF have separate
missing-value actions. It reports **all input variants** and **variants
passing all checks**. One variant can fail several checks, and it is counted
once in the overall failing total. The delivered VCF retains these variants.

#### Post-merge step 5 — Finish the dataset

Validate all required merged
VCFs, indexes, chromosome status, and merge status. Write detailed QC, the
final QC and dataset outcome, combined log, elapsed time, output paths,
and terminal manifest status. Before any cleanup, PostGWAS groups the final
PostGWAS header into each of the two build-specific VCFs — adding the
QC-assessment pass counts, population-frequency similarity metrics, and
input/adapter/VCF row counts beside the initial provenance written at merge
time — then reindexes both files and validates the regrouped header and
record count before replacing the originals. For an `OK` run, remove the raw merged GWAS-to-VCF adapter
VCF and its exact index by default; `--keep_gwas2vcf_intermediate` or
`vcf.keep_gwas2vcf_intermediate: true` retains and returns it. The two
annotated build-specific VCFs are never affected. If finalization stops
before this successful cleanup boundary, the intermediate can remain for
diagnosis. Only here does the manifest receive its ISO-8601 `completed_at`
value; the earlier VCF header timestamp is explicitly the VCF creation time.

In the final QC display:

- ✅ means the summarized requirement passed;
- ⚠️ means the section contains something the user should inspect; and
- ❌ means a required operation failed.

The outcome reports input rows, parsed rows, rows exported for conversion,
and merged VCF records separately. Overall QC percentages are relative to
all assessed variants in the VCF. If the VCF includes non-SNPs, a separate SNP-only
line shows the percentages among SNPs.

The allele-frequency section ranks reference populations by Pearson correlation
using the records with complete AF values across the panels being ranked. It
also shows the configured QC reference and its agreement rate. That rate is the
percentage of comparable study/reference AF pairs whose absolute difference
is at or below the reported cutoff. A reference can have discordant or missing
AF values even when the dataset completes successfully.

## Stage 6 — Optional input-to-VCF validation

**In:** the original input table and the merged VCF in the same build.
**Out:** a concordance verdict and per-category difference reports.

Enable this stage with `postgwas harmonisation --validate` or
`modules.harmonisation.concordance_validation.enabled: true`. It runs after
the required VCFs and QC are complete.

1. Select the merged VCF in the inferred input build.
2. Stage the original input, duplicate evidence, and VCF values.
   Apply the same resolved explicit chromosome exclusion to the original input;
   excluded X rows are outside concordance comparison and its reference scope.
3. Confirm that the VCF header build agrees with the inferred input build.
4. Prepare an optional external EAF source. A single all-chromosome file is
   staged once. A path containing `{chromosome}` is resolved with the confirmed
   build and read only for the chromosome currently being compared.
5. Compare one chromosome partition at a time to limit memory.
6. Report SNP, indel, and other-variant matching separately. SNP orientation can
   consider direct, swapped, complement, and complement-swapped alleles. For all
   sequence alleles, the comparison key removes shared trailing and leading VCF
   padding while preserving the original values. This proves equivalence across
   minimal padding differences but does not use a FASTA or claim equivalence for
   repeat-shifted indels that require left-alignment.
7. Compare effect, allele frequency, and Z in the VCF ALT orientation. Also
   compare SE and P using the configured tolerances. Frequency comparison
   follows the recorded frequency source. Palindromic comparisons use
   resolved orientation evidence when available.
8. Report unmatched variants separately. Same-position diagnostics compare
   only variants still unmatched on both sides.
9. Write summary, mismatch, input-only, VCF-only, duplicate-VCF,
   same-position, and optional all-match reports. Record the result in the
   manifest.

During a harmonisation run, concordance findings are report-only. A recorded
mismatch does not change the harmonisation outcome. If the comparison cannot
complete, the CLI records `CONCORDANCE_FAILED` and preserves existing VCFs.

The same comparison can be run later against an existing merged VCF with
`postgwas --validate`. See the
[Validation Reference](../reference/validation.md).

## Stage 7 — Finalize the multi-dataset run summary

**In:** the outcome of every dataset in the sample sheet.
**Out:** one auditable row per dataset in the run summary CSV.

After each dataset finishes, fails, or is interrupted, PostGWAS updates that
dataset's row in
`<output>/run_metadata/harmonisation_run_report.csv`. Its columns follow the
analysis order: dataset identity/status, initial input and ready-row SNP versus
indel/other counts, build inference, study-wide decisions, chromosome evidence,
dataset-wide parsed/rejected/exported/unprocessed accounting, population
comparison, final VCF/QC, and output provenance. A successful row records the
resolved and detected genome build, effect type, P-value type, final frequency
type, population result, key variant counts, and the final manifest. Failed or
partial rows retain the evidence that was available before failure, including
the count of rows explicitly unprocessed because a chromosome failed, and
include an actionable failure reason, recorded failure stage and dataset log
where available; datasets not reached after an interruption remain `NOT_RUN`.

For strand orientation, PostGWAS sums the already-recorded chromosome counters
for completed chromosomes only. It also writes expected, completed, and
summarized chromosome counts and checks:

```text
evaluated variants = retained variants + strand-stage removals
matched variants = forward + forward-swapped
                   + reverse-complement + reverse-complement-swapped
retained variants = matched variants
                   + unmatched variants retained by policy
                   + ambiguous variants forwarded by policy
                   + palindromic conflicts forwarded as listed
```

The terminal summary, dataset log, and HTML reports distinguish variants
matched to the orientation panel in Step 04 from rows retained for conversion.
A panel match requires the study alleles to align to the panel REF and ALT at
the same position. The original study effect allele matches ALT in the two
non-swapped outcomes and REF in the two swapped outcomes. These counts use the
matched variants as their denominator. The study EAF check uses its own set of
comparable non-palindromic SNPs.

The CSV is marked `partial`, `mixed`, or `inconsistent` when chromosome
coverage, status, or arithmetic does not support a complete result. No summary
statistics or VCF is rescanned. After all selected datasets have been handled,
the terminal shows the CSV location and the numbers that are OK, partial,
failed, or not finished, followed by the named unsuccessful datasets and their
recorded reasons and available logs.

A failed or partial dataset prevents a successful batch exit and a completed
batch checkpoint. Valid outputs from completed datasets remain available.

## What can happen to one input row?

| Final outcome | Meaning | Where to look |
|---|---|---|
| Retained unchanged | The row was already usable and correctly oriented. | Chromosome log and final VCF. |
| Retained after correction | OR conversion, a validated allele swap (including its required `1-EAF` update for a supported two-allele contrast — at a multiallelic site the complement is the combined frequency of every other allele), or statistic derivation was applied and counted. A suspected non-effect-frequency column is never corrected automatically. | Chromosome log and final VCF. |
| User-excluded chromosome | `--exclude-chr-x` or YAML `chromosome.exclude_x: true` excluded canonical X before scientific QC. Original values remain traceable. | Dataset rejected-variant file, `chromosome_excluded_by_user` reason, exclusion counts. |
| User-excluded region | `--remove-mhc` excluded a validated position inside the configured input-build interval in Dataset Step 03. | Dataset rejected-variant file, `region_excluded_by_user` reason, interval and exclusion counts. |
| Rejected during harmonisation | An explicit policy removed the row. Original input values and the reason are preserved. | Dataset rejected-variant file and reason report. |
| Unprocessed after chromosome failure | No variant-level rule rejected the row, but its chromosome did not complete. This outcome is permitted only for an explicitly allowed partial dataset. | Dataset manifest reconciliation ledger and run summary. |
| Adapter accounting failure | One or more exported rows were not emitted; the chromosome fails instead of silently continuing. | Adapter transcript and chromosome log. |
| Not lifted | The input-build record exists, but no target-build record was produced. | Non-lifted VCF and liftover counts. |
| Dataset failed | Continuing would be incomplete or scientifically unsafe, or required output/provenance could not be validated. | Dataset log and run manifest. |

## What should the user check before downstream analysis?

1. Check the harmonisation status and which chromosomes completed.
2. Genome build and strand evidence are convincing.
3. Effect type, SE scale, P-value type, and final EAF/MAF decisions are correct.
4. Rejection counts and reasons are acceptable.
5. Input, exported, adapter, and final VCF counts are understood.
6. Required VCFs and indexes are present and liftover retention is acceptable.
7. Reference-AF concordance and closest-population results are sensible.
8. QC results and variant counts are acceptable for the intended downstream method.
9. Review the concordance verdict and reported differences if validation was enabled.

## Related pages

- [Run Harmonisation](run-harmonisation.md) — what the command is for and how to run
  it.
- [Harmonisation Sample Sheet](sample-sheet.md) — how to declare your study's
  columns.
- [Harmonisation Outputs and QC](outputs-and-qc.md) — where every file described
  above is written.
- [Harmonisation Configuration](../../modules/harmonisation/configuration.md) —
  the policies and thresholds controlling these decisions.
