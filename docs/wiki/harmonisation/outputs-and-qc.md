# Harmonisation Outputs and QC

Harmonisation turns one study's raw summary statistics into build-specific
GWAS-VCFs, together with the reports, logs, and QC evidence needed to judge
whether those VCFs are fit for downstream analysis — meta-analysis, LDSC,
fine-mapping, or any other GWAS-VCF-based tool. This page describes the
primary outputs, reports, and QC evidence, what each contains, and how the
figures in them are computed, so that a result can be audited rather than
taken on faith.

For dataset `<dataset>`, the canonical dataset root is
`<output>/<dataset>/harmonisation/`. Names below are the current packaged
output-layout patterns; a changed canonical YAML changes the resolved paths.
This layout applies to new runs; PostGWAS does not relocate results created by
older versions.

Start with the [glance table](#outputs-at-a-glance) below for a one-line map
of what each output is and where to look. The sections that follow are
ordered the way a user actually needs them: first the files a run exists to
produce (VCFs, HTML reports, the run-level summary), then the evidence a run
records as it processes a study (input completeness, study-wide decisions,
the screen transcript), then the detailed accounting behind every exclusion
and QC call, and finally logs, provenance, and a closing checklist for what
to review before using the output.

## On this page

- [Outputs at a glance](#outputs-at-a-glance)
- [Primary VCFs](#primary-vcfs)
  - [PostGWAS VCF metadata](#postgwas-vcf-metadata)
  - [Consequence annotations](#consequence-annotations)
- [HTML reports](#html-reports)
  - [Standalone dataset report](#standalone-dataset-report)
  - [Run-level report](#run-level-report)
- [Run-level dataset summary](#run-level-dataset-summary)
- [Input completeness and numeric conversion](#input-completeness-and-numeric-conversion)
- [Study-wide decisions and inference notices](#study-wide-decisions-and-inference-notices)
- [Screen report](#screen-report)
- [Rejections and duplicate evidence](#rejections-and-duplicate-evidence)
- [QC summaries](#qc-summaries)
- [Frequency QC](#frequency-qc)
- [Optional concordance validation](#optional-concordance-validation)
  - [What gets compared](#what-gets-compared)
  - [Palindromic SNPs in concordance](#palindromic-snps-in-concordance)
  - [EAF replacement in concordance](#eaf-replacement-in-concordance)
  - [AF and metadata provenance](#af-and-metadata-provenance)
- [Logs and provenance](#logs-and-provenance)
- [What to review before downstream use](#what-to-review-before-downstream-use)
- [Related pages](#related-pages)

## Outputs at a glance

| Output | What to look for |
| --- | --- |
| [Primary VCFs and indexes](#primary-vcfs) | The GRCh37 and GRCh38 GWAS-VCFs and their indexes. Use the build that matches your downstream references. |
| [Dataset HTML and screen reports](#html-reports) | Input checks, study-wide decisions, chromosome coverage, and findings for one dataset. The saved screen report preserves the terminal transcript. |
| [Run-level CSV and HTML](#run-level-dataset-summary) | One row per selected dataset under `<output>/run_metadata/`, including datasets that failed or were never started. |
| [Rejections and duplicates](#rejections-and-duplicate-evidence) | Excluded rows, rejected counts by processing step, and the classification of duplicate groups. |
| [VCF QC assessment](#qc-summaries) | Measured values, rule flags, and counts for the input-build VCF. Flagged variants remain in the delivered VCF. |
| [Optional concordance](#optional-concordance-validation) | Direct comparison of the original summary statistics with the final input-build VCF when `--validate` is used. |
| [Logs and provenance](#logs-and-provenance) | Resolved configuration, commands, manifest, chromosome logs, and adapter input evidence. |

## Primary VCFs

`--output-builds` controls which indexed build-specific GWAS-VCFs are delivered.
Both are selected by default. Target-only runs keep the source merge
as a QC intermediate until successful finalisation. Liftover rejections remain
separate audit artifacts.

The combined HTML opens with the dataset outcomes and P-value tables. The detailed
report follows three parts in order:

1. Summary-statistics processing, from reading the input through export to GWAS-to-VCF.
2. VCF production and record accounting, with separate counts for rows not emitted by GWAS-to-VCF, source normalisation removals, and liftover rejections. The same table shows annotation, liftover and delivered VCF counts. A linked
liftover rejection count opens the matching source-build VCF records and offers
CSV and TSV downloads. When exact normalisation removals
reconcile with the saved counts, select the count to see the VCF records and
download the matching CSV or TSV. Each exact duplicate group shows the retained
representative and the removed records. The summary count includes removed
records only.
3. Final VCF quality control on the recorded assessment build.

The final QC section begins with assessed, passing and excluded record counts.
The exclusion popup previews the records and provides a complete CSV containing
the QC input fields and all failed rules per row. Rules and cutoffs come from the
resolved QC configuration. These exclusions describe the assessed subset.

The combined HTML's P-value, removal, liftover and final QC drill-downs are
published in one data folder alongside the report, named after the report file.
The source evidence path is set by `modules.harmonisation.output_layout.final_vcf_qc_failures`.
`modules.qc_summary.table.evidence_batch_rows` controls the export batch size.


The Imputation quality table shows missing INFO before and after range handling,
rounding adjustments, and retained, nullified, and removed records on separate rows.

The Standard error table brings together SE recovery and the final SE validity checks.
The effect estimates and P-value consistency table shows BETA and Z checks and
agreement across statistics.

Chromosome screen summaries use separate labelled sections in processing order:
effect-scale conversion, strand/allele alignment and EAF, sample size, effect
inputs, p-values, SE, Z, effect QC, INFO, identifiers and final completeness.
Stage 04 gives effect allele frequency, allele alignment and palindromic SNPs
separate tables. Variant-type counts require evidence recorded at the same QC step.
Archived runs may only have totals across variant types. The allele alignment table
includes a short explanation and an alignment-reference row with the recorded panel,
build and chromosome filename pattern.
Input field checks records the selected study EAF and INFO sources, including a
fixed INFO value when used. File-join diagnostics belong in the audit. The QC
tables summarise the assigned study values. Post-alignment EAF coverage uses
rows leaving the alignment step.

The variant flow table starts with summary-statistics rows read, then lists input
exclusions and recorded removals in chromosome processing order. It finishes
with conversion input counts by variant type and the total sent to GWAS-to-VCF.
The removal-reasons detail shows every recorded reason with a nonzero count in at
least one dataset. Each rejected row is counted under its recorded reason.
Select a linked nonzero removal count to open the matching rejected rows and
download their CSV or TSV with the recorded input fields and rejection reason, step
and detail. A link is shown when saved rejection evidence reconciles
with the displayed count. The allele alignment and
frequency QC section shows one combined removal total and lists the recorded
reasons and actions. A reference-frequency disagreement kept under a warning
policy is reported as an observation on a retained variant.

The terminal QC summary and HTML reports show whether the optional
`--remove-palindromic` filter was enabled. They show the number of palindromic
SNPs reaching the filter, the resolved MAF cutoff (default `0.4`), and separate
counts for SNPs meeting the cutoff and SNPs with missing working EAF. Outcomes
use `retained / removed`. With the user filter disabled, its removed count is
zero. Earlier orientation and frequency checks have their own outcomes. A
palindromic SNP with unavailable orientation cannot be retained. For a SNP
with resolved orientation and a later frequency disagreement, the configured
action can warn and retain, reject, or stop the chromosome. Subsequent checks
and VCF conversion can still remove retained SNPs.

The VCF section distinguishes variants rejected by liftover from successfully
lifted variants excluded by the configured swap policy. These counts reuse
validated liftover accounting. If detailed metrics are unavailable, the report
says so instead of assigning an unverified removal cause or assuming zero.
Saved screen reports use the same layout; already-running processes retain the
formatter loaded when they started.

After the live post-merge stages, the terminal shows one compact dataset summary.
Input and converter counts come first, followed by the study decisions, removals,
palindromic checks, VCF quality checks, and P-value counts by allele-pair type.
VCF variant types describe the alleles stored at that stage, which can change
during conversion. The detailed population and QC diagnostics remain in the
dataset log and report artifacts. Section colours follow the shared terminal theme.

The command promises two non-empty primary files:

- `<dataset>_GRCh37_merged.vcf.gz`;
- `<dataset>_GRCh38_merged.vcf.gz`.

The raw adapter merge
`<dataset>_gwas2vcf_<input-build>_merged.vcf.gz` is still created and validated
because it is a required merge group. On an `OK` run, PostGWAS deletes it and
its `.tbi` or `.csi` index by default. Supply
`--keep_gwas2vcf_intermediate` to retain and return it as a third output. Failed
or partial finalization can leave the intermediate in place because default
cleanup runs only after post-merge status is `OK`. The build keys come from
`vcf_processing.target_builds`; cleanup uses only the exact configured raw path
and cannot match either final VCF or another dataset.

### PostGWAS VCF metadata

The two final VCFs group their PostGWAS metadata immediately above the
`#CHROM` line. Scientific provenance and any applicable QC settings come
first. The variant counts come last. Each VCF declares its own coordinate
build and records the following dataset-level counts.

- Original input rows and single-nucleotide variant (SNV) rows, plus rows and
  SNV rows submitted to GWAS-to-VCF. Duplicate input rows are counted at the
  stage where they are present.
- Merged VCF records and SNV records for each output build, measured from the
  published dataset outputs.

The input-build VCF also records the selected reference panel and population,
the closest supported population and frequency similarity metrics, and the
active QC rules. Population-frequency coverage gives the count and
share of all VCF records with valid study and reference frequencies for each
population. Reference mismatches give the count above the configured absolute
ALT-allele frequency difference among records comparable to the selected
reference. The QC pass count is the number of variants in the original output
that pass every active QC rule. Files derived by filtering or subsetting the original VCF may inherit
its header metadata, which describes the original output.

Inspect the metadata with `bcftools view --no-version -h FILE.vcf.gz`. The two
primary VCFs are reindexed and checked before publication. Optional concordance
reads the final input-build VCF afterwards.

### Consequence annotations

With `--no-consequence-annotation`, PostGWAS omits `INFO/BCSQ` and records
the skip in the run manifest and VCF provenance.

`INFO/BCSQ` reports per-record consequences from `bcftools csq --local-csq`.
It does not establish joint haplotype effects. Intergenic records can legitimately
have no BCSQ value, as the [bcftools manual](https://samtools.github.io/bcftools/bcftools.html#csq)
explains. An unchanged variant count, readable index, or successful exit alone
does not verify coding annotations. Native regression fixtures check known
coding SNVs and intergenic controls while verifying that association statistics
and study samples survive annotation unchanged; they do not require a BCSQ value
on every record.

The canonical log records `PARAM consequence_annotation` with
`mode=local_per_record`. The YAML-configured VCF header
`postgwas_consequence_annotation` records `local_per_record` on merged annotated
source-build, target-build, and not-lifted outputs. The raw GWAS-to-VCF merge
records `not_applied` because consequence annotation has not been run on it.

## HTML reports

Every selected sample has a standalone report at
`<output>/<dataset>/harmonisation/<dataset>_harmonisation_report.html`, and
`<output>/run_metadata/` has one combined report covering every selected
sample in the run. Both reuse the same saved manifest, chromosome-stage and
QC metrics: they do not scan raw summary statistics or VCFs again, rerun
scientific tests, or alter any variant. Display percentages use the named
recorded denominator; tiny nonzero fractions are not rounded to zero or
complete coverage. Each aggregated chromosome metric retains its own
coverage. Sample-size ranges use extrema, never averaged chromosome medians.
Target liftover totals are explicitly labelled chromosome-stage totals rather
than new merged-VCF measurements.

Checks that were unnecessary or not reached remain visible rather than being
silently omitted. Missing evidence is labelled as not recorded, not applicable,
or not requested when that distinction is supported; it is never converted to
a zero count or an invented pass. Per-chromosome details retain the recorded
stage metrics so supplied statistics, derived values, corrections, exclusions
and retained warnings can be distinguished. Coverage is important for partial
runs: totals from completed chromosomes must not be read as whole-study totals
when other chromosomes did not finish.

Genome-build labels distinguish source-build from target-build VCFs. A
successfully lifted variant excluded by a policy is not the same as a variant
that failed liftover. Likewise, a retained reference-frequency disagreement is
not a changed frequency. Strand and EAF removals are not additional independent
totals to sum when one includes the other.

### Standalone dataset report

The opening outcome compares total records, SNPs and indels in the original
summary statistics, the records sent to GWAS-to-VCF, and each output VCF file.
The significance table compares genome-wide, suggestive, and nominal counts
for all records, SNPs and indels across those stages and the QC-passed subset
of the assessed VCF.
It also shows the assessed build, the genome-wide
P-value reporting cutoff, and QC pass counts for SNPs, palindromic SNPs, and
indels split by direction. Insertions and deletions use the VCF ALT length
relative to REF. Palindromic SNPs are included in the SNP total. The two checks
with the most failures show both total failures and records failing only that
check. The palindromic SNP breakdown reports failures and unique failures for
each active QC rule, plus the number failing one or multiple rules. The
detailed audit preserves the complete criteria and evidence.

It follows the analysis from input validation to final outputs. Use the opening
findings for a quick review, the section navigation to follow a question, and
expandable evidence for the underlying counts and settings. A processing status
of `OK` means the required operation completed; it does not mean every variant
passed every QC rule or that all warnings can be ignored.

The combined HTML report opens with paired SNP and indel rows for each
dataset, followed by P-value counts by stage. The table uses one column per
stage and separate rows for the configured genome-wide and suggestive cutoffs.
The adjacent-stage loss table includes the configured genome-wide, suggestive,
and nominal cutoffs. It compares full allele keys within the assessed build
and validates each stage against its saved cutoff totals. A confirmed loss
requires a matched downstream record that no longer qualifies or matching
recorded rejection evidence. Unmatched keys and ambiguous duplicate groups
are labelled unresolved. Linked cells offer a complete CSV and an HTML preview.
During a batch run the combined report shows the current dataset outcomes. Variant
detail tables are generated when the batch finishes or an interruption is recorded.
A short note below the table lists the active VCF QC conditions and assessed build.
The combined HTML opens with dataset outcomes and P-value counts. Use the links
at the top or select a section heading to expand the detailed chapters.
The population review shows the optional study-population declaration, the configured
orientation and comparison populations, and the closest reference population.
Select the closest population to see the Pearson correlations, shared variant count,
and recorded orientation and comparison reference filenames.
The pre-VCF section compares input sources, inferred builds and supporting reference evidence, study-wide
decisions, and chromosome checks across datasets. Each processing table
includes the statistical or frequency evidence relevant to its step. VCF QC and
output files are grouped across datasets on the same page.

The standalone report uses this section order:
**Dataset outcome and outputs**, **Study preparation**, **Genome build and
strand**, **Effect size**, **Standard error**, **P-value**, **INFO score**,
**Allele frequency**, and **VCF quality control**. Each table describes the
selected dataset. When recorded, the outcome includes build-specific VCF and
index links and the findings that need attention. QC pass counts apply to the
build that was assessed.

Dataset-specific detail sits beside the relevant section. Expand **Study and
run** for timings and chromosome coverage, **Study-wide decisions** for the
recorded interpretation, and **Strand and allele-frequency harmonisation** for
orientation checks and disagreements. The P-value section includes stage counts
and zero-P recovery. Both **Dataset outcomes** and **P-value counts by stage**
show the QC-passed SNP and indel counts for the assessed VCF build, including
the genome-wide, suggestive, and nominal P-value cutoffs. The outcomes table shows
the two highest-ranked eligible reference populations and their Pearson AF
correlations once per dataset. Select a linked genome-wide or suggestive count
to open its variant table. The separate P-value details folder contains the
paged HTML and matching TSV files. Links appear when the saved variant-level
evidence reconciles to the displayed count. The saved QC
assessment supplies these counts when the HTML is regenerated. VCF QC includes
output counts by build, reference-population
similarity and rule-specific QC. Further detail covers
export, liftover, and sample-size handling.

Open **Detailed evidence by processing step** for input mappings, the full
chromosome steps, scheduling and retries, row accounting, merge details,
configuration, and provenance. The outputs table links the standalone
GWAS–VCF comparison report when validation was requested and completed.

**Input field checks** identifies the columns, selected external files and
derived values used before VCF creation. When chromosome and position come
from one input column, its name is shown once. The study-wide decision table
shows the selected genome build, strand and statistical scales. Select an
underlined decision to inspect its saved evidence. Popups show observed values
and recorded cutoffs side by side. P-value scale evidence is separate from
zero-P recovery.

The population result in the VCF quality control table describes
allele-frequency similarity among the reference populations compared, not
confirmation of ancestry. Comparisons can have different usable denominators;
consult their recorded eligibility and missing-value evidence. The QC
assessment section displays recorded rule criteria and results, explains
overlapping failures, and makes clear that the merged VCF is not physically
filtered by this assessment. Low-Neff findings and other diagnostics should be
interpreted according to their configured action rather than assumed to be
automatic exclusions.

### Run-level report

The run report opens with a variant-count table and a significance table.
Variant counts use one SNP row and one indel row per dataset. Significance
counts use separate SNP and indel columns for each dataset, with one row per
stage and reporting cutoff.
The study-wide decisions table places datasets in columns and reports the
input columns, their interpretation, source and nonmissing coverage before
GWAS-to-VCF conversion.
The pre-VCF audit begins with the supplied columns, external filenames, and
derivation formulas. Separate-file EAF and INFO appear with the sample-sheet
filename and value column. Study-wide decisions show how many rows matched by
alleles, remained unmatched, or had a missing value after the join. Counts
appear in the workflow tables that follow, from
study validation through harmonised table export. These tables include
conditions that warned, adjusted values, or kept records. A record
that meets a check's condition has triggered that condition. The recorded
action shows the outcome. The resolved settings appear once. Partial
chromosome coverage is stated next to each affected count. The reject ledger
provides the unique removal total.

`<output>/run_metadata/harmonisation_run_report.html` compares datasets
in sample-sheet order. Missing evidence remains visible as **Not recorded**.
The output section groups links to the available run artifacts.

Output links are relative to the report when a report location is known, so
moving the output tree together preserves those links. Full recorded paths
remain available for provenance. A missing output is described instead of
offered as a working download; an intermediate is labelled as intentionally
removed only when the recorded cleanup evidence supports that explanation.
External references may still be unavailable on another computer. Keep the
report, manifest, QC tables and final outputs together when sharing results;
recorded full paths can reveal local directory names.

Reports are written atomically; failure to write a promised HTML report stops
reporting rather than allowing a nominally successful run without it.

## Run-level dataset summary

For a valid sample sheet,
`<output>/run_metadata/harmonisation_run_report.csv` contains exactly one row
for every selected dataset, in sample-sheet order. The
file is initialized before the first dataset starts and is atomically updated
after each dataset, so preflight-failed, failed, interrupted, partial, running,
and not-yet-run datasets remain visible rather than disappearing from the run
report.

The paired `harmonisation_run_report.html` presents the same evidence in a
browser. The CSV uses `Report /` columns for overview metrics and `Audit /`
columns for the detailed sections. The HTML exposes all original CSV summary
fields under **Run summary fields**.

The original columns are grouped from left to right in pipeline order: dataset identity and
status, initial input validation, build inference, study-wide decisions,
chromosome harmonisation, population-frequency comparison, final VCF/QC, and
output provenance. Each row includes:

- final dataset status, a single-line failure reason, the recorded orchestration
  failure stage and the dataset log path when available; a dataset not started
  because initial preflight failed has no dataset log;
- resolved and independently detected genome build, effect type, and P-value
  type, together with the source of each applied decision and explicit booleans
  showing whether effect and P-value types were selected automatically;
- final frequency type, study strand consensus, and closest reference
  population;
- combined strand-orientation counts across completed chromosomes: evaluated,
  matched, forward, forward-swapped, reverse-complement,
  reverse-complement-swapped, reference-unmatched, palindromic-ambiguous, and
  reference-ambiguous variants;
- expected, completed, and summarized chromosome counts, strand-accounting
  status, comparison panel/population, and the exact chromosome reference files
  represented in the totals;
- total input and input-QC-ready counts, including SNP and indel/other totals
  among rows ready for harmonisation; `excluded_chromosome_variants` for the
  user-requested chromosome exclusion; chromosome-harmonised counts; and final
  merged-VCF counts with their separate SNP and indel/other totals;
- QC-passed and QC-failed SNP counts and percentages, together with the number
  of active rules;
- effect-allele-frequency comparable, concordant, mismatched, and missing
  counts, numeric concordance/mismatch percentages, and the applied AF
  difference cutoff;
- the final effect-scale description, pre-VCF invalid-effect removal count, and
  QC-passed missing/invalid Neff, missing imputation-score, and Neff-outlier
  counts; and
- the dataset manifest, persistent screen-report, and standalone HTML-report
  paths.

Input-ready SNPs are rows whose retained effect and other alleles are both one
of A/C/G/T and exactly one base long. Every other retained row is counted as
indel/other, so those two fields reconcile exactly to `input_ready_variants`.
The combined strand fields reuse counters already saved by each completed
chromosome; PostGWAS does not reread the summary-statistics partitions or VCFs
to create this CSV. The additional final-QC fields are loaded from the QC JSON
already produced from the pipeline's single VCF extraction; they do not trigger
another VCF query. Percent columns contain numeric percentage values, not text
with a percent sign. If any expected chromosome is missing, the strand status
is `partial` and its coverage fields show the incomplete denominator. Therefore
a partial total is never presented as a complete whole-study total.

The final terminal summary names unsuccessful datasets with their recorded
stage, reason and available log. Dataset-specific failures allow independent
later datasets to run. Once all have been attempted, any failed or partial
dataset makes the command exit nonzero, retaining successful outputs without
creating a completed batch checkpoint. Invalid sheet rows remain detailed in
the initial preflight CSV.

HTML generation for both reports is presentation-only: it reuses the same
in-memory run-summary records and already-read dataset manifests used for the
CSV, including their existing chromosome summaries and QC-report paths. It
does not query a VCF, reread summary statistics, or derive new scientific
counts.

## Input completeness and numeric conversion

Direct harmonisation uses a compact **File validation** section. It reports
passed file groups and dataset preflight counts, then shows any problems with
their file paths. The validation audit includes resource purposes, configured
filename patterns, file identities, index checks, and detailed observations.

One **Input validation** section in the terminal and saved screen report combines
dataset/source identity, effective field mappings, each field's missing/conversion
counts and the read-stage removal ledger. It identifies the actual study column
or selected external/fixed source. Established file references are reused;
unregistered paths/templates retain their exact declaration. A separate verbose
sample-sheet dump is not repeated in the readable stream. **Missing in input** counts
original missing tokens across rows remaining after explicit chromosome
exclusion. **Invalid numeric** counts
non-missing cells changed to null by scalar conversion, using only the
non-missing values assessed after initial missing-field and coordinate filtering.
These denominators can differ; conversion failures are not automatically row
removals. Counts reuse the existing parsers rather than scanning the data again.

For example, 11,749,765 input rows with 315,449 read-stage mandatory-field
removals leave 11,434,316 retained rows. Missingness assessed on the original
input and conversion assessed on the retained rows keep those different
denominators. Missing counts for several fields are not summed into another
removal total; the disjoint row ledger owns removal accounting.

An absent Z column is reported as not supplied, with a planned calculation from
harmonised BETA and SE; it never borrows the effect column's missing count.
Missing identifiers use `CHROM_POS_OA_EA` for variants retained at identifier
processing. For reference-matched variants this is `CHROM_POS_REF_ALT`. Missing INFO actions reflect the resolved
`info.on_missing` setting. Multi-value INFO parsing and position validation are
identified separately rather than reported as zero scalar conversion failures.
Nonzero percentages below 0.01% display as `<0.01%`.

Successful conversion does not establish valid scientific ranges or statistical
consistency. The `qc_summary/<dataset>_field_completeness.tsv` table retains
field-processing evidence and records per-column numeric conversion counts as
JSON.

## Study-wide decisions and inference notices

An orchestrated run emits one **Study-wide decisions and evidence** report after
AF approval, INFO resolution, partition validation and chromosome-set checks,
immediately before prepared worker inputs are returned. It contains the build,
effect, SE, P-value, BETA/Z, strand, AF A/B and INFO decisions together. A and any
selected replacement B share one frequency subsection with their separate roles,
saved screens and terminal preparation outcome. No preliminary pending report
is followed by a second full report. Preparation approval does not establish
successful chromosome processing, final output validation or analysis readiness.

The build section shows one selected dataset build and pooled evidence, without
routine chromosome-by-chromosome rows in the readable terminal, screen or
dataset log. Full chromosome build evidence, distinct loci and normal/fallback
gate outcomes remain in structured stage evidence and successful/failed
manifests. A blocking conflict may identify the affected chromosomes in the
dataset failure reason.

When effect type is inferred automatically, an inline warning shows the study
column, inferred type, usable-value count, zero/negative count and percentage,
and median. The odds-ratio acceptance threshold and median interval are taken
from the resolved configuration, not fixed display defaults. The warning states
the planned transformation and asks the user to verify the study documentation
before declaring `effect_type`. The detailed explanation remains in the canonical
log. This presentation does not change the inference or scientific calculations.

An automatically selected p-value scale has a matching inline warning in the
same consolidated report. It shows the exact input column, finite numeric
count, excluded missing/non-numeric/non-finite count, observed range, and the
count and percentage above the resolved detection threshold. The displayed
minimum count, minimum percentage and median interval come from the detector's
recorded configuration. The median check is applied only to a `neglog10`
candidate; selecting `raw` does not establish that every cell is a valid
probability. The notice states whether values will remain raw or be converted
from `-log10(P)` using `P = 10^(-input value)`, and asks the user to confirm
`p_value_type` in the sample sheet or `pvalue.type` in YAML. It does not infer
whether the statistical test is one-sided or two-sided.

These routine notices are shown once in the orchestrated report when the study
applies automatic inference, not
when an explicit sample-sheet/YAML scale is applied or when detection fails.
Excluded values are omitted from inference, not removed at this step. The notice
is returned with the study decisions and saved in the canonical log; the screen
recorder captures the consolidated report even with terminal display hidden.
Direct library calls retain immediate inference notices by default; declaration
conflicts and fatal warnings remain immediate in every mode.
Chromosome workers reuse the decision without repeating this notice. Detection,
conversion, missingness and range policies remain unchanged; no additional
data scan is performed. Any tolerated negative values still follow the
configured chromosome range policy, which can reject, null or fail.

If preparation fails before its report, one partial report retains only measured
or known evidence, the failed check and the stop reason. Unperformed checks are
not described as passed. This covers failures in AF/staging, INFO inference,
partition writing and final chromosome checks. Failures after the report show
the failing stage and new findings without replaying unchanged build or
statistic-type sections. Mandatory stage start/completion/failure messages,
chromosome progress and final output/completeness summaries remain in place.

## Screen report

`<dataset>_screen_report.txt` at the dataset harmonisation root is the
persistent plain-text copy of normal harmonisation stdout. It is initialized
before analysis and flushed as output is produced, so messages already emitted
remain available if a later stage fails. In a multi-dataset run, each report
contains the shared run preparation and final summary plus only that dataset's
processing output; it does not duplicate another dataset's chromosome blocks.
The run-level CSV records the exact report path in `screen_report`.

Terminal display is enabled by default. `--hide-screen` suppresses the terminal
copy without disabling the dataset reports or the shared transcript. The
packaged transcript path is `<output>/run_metadata/screen.log`, and
`logging.screen_log_file` can change the relative location. Set
`logging.show_screen: true` in YAML to restore display when a run configuration
has disabled it. The shared transcript captures stdout and stderr, including
fatal CLI errors. Preflight failures are also recorded in each selected
dataset's report once the sample sheet has supplied reliable dataset IDs.

## Rejections and duplicate evidence

The chromosome summary and the **Allele alignment and frequency QC** section
use these terms for repeated-variant and allele/frequency rejections:

- **Repeated variant records** — one comma-separated entry distinguishing
  variants appearing more than once from their record count, extra copies
  removed, complete removals and records kept. Removal reasons name the
  actual differing fields, such as BETA, SE, Z-score, P-value or EAF; a
  combined reason counts each variant once. Reversed effect/other-allele
  order is reported separately. No repeats produce a compact zero summary.
  Older saved summaries without field evidence say that the differing fields
  were not recorded.
- **EAF exactly 0 or 1** — identifies endpoint frequencies and records the
  applied QC policy.
- **Palindromic orientation disagreement** — study-wide strand direction and
  study EAF support opposite orientations.
- **Palindromic orientation AF mismatch** — neither frequency orientation
  satisfies the reference comparison during orientation.
- **Palindromic AF check** — compares AF after an orientation has been
  selected.

These presentation changes do not change duplicate selection or frequency
filtering, and the three palindromic checks above are different checks: their
removal counts must not be added twice.

The chromosome **Allele alignment and frequency QC** section shows records entering
and remaining, with total removals for this combined stage. AF comparisons report
comparable records checked, records exceeding the recorded absolute AF-difference
limit (also shown in percentage points), and the actual configured handling.
Warning-only differences do not count as removals and do not change frequencies.
Other recorded orientation rejection reasons and endpoint-frequency
removals are named explicitly; duplicate handling remains separately labelled.
The former `Additional AF removals` subtotal is omitted because it mixed several
rejection reasons. Missing evidence is labelled as not recorded, rather than zero.
This display consumes saved counters; no thresholds, policies or data are changed.

`rejected/<dataset>_rejected_variants.tsv.gz` is the single row-level rejection
file. It consolidates input-stage and every chromosome-stage rejection. The
consolidated header and exact row count are validated before the source shards
are removed; a failed write or validation leaves every shard intact and fails
dataset finalization.

`qc_summary/<dataset>_reject_reasons.tsv` groups the rejected rows by their
recorded step and reason, with counts by source and a total. A reason can
appear under multiple steps if it applies to different variants. Each variant
is counted once, at the step that rejected it. The table lists observed
step and reason pairs. With no rejections, it contains only the header and
the zero total.
`qc_summary/<dataset>_duplicates.tsv` records all duplicate-group members,
their classification, conflicting fields, selection status, and action.

With `--exclude-chr-x` or YAML `chromosome.exclude_x: true`, canonical X rows
are recorded as `chromosome_excluded_by_user` before missingness or scientific
QC. Packaged normalization includes `X`, `chrX`, `23`, `25`, `XY`, `PAR1`, and
`PAR2`; custom normalization and rename policies remain authoritative.
Original values and source-row IDs are preserved. The dataset metric
`total_variant_removed_excluded_chromosomes` and run-summary column
`excluded_chromosome_variants` report the count. The manifest's
`dataset.field_completeness.chromosome_exclusion` records enabled state,
excluded chromosome labels, raw input rows, excluded rows, and retained rows.
These rows count once in raw-input accounting and the rejection ledger,
separately from invalid/unsupported chromosomes, and do not enter scientific
QC denominators or final variants. An X-only input fails without a successful
empty VCF. The default `exclude_x: false` preserves existing X handling.

Consistent duplicates are selected using configured completeness/quality/N
ordering and a deterministic input-order tie-break. Conflicting association
records are rejected as a group by default; PostGWAS does not select the
smallest P value.

## QC summaries

- `qc_summary/<dataset>_chromosomewise_harmonisation_metrics.tsv`: flattened
  chromosome-wise and dataset-level processing metrics; partial results may be
  written after chromosome failure.
- `qc_summary/<dataset>_pre_vcf_column_statistics.tsv`: per-chromosome
  statistics for the harmonised columns exported for VCF creation.
- `qc_summary/<dataset>_gwas2vcf_column_mapping.json`: the validated common
  mapping from GWAS-to-VCF field names to exported column positions.
- `qc_summary/<dataset>_<build>_vcf_qc_metrics.tsv`: side-by-side metrics for
  all input variants and variants passing all checks.
- `qc_summary/<dataset>_<build>_vcf_qc_rule_results.tsv`: active and inactive
  checks, pass conditions, counts by reason, failures, and overlap.
- `qc_summary/<dataset>_<build>_qc_assessment.json`: complete structured QC.
- `qc_summary/<dataset>_<build>_qc_summary.csv`: one row per dataset with
  the input, passing, and failing counts, percent passed, and overlap.
- `reports/<dataset>_<build>_qc_report.html`: QC outcome, results by rule,
  grouped variant metrics, input validation, settings, and output links.

A variant can match more than one rule. The total flagged count includes each
variant once. Variants flagged by this assessment remain in the delivered VCF.

The report separates score quality/completeness, reference concordance, allele
compatibility, and analysis-scope decisions. A flag means a variant matches
a configured rule. SNP-only, MHC, and palindromic rules can reflect the
intended analysis scope. PostGWAS provenance identifies whether the assessed
score came from study measurements or an external proxy.

This assessment is owned by the QC module and uses the schema-validated
`modules.qc_summary` rules, VCF fields, build-specific MHC interval, table
settings, and output layout. Harmonisation invokes that service internally and
includes the resolved QC configuration in its provenance. The `qc_summary`
pipeline target uses the same assessment implementation.

Harmonisation applies this assessment to its input-build merged VCF. The QC
service infers the coordinate build from that VCF's exact
`##genome_build=<build>` declaration and selects the matching output names and
MHC interval; QC does not carry a separate configured target-build value.

Every merged VCF declares its coordinate system explicitly as
`##genome_build=<build>`. Source-build annotated and raw GWAS-to-VCF outputs use
the detected input build; successfully lifted outputs use the target build. A
not-lifted VCF, `<dataset>_notlifted_<target-build>_merged.vcf.gz` when written,
uses the input build because those records never entered the
target coordinate system. PostGWAS adds this line while the existing
chromosome-concatenation stream is written, using uncompressed BCF between
bcftools commands, so no second full-file pass is required. This follows the
official [bcftools streaming guidance](https://samtools.github.io/bcftools/howtos/scaling.html)
and the VCF `##key=value` metadata convention in the
[VCF specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf).

## Frequency QC

`eaf_qc/` holds two per-chromosome files, each written only when its count is
greater than zero: `<dataset>_missing_eaf_chr<chromosome>.tsv` for variants
with no usable frequency, and `<dataset>_outofbound_eaf_chr<chromosome>.tsv`
for variants whose frequency falls outside 0 to 1. Both report on whichever
EAF column harmonisation is working with at that point — the study's own
reported frequency, or a selected reference-source replacement when one was
adopted — not necessarily the originally reported study EAF. The main QC
reports include study/reference comparable pairs and frequency-difference
summaries where comparison is possible.

## Optional concordance validation

The integrated `--validate` check reports how many variants have mismatched
values and writes the individual records to the mismatch table. A completed
comparison that exceeds a configured limit records a warning. The dataset
keeps its harmonisation status and the batch continues. If an execution error
prevents the comparison from completing, the dataset reports
`CONCORDANCE_FAILED`. The standalone concordance command uses its configured
limits to determine its exit status.

### What gets compared

With `--validate`, each dataset receives a standalone
`{dataset_id}_gwas_vcf_comparison.html` in `qc_summary/concordance/`.
It identifies both files and builds, tabulates SNVs and indels, and shows
allele-aware matches and source-only records before the statistic tables.
The indel breakdown uses VCF REF/ALT lengths, assigning input direction
only for matched VCF indels. The report records position-only diagnostics
separately and links the detailed tables. Select an underlined count or
mismatch rate to open a paginated table of affected variants with GWAS and VCF
alleles, effect size, SE, AF, Z, and P. The `{dataset_id}_variant_details/`
folder holds the offline popup pages and the full compressed mismatch TSV.
Keep that folder beside the comparison report when moving the HTML.
The duplicate count opens groups ordered by chromosome, comparison position,
and allele pair. Each group stays on one page and shows the removed copies and
the comparison representative when one was kept. Representatives shown here
are additional context and are excluded from the duplicate-removal count.
The comparison identifies the GWAS value and VCF field for each statistic.
The selected GWAS EAF can come from an inline column, an external EAF file
configured in the sample sheet, or the selected MAF replacement file. All
three use the same AF check against `FORMAT/AF` after allele alignment.
If the selected scale is MAF, the comparison uses folded frequencies.

The same directory receives the summary, value
mismatches, input-only variants, VCF-only variants, VCF duplicate records, and
one-to-one same-position diagnostic pairs, plus optionally all allele-aware
matched rows. Comparisons orient effects, EAF, and Z statistics to VCF ALT,
compare canonical SE directly, and match full allele sequences in direct or
swapped order at the recorded coordinates. Counts and value summaries
are separated into SNP, indel, and other-variant strata. Input-only and VCF-only
counts are report-only; they cause a warning but never fail the value audit.
The common percentage uses the unique allele-aware union, while source-only
percentages use the corresponding source total. Same-position comparison runs
only for allele-unmatched records and is restricted to unambiguous
one-input/one-VCF pairs of the same variant type. It uses orientation-invariant
values and remains diagnostic; type-mismatched and multiallelic positions are
reported without being paired.

### Palindromic SNPs in concordance

Retained palindromic SNPs are included in effect, EAF, and Z concordance when
the run manifest supplies the forward/reverse study consensus that harmonisation
used to orient them. A missing consensus is reported and never replaced by an
allele-frequency strand guess; SE remains directly comparable.

### EAF replacement in concordance

When the whole-study comparison supports selected native or initially external A as MAF
and selects an explicitly supplied replacement reference, the sample-sheet
mapping and original MAF values remain provenance. The run manifest records
`eaf_input_interpretation: maf`, `eaf_selected_source: replacement_reference`,
and `eaf_replacement` with the selected file template, value column, and original
resolved chromosome files. Only completed chromosomes with validated
`reference_imputed` frequency provenance establish the final EAF output type.
The report labels this output as a reference proxy and shows recorded replacement
counts with their chromosome coverage; it does not describe the panel values as
study-measured EAF.

Replacement selects one source for the whole output frequency column after
supported whole-study MAF evidence; an isolated bad input cell never triggers
it. Numerical and missing-value QC then applies to the selected reference EAF.
Original MAF cells, including missing or invalid values excluded from the
classification evidence, remain preserved. A row with missing original MAF can
remain when its selected reference EAF and other required fields pass validation.
An entirely unusable original frequency column cannot establish MAF and stops
before replacement selection. B is screened once across merged GWAS rows in
original listed GWAS-EA direction before consistency checking. MAF-like B records
`replacement_frequency_maf_like`; zero usable B records
`no_usable_replacement_frequencies`. Both stop without another default comparison,
replacement, retry or fallback. Reports show each saved screen's source role,
GWAS-row scope, allele direction, rows, usable/unusable counts, numerator/fraction,
cutoff and result, followed by computed diagnostic N/n, exclusions, exact reason
and approval status. Source-panel statistics are descriptive only. An early
screen failure does not invent later correlation or consistency measurements.
Reports keep original usability separate from retained replacement values and
output-frequency missingness; rendering does not rescan data. External A keeps
its source descriptor and explicit absent-native-column provenance through B adoption.

### AF and metadata provenance

Automatic and standalone concordance read that manifest selection and reuse the
existing full-allele reference lookup. Expected AF comes from the selected
reference, while `input_af_original` preserves the original MAF in matched-row
audits. Selected replacement also leaves working `input_af` as original MAF and
records its independent ALT expectation as `reference_expected_alt_af`. A
replacement with reversed REF/ALT uses the same validated reference-frequency
calculation as production. A single valid allele pair retains `1-AF`; eligible
complete SNP sites with one common REF use
`1 - sum(all distinct ALT frequencies)`. Direct listed ALT frequencies remain
unchanged. All components must belong to the same complete site and population;
missing, conflicting, discarded or invalid components cannot be ignored when
forming a sum. Multiple overlapping indel records or different REF alleles at
one coordinate do not establish an eligible SNP allele set.

Unresolved generated EAF remains missing with recorded assignment diagnostics.
It counts as unusable in the original reference-coverage denominator and follows
the configured required-field missing action; the packaged
`final_check.on_missing: reject` records and removes the row. Coverage and
rejection limits remain active. Original MAF and reported reference values are
preserved. Diagnostic effect-versus-all-other folding may include independently
resolved multiallelic evidence; orientation, palindrome and value safeguards
remain. The replacement does not reclassify A. Workers reuse the global source
decision without repeating chromosome-level semantic checks.
Ordinary CSV external sources retain their existing direct concordance lookup
contract.

The complete-site calculation applies to reference-frequency attachment. The
bundled GWAS2VCF adapter remains unchanged and still uses `1-AF` for allele
reversal. At a multiallelic site, that complement can include other alleles
rather than the required opposite allele. No additional export check is made;
this change does not establish unrestricted multiallelic VCF allele-swap
support. The existing `vcf.liftover_swap` policy remains unchanged.

The comparison API's `input_eaf_is_maf` describes the confirmed original
interpretation, not initial distribution suspicion; accepted MAF-looking EAF
therefore does not activate replacement lookup. Exact-match AF comparisons remain
in final VCF ALT orientation without minor-frequency folding, so an erroneous
`1-AF` export remains detectable.
Allele-unmatched position-only pairs cannot establish the selected reference
value; their AF comparison is unavailable, while effect, SE, Z and P diagnostic
comparisons remain. The selected reference never supplies study-strand evidence.

Merged-VCF AF provenance keeps the original study column and input type separate
from the selected reference source. Reference template/files refer to the original
selection even when workers consumed projected Parquet partitions. The AF
harmonisation description identifies the selected column and final ALT EAF;
the original input MAF is not described as inverted. This follows the
[GWAS-VCF ALT-oriented association-field contract](https://github.com/MRCIEU/gwas-vcf-specification)
and the [VCF allele-specific AF definition](https://samtools.github.io/hts-specs/VCFv4.5.pdf).

For initially external A followed by replacement B, `postgwas_af_input_column`
names A's original external column. `postgwas_af_native_input_column` explicitly
records `not_provided` when the GWAS had no mapped frequency column.
`postgwas_af_initial_source` and `postgwas_af_initial_reference_files` identify
the preserved A source; `postgwas_af_reference_column` and the existing reference
file/template headers identify final B. Private working-column names are not
published as scientific input columns. The harmonisation and swap descriptions
preserve the distinction between supplied external A and study-measured AF.
These additive metadata names are configured under `vcf_processing.provenance.headers`;
they do not change frequencies, numeric defaults or QC policies.

## Logs and provenance

The output root has `run_metadata/` with the run log, resolved configuration,
multi-dataset CSV, and combined HTML report described above. Each dataset also has `run_metadata/`
with its normalized sample-sheet row, resolved configuration, command, and
dataset log. Within the harmonisation directory:

- `<dataset>_screen_report.txt` is the readable terminal transcript described
  above;
- `<dataset>_harmonisation_report.html` is the standalone dataset report;
- `qc_summary/<dataset>_gwas2vcf_input/` archives the compressed
  per-chromosome TSVs passed to GWAS-to-VCF. Their final `strand_action` column
  records each retained variant's allele-orientation action; the positional
  adapter mapping deliberately excludes that audit-only column;
- `<dataset>_run_manifest.json` records status, build, VCFs, QC reports, timing,
  chromosome state, and optional validation. The terminal, CSV, and HTML reports
  share the finalised `dataset.strand_orientation_summary`. Reports rebuilt from
  older manifests derive it from their recorded chromosome counters;
- `logs/<dataset>_dataset.log` is the dataset log;
- `logs/<dataset>_chr<chromosome>.log` preserves chromosome attempts;
- `logs/<dataset>_combined.log` concatenates the final audit trail;
- `logs/adapters/gwas2vcf/` contains exact adapter commands, output, and exit
  codes.

Each chromosome EAF QC object separates comparable and discordant reference-AF
counts for palindromic and non-palindromic variants. The packaged policy warns for both variant groups after orientation and
retains the variant at this check. Strand-reference duplicate counts report exact groups,
conflicting-value groups, discarded groups, and removed reference rows.
The strand QC object records `native_frequency_swap_policy`,
`native_reported_biallelic_snp_swaps`, the scope of reported study allele evidence,
and the explicit two-reported-allele assumption. These counts describe strand
orientation before later frequency/statistical QC. The source-independent
`multiallelic_effect_orientation_unsupported` counter records rejected effect
swaps or unverified unmatched-retention orientations at study-multiallelic SNP
sites. `native_multiallelic_eaf_swap_unsupported` separately records remaining
native-frequency restrictions. Both counters contribute once to total strand
removals and row reconciliation, and appear in chromosome reports and run
CSV/HTML as `strand_multiallelic_effect_orientation_unsupported` and
`strand_native_multiallelic_eaf_swap_unsupported`.

Reported SNP counts and complete possible strand-equivalent pair sets are
internal row-bound evidence captured for all AF sources before input filtering.
Unique reference-supported automatic alignment must verify pair equivalence;
frequency does not select it. This evidence survives prepared-file reuse and is
removed before adapter export. Unswapped per-allele associations remain eligible
for normal QC. Neither native nor external frequencies establish a missing
multiallelic association-model transformation.
The strand section counts variants with no compatible orientation-panel pair,
those rescued by default FASTA matching, and those excluded. The
`reference_unmatched_fasta_*` actions record the accepted strand and allele
order. Those rows have no aligned orientation-panel AF for that comparison.
The separate comparison panel can still annotate matching rows in the VCF.

The chromosome report also counts ambiguous non-palindromic orientations
resolved by FASTA, and multiallelic effect swaps aligned under the pairwise
assumption. The rejection audit preserves the original alleles and values for
rows with unresolved orientations. Accepted rows still pass the EAF,
completeness, and GWAS-to-VCF checks.

## What to review before downstream use

- **Run completion and coverage.** Check the dataset status, the evidence for an
  inferred input build, and the expected and completed chromosomes. A partial
  run's counts describe the chromosomes represented in each report.
- **VCFs and indexes.** Keep each final VCF with its matching index. Check the
  declared genome build against downstream references.
- **Exclusions and liftover.** Review the counts and reasons for rejected rows.
  Check failed liftover separately from successful liftover followed by exclusion
  under the configured swap policy.
- **VCF QC.** Review the number of variants passing all active rules, the
  rule-specific flags, and the effective sample size distribution. Reference AF
  disagreement can reflect population differences, an allele-orientation problem,
  or a problem with the study input. Consult the comparable-record counts before
  interpreting the disagreement rate.
- **Concordance.** If you ran `--validate`, check the value mismatches and review
  input-only and VCF-only counts alongside the allele-aware matched comparisons.

Keep the final VCFs and indexes with the reports, manifest, resolved YAML, and
logs. Move the output tree together to preserve relative report links. On
successful runs, `--keep_gwas2vcf_intermediate` preserves the raw adapter VCF
for troubleshooting.

## Related pages

- [Run harmonisation](run-harmonisation.md)
- [Prepare the sample sheet](sample-sheet.md)
- [Follow the processing order](processing-order.md)
- [Review configuration and policies](policies.md)
