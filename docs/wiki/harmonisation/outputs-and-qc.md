# Harmonisation Outputs and QC

For dataset `<dataset>`, the canonical dataset root is
`<output>/<dataset>/harmonisation/`. Names below are the current packaged
output-layout patterns; a changed canonical YAML changes the resolved paths.
This layout applies to new runs; PostGWAS does not relocate results created by
older versions.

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
consistency. The detailed field-completeness TSV retains technical lifecycle
information and adds per-column numeric conversion evidence as JSON.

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

## Primary VCFs

Chromosome screen summaries use separate labelled sections in processing order:
effect-scale conversion, strand/allele alignment and EAF, sample size, effect
inputs, p-values, SE, Z, effect QC, INFO, identifiers and final completeness.
The accounting section reports overall removals once. Strand/EAF removals are
explicitly labelled as a combined total; additional AF removals are the drop
after strand alignment. Reference-frequency disagreements kept by a warning
policy are reported as retained observations, not changed frequencies.

The VCF section distinguishes variants rejected by liftover from successfully
lifted variants excluded by the configured swap policy. These counts reuse
validated liftover accounting. If detailed metrics are unavailable, the report
says so instead of assigning an unverified removal cause or assuming zero.
Saved screen reports use the same layout; already-running processes retain the
formatter loaded when they started.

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
active virtual QC rules. Population-frequency coverage gives the count and
share of all VCF records with valid study and reference frequencies for each
population. Reference mismatches give the count above the configured absolute
ALT-allele frequency difference among records comparable to the selected
reference. The total QC pass count describes the virtual subset of the original
output. Files derived by filtering or subsetting the original VCF may inherit
its header metadata, which describes the original output.

Inspect the metadata with `bcftools view --no-version -h FILE.vcf.gz`. The two
primary VCFs are reindexed and checked before publication. Optional concordance
reads the final input-build VCF afterwards.

### Consequence annotations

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

## Run-level dataset summary

For a valid sample sheet,
`<output>/run_metadata/harmonisation_run_summary.csv` contains exactly one row
for every selected dataset, in sample-sheet order. The
file is initialized before the first dataset starts and is atomically updated
after each dataset, so preflight-failed, failed, interrupted, partial, running,
and not-yet-run datasets remain visible rather than disappearing from the run
report.

Columns are grouped from left to right in pipeline order: dataset identity and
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

## HTML reports

Every selected sample has a standalone report at
`<output>/<dataset>/harmonisation/<dataset>_harmonisation_report.html`. It
follows the analysis from input validation to final outputs. Use the opening
findings for a quick review, the section navigation to follow a question, and
expandable evidence for the underlying counts and settings. A processing status
of `OK` means the required operation completed; it does not mean every variant
passed every QC rule or that all warnings can be ignored.

The dataset report has eight numbered sections:

| Section | What it explains |
|---|---|
| 1. Results at a glance | Processing outcome, main variant counts, and findings requiring attention. |
| 2. Inputs and initial checks | Study identity, exact input column mappings, selected internal/external/fixed sources, and initial configuration/resource evidence. |
| 3. Whole-study preparation | All eight dataset steps, including input cleaning, build and strand decisions, statistic-type interpretation, and chromosome preparation. |
| 4. Chromosome harmonisation | All sixteen chromosome steps in execution order, with a compact chromosome overview and expandable evidence for each chromosome. |
| 5. Chromosome completion and variant accounting | Completed/failed chromosomes, attempts, rejected and unprocessed rows, reconciliation, and rejection evidence. |
| 6. Merging and final dataset QC | All five post-merge steps, build-specific VCF outputs, population-frequency comparison, cleanup, virtual QC rules, and final validation. |
| 7. Input–VCF concordance | Optional matching and statistical agreement, separated into SNP, indel, and other-variant results when recorded. |
| 8. Final interpretation and downloads | Follow-up actions, output files, effective configuration, resource paths, timing, and reproducibility evidence. |

Each step explains its purpose, inputs, recorded policy, action and outcome.
The opening **Results at a glance** includes prominent cards for the inferred
genome build, detected effect type, detected P-value type, and **Most similar
reference population**, alongside variant-count cards. Detection is reported separately
from the settings actually used in subsection 1.3; a supplied declaration is
not relabelled as a detected result. Unavailable detection remains unrecorded.
The end-to-end summary then provides ten linked subsections:

1. **Study and run:** input identity, declared trait and recorded interpretation,
   version, completion time, duration, chromosome coverage and resource checks.
2. **Input validation:** rows read, each read-stage removal category, retained
   SNPs and retained indels/other variants, with labelled denominators.
3. **Study-wide decisions:** genome build and supporting testable markers,
   inferred versus declared effect/P-value types, SE scale, frequency
   interpretation and the transformations recorded for export.
4. **Strand and allele frequency:** reference panel/population, consensus,
   orientation counts, unmatched and ambiguous variants, study versus external
   EAF, frequency comparisons, and retained versus rejected disagreements.
5. **Sample size and statistics:** count sources and formula, missingness actions,
   recorded sample-size ranges, supplied versus reconstructed BETA/SE/Z,
   p-value clipping, consistency checks, and INFO provenance/corrections.
6. **Export and liftover:** pre-VCF accounting and rejection reasons, adapter and
   normalized counts, source/target builds, liftover failures, successful lifts
   excluded by policy, and merge outcomes.
7. **Reference-frequency QC:** agreement threshold, comparable/missing variants,
   and a table for every recorded reference population showing correlation,
   mean absolute AF difference, comparable variants and missing reference AF.
   Correlations use their recorded eligible comparison set; missingness uses
   all raw merged-VCF records. The selected-reference AF agreement check has
   its own denominator.
8. **Final VCF QC:** assessed build, all-record and SNP-specific pass/fail counts,
   each active rule, and missingness/low-Neff diagnostics.
9. **Input–VCF concordance:** matching and statistical agreement where recorded;
   not-requested, failed, and missing evidence are not presented as passing.
10. **Final takeaway:** unresolved decisions, cautions and links to outputs and
    supporting evidence. Successful processing is not blanket scientific approval.

These summaries reuse saved manifest, chromosome-stage and QC metrics. They do
not scan raw summary statistics or VCFs again, rerun scientific tests, or alter
any variant. Display percentages use the named recorded denominator; tiny
nonzero fractions are not rounded to zero or complete coverage. Each aggregated
chromosome metric retains its own coverage. Sample-size ranges use extrema,
never averaged chromosome medians. Target liftover totals are explicitly
labelled chromosome-stage totals rather than new merged-VCF measurements.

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

The population result describes allele-frequency similarity among the reference
populations compared, not confirmation of ancestry. Comparisons can have different usable
denominators; consult their recorded eligibility and missing-value evidence.
The virtual-QC section displays recorded rule criteria and results, explains
overlapping failures, and makes clear that the merged VCF is not physically
filtered by this assessment. Low-Neff findings and other diagnostics should be
interpreted according to their configured action rather than assumed to be
automatic exclusions.

`<output>/run_metadata/harmonisation_run_report.html` begins with a
one-row-per-sample overview and provides dataset search plus expandable
complete report sections for every selected sample in sample-sheet order. It
therefore remains useful when some samples are `OK` and others are `PARTIAL`,
`FAILED`, `PREFLIGHT_FAILED`,
`INTERRUPTED`, or not yet run. Each overview row links to the corresponding
standalone report.

Output links are relative to the report when a report location is known, so
moving the output tree together preserves those links. Full recorded paths
remain available for provenance. A missing output is described instead of
offered as a working download; an intermediate is labelled as intentionally
removed only when the recorded cleanup evidence supports that explanation.
External references may still be unavailable on another computer. Keep the
report, manifest, QC tables and final outputs together when sharing results;
recorded full paths can reveal local directory names.

HTML generation is presentation-only. It reuses the same in-memory run-summary
records and already-read dataset manifests used for the CSV, including their
existing chromosome summaries and QC-report paths. It does not query a VCF,
reread summary statistics, or derive new scientific counts. Reports are
written atomically; failure to write a promised HTML report stops reporting
rather than allowing a nominally successful run without it.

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

The chromosome summary presents **Repeated variant records** as one comma-separated
entry. It distinguishes variants appearing more than once from their record count,
extra copies removed, complete removals and records kept. Removal reasons name the
actual differing fields, such as BETA, SE, Z-score, P-value or EAF; a combined reason
counts each variant once. Reversed effect/other-allele order is reported separately.
No repeats produce a compact zero summary. Older saved summaries without field
evidence say that the differing fields were not recorded. The label **EAF exactly
0 or 1** identifies endpoint frequencies and records the applied QC policy. These
presentation changes do not change duplicate selection or frequency filtering.

The chromosome **Allele alignment and frequency QC** section shows records entering
and remaining, with total removals for this combined stage. AF comparisons report
comparable records checked, records exceeding the recorded absolute AF-difference
limit (also shown in percentage points), and the actual configured handling.
Warning-only differences do not count as removals and do not change frequencies.
**Palindromic orientation disagreement** means study-wide strand direction and
study EAF support opposite orientations. **Palindromic orientation AF mismatch**
means neither frequency orientation satisfies the reference comparison during
orientation. **Palindromic AF check** compares AF after an orientation has been
selected. These are different checks and their removal counts must not be added
twice. Other recorded orientation rejection reasons and endpoint-frequency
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
- `qc_summary/<dataset>_<build>_vcf_qc_metrics.tsv`: raw merged-VCF and final
  virtual-subset metrics.
- `qc_summary/<dataset>_<build>_vcf_qc_rule_results.tsv`: each active rule,
  scientific category and purpose, criterion, virtual-subset decision,
  input-wide percentage, unique-only impact, overlap, and directional trigger
  counts evaluated against all input records.
- `qc_summary/<dataset>_<build>_qc_assessment.json`: complete structured QC.
- `qc_summary/<dataset>_<build>_qc_summary.csv`: combined overall, metric,
  rule, validation, and execution-provenance rows for portable review.
- `reports/<dataset>_<build>_qc_report.html`: detailed self-contained QC report
  with key findings, PostGWAS AF/score provenance, readable rule cards, inactive
  rules, and exact accounting, rendered from the same reconciled assessment
  without rereading the VCF.

Rule counts can overlap. Only the combined mask defines total excluded and
virtual QC-passed records. Harmonisation does not write a filtered replacement
VCF from this assessment.

The report separates score quality/completeness, reference concordance, allele
compatibility, and analysis-scope decisions. It describes matching variants as
excluded from the virtual subset rather than treating every SNP-only, MHC, or
palindromic policy match as a defective variant. Configured PostGWAS provenance
also states whether the assessed score is study measured or an external proxy.

This assessment is owned by the QC module and uses the schema-validated
`modules.qc_summary` rules, VCF fields, build-specific MHC interval, table
settings, and output layout. Harmonisation invokes that service internally and
includes the resolved QC configuration in its provenance, so `postgwas qc` and
harmonisation do not maintain separate summary policies.

Harmonisation applies this assessment to its input-build merged VCF. The QC
service infers the coordinate build from that VCF's exact
`##genome_build=<build>` declaration and selects the matching output names and
MHC interval; QC does not carry a separate configured target-build value.

Every merged VCF declares its coordinate system explicitly as
`##genome_build=<build>`. Source-build annotated and raw GWAS-to-VCF outputs use
the detected input build; successfully lifted outputs use the target build. A
not-lifted VCF uses the input build because those records never entered the
target coordinate system. PostGWAS adds this line while the existing
chromosome-concatenation stream is written, using uncompressed BCF between
bcftools commands, so no second full-file pass is required. This follows the
official [bcftools streaming guidance](https://samtools.github.io/bcftools/howtos/scaling.html)
and the VCF `##key=value` metadata convention in the
[VCF specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf).

## Frequency QC

`eaf_qc/` contains per-chromosome records with missing or out-of-range study
EAF. The main QC reports include study/reference comparable pairs and
frequency-difference summaries where comparison is possible.

## Optional concordance validation

With `--validate`, `qc_summary/concordance/` receives the summary, value
mismatches, input-only variants, VCF-only variants, VCF duplicate records, and
one-to-one same-position diagnostic pairs, plus optionally all allele-aware
matched rows. Comparisons orient effects, EAF, and Z statistics to VCF ALT,
compare canonical SE directly, and consider direct, swapped, complement, and
complement-swapped alleles under configured policy. Counts and value summaries
are separated into SNP, indel, and other-variant strata. Input-only and VCF-only
counts are report-only; they cause a warning but never fail the value audit.
The common percentage uses the unique allele-aware union, while source-only
percentages use the corresponding source total. Same-position comparison runs
only for allele-unmatched records and is restricted to unambiguous
one-input/one-VCF pairs of the same variant type. It uses orientation-invariant
values and remains diagnostic; type-mismatched and multiallelic positions are
reported without being paired.

Retained palindromic SNPs are included in effect, EAF, and Z concordance when
the run manifest supplies the forward/reverse study consensus that harmonisation
used to orient them. A missing consensus is reported and never replaced by an
allele-frequency strand guess; SE remains directly comparable.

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
counts for palindromic and non-palindromic variants. The packaged policy warns
for non-palindromic discordance and rejects palindromic discordance after
consensus orientation. Strand-reference duplicate counts report exact groups,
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
The strand section also distinguishes the number of population-reference
unmatched variants detected, retained by explicit opt-in, and removed under the
default policy. Retained rows use the auditable actions
`reference_unmatched_retained` or
`reference_unmatched_retained_reverse_complement`; their population-reference
AF is missing, so they are excluded from study-versus-panel AF comparison. They
remain subject to every later EAF and completeness rule and to the GWAS-to-VCF
genome-FASTA and exact record-count gates. The chromosome table in the HTML
report shows retained and removed unmatched counts separately.

## What to review before downstream use

Confirm final status, inferred input build, complete chromosome set, primary
VCF/index integrity, rejected fractions and reasons, liftover loss, raw and
virtual QC counts, effective-N distribution, study/reference AF concordance,
and any concordance-validation failures. Keep the raw VCF, reports, manifest,
resolved YAML, and logs together.
