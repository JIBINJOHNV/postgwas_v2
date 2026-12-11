# Run GWAS-VCF quality control

<a id="gwas-vcf-quality-control"></a>

Use QC to see how many variants in a harmonised GWAS-VCF pass your rules and
why the others fail. PostGWAS writes a report and leaves the input VCF
unchanged. To create a filtered VCF, use [summary-statistics filtering](filtering.md).

Harmonisation already assesses its input-build merged VCF using the same
rules. Run the `qc_summary` pipeline step when you want to assess an existing
harmonised VCF again, for example with a different P-value or frequency cutoff.
See [QC during harmonisation](../harmonisation/outputs-and-qc.md) for the
assessment performed there.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
  - [Run QC using the defaults](#run-qc-using-the-defaults)
  - [Show help and save a configuration](#show-help-and-save-a-configuration)
  - [Test every QC policy option](#test-every-qc-policy-option)
- [CLI options](#cli-options)
  - [QC options](#qc-options)
  - [Pipeline options](#pipeline-options)
- [Outputs](#outputs)
  - [Scientific reports](#scientific-reports)
  - [Run records](#run-records)
  - [Read the report](#read-the-report)
- [Next steps](#next-steps)
  - [If the step fails](#if-the-step-fails)
  - [How QC calculates the counts](#how-qc-calculates-the-counts)

## Input requirements

Start with a non-empty, indexed PostGWAS-harmonised VCF containing exactly one
sample column. Keep the index beside the VCF. PostGWAS uses the build declared
in the header and requires the PostGWAS provenance headers and the INFO and
FORMAT fields it reads. The packaged policy uses `INFO/EUR` as the reference
allele frequency. If your VCF uses a different compatible field, set
`--reference-af-column` to that tag. The step reads frequencies already in the
file. It uses the configured `bcftools` executable.

## Command examples

### Run QC using the defaults

Replace the VCF path and dataset ID with your own values.

```console
postgwas pipeline \
  --modules qc_summary \
  --vcf study.vcf.gz \
  --dataset-id STUDY \
  --output-directory results
```

For this command and a GRCh37 input, open
`results/01_qc_summary/reports/STUDY_GRCh37_qc_report.html`.
In a pipeline with several steps, QC assesses the VCF that reaches its step.
Use the command above to assess the original input without preceding steps.

### Show help and save a configuration

```console
postgwas pipeline --modules qc_summary --help
postgwas config export --pipeline qc_summary --style full --output qc_summary.yaml
postgwas config validate --config qc_summary.yaml
```

Edit the exported YAML and add `--run-config qc_summary.yaml` to the run
command. MHC exclusion is off by default. Enable it with `--remove-mhc`
or `modules.qc_summary.rules.remove_mhc: true`. QC-specific coordinate
overrides apply to the build declared in the input VCF. Any coordinate you
omit comes from that build's YAML interval. Use GRCh37 coordinates only
with a GRCh37 VCF.

### Test every QC policy option

This GRCh37 example turns on the P-value, palindromic, and MHC checks and
lets non-SNP variants reach the other checks. Use a reference tag declared in your VCF in
place of `EUR` if needed.

```console
postgwas pipeline \
  --modules qc_summary \
  --vcf study.vcf.gz \
  --dataset-id STUDY \
  --output-directory results/qc_policy_test \
  --run-config qc_summary.yaml \
  --minimum-neglog10-p 6 \
  --maximum-neglog10-p 8 \
  --missing-pvalue-action remove \
  --minimum-maf 0.01 \
  --maximum-maf 0.40 \
  --reference-af-column EUR \
  --maximum-af-difference 0.20 \
  --missing-study-af-action remove \
  --missing-reference-af-action remove \
  --minimum-info 0.70 \
  --maximum-info 1.05 \
  --missing-info-action remove \
  --include-indels \
  --remove-palindromic \
  --palindromic-af-lower 0.40 \
  --palindromic-af-upper 0.60 \
  --remove-mhc \
  --qc-mhc-chrom 6 \
  --qc-mhc-start 28477797 \
  --qc-mhc-end 33448354 \
  --sample-size-reference-quantile 0.90 \
  --sample-size-minimum-fraction 0.6666666666666666 \
  --threads 2 \
  --memory-gb 4 \
  --seed 10 \
  --resume
```

Under **Association significance**, the report counts P > 0.000001,
P < 0.00000001, and missing P values separately. Remove `--include-indels`
when you want to test SNP-only QC with the unedited export. Repeat the same
command to test resume. Replace `--resume` with `--overwrite` to test a fresh
run in the same directory. Add `--hide-screen` for a run that logs to disk.

### Apply the multiallelic site policy

A site qualifies when its VCF records have three or more distinct alleles at
the same chromosome and POS. Separate rows and comma-separated ALT alleles
both contribute. Repeated copies of the same allele pair add no alleles.
Variants at different positions are evaluated independently.

Use `snp-only` for sites with only SNPs, `indel-only` for sites with only indels,
or `any` for all multiallelic sites, including mixed and other allele types.
The flag alone selects `any`. The default is `off`.
The rule examines the input to this step before the other QC rules are applied.
Use `--include-indels` if other indels should remain eligible under those rules.
Set `modules.qc_summary.rules.remove_multiallelic` to save the policy in YAML.

QC Summary counts all records at selected sites as failures and excludes
them from the reported passing subset. The input VCF stays intact.

```console
postgwas pipeline \
  --modules qc_summary \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results \
  --remove-multiallelic any
```

## CLI options

Run `postgwas pipeline --modules qc_summary --help` to see the options
in your installed version.

### QC options

| Option | What it changes and what QC reports | Packaged default |
|---|---|---|
| `--minimum-neglog10-p VALUE` | Sets a P-value cutoff. Enter `6` to allow P values up to 0.000001. QC reports how many variants exceed the cutoff. | Off |
| `--maximum-neglog10-p VALUE` | Counts variants above this −log₁₀(P) limit. For example, `8` flags P values smaller than 0.00000001. With both bounds set, QC reports each tail separately. | Off |
| `--missing-pvalue-action ACTION` | With a P-value cutoff set, QC counts variants with missing P values separately. Use `remove` to have them fail or `keep` to let them pass this check. | `remove` |
| `--minimum-maf VALUE` | Sets the minimum frequency of the less common allele in your study. QC reports how many variants fall below it. A minimum MAF of 1% accepts study AF from 1% through 99%. | 0.01 |
| `--maximum-maf VALUE` | Counts variants whose less common allele exceeds this frequency. A maximum of 0.40 flags MAF above 40%, regardless of which allele is less common. | Off |
| `--reference-af-column TAG` | Chooses the reference frequency INFO tag already present in the VCF. The concordance result identifies the tag used to compare against study `INFO/AF`. | `EUR` |
| `--maximum-af-difference VALUE` | Sets how far apart study and reference frequencies can be. QC reports how many variants exceed that difference. | 0.20, or 20 percentage points |
| `--missing-study-af-action ACTION` | When study AF is missing for MAF or the AF-difference check, `remove` counts the variant as failing that check and `keep` does not. Both report the missing count. | `remove` |
| `--missing-reference-af-action ACTION` | When reference AF is missing, `remove` counts the variant as failing the AF-difference check and `keep` does not. Both report the missing count. | `remove` |
| `--minimum-info VALUE` | Sets the lowest imputation quality score allowed. QC reports how many variants score below it. | 0.70 |
| `--maximum-info VALUE` | Sets the highest imputation quality score allowed. When set, QC reports how many variants score above it. | Off |
| `--missing-info-action ACTION` | Use `remove` to fail variants with missing imputation quality scores or `keep` to let them pass this check. QC still reports how many scores are missing. | `remove` |
| `--include-indels` | Turns off the SNP-only rule. Indels and other non-SNP records can appear in the QC-passed counts if they pass the remaining rules. | Off |
| `--remove-multiallelic [VALUE]` | Flags multiallelic sites under `off`, `snp-only`, `indel-only`, or `any`. Use the flag alone for `any`. | `off` |
| `--remove-palindromic` | Counts A/T and C/G SNPs whose study allele frequencies fall within the bounds below and excludes them from the reported passing subset. | Off |
| `--palindromic-af-lower VALUE` | Sets the inclusive lower frequency bound used to count variants when the palindromic rule is on. | 0.40 |
| `--palindromic-af-upper VALUE` | Sets the inclusive upper frequency bound used to count variants when the palindromic rule is on. | 0.60 |
| `--remove-mhc` | Counts variants inside the build-specific chromosome 6 MHC interval and excludes them from the reported passing subset. Both endpoints are included. | Off |
| `--qc-mhc-chrom CHROM` | Overrides the chromosome used by the MHC rule. Requires `--remove-mhc` or its YAML setting. | Build-specific YAML interval |
| `--qc-mhc-start POSITION` | Overrides the one-based inclusive start of the MHC interval. Requires the MHC rule to be enabled. | Build-specific YAML interval |
| `--qc-mhc-end POSITION` | Overrides the one-based inclusive end of the MHC interval. Requires the MHC rule to be enabled. | Build-specific YAML interval |
| `--sample-size-reference-quantile VALUE` | Chooses which percentile of usable input effective sample sizes (Neff) supplies the benchmark. QC reports that percentile and its Neff value. | 0.90 |
| `--sample-size-minimum-fraction VALUE` | Sets the low-Neff cutoff as a fraction of the benchmark. QC reports how many variants fall below it before and after QC. These variants can still pass. | Two-thirds |

For the reference comparison, use frequencies for the same allele and genome
build and a population appropriate for your study. A missing value inside a
record follows the relevant missing-value rule. A missing header declaration
stops validation before QC runs.

### Pipeline options

| Option | When to use it |
|---|---|
| `--modules qc_summary` | Select QC. Supply only this target to assess the entry VCF before any other analysis. |
| `--vcf PATH` | Give the path to the harmonised, indexed input VCF. |
| `--dataset-id NAME` | Set the dataset name used in reports and filenames. |
| `--output-directory PATH` | Choose where the pipeline saves its numbered step directories. |
| `--run-config PATH` | Load a pipeline YAML. Explicit CLI values override the same YAML settings. |
| `--resume` | Reuse validated results when possible. This is the default. |
| `--overwrite` | Start fresh and replace previous run outputs. Use this in place of `--resume`. |
| `--hide-screen` | Hide terminal output while keeping the screen log. |
| `--threads N` | Set the total CPU-thread budget. |
| `--memory-gb GB` | Set the pipeline memory budget in gigabytes. |
| `--seed N` | Set the seed for pipeline steps that use randomness. The QC counts are deterministic. |
| `--help`, `-h` | Show the options for the selected pipeline steps and exit. |
| `--apply-filter` | Add [filtering](filtering.md) to the plan. This can change which variants reach QC. |
| `--apply-imputation` | Add [summary-statistics imputation](imputation.md). This can change the VCF that reaches QC. |
| `--apply-visualization` | Add a [Manhattan plot](visualization.md) to the workflow. |

The last four switches add analyses with their own input or resource
requirements. Inspect the help for the combined plan before you run it. If
the plan includes both QC and filtering, a shared CLI policy flag applies
to both. Use separate YAML module settings when they need different values.

## Outputs

The paths below are relative to the numbered QC step directory, such as
`results/01_qc_summary/`. The scientific reports contain **summary counts
and metrics**. For example, the rule TSV tells you how many variants exceeded
the P-value cutoff, while the assessment JSON holds the same result in
structured form. These reports contain no variant-by-variant list.

### Scientific reports

| File | What it contains |
|---|---|
| `reports/<dataset>_<build>_qc_report.html` | QC outcome, a rule results table, side-by-side variant metrics, input validation and sources, and links to run files. |
| `qc_summary/<dataset>_<build>_vcf_qc_metrics.tsv` | One row per metric. Columns show the metric group, metric name, and side-by-side values for all input variants and variants passing all checks. |
| `qc_summary/<dataset>_<build>_vcf_qc_rule_results.tsv` | One row per rule, reason, or inactive check. The report gives the pass condition, action, variant count, and overlap counts. Percentages use all input variants as the denominator. |
| `qc_summary/<dataset>_<build>_qc_summary.csv` | One row per dataset with the input, passing, and failing counts, percent passed, and count failing multiple checks. |
| `qc_summary/<dataset>_<build>_qc_assessment.json` | The full structured assessment, including `raw` and `qc_passed` metrics, rule details, settings, VCF validation, and provenance. |

For scripts that read earlier exports, use `input_variants`, `passed_all_checks`,
and `failed_at_least_one_check` in the summary CSV in place of `raw_variants`,
`qc_passed_variants`, and `excluded_variants`. `percent_passed` is on a
0–100 scale. The metrics TSV pairs the earlier `raw` and `qc_passed` rows into
`all_input_variants` and `variants_passing_all_checks` columns. In the rule TSV,
`variant_count` gives the number of variants that failed a rule or matched a
specific reason. For a reason row, `action` tells you whether those variants
passed or failed that check. A zero is a measured count. A blank numeric cell
means the value is unavailable or does not apply.
Use the assessment JSON for structured settings and validation details.

### Run records

| File | What it contains |
|---|---|
| `qc_summary/<dataset>_<build>_qc_resolved.yaml` | The input path, QC thresholds, missing-value actions, VCF field mappings, and compute settings used after applying YAML and CLI overrides. |
| `qc_summary/<dataset>_<build>_qc.log` | The QC step's audit log. It records validation, resolved rules, execution stages and timings, warnings or errors, report paths, and the final status. |
| `qc_summary/<dataset>_<build>_qc_complete.yaml` | The QC completion record. It stores the configuration digest, fingerprints of the input and reports, and key metrics. PostGWAS uses it to verify previously completed QC output. |
| `qc_summary/<dataset>_qc_preflight.log` | Early QC errors that occur before the step can open a build-specific log, such as an invalid or missing genome-build declaration. It is written when needed. |

The pipeline also saves workflow records under the **pipeline output root**,
for example `results/run_metadata/`, outside the numbered step directory.

| File | What it contains |
|---|---|
| `run_metadata/screen.log` | The pipeline's terminal transcript, including progress and messages in order. It is saved even when you use `--hide-screen`. |
| `run_metadata/input_validation.yaml` | The pipeline's startup audit. It records input paths, file checks and failures, and checks deferred until an earlier step generates the required input. |
| `run_metadata/checkpoints/<step>_qc_summary.yaml` | The pipeline stage checkpoint. It records the stage's inputs, outputs, and state so validated work can be reused. |
| `run_metadata/checkpoints/checkpoint_events.log` | Checkpoint decisions, such as reuse, restart, or refusal, when those decisions are logged. |

### Read the report

Start with the input, passing, and flagged counts. Each input variant is
counted once as either passing or flagged. Review the individual rules to see
why variants were flagged.

For example, suppose 20 variants exceed the P-value cutoff, 10 fail the
imputation quality rule, and 5 fail both. If these are the only failures, the
report shows **25 flagged variants** overall. The rule counts are still 20
and 10. Each rule also shows how many variants failed that rule alone and how
many failed it alongside another rule.

The **QC-passed** metrics describe the records that passed every active rule.
They can help you compare the input with the passing subset. Check why a variant
failed before drawing conclusions about quality. For example, an MHC exclusion
reflects the scope of your analysis. For imputation quality, read the score
provenance to see whether the value was measured in the study, taken from a
reference, or assigned as a fixed value.

Each report also profiles the effective sample size (Neff) for all input
variants and, separately, for the variants passing QC rules: how many values
are usable, their minimum, maximum, mean, and standard deviation, and two
diagnostics. The low-Neff diagnostic counts values below the threshold set by
`--sample-size-reference-quantile` and `--sample-size-minimum-fraction` (see
[QC options](#qc-options)); see [How QC calculates the counts](#how-qc-calculates-the-counts) for how that threshold is derived from your input. A
separate, YAML-only upper-tail diagnostic counts values above a high multiple
of the standard deviation (`rules.sample_size_outlier_standard_deviations`, 5
by default), which can flag an implausibly high reported sample size. Neither
diagnostic removes variants from the passing subset.

## Next steps

### If the step fails

| What you see | What to check |
|---|---|
| The pipeline refuses the VCF | Check the pipeline input-validation audit for the VCF, index, sample count, and required PostGWAS metadata. If the VCF was prepared outside PostGWAS, run harmonisation on the original summary statistics. |
| QC reports missing INFO or FORMAT declarations | Read the QC log for the missing tags. Confirm that the input and configured reference-frequency tag match. |
| QC cannot determine the genome build | Check for a single supported `##genome_build` header. The step's `qc_summary/<dataset>_qc_preflight.log` records early failures when the build cannot be determined. |
| Resume refuses a result | Check the checkpoint event log for an output that changed after validation. Review it before using `--overwrite`. |

### How QC calculates the counts

PostGWAS reads the configured summary-statistics fields with one
`bcftools query` and evaluates the rules independently. It uses a temporary
table and two streaming passes to calculate the effective sample size
statistics and then the per-rule and combined results. The threshold for low
Neff is calculated from the input once and reused for both subsets. The
temporary table requires disk space proportional to the number of records and
is removed after the assessment. The resolved YAML records field mappings and
MHC intervals. The log and completion record provide the audit trail.

[GWAS-VCF specification](https://pmc.ncbi.nlm.nih.gov/articles/PMC7805039/) ·
[bcftools query documentation](https://samtools.github.io/bcftools/bcftools.html) ·
[LDSC low-sample-size rule](https://github.com/bulik/ldsc/blob/master/munge_sumstats.py)
