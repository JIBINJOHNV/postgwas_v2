# Run GWAS-VCF filtering

<a id="gwas-vcf-filtering"></a>

Use filtering to create an indexed GWAS-VCF containing variants that pass your
rules. The pipeline uses that new VCF for later analyses. To see how many
variants would pass without creating a filtered VCF, use
[QC summary](qc-summary.md).

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
  - [Run filtering using the defaults](#run-filtering-using-the-defaults)
  - [Save and reuse a policy](#save-and-reuse-a-policy)
  - [Explicit filtering policy](#explicit-filtering-policy)
  - [Keep an audit copy of all variants](#keep-an-audit-copy-of-all-variants)
- [CLI options](#cli-options)
  - [Filtering options](#filtering-options)
  - [Pipeline options](#pipeline-options)
- [Outputs](#outputs)
  - [Scientific reports](#scientific-reports)
  - [Run records](#run-records)
  - [Read the counts](#read-the-counts)
- [Next steps](#next-steps)
  - [If the step fails](#if-the-step-fails)
  - [How filtering applies the rules](#how-filtering-applies-the-rules)

## Input requirements

Start with an indexed, single-sample PostGWAS-harmonised GWAS-VCF. Keep its
`.tbi` or `.csi` index beside it. The VCF needs a supported
`##genome_build=<build>` declaration, the PostGWAS provenance headers, and
the required INFO and FORMAT fields. The pipeline checks these declarations
and requires exactly one sample column before filtering starts.

For the packaged frequency comparison, the VCF must contain `INFO/EUR`. Set
`--reference-af-column` if your study uses a different compatible reference
tag. The step uses the configured `bcftools`, `tabix`, and `bash`
executables. [bcftools filtering documentation](https://samtools.github.io/bcftools/bcftools.html)

## Command examples

<a id="pipeline-mode"></a>

### Run filtering using the defaults

Replace the input path and dataset ID in this command.

```console
postgwas pipeline \
  --modules sumstat_filter \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results/filtering
```

For this GRCh37 example, the passing VCF is
`results/filtering/01_filter_pre_imp/STUDY_GRCh37_filtered.vcf.gz`.

With the packaged settings, records need a study minor allele frequency of at
least 1%, an imputation quality score of at least 0.70, and a study–reference
allele-frequency difference of no more than 20 percentage points. The SNP-only
rule is active. P-value bounds, upper MAF and INFO bounds, the palindromic rule,
and MHC exclusion are off by default.

### Save and reuse a policy

Export a **pipeline configuration** for use with `--run-config`.

```console
postgwas pipeline --modules sumstat_filter --help
postgwas config export --pipeline sumstat_filter --style full --output filtering.yaml
postgwas config validate --config filtering.yaml
```

Edit the filtering settings under `modules.filtering`, then run:

```console
postgwas pipeline \
  --modules sumstat_filter \
  --run-config filtering.yaml \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results/filtering_configured
```

You can also supply the VCF through `modules.filtering.inputs.vcf`. An explicit
CLI value overrides the matching YAML setting.

### Explicit filtering policy

This example uses every filtering-policy option. It keeps P values between
approximately 10⁻¹⁰ and 5×10⁻⁸ and MAF between 1% and 20%. It uses `INFO/EUR`
for the reference comparison and assumes an imputation quality score for which
an upper bound of 1.0 is appropriate. Choose the reference tag and score bounds
that match your data. The command allows indels and other non-SNP records to
pass if they meet the other rules. It excludes palindromic SNPs within the
specified study allele-frequency range and variants in the GRCh37 MHC interval.
It also saves a soft-filter VCF containing all input records for review.

```console
postgwas pipeline \
  --modules sumstat_filter \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results/filtering_custom \
  --minimum-neglog10-p 7.30103 \
  --maximum-neglog10-p 10 \
  --minimum-maf 0.01 \
  --maximum-maf 0.20 \
  --reference-af-column EUR \
  --maximum-af-difference 0.20 \
  --minimum-info 0.70 \
  --maximum-info 1.0 \
  --missing-pvalue-action remove \
  --missing-study-af-action remove \
  --missing-reference-af-action remove \
  --missing-info-action remove \
  --include-indels \
  --remove-palindromic \
  --palindromic-af-lower 0.40 \
  --palindromic-af-upper 0.60 \
  --remove-mhc \
  --mhc-chrom 6 \
  --mhc-start 28477797 \
  --mhc-end 33448354 \
  --write-soft-filter-vcf
```

MHC endpoints are one-based and inclusive. When MHC exclusion is enabled,
omitted coordinates come from the VCF build's configured interval. The
packaged intervals are GRCh37 `6:28,477,797–33,448,354` and GRCh38
`6:28,510,120–33,480,577`. Supply custom coordinates on the input VCF's
genome build. PostGWAS validates the interval and checks that the chromosome
is declared in the VCF header. Verify the VCF build before reusing an interval. [GRCh37 MHC coordinates](https://www.ncbi.nlm.nih.gov/grc/human/regions/MHC?asm=GRCh37) · [GRCh38 MHC coordinates](https://www.ncbi.nlm.nih.gov/grc/human/regions/MHC?asm=GRCh38)

### Keep an audit copy of all variants

Add `--write-soft-filter-vcf` to save a separate indexed VCF containing
all input records. A failed record carries a FILTER ID for each removal rule
it fails. The pipeline continues with the passing VCF.

```console
postgwas pipeline \
  --modules sumstat_filter \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results/filtering_audit \
  --write-soft-filter-vcf
```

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
Set `modules.filtering.remove_multiallelic` to save the policy in YAML.

BCFtools removes every record at each selected position from the hard-filtered
VCF. With `--write-soft-filter-vcf`, the audit VCF retains these records
with the configured `PGWAS_MULTIALLELIC` FILTER ID.

```console
postgwas pipeline \
  --modules sumstat_filter \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results \
  --remove-multiallelic any
```

## CLI options

Run `postgwas pipeline --modules sumstat_filter --help` to see the options
in your installed version.

### Filtering options

| Option | What it changes and what filtering does | Packaged default |
|---|---|---|
| `--minimum-neglog10-p VALUE` | Variants pass when `FORMAT/LP` is at or above this minimum. Enter `−log10(P)`. A value of `7.30103` corresponds to approximately `P ≤ 5×10⁻⁸`. | Off |
| `--maximum-neglog10-p VALUE` | Variants pass when `FORMAT/LP` is at or below this maximum. For example, `10` keeps `P ≥ 1e-10`. | Off |
| `--missing-pvalue-action ACTION` | With a P-value bound active, use `remove` to fail variants with a missing P value or `keep` to let them pass. | `remove` |
| `--minimum-maf VALUE` | Variants pass when study minor allele frequency (`MAF = min(AF, 1 − AF)`) is at or above this minimum. | 0.01 |
| `--maximum-maf VALUE` | Variants pass when study MAF is at or below this maximum. For example, `0.2` accepts study ALT frequencies of `AF ≤ 0.2` or `AF ≥ 0.8`. | Off |
| `--reference-af-column TAG` | Chooses the VCF INFO tag that supplies the reference allele frequency for study/reference concordance. | `EUR` |
| `--maximum-af-difference VALUE` | Variants pass when the absolute study–reference allele-frequency difference is at or below this maximum. | 0.20, or 20 percentage points |
| `--missing-study-af-action ACTION` | When study AF is missing for an enabled MAF or AF-difference filter, `remove` excludes the variant and `keep` lets it through that filter. | `remove` |
| `--missing-reference-af-action ACTION` | When reference AF is missing for the enabled AF-difference filter, `remove` excludes the variant and `keep` lets it through that filter. | `remove` |
| `--minimum-info VALUE` | Variants pass when imputation quality is at or above this minimum. | 0.70 |
| `--maximum-info VALUE` | Variants pass when imputation quality is at or below this maximum. Accepts 0 through 2, inclusive. Use the score provenance to choose a cutoff. | Off |
| `--missing-info-action ACTION` | Use `remove` to fail variants with a missing imputation quality score, or `keep` to let them pass. | `remove` |
| `--include-indels` | Lets indels and other non-SNP records pass if they meet the other active rules. Off by default, so only SNPs pass. | Off |
| `--remove-multiallelic [VALUE]` | Removes multiallelic sites under `off`, `snp-only`, `indel-only`, or `any`. Use the flag alone for `any`. | `off` |
| `--remove-palindromic` | Fails A/T and C/G SNPs whose study allele frequency falls within the bounds below. | Off |
| `--palindromic-af-lower VALUE` | Inclusive lower frequency bound used when the palindromic rule is active. | 0.40 |
| `--palindromic-af-upper VALUE` | Inclusive upper frequency bound used when the palindromic rule is active. | 0.60 |
| `--remove-mhc` | Fails variants inside the build-specific MHC interval. Both endpoints are included. | Off |
| `--mhc-chrom CHROM` | Overrides the chromosome used by `--remove-mhc` for the build inferred from the input VCF. Requires `--remove-mhc` (or its YAML setting) to be active. | Build-specific `mhc_regions` entry |
| `--mhc-start POSITION` | Overrides the one-based inclusive MHC start for the inferred build. Requires the MHC rule to be enabled. | Build-specific `mhc_regions` entry |
| `--mhc-end POSITION` | Overrides the one-based inclusive MHC end for the inferred build. Requires the MHC rule to be enabled. | Build-specific `mhc_regions` entry |
| `--write-soft-filter-vcf` | Also writes an indexed audit VCF that retains every input record, with FILTER IDs for each active rule it fails. The hard-filtered VCF remains the pipeline output used downstream. | Off |

Compare frequencies for the same allele and use a reference population
appropriate for the study. Read the VCF's imputation-score provenance before
setting `--maximum-info`. Both filtering and QC summary leave it unset by
default.

### Pipeline options

| Option | When to use it |
|---|---|
| `--modules sumstat_filter` | Select filtering. Combine with other names, for example `--modules sumstat_filter qc_summary`, to run them in the same pipeline. |
| `--vcf PATH` | Give the path to the harmonised, indexed input VCF. |
| `--dataset-id NAME` | Set the dataset name used in reports and filenames. |
| `--output-directory PATH` | Choose where the pipeline saves its numbered step directories. |
| `--run-config PATH` | Load a pipeline YAML. Explicit CLI values override the same YAML settings. |
| `--resume` | Reuse validated results when possible. This is the default. |
| `--overwrite` | Start fresh and replace previous run outputs. Use this in place of `--resume`. |
| `--hide-screen` | Hide terminal output while keeping the screen log. |
| `--threads N` | Set the total CPU-thread budget. |
| `--memory-gb GB` | Set the pipeline memory budget in gigabytes. |
| `--seed N` | Set the seed for pipeline steps that use randomness. Filtering's rule evaluation is deterministic. |
| `--help`, `-h` | Show the options for the selected pipeline steps and exit. |
| `--apply-filter` | Add filtering before another selected analysis. Use `--modules sumstat_filter` for a filtering-only run. |
| `--apply-imputation` | Add [summary-statistics imputation](imputation.md) to the plan. |
| `--apply-visualization` | Add a [Manhattan plot](visualization.md) to the plan. |

Additional analysis steps can have their own input or resource requirements. Inspect the help for the combined plan before you run it. If
the plan includes both filtering and QC summary, a shared CLI policy flag
applies to both. Use separate YAML module settings when they need different
values. To request filtering before another analysis, see the
[pipeline workflow](../core/pipeline-workflow.md).

## Outputs

In the file-validation report, **Chromosomes with variants** lists
chromosomes with retained records. **Contigs declared in VCF header** lists
the header declarations, which can include chromosomes with no retained
variants. Counts come from [bcftools index statistics](https://samtools.github.io/bcftools/bcftools.html#index).

Paths below are relative to the numbered filtering step directory. A
filtering-only run uses `01_filter_pre_imp/`. Filtering after imputation
uses the numbered `filter_post_imp` directory.

### Scientific reports

| File | What it contains |
|---|---|
| `<dataset>_<build>_filtered.vcf.gz` | The variants that pass every active filtering rule. |
| `<dataset>_<build>_filtered.vcf.gz.tbi` | The Tabix index for the passing VCF. |
| `<dataset>_<build>_soft_filtered.vcf.gz` | Every input record, with FILTER IDs for each removal rule the record fails. Produced when `--write-soft-filter-vcf` is enabled. |
| `<dataset>_<build>_soft_filtered.vcf.gz.tbi` | The Tabix index for the optional audit VCF. |
| `qc_summary/<dataset>_<build>_filter_reason_summary.tsv` | Rule counts and actions, followed by first-failure audit rows and reconciliation totals. |
| `qc_summary/<dataset>_<build>_filter_summary.csv` | Overall input, passing, and removed counts, plus separate rule and first-failure audit rows, input validation, and report paths. |
| `reports/<dataset>_<build>_filter_report.html` | Input validation, before-and-after counts, results by rule, first-failure accounting, resolved settings, and links to the supporting files. |
| `<dataset>_<build>_mhc_exclude.bed` | The MHC interval used for filtering in zero-based, half-open BED coordinates. Produced when MHC exclusion is active. |

### Run records

| File | What it contains |
|---|---|
| `logs/<dataset>_<build>_filter_gwas_vcf_bcftools.log` | The resolved configuration, software commands and versions, input checks, timing, warnings or errors, and final status. |
| `logs/<dataset>_filter_preflight.log` | Early filtering errors that occur before a build-specific log can be opened. |

The pipeline also saves workflow records under the **pipeline output root**,
for example `results/run_metadata/`, outside the numbered step directory:
its screen transcript, input-validation audit, and a per-step checkpoint
record used to decide whether `--resume` can reuse this step's results.

### Read the counts

The main rule table shows **Reason**, **Variant count**, and **Action**.
The count is the number of input variants that matched the reason. An
`EXCLUDE` action removes those variants. A `KEEP` action lets them pass this
check. They can still fail another rule.

Expand **Removal accounting and FILTER IDs** for the first-failure audit.
For example, if 20 variants fail MAF and 10 fail imputation quality, with five
failing both, the result is 25 distinct removals. If MAF comes first, the
audit assigns 20 removals to MAF and five to imputation quality.

In the CSV and TSV, use `record_type=rule` for counts by reason and
`record_type=primary_removal` for the first-failure counts. Both use the
`variant_count` column. Sum only the primary-removal rows to reconcile
the number of variants removed from the filtered VCF.

## Next steps

### If the step fails

| What you see | What to check |
|---|---|
| The pipeline refuses the VCF | Check the pipeline input-validation audit for the VCF, index, sample count, and required PostGWAS metadata. If the VCF was prepared outside PostGWAS, run harmonisation on the original summary statistics. |
| Filtering refuses to start | Read the preflight or service log for a missing or malformed PostGWAS provenance header, an unsupported build declaration, a missing required INFO or FORMAT tag, or an active MHC rule whose chromosome is absent from the VCF header. |
| The input declares a PostGWAS FILTER ID | The input header already contains a configured removal ID. Start from the original harmonised VCF so the audit describes the current filtering run. |
| No variants pass | Review your cutoffs and missing-value rules. Filtering stops before publishing a new VCF when no records pass. |
| Filter-reason reconciliation fails | The observed variant counts disagree with the rule audit or with the expected audit VCF count. The log records the discrepancy and the step stops before publishing results. |
| Resume refuses a result | Check the checkpoint event log for an output that changed after validation. Review it before using `--overwrite`. |

### How filtering applies the rules

Filtering builds the passing VCF from the active rules. A separate pass
counts failures by rule. When you request the soft-filtered VCF, that pass
also saves the tagged records. PostGWAS checks that the difference between
the input and passing counts agrees with the number of distinct removals in
the audit. The optional soft-filtered VCF must contain the same number of
records as the input. The step publishes the VCFs and reports after these
checks pass.
