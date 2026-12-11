# Run imputation

Run `postgwas pipeline --modules imputation` with an indexed, harmonised
GWAS-VCF. The pipeline prepares the chromosome tables and runs PRED-LD to
estimate association statistics for variants missing from the VCF.

**PostGWAS runs harmonisation again after PRED-LD finishes.** The same
imputation command combines the observed variants with eligible imputed
variants, runs harmonisation on that combined dataset, and validates the
final GWAS-VCF. See [what happens after PRED-LD](#re-harmonise-and-validate-the-imputed-results).

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
  - [Run imputation using the defaults](#run-imputation-using-the-defaults)
  - [Use a custom effect allele frequency reference](#use-a-custom-effect-allele-frequency-reference)
  - [Set options for re-harmonisation](#set-options-for-re-harmonisation)
  - [Use a run configuration](#use-a-run-configuration)
- [Allele-frequency references](#allele-frequency-references)
  - [Reference-frequency check](#reference-frequency-check)
- [CLI options](#cli-options)
  - [Inputs and dataset selection](#inputs-and-dataset-selection)
  - [Variant scope](#variant-scope)
  - [Run controls](#run-controls)
  - [Imputation settings](#imputation-settings)
  - [Effect allele frequency](#effect-allele-frequency)
  - [Sample counts and INFO](#sample-counts-and-info)
  - [Additional pipeline steps](#additional-pipeline-steps)
  - [Re-harmonisation CLI options](#re-harmonisation-cli-options)
  - [YAML settings and defaults](#yaml-settings-and-defaults)
- [Processing steps](#processing-steps)
  - [Validate inputs and prepare chromosome tables](#validate-inputs-and-prepare-chromosome-tables)
  - [TOP-LD pair validation](#top-ld-pair-validation)
  - [Estimate effect allele frequency](#estimate-effect-allele-frequency)
  - [Palindromic variants](#palindromic-variants)
  - [Sample size and case-control counts](#sample-size-and-case-control-counts)
  - [Imputation quality score (INFO)](#imputation-quality-score-info)
  - [Re-harmonise and validate the imputed results](#re-harmonise-and-validate-the-imputed-results)
- [Outputs](#outputs)
- [Next steps](#next-steps)

## Input requirements

| Input | What to provide |
| --- | --- |
| Study VCF | Pass an indexed, single-sample PostGWAS-harmonised GWAS-VCF to `--vcf`. |
| PRED-LD reference | Pass the TOP-LD panel root to `--imputation-ld-reference`. The root contains `TOP_LD/EUR/SNV/` for a European panel. |
| Build and population | Set `--genome-build` to the build of both the study VCF and the LD panel. Set `--population` to the LD panel population appropriate for the study. |
| Harmonisation references | Pass the [harmonisation resource directory](../harmonisation/references.md) to `--resource-directory`. PostGWAS uses these resources after imputation to align the combined variants and write the final VCFs. |

Choose a dataset ID and an output directory. Verify the [installed software](../getting-started/installation.md),
including `bcftools` and the configured liftover plugin.

## Command examples

### Run imputation using the defaults

Replace the example paths and match the build and population to your files.
This command runs both PRED-LD and the subsequent harmonisation step.

```console
postgwas pipeline \
  --modules imputation \
  --vcf /project/input/Study_GRCh38_merged.vcf.gz \
  --imputation-ld-reference /project/references/pred_ld \
  --resource-directory /project/references/gwas2vcf \
  --genome-build GRCh38 \
  --population EUR \
  --dataset-id Study \
  --output-directory /project/results/imputation
```

### Use a custom effect allele frequency reference

This example uses `INFO/EUR` to [check the estimated effect allele frequency](#reference-frequency-check)
before harmonisation. A difference of up to 0.10 passes the check.

```console
postgwas pipeline \
  --modules imputation \
  --vcf /project/input/Study_GRCh38_merged.vcf.gz \
  --imputation-ld-reference /project/references/pred_ld \
  --resource-directory /project/references/gwas2vcf \
  --genome-build GRCh38 \
  --population EUR \
  --dataset-id Study \
  --imputation-af-reference /project/references/GRCh38_EUR.vcf.gz \
  --imputation-af-info-tag EUR \
  --imputation-maximum-af-difference 0.10 \
  --output-directory /project/results/imputation_custom_reference
```

### Set options for re-harmonisation

Use the same pipeline command to configure the harmonisation step. This
example uses ALFA EUR, removes indels and palindromic SNPs with MAF of at
least 0.42, and adds a concordance report for the combined dataset.

```console
postgwas pipeline \
  --modules imputation \
  --vcf /project/input/Study_GRCh38_merged.vcf.gz \
  --imputation-ld-reference /project/references/pred_ld \
  --resource-directory /project/references/gwas2vcf \
  --genome-build GRCh38 \
  --population EUR \
  --dataset-id Study \
  --orientation-af-source ALFA \
  --orientation-af-column EUR \
  --comparison-af-source ALFA \
  --comparison-af-column EUR \
  --remove-indels \
  --remove-palindromic \
  --palindromic-maf-min 0.42 \
  --validate \
  --output-directory /project/results/imputation_custom_harmonisation
```

### Use a run configuration

Export the pipeline configuration, edit it, and add
`--run-config /project/imputation.yaml` to your imputation command.

```console
postgwas config export \
  --pipeline imputation \
  --style full \
  --output /project/imputation.yaml
```

## Allele-frequency references

| Source | What it provides |
| --- | --- |
| Study VCF and TOP-LD | The study VCF provides observed effect allele frequencies. TOP-LD identifies which input variants contribute to the [frequency estimate](#estimate-effect-allele-frequency) and provides the direction of their LD. |
| Imputation comparison VCF | The reference effect allele frequency for checking a newly imputed variant before harmonisation. PostGWAS uses the configured comparison panel unless you provide a custom imputation VCF and INFO tag. |
| Harmonisation reference panels | The orientation table helps determine allele order and strand. The comparison VCF supplies population frequencies for annotation and QC of the harmonised results. [Panel selection](../harmonisation/run-harmonisation.md#allele-frequency-references) |

### Reference-frequency check

PostGWAS compares the estimated effect allele frequency with the reference
frequency for the same chromosome, position, REF, and ALT in the same build.

| Result | Decision for the imputed variant |
| --- | --- |
| Difference is at or below the cutoff | It passes the frequency check. An estimate of 0.25 and a reference value of 0.24 differ by 0.01. |
| Difference is above the cutoff | It is excluded from the table sent to harmonisation. |
| Reference frequency is missing | PostGWAS records the missing comparison. The variant can continue if it passes the other imputation checks. |
| Estimated frequency is missing | The variant is excluded from the table sent to harmonisation. |

If you provide a custom reference, use both `--imputation-af-reference` and
`--imputation-af-info-tag`. The indexed VCF must cover the selected chromosomes
with matching labels. Its INFO tag must describe the selected population and
contain one floating-point value per alternate allele (`Number=A, Type=Float`).
[VCF specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf)

## CLI options

Run `postgwas pipeline --modules imputation --help` to see the options in your
installed version.
Explicit CLI values override the corresponding YAML settings.

### Inputs and dataset selection

| Option | What it does |
| --- | --- |
| `--modules MODULE [MODULE ...]` | Select `imputation` for this workflow. You can also select other supported downstream analyses. |
| `--vcf PATH` | **Required.** Indexed, single-sample PostGWAS GWAS-VCF. The pipeline builds the chromosome-level PRED-LD inputs from this file. |
| `--dataset-id NAME` | **Required.** Names the dataset and its outputs. Use only ASCII letters, digits, underscores, and hyphens. YAML key `run.dataset_id`. |
| `--output-directory PATH` | **Required.** Root for results, reports, and checkpoints. YAML key `run.output_directory`. |
| `--imputation-ld-reference PATH` | **Required.** Root of the PRED-LD panel. For the EUR TOP-LD example, supply the directory above `TOP_LD/EUR/SNV/`. YAML key `modules.imputation.ld_reference_directory`. |
| `--resource-directory PATH` | **Required.** PostGWAS harmonisation resource root for creating the final GWAS-VCFs. YAML key `resources.root`. |
| `--genome-build BUILD` | **Required.** Declare `GRCh37` or `GRCh38` for the LD panel. The value must match the VCF build. YAML key `modules.imputation.genome_build`. |
| `--population CODE` | Select the LD panel population. Choices are `EUR`, `AFR`, `EAS`, `SAS`, and `AMR`. Match it to the study and installed panel. |
| `--run-config PATH` | Read a run YAML for the selected analyses. Explicit CLI values override matching YAML settings. The metadata methods can be set in YAML or overridden on the CLI. |
| `-h`, `--help` | Show the resolved workflow, its CLI options, and command examples. |

### Variant scope

| Option | What it does |
| --- | --- |
| `--imputation-palindromic-action ACTION` | `harmonise` sends eligible palindromic variants to re-harmonisation. `exclude` withholds palindromic variants above the MAF cutoff. Default is `harmonise`. YAML key `modules.imputation.palindromic_action`. |
| `--imputation-palindromic-maf-cutoff MAF` | Withhold palindromic variants with MAF strictly above this cutoff when the action is `exclude`. Allowed range is `0 < MAF ≤ 0.50`. Default is `0.40`. YAML key `modules.imputation.palindromic_maf_cutoff`. |

These settings apply to newly imputed variants before harmonisation.
See [re-harmonisation CLI options](#re-harmonisation-cli-options) for filters
that apply to the combined results.

### Run controls

| Option | What it does |
| --- | --- |
| `--threads N` | Set the total CPU-thread budget across concurrent tasks. PostGWAS resolves it automatically when omitted. |
| `--memory-gb GB` | Set the total memory budget. The scheduler uses it to limit concurrent chromosome workers. |
| `--seed N` | Set the shared random seed used by pipeline steps with randomised operations. |
| `--resume` | Reuse validated completed stages and continue from the first incomplete stage. Mutually exclusive with `--overwrite`. |
| `--overwrite` | Restart the workflow and replace eligible outputs from the previous run. Mutually exclusive with `--resume`. |
| `--hide-screen` | Suppress terminal display and keep writing the screen log. |

### Imputation settings

| Option | What it does |
| --- | --- |
| `--imputation-engine ENGINE` | Select the imputation engine. The supported value is `pred_ld`. |
| `--ref NAME` | Select the LD reference mode. The supported value is `TOP_LD`. |
| `--imputation-r2-threshold R2` | Set the minimum LD r² for tagging with linked variants. |
| `--imputation-minimum-maf MAF` | Set the minimum reference minor allele frequency for PRED-LD. |
| `--duplicate-id-policy POLICY` | Resolve conflicting formatter IDs after exact repeats are collapsed. `exclude_all` removes all conflicting rows and `error` stops. `lowest_p` selects the smallest P and keeps the first input row when all ranks are missing or the best rank is tied. `most_significant`, `highest_maf`, and `highest_info` require a unique best rank and exclude groups with missing ranks or tied winners. |
| `--correlation-method METHOD` | Select `pearson` or `spearman` for the beta and Z correlations in post-processing QC. |

### Effect allele frequency

| Option | What it does |
| --- | --- |
| `--imputation-af-method METHOD` | Mean or median of allele frequencies from LD-linked input variants. Frequencies are aligned using the LD sign before calculation. Default is `mean`. |
| `--imputation-af-reference VCF` | Optional bgzip-compressed `.vcf.gz` with a `.tbi` or `.csi` index. Its INFO field must provide allele-specific frequencies for the selected genome build and population. Supply `--imputation-af-info-tag` with this option. |
| `--imputation-af-info-tag TAG` | INFO tag in the imputation reference VCF. For example, `EUR` selects `INFO/EUR`. The header must declare one floating-point frequency per alternate allele (`Number=A, Type=Float`). |
| `--imputation-maximum-af-difference VALUE` | Remove an imputed variant before re-harmonisation if the absolute difference between its estimated effect allele frequency and the reference frequency for the same allele exceeds this value. Allowed range is 0 to 1. Default is `0.20` with the packaged QC settings. YAML key `modules.imputation.allele_frequency.maximum_difference`. |

### Sample counts and INFO

| Option | What it does |
| --- | --- |
| `--imputation-sample-count-method METHOD` | Mean or median of sample counts from LD-linked input variants. Default is `mean`. |
| `--imputation-info-score-method METHOD` | Mean or median of INFO scores from LD-linked input variants. Default is `mean`. |

### Additional pipeline steps

| Option | What it does |
| --- | --- |
| `--apply-filter` | Add variant filtering before and after imputation when used in this workflow. |
| `--apply-imputation` | Add imputation to a workflow selected for another analysis. Selecting `--modules imputation` already includes this step. |
| `--apply-visualization` | Add a Manhattan plot to the workflow. |

### Re-harmonisation CLI options

Pass these options to `postgwas pipeline --modules imputation` to control the
harmonisation that runs after PRED-LD. They use the same policy definitions
as standalone harmonisation.

| Policy | Options | Effect on the combined dataset |
| --- | --- | --- |
| Reference panels | `--orientation-af-source`, `--orientation-af-column`, `--comparison-af-source`, `--comparison-af-column` | Select the orientation and comparison resources. The comparison panel also supplies the earlier imputation frequency lookup when a custom AF VCF is absent. |
| Chromosome, indel, and region filters | `--exclude-chr-x`, `--remove-indels`, `--remove-mhc`, and `--mhc-chrom`, `--mhc-start`, `--mhc-end` | Apply the enabled filters during harmonisation. Region coordinates are one-based, inclusive, and use the input build. |
| Multiallelic sites | `--remove-multiallelic [VALUE]` | Apply the harmonisation site policy to the imputed summary statistics. Choose `off` (default), `snp-only`, `indel-only`, or `any`. If filtering and re-harmonisation are both in the workflow, use `--harmonisation-remove-multiallelic` for the re-harmonisation step. |
| Palindromic SNPs | `--remove-palindromic`, `--palindromic-maf-min` | After harmonisation checks the effect allele frequency, exclude palindromic SNPs at or above the selected MAF. |
| Field and allele handling | Strand, EAF, INFO, and P-value options | Apply the resolved policies when aligning alleles, checking frequency and INFO, handling reported zero P values, and writing raw P values. [Harmonisation CLI reference](../harmonisation/run-harmonisation.md#cli-options) |
| Additional output | `--validate`, `--keep_gwas2vcf_intermediate` | Request concordance between the generated table and the final same-build VCF, or retain the merged adapter VCF and its index. |

With `--apply-filter`, `--remove-mhc` controls the pipeline filtering steps.
Use `--harmonisation-remove-mhc` to control the harmonisation step.
The workflow's help shows the applicable names whenever options overlap.

<!-- GENERATED: RE-HARMONISATION CLI OPTIONS -->

### YAML settings and defaults

[Export a run configuration](#use-a-run-configuration) to see the packaged
settings. Imputation settings live under `modules.imputation` and
re-harmonisation settings under `modules.harmonisation`.
`modules.imputation.allele_frequency` contains `reference_vcf`,
`reference_info_tag`, and `maximum_difference`.

PRED-LD worker scheduling, reference filename templates, and ID sampling
are configured under `modules.imputation.engines.pred_ld`. Preflight checks
that the run's `execution.memory_gb` budget can fit at least one configured
worker reservation. These reservations guide scheduling.

## Processing steps

### Validate inputs and prepare chromosome tables

PostGWAS checks the study VCF, the build and population of the selected LD
resources, and the required tools. It detects whether TOP-LD uses rsIDs or
IDs built from chromosome, position, REF, and ALT, then prepares the
chromosome tables. Mixed or unrecognised ID conventions stop preflight.
The validation audit records the resource checks and the detected format.

### TOP-LD pair validation

Immediately after PRED-LD joins annotations by position, PostGWAS checks
both allele pairs against the original TOP-LD link. Only verified links
can be used to select the strongest LD-linked input variant or estimate
metadata. The log records accepted and rejected links, and the LD archive
keeps the verified links.

For example, a chr22 link with r² of 0.993 points to `17523010:G:A`.
The position join also found the deletion `17523010:GA:G`. The check
keeps the link to `G:A` and removes the mismatched link to `GA:G`.
[TOP-LD methods](https://pubmed.ncbi.nlm.nih.gov/35504290/)

### Estimate effect allele frequency

PostGWAS uses observed effect allele frequencies from input variants that
meet the LD cutoff for the imputed variant. After accounting for allele
order, a positive LD sign contributes the observed frequency and a negative
LD sign contributes `1 − observed frequency`.

| LD-linked input variant | Observed effect allele frequency | Aligned LD sign | Value used |
| --- | ---: | --- | ---: |
| Variant 1 | 0.20 | Positive | 0.20 |
| Variant 2 | 0.75 | Negative | 0.25 |
| Variant 3 | 0.30 | Positive | 0.30 |

In this example, both mean and median give 0.25. Use
`--imputation-af-method` to select the aggregation method. PostGWAS then
runs the [reference-frequency check](#reference-frequency-check).

### Palindromic variants

Eligible palindromic candidates proceed to re-harmonisation by default.
With `--imputation-palindromic-action exclude`, only newly imputed palindromic
variants with estimated MAF strictly above `--imputation-palindromic-maf-cutoff`
are removed at this stage. At a cutoff of 0.40, frequencies strictly between
0.40 and 0.60 are removed. The combined table records the reason as
`palindromic_maf_above_cutoff`.

### Sample size and case-control counts

For case-control studies, PostGWAS takes the mean or median of control counts
and total sample sizes across the same LD-linked input variants with valid
paired counts. It rounds the two results and subtracts controls from total N
to obtain cases. For quantitative studies, the handoff supplies total N.
In case-control GWAS-VCF output, `FORMAT/NC` is cases, `FORMAT/NCO` is controls,
and `FORMAT/SS` is total N. Re-harmonisation computes `FORMAT/NEF` from
the resulting case and control counts.

### Imputation quality score (INFO)

PostGWAS takes the mean or median of available INFO scores from LD-linked
input variants. The combined table records how many linked input variants
contributed to sample counts and INFO. The LD archive records pairwise
`R2` separately. Observed study values are carried through.

### Re-harmonise and validate the imputed results

Once the chromosome results have been combined, PostGWAS automatically calls
the harmonisation module as part of the imputation pipeline step.

| Step | What PostGWAS does |
| --- | --- |
| Prepare the input for harmonisation | Write the handoff TSV with observed variants and imputed variants that passed the imputation checks. Generate the sample sheet that maps its alleles, effect sizes, standard errors, P values, effect allele frequencies, sample counts, and INFO. |
| Harmonise the combined dataset | Use `--resource-directory` and the resolved [harmonisation policies](#re-harmonisation-cli-options) to align alleles to the reference, check the statistics, and apply enabled filters. These checks can affect observed as well as imputed rows. |
| Write and validate the GWAS-VCFs | Write the indexed GRCh37 and GRCh38 results under `imputed_harmonised/` with the packaged settings. In each VCF, ALT is the effect allele. The pipeline validates the VCF in the input build and passes that file to subsequent analyses. |

To find why a variant is missing from the final VCF, check the handoff status
in the all-chromosome imputation table first. For a variant that entered
harmonisation, check the harmonisation rejection and QC reports.

The reference AF difference table shows how many agreeing variants fall in
each band, with a cumulative count through the agreement cutoff. Set
`modules.imputation.allele_frequency.report_difference_breakpoints` in the
run YAML to change the internal boundaries. The packaged values are
`[0.05, 0.10]` (5 and 10 percentage points). The active agreement cutoff
sets the inclusive upper edge of the last band. Only breakpoints below
that cutoff appear in the report.

### Compare overlapping variants

Before re-harmonisation, PostGWAS compares beta and Z-scores for variants with
both an observed and an imputed association. The report shows all matched
pairs, pairs with observed effect-allele frequency at or above the configured
minimum, and pairs remaining after excluding palindromic variants above the
configured minor allele frequency. The two filtered comparisons each start
from the full set of matched pairs and omit pairs with unavailable observed
frequency. Minor allele frequency is the smaller of the observed effect-allele
frequency and its complement.

Set `modules.imputation.engines.pred_ld.overlap_comparison.minimum_observed_af`
and `modules.imputation.engines.pred_ld.overlap_comparison.maximum_palindromic_maf`
in the run YAML. The packaged values are 0.01 and 0.42. The report records the
resolved cutoffs, pair counts, and the chromosome results using the configured
`correlation_method`. These comparisons do not filter the variants sent to
re-harmonisation.

## Outputs

Paths below are relative to `--output-directory` for the imputation-only
pipeline with the default layout. Adding pipeline stages can change the
numbered step directories.

| File or directory | What it contains and how to use it |
| --- | --- |
| `02_imputation/imputation_run_report.html` and `02_imputation/imputation_run_report.csv` | Start with this report and its matching CSV. They show the input GWAS-VCF record count, the rows supplied to and returned by PRED-LD, the imputed rows removed at each stage, and the observed and imputed rows sent to re-harmonisation. They also report frequency agreement, estimated fields, chromosome counts, and the final VCF counts for each build. The base filename is set by `modules.imputation.report_basename`. |
| `imputed_harmonised/<dataset>_imputed/harmonisation/` | Final indexed `<dataset>_imputed_GRCh37_merged.vcf.gz` and `<dataset>_imputed_GRCh38_merged.vcf.gz`, plus the dataset manifest, report, and QC files. Use the VCF in the genome build required downstream. |
| `01_formatter/pred_ld/<dataset>_chr<chromosome>_pred_ld_input.tsv` | One formatter input table per chromosome. It contains study variant IDs and alleles, association statistics, ALT frequency, sample counts, and INFO passed to PRED-LD. |
| `02_imputation/<dataset>_PREDLD_allchr.tsv.gz` | Main table for auditing both observed and imputed variants before re-harmonisation. Filter `imputed` to `yes` for imputed-only rows. It includes alleles, beta, SE, Z, P, AF, INFO, and sample counts. Includes aligned frequencies, contributor counts, reference comparison, and handoff status. |
| `02_imputation/<dataset>_PREDLD_signed_ld_handoff.tsv.gz` | Contains observed rows and imputed candidates eligible for re-harmonisation, with the AF column named `signed_ld_estimated_or_observed_alt_af` by default. Review the all-chromosome table to see candidates omitted from the handoff. |
| `02_imputation/<dataset>_harmonisation_sample_sheet.csv` | Generated input map for re-harmonisation. It names the signed-LD handoff table and maps the allele, statistic, frequency, INFO, and count columns. |
| `02_imputation/<dataset>_PREDLD_correlations.tsv` | Per-chromosome counts and beta and Z correlations for variants represented in both the raw imputed and observed results. Correlations require enough matched pairs. |
| `02_imputation/<dataset>_imputation_results.txt.gz` | Archive of the raw per-chromosome `imputation_results_chr<chromosome>.txt` outputs, including PRED-LD association estimates and imputation flags before PostGWAS consolidation. |
| `02_imputation/<dataset>_LD_info_TOP_LD.txt.gz` | Archive of validated links per chromosome. Inspect the input and target variant IDs (`rsID1`, `rsID2`), original TOP-LD IDs (`Uniq_ID_1`, `Uniq_ID_2`), `R2`, and signed correlation to trace an imputed variant to its links. |
| `02_imputation/<dataset>_master.log` and `<dataset>_predld_combined.log` | PRED-LD scheduling, chromosome execution, and consolidation records. The combined log also records the selected methods and signed-LD handoff and frequency QC counts. |
| `run_metadata/screen.log`, `input_validation.yaml`, and `checkpoints/` | Pipeline transcript, input and resource validation audit, and stage checkpoint records under `run_metadata/`. |

The chromosome-level PRED-LD text files are replaced by the two archives after
successful consolidation. The all-chromosome table can contain imputed rows
that a handoff rule or later harmonisation check excludes from the final VCF.
Use the [harmonisation output guide](../harmonisation/outputs-and-qc.md) to
interpret its reports and rejected variants.

## Next steps

1. Check the imputation report for chromosome completion, frequency agreement,
   completeness of the estimated fields, and the number of imputed variants
   retained in the final VCF.
2. Review the [harmonisation QC and exclusions](../harmonisation/outputs-and-qc.md).
   Use the validated VCF for the build required by the downstream references.

For failed chromosomes, start with the combined PRED-LD log.
[Troubleshooting](../help/troubleshooting.md)

Imputed associations depend on LD coverage, allele orientation, the r² cutoff,
and the reference population. Review these assumptions before interpreting
results. [PRED-LD software and methods](https://github.com/pbagos/PRED-LD)
