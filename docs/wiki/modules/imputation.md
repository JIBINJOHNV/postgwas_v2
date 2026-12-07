# Imputation

## Purpose

The imputation pipeline uses PRED-LD to infer missing summary statistics
from a harmonised GWAS-VCF and a matching LD reference. It prepares the
chromosome inputs and re-harmonises the combined results.

## What the analysis does

For each configured chromosome, PRED-LD selects LD-linked reference variants,
propagates effect direction using LD correlation, and produces imputed and
observed records. PostGWAS combines chromosomes, reports correlations for
duplicated imputed/observed markers, propagates sample metadata from LD-linked
donors, writes a harmonisation sample sheet, and invokes
harmonisation on the combined table.

## When to use it

Use it only when missing summary statistics materially limit a downstream
analysis and a build- and ancestry-matched PRED-LD resource exists. Compare
imputed and observed statistics before relying on the expanded dataset.

## Input requirements

- An indexed, single-sample PostGWAS-harmonised GWAS-VCF.
- A compatible PRED-LD LD-reference directory and PostGWAS resource directory.
- An explicit genome-build declaration for the PRED-LD release. PRED-LD resource
  filenames do not encode a build, so PostGWAS cannot safely infer it.
- Population, reference mode, dataset ID, output directory, and adequate memory.
  The dataset ID may contain only ASCII letters, digits, underscores, and
  hyphens. PostGWAS uses it to generate the sample sheet for
  re-harmonisation.
- [Harmonisation resources](../reference/reference-resources.md) for preparing
  the imputed output as a GWAS-VCF.

Pipeline preflight validates the harmonised GWAS-VCF once, compares its build
with `modules.imputation.genome_build`, validates every chromosome-specific
`TOP_LD` reference file and the harmonisation software, and only then allows the
formatter to create PRED-LD input tables. The validated resource identities are
rechecked before imputation so a replaced reference cannot be consumed without
restarting validation.

The terminal shows one imputation preflight summary for the TOP-LD files,
indexed AF references, and required tools. A failed check shows the affected
path and reason. The detailed checks remain in `run_metadata/input_validation.yaml`.

## Command

See [full CLI options](#full-cli-options) for each flag and its purpose.

```console
postgwas pipeline --modules imputation --help
```

## Pipeline mode

The pipeline creates the PRED-LD chromosome tables from the indexed study VCF.
Set the study folder, resources folder, and VCF filename for your installation.
This example uses an EUR TOP-LD panel built on GRCh38 and a matching study VCF.

```bash
study_dir="$HOME/gwas/harmonised"
resources="$HOME/reference/postgwas"

postgwas pipeline \
  --modules imputation \
  --vcf "$study_dir/Study_GRCh38_merged.vcf.gz" \
  --imputation-engine pred_ld \
  --imputation-ld-reference "$resources/imputation/pred-ld/ref" \
  --resource-directory "$resources/gwas2vcf" \
  --genome-build GRCh38 \
  --population EUR \
  --ref TOP_LD \
  --imputation-r2-threshold 0.8 \
  --imputation-minimum-maf 0.001 \
  --dataset-id Study \
  --output-directory results/imputation
```

`--imputation-ld-reference` points to the directory containing
`TOP_LD/EUR/SNV/` in this example. `--resource-directory` points to the
PostGWAS `gwas2vcf` resource root used for re-harmonisation. Match the study
and panel genome builds. During preflight, PostGWAS automatically samples the identifiers in
the `rsID` column of every selected TOP-LD chromosome annotation and chooses
`rsid` or `unique` for the PRED-LD formatter. For `rsid`, the formatter extracts
rsIDs already present in the VCF. For `unique`, it builds the configured
identifier from chromosome, position, REF, and ALT. Mixed or unrecognised
samples stop preflight.

Identifier matching and allele orientation are separate checks. The formatter
uses the input VCF's REF and ALT, while PRED-LD checks the alleles of linked
variants after matching. An identifier match alone supplies no evidence for
the orientation of an ambiguous allele pair.

By default, this command takes the mean of the signed-LD-aligned frequencies. Subsequent
pipeline analyses consume the validated re-harmonised GWAS-VCF. Review the
imputation and re-harmonisation QC before using the added variants.

### Harmonise raw summary statistics, then impute

Use the same harmonisation resource root for both commands. Start with a
[reviewed sample sheet](../harmonisation/sample-sheet.md) containing a row with
dataset ID `Study`. Run harmonisation first and review its final status and
QC report. Then run the second command with the indexed output in the build
matched by your LD panel. The imputation pipeline automatically harmonises its
augmented results again.

```bash
resources="$HOME/reference/postgwas"

postgwas harmonisation \
  --sample-sheet studies.csv \
  --dataset-id Study \
  --resource-directory "$resources/gwas2vcf" \
  --output-directory results/harmonisation
```

In the same shell, pass the GRCh38 output to the imputation pipeline.

```bash
postgwas pipeline \
  --modules imputation \
  --vcf results/harmonisation/Study/harmonisation/Study_GRCh38_merged.vcf.gz \
  --imputation-engine pred_ld \
  --imputation-ld-reference "$resources/imputation/pred-ld/ref" \
  --resource-directory "$resources/gwas2vcf" \
  --genome-build GRCh38 \
  --population EUR \
  --ref TOP_LD \
  --imputation-r2-threshold 0.8 \
  --imputation-minimum-maf 0.001 \
  --dataset-id Study \
  --output-directory results/imputation
```

## Parameters

### Full CLI options

These options are available for `postgwas pipeline --modules imputation`.
**Required** means the pipeline needs a value after resolving CLI options
and YAML. For the indexed study VCF, supply `--vcf` on the command line.
Additional analyses can introduce their own inputs. Add `--help` to the
selected workflow to inspect those requirements.

| Option | Requirement and purpose |
| --- | --- |
| `--modules MODULE [MODULE ...]` | Select `imputation` for this workflow. You can also select other supported downstream analyses. |
| `--vcf PATH` | **Required.** Indexed, single-sample PostGWAS GWAS-VCF. The pipeline builds the chromosome-level PRED-LD inputs from this file. |
| `--dataset-id NAME` | **Required.** Names the dataset and its outputs. Use only ASCII letters, digits, underscores, and hyphens. YAML key `run.dataset_id`. |
| `--output-directory PATH` | **Required.** Root for results, reports, and checkpoints. YAML key `run.output_directory`. |
| `--imputation-ld-reference PATH` | **Required.** Root of the PRED-LD panel. For the EUR TOP-LD example, supply the directory above `TOP_LD/EUR/SNV/`. YAML key `modules.imputation.ld_reference_directory`. |
| `--resource-directory PATH` | **Required.** PostGWAS harmonisation resource root for creating the final GWAS-VCFs. YAML key `resources.root`. |
| `--genome-build BUILD` | **Required.** Declare `GRCh37` or `GRCh38` for the LD panel. The value must match the VCF build. YAML key `modules.imputation.genome_build`. |
| `--population CODE` | Select the LD panel population. Choices are `EUR`, `AFR`, `EAS`, `SAS`, and `AMR`. Match it to the study and installed panel. |
| `--imputation-engine ENGINE` | Select the imputation engine. The supported value is `pred_ld`. |
| `--ref NAME` | Select the LD reference mode. The supported value is `TOP_LD`. |
| `--imputation-r2-threshold R2` | Set the minimum LD r² for tagging with linked variants. |
| `--imputation-minimum-maf MAF` | Set the minimum reference minor allele frequency for PRED-LD. |
| `--correlation-method METHOD` | Select `pearson` or `spearman` for the beta and Z correlations in post-processing QC. |
| `--imputation-af-method METHOD` | Mean or median of allele frequencies from LD-linked input variants. Frequencies are aligned using the LD sign before calculation. Default is `mean`. |
| `--imputation-sample-count-method METHOD` | Mean or median of sample counts from LD-linked input variants. Default is `mean`. |
| `--imputation-info-score-method METHOD` | Mean or median of INFO scores from LD-linked input variants. Default is `mean`. |
| `--duplicate-id-policy POLICY` | Resolve conflicting formatter IDs after exact repeats are collapsed. `exclude_all` removes all conflicting rows and `error` stops. `lowest_p` selects the smallest P and keeps the first input row when all ranks are missing or the best rank is tied. `most_significant`, `highest_maf`, and `highest_info` require a unique best rank and exclude groups with missing ranks or tied winners. |
| `--run-config PATH` | Read a run YAML for the selected analyses. Explicit CLI values override matching YAML settings. The metadata methods can be set in YAML or overridden on the CLI. |
| `--threads N` | Set the total CPU-thread budget across concurrent tasks. PostGWAS resolves it automatically when omitted. |
| `--memory-gb GB` | Set the total memory budget. The scheduler uses it to limit concurrent chromosome workers. |
| `--seed N` | Set the shared random seed used by pipeline steps with randomised operations. |
| `--resume` | Reuse validated completed stages and continue from the first incomplete stage. Mutually exclusive with `--overwrite`. |
| `--overwrite` | Restart the workflow and replace eligible outputs from the previous run. Mutually exclusive with `--resume`. |
| `--hide-screen` | Suppress terminal display and keep writing the screen log. |
| `--apply-filter` | Add variant filtering before and after imputation when used in this workflow. |
| `--apply-imputation` | Add imputation to a workflow selected for another analysis. Selecting `--modules imputation` already includes this step. |
| `--apply-manhattan` | Add a Manhattan plot to the workflow. |
| `--heritability` | Add LDSC SNP heritability estimation. Supply the required LDSC references shown in that workflow's help. |
| `-h`, `--help` | Show the resolved workflow, its CLI options, and command examples. |

### YAML settings and defaults

```console
postgwas config export --pipeline imputation --style full --output imputation.yaml
```

The pipeline uses the `pred_ld` engine with `TOP_LD`. Its post-processor
consumes the `LD_info_TOP_LD` output. Canonical `modules.imputation` YAML supplies
minimum LD r² 0.8, reference MAF 0.001, population EUR, reference mode
`TOP_LD`, and Pearson correlation. The reference directory and genome build
are intentionally unset and required from YAML or CLI. CLI options override
matching YAML values. The runner applies additional memory-aware scheduling;
begin with conservative parallel settings for a new system.

Worker concurrency is bounded by the resolved `execution.memory_gb` budget
(`--memory-gb` overrides it), not host RAM. Resource preflight stops before
formatter or PRED-LD execution when that budget cannot fit the configured
`memory_gb_per_worker` reservation. The runner repeats this guard before
creating its outputs and logs both the budget and selected worker count.
Reservations are planning estimates, not enforced operating-system limits.

`--correlation-method` controls the observed-versus-imputed post-processing
correlation and overrides `engines.pred_ld.correlation_method`. Worker memory,
free-memory thresholds, polling intervals, large-chromosome classification, and
the preferred chromosome schedule are controlled under
`modules.imputation.engines.pred_ld` in YAML. These scheduling settings affect
resource use and execution order, not the statistical model. The same section's
`reference_subdirectory_template`, `reference_file_template`, and
`reference_file_kinds` describe the installed PRED-LD release layout.
`reference_identifier_sample_rows` controls the maximum number of annotation
rows read per chromosome for the identifier decision. The input-validation
audit records the inferred convention and the number of rows inspected.

## Processing steps

The chromosome progress counter advances after PRED-LD exits successfully
and both chromosome output files are present and nonempty. Result
consolidation and re-harmonisation then report their own progress. The
pipeline step completes after the final VCF passes validation.

### TOP-LD pair validation

After PRED-LD attaches annotations by position, PostGWAS compares each
joined donor and target (`Position:REF:ALT`) with the original TOP-LD
`Uniq_ID_1` and `Uniq_ID_2`. Both IDs must match before PRED-LD selects
the donor with the highest LD r². This prevents an LD value for one
allele pair from being assigned to another at the same position. The
reference files and observed summary statistics are unchanged.

The chromosome log reports the numbers of accepted and rejected links.
The LD output archive contains the accepted links and their original IDs,
which also supply the links for donor metadata. A target without an
accepted link receives no imputed estimate. A chromosome with no accepted
links fails with its chromosome number in the log.
[TOP-LD methods](https://pubmed.ncbi.nlm.nih.gov/35504290/)

For example, the chr22 TOP-LD file recorded an LD link with r² 0.993 from
`17519945:C:T` to `17523010:G:A`. The annotation file also listed
`17523010:GA:G` at the same position. The position join returned both
target rows. The allele check accepts the link to `G:A` and rejects its
copy attached to `GA:G`. Both variants remain in the reference panel.

### Allele frequency

LD-linked input variants have summary statistics in the input file and a
verified TOP-LD link to the variant being imputed. AF, counts and INFO each
support `mean` or `median`. The canonical defaults are:

```yaml
modules:
  imputation:
    allele_frequency:
      method: mean
    sample_counts:
      method: mean
    info_score:
      method: mean
```

PostGWAS aligns each contributing frequency to the target ALT before
calculating the selected statistic. It uses the frequency for positive LD
and its complement for negative LD after checking the counted alleles. An
indexed comparison AF VCF is required for every configured chromosome.
The LD panel population and the two configured comparison AF columns must
agree. [TOP-LD methods](https://pubmed.ncbi.nlm.nih.gov/35504290/)

Candidates with unavailable estimates, a discordant reference AF, unverified
association LD or unverified palindromic orientation remain in the combined
TSV with the reason they were withheld from re-harmonisation.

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

This is the last processing step of imputation. The pipeline runs it
automatically after the chromosome results have been combined.

1. **Prepare the harmonisation inputs.** PostGWAS writes a sample sheet that
   maps the merged results' positions, alleles, effect sizes, P values, AF,
   INFO, and sample counts. The sheet points to the handoff TSV containing
   observed rows and imputed rows eligible for re-harmonisation.
2. **Run harmonisation on the augmented dataset.** PostGWAS assigns the
   configured imputed dataset suffix, `_imputed` by default, and uses the
   resources from `--resource-directory`. Harmonisation aligns records to the
   reference, applies the resolved field and variant checks, writes the
   indexed GWAS-VCFs for GRCh37 and GRCh38 under `imputed_harmonised/`, and
   records exclusions and QC findings.
3. **Validate and hand off the output.** The pipeline selects and validates
   the indexed GWAS-VCF in the original input build for subsequent analyses.
   Review the harmonisation report and use the all-chromosome table to trace
   imputed variants that were excluded before or during re-harmonisation.

## Outputs

Paths below are relative to `--output-directory` for the imputation-only
pipeline with the default layout. Adding pipeline stages can change the
numbered step directories.

| File or directory | What it contains and how to use it |
| --- | --- |
| `01_formatter/pred_ld/<dataset>_chr<chromosome>_pred_ld_input.tsv` | One formatter input table per chromosome. It contains study variant IDs and alleles, association statistics, ALT frequency, sample counts, and INFO passed to PRED-LD. |
| `02_imputation/<dataset>_PREDLD_allchr.tsv.gz` | Main table for auditing both observed and imputed variants before re-harmonisation. Filter `imputed` to `yes` for imputed-only rows. It includes alleles, beta, SE, Z, P, AF, INFO, and sample counts. Includes aligned frequencies, contributor counts, reference comparison, and handoff status. |
| `02_imputation/<dataset>_PREDLD_signed_ld_handoff.tsv.gz` | Contains observed rows and imputed candidates eligible for re-harmonisation, with the AF column named `signed_ld_estimated_or_observed_alt_af` by default. Review the all-chromosome table to see candidates omitted from the handoff. |
| `02_imputation/<dataset>_harmonisation_sample_sheet.csv` | Generated input map for re-harmonisation. It names the signed-LD handoff table and maps the allele, statistic, frequency, INFO, and count columns. |
| `02_imputation/<dataset>_PREDLD_correlations.tsv` | Per-chromosome counts and beta and Z correlations for variants represented in both the raw imputed and observed results. Correlations require enough matched pairs. |
| `02_imputation/<dataset>_imputation_results.txt.gz` | Archive of the raw per-chromosome `imputation_results_chr<chromosome>.txt` outputs, including PRED-LD association estimates and imputation flags before PostGWAS consolidation. |
| `02_imputation/<dataset>_LD_info_TOP_LD.txt.gz` | Archive of validated links per chromosome. Inspect the input and target variant IDs (`rsID1`, `rsID2`), original TOP-LD IDs (`Uniq_ID_1`, `Uniq_ID_2`), `R2`, and signed correlation to trace an imputed variant to its links. |
| `02_imputation/<dataset>_master.log` and `<dataset>_predld_combined.log` | PRED-LD scheduling, chromosome execution, and consolidation records. The combined log also records the selected methods and signed-LD handoff and frequency QC counts. |
| `02_imputation/imputation_run_report.html` and `02_imputation/imputation_run_report.csv` | Standalone imputation report and matching summary table. Cover Step 2 LD links, removals, frequency agreement, estimated fields, chromosome results, and imputed variants in the validated VCF for each build. The base filename is set by `modules.imputation.report_basename`. |
| `imputed_harmonised/<dataset>_imputed/harmonisation/` | Final indexed `<dataset>_imputed_GRCh37_merged.vcf.gz` and `<dataset>_imputed_GRCh38_merged.vcf.gz`, plus the dataset manifest, report, and QC files. Use the VCF in the genome build required downstream. |
| `run_metadata/screen.log`, `input_validation.yaml`, and `checkpoints/` | Pipeline transcript, input and resource validation audit, and stage checkpoint records under `run_metadata/`. |

The chromosome-level PRED-LD text files are replaced by the two archives after
successful consolidation. The all-chromosome table can contain imputed rows
that a handoff rule or later harmonisation check excludes from the final VCF.
Use the [harmonisation output guide](../harmonisation/outputs-and-qc.md) to
interpret its reports and rejected variants.

## QC and logs

Verify every expected chromosome succeeded, inspect imputed-marker counts and
duplicate beta/Z correlations, confirm donor-derived NC/SS/AF/SI completeness,
and review the entire second harmonisation QC. A missing, empty, or failed
configured chromosome now fails the PRED-LD stage; the combined log records all
affected chromosomes and their reasons.

## Interpretation

Imputed statistics are model- and reference-dependent estimates, not observed
study results. LD population, build, allele orientation, donor coverage, and r²
threshold directly affect their validity.

## Common problems

Missing chromosome formatter files, incompatible reference build/population,
insufficient memory, missing PRED-LD side files, no successful chromosome,
incomplete donor statistics, or failure of the re-harmonisation prerequisites.

## Limitations

Only PRED-LD `TOP_LD` is currently supported. The supplied reference panel's
genome build must be declared explicitly because its filenames do not encode
that provenance.

## Scientific references

- [PRED-LD software and method documentation](https://github.com/pbagos/PRED-LD)
