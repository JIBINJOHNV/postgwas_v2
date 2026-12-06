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
  The dataset ID must start with an ASCII letter and use only ASCII letters,
  underscores, or hyphens. PostGWAS uses it to generate the sample sheet for
  re-harmonisation.
- [Harmonisation resources](../reference/reference-resources.md) for preparing
  the imputed output as a GWAS-VCF.

Pipeline preflight validates the harmonised GWAS-VCF once, compares its build
with `modules.imputation.genome_build`, validates every chromosome-specific
`TOP_LD` reference file and the harmonisation software, and only then allows the
formatter to create PRED-LD input tables. The validated resource identities are
rechecked before imputation so a replaced reference cannot be consumed without
restarting validation.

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
and panel genome builds and use `--variant-id-type unique` when the panel
uses matching chromosome-position-REF-ALT identifiers. The default ID type is
`rsid`.

This command uses the default `donor_mean` frequency method. Subsequent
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
| `--dataset-id NAME` | **Required.** Names the dataset and its outputs. Start with an ASCII letter and use only ASCII letters, underscores, and hyphens. YAML key `run.dataset_id`. |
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
| `--variant-id-type TYPE` | Use `rsid` to extract an rsID from the VCF or `unique` to construct a chromosome-position-REF-ALT ID. Match the panel's identifier convention. |
| `--duplicate-id-policy POLICY` | Resolve conflicting formatter IDs after exact repeats are collapsed. `exclude_all` removes all conflicting rows and `error` stops. `lowest_p` selects the smallest P and keeps the first input row when all ranks are missing or the best rank is tied. `most_significant`, `highest_maf`, and `highest_info` require a unique best rank and exclude groups with missing ranks or tied winners. |
| `--run-config PATH` | Read a run YAML for the selected analyses. Explicit CLI values override matching YAML settings. Use YAML to select the allele-frequency estimator. |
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
`reference_file_kinds` describe the installed PRED-LD release layout, so the
resource path convention is validated configuration rather than Python logic.

## Processing steps

### Allele frequency

The canonical setting `modules.imputation.allele_frequency.method` defaults to
`donor_mean`, which averages donor frequencies as supplied. To enable the
LD-aligned method, save the following as
`imputation.yaml` and append `--run-config imputation.yaml` to the pipeline
command above.

```yaml
modules:
  imputation:
    allele_frequency:
      method: signed_ld_donor_mean
```

The LD-aligned method requires TOP-LD files containing `Uniq_ID_1` and
`Uniq_ID_2` and an indexed harmonisation comparison AF VCF for every
configured chromosome. The imputation population, harmonisation comparison
AF column, and QC reference AF column must agree.

PostGWAS verifies both LD endpoints and resolves the TOP-LD REF-to-REF sign
for the donor's counted allele and the target ALT. It averages donor AF on
positive links and its complement on negative links. The estimate is a
donor-derived target ALT frequency. The combined TSV records the original
donor mean, aligned estimate, usable and excluded link counts, and exact-allele
reference QC. Observed rows carry their study AF through the combined table.
Re-harmonisation puts the frequency for the final ALT allele in `FORMAT/AF`.

The signed-LD handoff TSV carries per-variant AF provenance. Candidates
with unavailable estimates, unverified association LD, or unverified
imputed palindromic orientation remain in the combined TSV with their
handoff status. A discordant reference AF produces a QC flag at the handoff
and existing harmonisation QC still applies downstream. Keep the combined and
handoff TSVs alongside the final VCF. The estimator remains opt-in.

### Sample size and case-control counts

For each imputed variant, PostGWAS joins its LD links to **observed donor
variants with per-variant counts**. It averages the donors' control counts
(`NC` in the PRED-LD table) and total sample sizes (`SS`) separately, giving each
matched link equal weight. It rounds both means and records the case count as
`max(0, rounded SS − rounded NC)` in `ncase_col`. Each calculation uses the
links for that target variant.

The generated sample sheet maps those control and case columns into
re-harmonisation. In the final GWAS-VCF, `FORMAT/NC` means **cases**,
`FORMAT/NCO` means **controls**, and `FORMAT/SS` is the total. For valid case
and control counts, re-harmonisation computes the effective sample size
`FORMAT/NEF` as the rounded value of `4 / (1 / cases + 1 / controls)`.

### Imputation quality score (INFO)

Observed rows retain their existing `SI` in the combined table. For an imputed
row, `SI` is the mean of the available INFO scores from the same linked donor
records used for sample counts. Re-harmonisation reads that column as the
imputation-quality score and exports it as `FORMAT/SI`. A target
with no usable donor INFO score has missing `SI` in the combined table. The
configured harmonisation rules determine how missing values are handled.
The LD archive separately records the pairwise tagging statistic `R2`.

The signed-LD allele checks control which donor frequencies contribute to
`AF`. The sample counts and INFO use their existing donor means in either
frequency mode. For example, two linked donors with 800 and 1,000 controls,
total sample sizes of 1,000 and 1,400, and INFO scores of 0.90 and 0.80 give
900 controls, 300 cases, total N of 1,200, effective N of 900, and INFO of 0.85.

### Re-harmonise and validate the imputed results

This is the last processing step of imputation. The pipeline runs it
automatically after the chromosome results have been combined.

1. **Prepare the harmonisation inputs.** PostGWAS writes a sample sheet that
   maps the merged results' positions, alleles, effect sizes, P values, AF,
   INFO, and sample counts. With `donor_mean` the sheet points to the
   all-chromosome TSV. With signed LD it points to the handoff TSV containing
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
| `02_imputation/<dataset>_PREDLD_allchr.tsv.gz` | Main table for auditing both observed and imputed variants before re-harmonisation. Filter `imputed` to `yes` for imputed-only rows. It includes alleles, beta, SE, Z, P, AF, INFO, and sample counts. Signed-LD mode adds donor-frequency, reference-comparison, and handoff-status columns. |
| `02_imputation/<dataset>_PREDLD_signed_ld_handoff.tsv.gz` | Written with `signed_ld_donor_mean` using the default filename. It contains observed rows and imputed candidates eligible for re-harmonisation, with the AF column named `signed_ld_estimated_or_observed_alt_af` by default. Review the all-chromosome table to see candidates omitted from the handoff. |
| `02_imputation/<dataset>_harmonisation_sample_sheet.csv` | Generated input map for re-harmonisation. It names the combined table, or the signed-LD handoff table when enabled, and maps the allele, statistic, frequency, INFO, and count columns. |
| `02_imputation/<dataset>_PREDLD_correlations.tsv` | Per-chromosome counts and beta and Z correlations for variants represented in both the raw imputed and observed results. Correlations require enough matched pairs. |
| `02_imputation/<dataset>_imputation_results.txt.gz` | Archive of the raw per-chromosome `imputation_results_chr<chromosome>.txt` outputs, including PRED-LD association estimates and imputation flags before PostGWAS consolidation. |
| `02_imputation/<dataset>_LD_info_TOP_LD.txt.gz` | Archive of the raw `LD_info_TOP_LD_chr<chromosome>.txt` files. Inspect the donor and target IDs (`rsID1` and `rsID2`), `R2`, and signed correlation here when tracing an imputed variant to its links. |
| `02_imputation/<dataset>_master.log` and `<dataset>_predld_combined.log` | PRED-LD scheduling, chromosome execution, and consolidation records. The combined log also records signed-LD handoff and frequency QC counts when enabled. |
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
