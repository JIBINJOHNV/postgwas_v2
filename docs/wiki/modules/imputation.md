# Imputation

## Purpose

The current imputation command uses PRED-LD to infer missing summary statistics
from formatted per-chromosome inputs and an LD reference, then post-processes
and re-harmonises the available results.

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

- Formatter-created `pred_ld/` files named
  `<dataset>_chr<chromosome>_pred_ld_input.tsv`.
- A compatible PRED-LD LD-reference directory and PostGWAS resource directory.
- An explicit genome-build declaration for the PRED-LD release. PRED-LD resource
  filenames do not encode a build, so PostGWAS cannot safely infer it.
- Population, reference mode, dataset ID, output directory, and adequate memory.
- Full harmonisation prerequisites because imputed output is re-harmonised.

Pipeline preflight validates the harmonised GWAS-VCF once, compares its build
with `modules.imputation.genome_build`, validates every chromosome-specific
`TOP_LD` reference file and the harmonisation software, and only then allows the
formatter to create PRED-LD input tables. The validated resource identities are
rechecked before imputation so a replaced reference cannot be consumed without
restarting validation.

## Direct mode

```text
postgwas imputation --pred-ld-input-directory PATH [options]
```

### PRED-LD from prepared chromosome tables

```console
postgwas imputation \
  --pred-ld-input-directory formatted/pred_ld \
  --imputation-ld-reference reference/pred_ld \
  --resource-directory resources \
  --genome-build GRCh37 \
  --population EUR \
  --dataset-id STUDY \
  --output-directory results
```

### Explicit PRED-LD settings

```console
postgwas imputation \
  --pred-ld-input-directory formatted/pred_ld \
  --imputation-engine pred_ld \
  --imputation-ld-reference reference/pred_ld \
  --imputation-r2-threshold 0.8 \
  --imputation-minimum-maf 0.001 \
  --ref TOP_LD \
  --resource-directory resources \
  --genome-build GRCh37 \
  --population EUR \
  --dataset-id STUDY \
  --output-directory results \
  --threads 2
```

The input directory must first be created with
[formatter's `pred_ld` export](formatting.md#direct-mode). It is not a directory
of raw GWAS files. The resource root must also satisfy the
[harmonisation resource requirements](../reference/reference-resources.md),
because a successful PRED-LD invocation is followed by re-harmonisation.

## Pipeline mode

The pipeline accepts an indexed, single-sample PostGWAS-harmonised VCF and
creates its own PRED-LD chromosome tables. Do not pass
`--pred-ld-input-directory` in this mode:

```console
postgwas pipeline \
  --modules imputation \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --imputation-engine pred_ld \
  --imputation-ld-reference reference/pred_ld \
  --resource-directory resources \
  --genome-build GRCh37 \
  --population EUR \
  --ref TOP_LD \
  --imputation-r2-threshold 0.8 \
  --imputation-minimum-maf 0.001 \
  --dataset-id STUDY \
  --output-directory results/imputation_pipeline
```

`reference/pred_ld` is the complete compatible PRED-LD panel; `resources` is the
PostGWAS reference root used by re-harmonisation. They are different resource
roles even when installed beneath one parent directory. Subsequent pipeline
analyses consume the validated re-harmonised GWAS-VCF, not the unharmonised
`PREDLD_allchr` table. Review imputation and re-harmonisation QC before treating
the additional records as usable downstream inputs.

## Parameters

```console
postgwas config export --module imputation --style full --output imputation.yaml
```

Only `pred_ld` is implemented in direct mode. PostGWAS currently supports its
`TOP_LD` handoff because the bundled post-processor consumes the corresponding
`LD_info_TOP_LD` output contract. Canonical `modules.imputation` YAML supplies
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

The canonical setting `modules.imputation.allele_frequency.method` defaults to
`donor_mean`. Select the LD-aligned method in the run YAML:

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
reference QC. Observed AF and the existing effect, INFO, and sample-count
calculations are preserved on the same inputs.

The signed-LD handoff TSV carries per-variant AF provenance. Candidates
with unavailable estimates, unverified association LD, or unverified
imputed palindromic orientation remain in the combined TSV with their
handoff status. A discordant reference AF produces a QC flag at the handoff
and existing harmonisation QC still applies downstream. Keep the combined and
handoff TSVs alongside the final VCF. The estimator remains opt-in.

Read the prevalidated LD reference in place, schedule chromosome workers, run
the bundled PRED-LD entry point, require both PRED-LD outputs from every
configured chromosome, combine logs, join imputed variants to donor statistics,
compute duplicate beta and Z correlations using the configured method, create
combined and correlation tables, archive raw chromosome files, generate the
harmonisation sheet, and re-harmonise to a sibling `imputed_harmonised`
directory. Reading the reference in place avoids copying the complete panel for
each run.

## Outputs

Intermediate and post-processing outputs include:

- `imputation_results_chr<chromosome>.txt` and
  `LD_info_TOP_LD_chr<chromosome>.txt` before consolidation;
- `<dataset>_master.log` and `<dataset>_predld_combined.log`;
- `<dataset>_PREDLD_allchr.tsv.gz`;
- `<dataset>_PREDLD_correlations.tsv`;
- `<dataset>_harmonisation_sample_sheet.csv`;
- `<dataset>_imputation_results.txt.gz` and
  `<dataset>_LD_info_TOP_LD.txt.gz` archives;
- re-harmonised GWAS-VCFs and QC under `imputed_harmonised`.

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
