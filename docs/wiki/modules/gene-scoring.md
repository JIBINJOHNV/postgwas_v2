# Gene Scoring

## Introduction

Gene Scoring uses genome-wide association evidence to rank genes for a trait.
Start with an indexed PostGWAS-harmonised GWAS-VCF and select PoPS, K-POPS, or
both. The pipeline formats the GWAS data and runs MAGMA once, then passes the
validated MAGMA gene results to each selected scorer.

When both methods run, the combined report shows their scores and ranks side
by side and identifies genes scored by either or both methods. Use the rankings
to prioritise genes for follow-up.

## Table of contents

- [Available methods](#available-methods)
- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
- [CLI options](#cli-options)
  - [Pipeline inputs and run controls](#pipeline-inputs-and-run-controls)
  - [Common Gene Scoring settings](#common-gene-scoring-settings)
  - [MAGMA settings](#magma-settings)
  - [PoPS settings](#pops-settings)
  - [K-POPS settings](#k-pops-settings)
- [Processing steps](#processing-steps)
- [Outputs](#outputs)
- [Next steps](#next-steps)

## Available methods

**PoPS (Polygenic Priority Score)** learns which gene features are associated
with genome-wide MAGMA gene-association scores. Features can include gene
expression, pathway membership, and protein interaction data. The fitted
model uses those features to rank genes for the trait.
[Original PoPS tool](https://github.com/FinucaneLab/pops) ·
[PoPS publication](https://doi.org/10.1038/s41588-023-01443-6)

**K-POPS (Kernelized Polygenic Priority Score)** represents functional
similarity between genes in a precomputed matrix called a kernel. It fits
kernel ridge regression to MAGMA gene-association scores and uses the
kernel to predict scores. Optional attribution outputs show how training
genes contribute to a prediction.
[Original K-POPS tool](https://github.com/JasonTan-code/k-pops) ·
[K-POPS publication](https://pubmed.ncbi.nlm.nih.gov/42465433/)

| Selection | Analysis |
| --- | --- |
| `--gene-scoring-method pops` | PoPS feature-based gene scoring |
| `--gene-scoring-method kpops` | K-POPS kernel-based gene scoring |
| `--gene-scoring-method all` | Both methods and their combined comparison |

The canonical default is `modules.gene_scoring.methods: [pops]`. Supply
`--gene-scoring-method` once to override the list.

## Input requirements

Supply an indexed [PostGWAS-harmonised GWAS-VCF](../harmonisation/run-harmonisation.md),
a dataset ID, and an output directory. Supply a TSV or CSV gene annotation
with `--gene-annotation` or `pipeline.gene_annotation.file`. Required headers
are `ENSGID`, `CHR`, `START`, `END`, `STRAND`, `NAME`, and `TSS` in any
order. Header matching is case-insensitive. PostGWAS generates the native
positional MAGMA `.loc` and a single headered annotation for the selected
PoPS and K-POPS methods.

If the annotation path is omitted or the file is missing or invalid, the
pipeline exits with status 2 before formatting or analysis. Check the screen
log for the reason. By default, generated annotations are recorded under
`run_metadata/gene_annotation/`.

| Stage | Required external references |
| --- | --- |
| MAGMA | PLINK BED/BIM/FAM prefix. Use an LD panel compatible with the study. |
| PoPS | Feature prefix with its gene-row file and declared matrix and column chunks. |
| K-POPS | Kernel prefix with its matrix and gene-order files. |

Use one compatible genome build across the study, MAGMA, and both scoring
resources. PostGWAS validates the input and selected external resources,
runs the formatter and MAGMA once, and passes the validated MAGMA gene
results to each selected scorer. The report runs after those steps succeed.

## Command examples

Replace the example paths, annotation source metadata, and feature-chunk
count with the values for your resources. The examples use GRCh37.

### Run PoPS

```console
postgwas pipeline \
  --modules gene_scoring \
  --gene-scoring-method pops \
  --gene-scoring-genome-build GRCh37 \
  --gene-annotation genes.tsv \
  --magma-positional-gene-id-type ensembl \
  --magma-positional-source-name GENE_LOCATION_SOURCE \
  --magma-positional-source-version SOURCE_RELEASE \
  --magma-positional-source-url https://example.org/SOURCE_RECORD \
  --magma-positional-context GENE_LOCATION_CONTEXT \
  --vcf study.vcf.gz \
  --magma-ld-reference reference/1000G_EUR \
  --dataset-id STUDY \
  --output-directory results \
  --feature-matrix-prefix reference/FLAMES/pops_features_full_FUMA_compatible/features_munged/pops_features \
  --feature-matrix-chunks 116 \
  --control-features-file reference/FLAMES/pops_features_full_FUMA_compatible/control.features
```

### Run K-POPS

```console
postgwas pipeline \
  --modules gene_scoring \
  --gene-scoring-method kpops \
  --gene-scoring-genome-build GRCh37 \
  --gene-annotation genes.tsv \
  --magma-positional-gene-id-type ensembl \
  --magma-positional-source-name GENE_LOCATION_SOURCE \
  --magma-positional-source-version SOURCE_RELEASE \
  --magma-positional-source-url https://example.org/SOURCE_RECORD \
  --magma-positional-context GENE_LOCATION_CONTEXT \
  --vcf study.vcf.gz \
  --magma-ld-reference reference/1000G_EUR \
  --dataset-id STUDY \
  --output-directory results \
  --kernel-matrix-prefix /path/to/postgwas-resources/kpops/kernels/GRCh37/pops_features_standardized_linear
```

### Run both methods

```console
postgwas pipeline \
  --modules gene_scoring \
  --gene-scoring-method all \
  --gene-scoring-genome-build GRCh37 \
  --gene-annotation genes.tsv \
  --magma-positional-gene-id-type ensembl \
  --magma-positional-source-name GENE_LOCATION_SOURCE \
  --magma-positional-source-version SOURCE_RELEASE \
  --magma-positional-source-url https://example.org/SOURCE_RECORD \
  --magma-positional-context GENE_LOCATION_CONTEXT \
  --vcf study.vcf.gz \
  --magma-ld-reference reference/1000G_EUR \
  --dataset-id STUDY \
  --output-directory results \
  --feature-matrix-prefix reference/FLAMES/pops_features_full_FUMA_compatible/features_munged/pops_features \
  --feature-matrix-chunks 116 \
  --control-features-file reference/FLAMES/pops_features_full_FUMA_compatible/control.features \
  --kernel-matrix-prefix /path/to/postgwas-resources/kpops/kernels/GRCh37/pops_features_standardized_linear
```

## CLI options

This reference covers the Gene Scoring workflow with both methods selected.
PoPS and K-POPS settings apply when their respective methods run. Optional
pipeline stages expose additional options documented in their guides.
Thread and memory defaults are resolved for the machine running the pipeline.

### Pipeline inputs and run controls

| Option | Description |
| --- | --- |
| `-h, --help` | show this help message and exit |
| `--resume` | Reuse validated completed steps and continue from the first incomplete step (Default: true). |
| `--overwrite` | Start the analysis from the first step and replace files created by the previous run (Default: false). |
| `--threads N` | Total CPU-thread budget across all concurrent tasks. PostGWAS chooses automatically if omitted. |
| `--memory-gb GB` | Maximum total memory PostGWAS may use, in gigabytes. If omitted, PostGWAS uses up to 90% of available physical memory. |
| `--seed N` | Number used to make randomized analyses reproducible. Use the same value to reproduce a run (Default: 10). |
| `--hide-screen` | Hide PostGWAS terminal output while continuing to save the same screen stream to logging.screen_log_file (Default: false). |
| `--gene-annotation PATH` | Required: Shared gene annotation with columns ENSGID, CHR, START, END, STRAND, NAME, and TSS. |
| `--vcf PATH` | Required: Harmonised GWAS-VCF file to analyse. |
| `--dataset-id NAME` | Required: Short, unique name for the dataset, such as PGC3_SCZ_EUR. Use only ASCII letters, digits, underscores and hyphens. The name is used in output filenames. |
| `--output-directory PATH` | Required: Folder where PostGWAS will save results and logs. |
| `--duplicate-id-policy POLICY` | Action for conflicting duplicate IDs after collapsing exact repeated records and applying supported reference matching (currently LDSC --merge-alleles). exclude_all removes every ambiguous record; error stops; most_significant, highest_maf, and highest_info retain only a unique best-ranked row. A missing ranking value or tied best rank excludes the whole group. Per-target YAML settings can use different policies (Default: exclude_all). Available options: exclude_all, error, lowest_p, most_significant, highest_maf, highest_info. |
| `--run-config PATH` | YAML file containing settings and reference resources for every selected module. |
| `--modules [MODULE ...]` | Required: One or more final analyses to run, for example finemap magma pops. Available options: harmonisation, sumstat_filter, annot_ldblock, formatter, imputation, locus_analysis, finemap, magma, gcta_cojo, gcta_gene, gene_property, single_cell, pops, kpops, caldera, flames, gene_scoring, gene_set_association, gene_association, trait_architecture, heritability, visualization, qc_summary, mixer, allele_orientation, enrichment. |
| `--apply-filter` | Run quality-control filtering before downstream analyses. |
| `--apply-imputation` | Impute missing summary statistics before downstream analyses. |
| `--apply-visualization` | Add the visualization stage. |

### Common Gene Scoring settings

| Option | Description |
| --- | --- |
| `--gene-scoring-method METHOD [METHOD ...]` | Select PoPS, K-POPS, or both (Default: pops). Available options: pops, kpops, all. |
| `--gene-scoring-genome-build BUILD` | Declare the build for all selected scoring methods. Supply this or each selected method’s build (Default: unset). Available options: GRCh37, GRCh38. |
| `--gene-scoring-use-magma-covariates, --no-gene-scoring-use-magma-covariates` | Project out technical MAGMA covariates (Default: unset). |
| `--gene-scoring-remove-hla-during-training, --no-gene-scoring-remove-hla-during-training` | Exclude HLA-region genes during model fitting (Default: unset). |
| `--gene-scoring-verbose, --no-gene-scoring-verbose` | Capture verbose scoring output (Default: unset). |

### MAGMA settings

| Option | Description |
| --- | --- |
| `--magma-ld-reference PREFIX` | Required: LD-reference prefix with configured companion files: .bed, .bim, .fam. |
| `--gene-set-file PATH` | Optional standard GMT or native MAGMA set-annotation file for competitive gene-set analysis. |
| `--magma-positional-gene-id-type {entrez,ensembl,symbol,mixed}` | Identifier system stored in column 1 of the positional MAGMA gene-location file (Default: entrez). Available options: entrez, ensembl, symbol, mixed. |
| `--magma-positional-source-name TEXT` | Name of the source that supplied the positional gene-location file (Default: NCBI gene locations distributed by MAGMA). |
| `--magma-positional-source-version TEXT` | Version of the positional gene-location source (Default: NCBI37.3). |
| `--magma-positional-source-url URL` | Provenance URL for the positional gene-location source (Default: https://cncr.nl/research/magma/). |
| `--magma-positional-context TEXT` | Gene or tissue context represented by the positional gene-location file (Default: protein-coding gene body with configured windows). |
| `--magma-mapping NAME [NAME ...]` | One or more mapping definitions from modules.magma.mapping.definitions; each is analysed as a separate hypothesis family. The generated functional-resource YAML lists every available tissue and cell context (Default: positional). |
| `--primary-magma-mapping NAME` | Mapping designated as the primary MAGMA result. Use positional, eMAGMA, H-MAGMA, or nMAGMA rather than chromMAGMA when subsequent analyses require ordinary MAGMA gene units (Default: positional). |
| `--window-upstream KB` | Kilobases added upstream of each gene (Default: 35). |
| `--window-downstream KB` | Kilobases added downstream of each gene (Default: 10). |
| `--gene-model MODEL` | MAGMA model supported with SNP p-value input, for example snp-wise=mean, snp-wise=top or multi=snp-wise (Default: snp-wise=mean). |
| `--sample-size-column COLUMN` | Per-variant total-sample-size column in the p-value table (Default: N_COL). |
| `--minimum-snp-overlap FRACTION` | Minimum fraction of unique formatter variants that must have exact BIM field-2 matches when --resolve-variants-to-reference is enabled (Default: 0.5). |
| `--minimum-gene-id-overlap FRACTION` | Minimum gene-ID overlap required between tested MAGMA units and a gene-set file unless a mapping definition supplies its own validated floor (Default: 0.5). |
| `--gene-set-identifier-mismatch {skip,error}` | Action when gene-set identifiers are incompatible with the selected gene mapping: skip preserves gene-association analysis and omits competitive pathway analysis; error stops the complete MAGMA run (Default: skip). Available options: skip, error. |
| `--alternate-gene-id-duplicate-policy {longest_interval,error}` | Handling when gene-location column 6 is selected for positional MAGMA but one alternate identifier labels multiple intervals: longest_interval retains the longest interval and error stops pathway-compatible reference preparation (Default: longest_interval). Available options: longest_interval, error. |
| `--gene-location-alternate-id-type {entrez,ensembl,symbol,mixed}` | Identifier system stored in the optional alternate gene-location column and used by a derived positional MAGMA reference when it matches the pathway file (Default: symbol). Available options: entrez, ensembl, symbol, mixed. |
| `--duplicate-policy {err,lowest_p,remove}` | Handling for repeated SNP IDs after optional LD-reference filtering: err stops, lowest_p retains one row with the lowest valid p-value, and remove excludes every row in each duplicated-ID group (Default: lowest_p). Available options: err, lowest_p, remove. |
| `--resolve-variants-to-reference, --no-resolve-variants-to-reference` | Compare formatter-created variant IDs with the configured BIM variant-ID field and retain only exact identifier matches. When disabled, use the formatter files directly without reference filtering (Default: false). |
| `--magma-memory-per-worker-gb GB` | Memory budget assigned to each concurrent MAGMA gene-association worker. PostGWAS limits the worker count using this value and the total --memory-gb budget; it does not impose a memory limit on MAGMA (Default: 16 GB). |
| `--mhc-policy {include,exclude_snps,exclude_genes,exclude_both}` | MHC handling: include keeps all MHC SNPs and genes; exclude_snps removes MHC SNPs before annotation and gene testing; exclude_genes removes overlapping annotated units from gene and competitive gene-set analysis; exclude_both applies both exclusions (Default: exclude_both). Available options: include, exclude_snps, exclude_genes, exclude_both. |
| `--mhc-chrom CHROM` | Override the MHC chromosome. Supply all three MHC override options together (Default: 6). |
| `--mhc-start POSITION` | Override the one-based inclusive MHC start position. Supply all three MHC override options together (Default: 28477797). |
| `--mhc-end POSITION` | Override the one-based inclusive MHC end position. Supply all three MHC override options together (Default: 33448354). |
| `--exclude-chromosomes CHROM [CHROM ...]` | Chromosomes excluded from SNP, gene, and competitive gene-set analysis. X is retained unless explicitly listed (Default: Y MT). |

### PoPS settings

| Option | Description |
| --- | --- |
| `--feature-matrix-prefix PREFIX` | Required: standard-PoPS prefix shared by its matrix, column, and row files (Default: unset). |
| `--feature-matrix-chunks N` | Number of consecutively numbered feature-matrix chunks; this must match the files below --feature-matrix-prefix (Default: 2). |
| `--gene-universe-policy POLICY` | How MAGMA genes with Z-scores absent from PoPS resources are handled: strict fails before fitting; intersect explicitly derives aligned compatible and excluded MAGMA files with a full audit report (Default: strict). Available options: strict, intersect. |
| `--use-magma-covariates` | Project out technical covariates read from MAGMA .genes.raw, such as gene size and density, before fitting. This does not consume a MAGMA gene-property .gsa.out file or use --covariate-model (Default: true). |
| `--ignore-magma-covariates` | Do not project out MAGMA covariates. |
| `--use-magma-error-covariance` | Use the MAGMA gene-error covariance during fitting (Default: true). |
| `--ignore-magma-error-covariance` | Do not use the MAGMA gene-error covariance. |
| `--covariate-projection-chromosomes CHROM [CHROM ...]` | Chromosomes used to estimate covariate effects; omit to use all annotated chromosomes. |
| `--remove-hla-during-covariate-projection` | Apply upstream PoPS HLA exclusion during covariate projection (Default: true). |
| `--keep-hla-during-covariate-projection` | Keep HLA-region genes during covariate projection. |
| `--feature-subset-file PATH` | Optional file containing the only feature names eligible for selection. |
| `--control-features-file PATH` | Optional file listing features retained in the model; the official PoPS example and FUMA FLAMES workflow supply this file. |
| `--feature-selection-chromosomes CHROM [CHROM ...]` | Chromosomes used for marginal feature selection; omit to use all annotated chromosomes. |
| `--feature-selection-p-cutoff P` | Strict marginal-association p-value cutoff for feature selection (Default: 0.05). |
| `--maximum-selected-features N` | Optional positive maximum excluding configured control features. |
| `--forward-selected-features N` | Optional positive number selected by upstream forward stepwise selection. |
| `--remove-hla-during-feature-selection` | Apply upstream PoPS HLA exclusion during feature selection (Default: true). |
| `--keep-hla-during-feature-selection` | Keep HLA-region genes during feature selection. |
| `--training-chromosomes CHROM [CHROM ...]` | Chromosomes used to fit coefficients; omit to use all annotated chromosomes. |
| `--remove-hla-during-training` | Apply upstream PoPS HLA exclusion during coefficient fitting (Default: true). |
| `--keep-hla-during-training` | Keep HLA-region genes during coefficient fitting. |
| `--pops-regression-model METHOD` | Upstream PoPS coefficient model: ridge, lasso or linreg (Default: ridge). Available options: ridge, lasso, linreg. |
| `--save-matrix-files` | Write upstream PoPS training and prediction matrices (Default: false). |
| `--no-save-matrix-files` | Do not write upstream PoPS matrix files. |
| `--pops-verbose, --no-pops-verbose` | Capture verbose PoPS output (Default: false). |
| `--pops-genome-build BUILD` | Required: Genome build shared by MAGMA and PoPS resources (Default: unset). Available options: GRCh37, GRCh38. |

### K-POPS settings

| Option | Description |
| --- | --- |
| `--kernel-matrix-prefix PREFIX` | Required: Kernel prefix before the .bin matrix and .genes gene-order suffixes. The float32 matrix must be square, finite, symmetric, and ordered exactly like the gene file. |
| `--kpops-gene-universe-policy POLICY` | How MAGMA genes absent from the K-POPS annotation or kernel are handled: intersect retains the validated shared genes and writes an audit; strict stops before fitting (Default: intersect). Available options: strict, intersect. |
| `--kpops-script PATH` | Executable name or path for the pinned K-POPS program. Installation normally provides it; override only for a nonstandard installation (Default: k-pops.py). |
| `--kpops-genome-build BUILD` | Required: Genome build shared by MAGMA coordinates, the gene annotation, and kernel genes. PostGWAS validates this declaration but does not infer or lift coordinates (Default: unset). Available options: GRCh37, GRCh38. |
| `--kpops-training-chromosomes CHROM [CHROM ...]` | Training design: 'loco' fits one leave-one-chromosome-out model per chromosome; 'all' trains and predicts with all chromosomes; explicit annotation chromosome labels train once on those chromosomes and predict the remaining chromosomes (Default: loco). |
| `--kpops-device {cpu,cuda,mps}` | PyTorch compute device: cpu for general use, cuda for a supported NVIDIA GPU, or mps for supported Apple Silicon (Default: cpu). Available options: cpu, cuda, mps. |
| `--top-contributor-gene-count N` | Number of highest positive kernel-contribution genes reported for each prediction; this changes explanation columns, not the K-POPS score (Default: 5). |
| `--anchor-genes GENE [GENE ...]` | Known genes used to calculate each prediction's Anchor_Score. Supply space-separated identifiers in the format selected by --anchor-gene-type (Default: none). |
| `--anchor-gene-type {ENSGID,NAME}` | Identifier format used by --anchor-genes: ENSGID for Ensembl gene IDs or NAME for gene symbols. Ambiguous annotation symbols are rejected (Default: ENSGID). Available options: ENSGID, NAME. |
| `--kpops-use-magma-covariates, --no-kpops-use-magma-covariates` | Project MAGMA gene-size, gene-density, and inverse-MAC covariates derived from the .genes.raw file out of target Z statistics before kernel fitting; use --no-kpops-use-magma-covariates to fit unadjusted targets (Default: true). |
| `--save-attribution-files, --no-save-attribution-files` | Write the dense gene-by-gene contribution matrix and its row and column gene-order files. Storage grows quadratically with gene count (Default: false). |
| `--kpops-verbose, --no-kpops-verbose` | Include verbose messages from the upstream K-POPS program in the captured command log (Default: false). |
| `--kpops-remove-hla-during-training, --no-kpops-remove-hla-during-training` | Exclude HLA-region genes from K-POPS model fitting (Default: true). |

```console
postgwas pipeline --modules gene_scoring --gene-scoring-method all --help
postgwas config export --pipeline gene_scoring --style full --output gene_scoring.yaml
```

To export both methods, set `modules.gene_scoring.methods: [pops, kpops]` in
an input run configuration and pass it to export with `--run-config`.
Use the shared `--resume` and `--overwrite` controls for reruns.

## Processing steps

1. **Validate and prepare the study.** PostGWAS checks the indexed
   harmonised GWAS-VCF and the selected external resources. The formatter
   produces input tables for MAGMA.
2. **Run MAGMA gene association.** The pipeline runs MAGMA once and passes
   the validated primary gene results to each selected scorer. Use gene
   identifiers and a genome build compatible with the scoring resources.
3. **Check compatibility and score genes.** PoPS checks the MAGMA targets
   against its annotation and feature rows. K-POPS checks the targets against
   its annotation and kernel gene order. PoPS defaults to `strict` and K-POPS
   defaults to `intersect`. Review the method audits for gene exclusions.
4. **Publish the report.** The report links the input-preparation and MAGMA
   results, presents each selected scorer, and compares scores and ranks by
   exact gene ID when both methods run.

## Outputs

The numbered Gene Scoring stage contains
`reports/{dataset_id}_gene_scoring.html`. The earlier MAGMA and scoring
stage directories contain their method results, logs, and audits.

| Report section | What to review |
| --- | --- |
| Results overview | Output gene counts and finite scores by method. |
| Input preparation and MAGMA | Formatter QC and the MAGMA results used for scoring. |
| PoPS and K-POPS | Each selected method’s native results and recorded fitting or compatibility information. |
| Score agreement and coverage | With both methods selected, counts scored by each and by both, and Spearman correlation within the shared scored genes. |
| Gene scores | Searchable scores and within-method ranks joined on exact gene ID. The table retains genes present in either method output. Average ranks are used for ties. |
| Files, references, and quality control | The analysis GWAS-VCF, method files, validated resources recorded at preflight, and the shared pipeline validation audit. |

A dash marks an unavailable value. Check the method records for documented
exclusions. The comparison uses relative rankings. Scores do not represent
association p-values or calibrated causal probabilities.

## Next steps

Review the [pipeline validation guide](../core/pipeline-input-validation.md)
and method details for [PoPS](pops.md) and [K-POPS](kpops.md) before using the
rankings downstream.
