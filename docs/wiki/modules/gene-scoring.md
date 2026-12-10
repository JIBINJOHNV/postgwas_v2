# Gene Scoring

Use `postgwas pipeline --modules gene_scoring` to run PoPS, K-POPS, or both
from the same indexed PostGWAS-harmonised GWAS-VCF.

| Selection | Analysis |
| --- | --- |
| `--gene-scoring-method pops` | PoPS feature-based gene scoring |
| `--gene-scoring-method kpops` | K-POPS kernel-based gene scoring |
| `--gene-scoring-method all` | Both methods and their combined comparison |

The canonical default is `modules.gene_scoring.methods: [pops]`. Supply
`--gene-scoring-method` once to override the list.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
- [CLI options](#cli-options)
- [Outputs](#outputs)
- [Next steps](#next-steps)

## Input requirements

Supply an indexed [PostGWAS-harmonised GWAS-VCF](../harmonisation/run-harmonisation.md),
a dataset ID, and an output directory.

| Stage | Required external references |
| --- | --- |
| MAGMA | PLINK BED/BIM/FAM prefix and a strand-aware Ensembl MAGMA gene-location file with source metadata. Use an LD panel compatible with the study. |
| PoPS | Gene annotation and a feature prefix with its gene-row file and declared matrix and column chunks. |
| K-POPS | Gene annotation and a kernel prefix with its matrix and gene-order files. |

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
  --magma-positional-gene-id-type ensembl \
  --magma-positional-source-name GENE_LOCATION_SOURCE \
  --magma-positional-source-version SOURCE_RELEASE \
  --magma-positional-source-url https://example.org/SOURCE_RECORD \
  --magma-positional-context GENE_LOCATION_CONTEXT \
  --vcf study.vcf.gz \
  --magma-ld-reference reference/1000G_EUR \
  --gene-location-file reference/FUMA/ENSGv102.coding.genes.txt \
  --dataset-id STUDY \
  --output-directory results \
  --feature-matrix-prefix reference/FLAMES/pops_features_full_FUMA_compatible/features_munged/pops_features \
  --feature-matrix-chunks 116 \
  --pops-gene-location-file reference/FLAMES/pops_features_full_FUMA_compatible/gene_annots.txt \
  --control-features-file reference/FLAMES/pops_features_full_FUMA_compatible/control.features
```

### Run K-POPS

```console
postgwas pipeline \
  --modules gene_scoring \
  --gene-scoring-method kpops \
  --gene-scoring-genome-build GRCh37 \
  --magma-positional-gene-id-type ensembl \
  --magma-positional-source-name GENE_LOCATION_SOURCE \
  --magma-positional-source-version SOURCE_RELEASE \
  --magma-positional-source-url https://example.org/SOURCE_RECORD \
  --magma-positional-context GENE_LOCATION_CONTEXT \
  --vcf study.vcf.gz \
  --magma-ld-reference reference/1000G_EUR \
  --gene-location-file reference/FUMA/ENSGv102.coding.genes.txt \
  --dataset-id STUDY \
  --output-directory results \
  --kpops-gene-annotation-file /path/to/postgwas-resources/pops/GRCh37_gene_annot_jun10.txt \
  --kernel-matrix-prefix /path/to/postgwas-resources/kpops/kernels/GRCh37/pops_features_standardized_linear
```

### Run both methods

```console
postgwas pipeline \
  --modules gene_scoring \
  --gene-scoring-method all \
  --gene-scoring-genome-build GRCh37 \
  --magma-positional-gene-id-type ensembl \
  --magma-positional-source-name GENE_LOCATION_SOURCE \
  --magma-positional-source-version SOURCE_RELEASE \
  --magma-positional-source-url https://example.org/SOURCE_RECORD \
  --magma-positional-context GENE_LOCATION_CONTEXT \
  --vcf study.vcf.gz \
  --magma-ld-reference reference/1000G_EUR \
  --gene-location-file reference/FUMA/ENSGv102.coding.genes.txt \
  --dataset-id STUDY \
  --output-directory results \
  --feature-matrix-prefix reference/FLAMES/pops_features_full_FUMA_compatible/features_munged/pops_features \
  --feature-matrix-chunks 116 \
  --pops-gene-location-file reference/FLAMES/pops_features_full_FUMA_compatible/gene_annots.txt \
  --control-features-file reference/FLAMES/pops_features_full_FUMA_compatible/control.features \
  --kpops-gene-annotation-file /path/to/postgwas-resources/pops/GRCh37_gene_annot_jun10.txt \
  --kernel-matrix-prefix /path/to/postgwas-resources/kpops/kernels/GRCh37/pops_features_standardized_linear
```

## CLI options

| Scope | Options |
| --- | --- |
| Common scoring settings | `--gene-scoring-genome-build`, MAGMA covariate projection, HLA exclusion during fitting, and verbosity. The corresponding method-specific flag takes precedence when supplied. |
| PoPS | Feature matrix and chunk count, gene locations, control features, feature selection, covariance, training chromosomes, and `--pops-regression-model`. |
| K-POPS | Kernel prefix, annotation, training design, kernel-fitting device, anchor genes, contributors, and attribution. |

Use contextual help for the complete options and defaults. Review the
gene-universe policies before running. PoPS defaults to `strict` and K-POPS
defaults to `intersect`. The method QC records describe exclusions.

```console
postgwas pipeline --modules gene_scoring --gene-scoring-method all --help
postgwas config export --pipeline gene_scoring --style full --output gene_scoring.yaml
```

To export both methods, set `modules.gene_scoring.methods: [pops, kpops]` in
an input run configuration and pass it to export with `--run-config`.
Use the shared `--resume` and `--overwrite` controls for reruns.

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
