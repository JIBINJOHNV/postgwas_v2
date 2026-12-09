# Run K-POPS

<a id="k-pops"></a>

<a id="purpose"></a>

K-POPS prioritises candidate genes by fitting kernel ridge regression to MAGMA
gene-association statistics against a precomputed gene-similarity kernel,
reporting each gene's prediction plus its supporting contributor genes.
PostGWAS integrates [K-POPS v1.0.0](https://github.com/JasonTan-code/k-pops/tree/8acd49ed8c96565b17c2997420f514f24b65e096)
at pinned upstream commit `8acd49ed8c96565b17c2997420f514f24b65e096`.

<a id="when-to-use-it"></a>

Use K-POPS after MAGMA gene association, when a compatible precomputed kernel
matrix and gene annotation are available for the same genome build and gene
identifiers as the MAGMA run. It is an alternative gene-prioritisation method
to PoPS, using a kernel-regression formulation rather than PoPS's linear
feature-selection model; the two are not interchangeable inputs to CALDERA,
which was trained specifically on PoPS evidence.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
  - [Command syntax](#command-syntax)
  - [Direct mode](#direct-mode)
    - [Full model-option example](#full-model-option-example)
  - [Pipeline mode](#pipeline-mode)
- [CLI options](#cli-options)
- [Outputs](#outputs)
  - [QC and logs](#qc-and-logs)
- [Next steps](#next-steps)
  - [Interpretation](#interpretation)
  - [Common problems](#common-problems)
  - [Limitations](#limitations)
  - [What the analysis does](#what-the-analysis-does)
  - [Processing steps](#processing-steps)
  - [Scientific references](#scientific-references)

## Input requirements

K-POPS does not infer genome build or gene-identifier compatibility. One
build and gene identifier convention must be shared by the MAGMA gene
association, the K-POPS gene annotation, and the genes represented by the
binary kernel matrix.

- `magma_association_prefix`: prefix for `.genes.out` and `.genes.raw`. Both
  files must come from the same gene-association run and have identical gene
  order, because the raw file supplies gene covariates and covariance
  metadata in that order.
- `gene_annotation_file`: K-POPS annotation containing the configured
  Ensembl ID, gene name, chromosome, and TSS columns. Ensembl IDs must be
  unique; duplicate gene symbols are permitted because they occur in the
  official upstream annotation. A gene-symbol anchor is rejected when it maps
  to multiple Ensembl IDs, avoiding the upstream dictionary conversion's
  otherwise ambiguous choice.
- `kernel_matrix_prefix`: prefix for the float32 `.bin` matrix and `.genes`
  order file. PostGWAS verifies kernel dimensions, finite values, and
  symmetry in bounded row chunks before analysis.
- `gene_universe_policy`: `intersect` (default) or `strict` handling for MAGMA
  genes absent from the K-POPS annotation or kernel.
- `script_path`: installed `k-pops.py` command name, normally resolved
  automatically from the active environment; `--kpops-script` may override it
  for a nonstandard installation.

Genome build and chromosome convention: declared explicitly through
`--kpops-genome-build`, never inferred or lifted. Population/ancestry: not
applicable; K-POPS operates on MAGMA gene statistics, not genotypes. Variant
identifiers: not applicable (gene-level analysis). Sample size: inherited from
the upstream MAGMA run; not separately configured. File schema: MAGMA
`.genes.out`/`.genes.raw` pair and upstream K-POPS kernel/annotation formats,
below.

`gene_universe_policy` controls MAGMA genes absent from the K-POPS annotation
or kernel. The default `intersect` policy retains only genes present in all
three inputs, preserves their original MAGMA order, subsets `.genes.out` and
`.genes.raw` together in temporary run storage, warns with retained and
excluded counts, and publishes a gene-level TSV plus YAML compatibility
report; original MAGMA files are never changed. The temporary `.genes.raw`
subset is used only for the technical MAGMA covariates read by K-POPS and is
deleted after the run. `strict` stops before fitting whenever any MAGMA gene
is incompatible. A chromosome disagreement for a shared gene always fails,
because an identifier intersection cannot repair inconsistent genomic
annotation. This default makes upstream K-POPS's implicit target selection
explicit and auditable: the pinned upstream implementation intersects MAGMA
targets with annotation chromosomes before indexing the kernel, and PostGWAS
additionally validates the retained universe and refuses to run when it falls
below `minimum_gene_count`.

## Command examples

<a id="command"></a>

### Command syntax

```console
postgwas kpops --help
postgwas pipeline --modules kpops --help
```

### Direct mode

```console
postgwas kpops \
  --magma-association-prefix magma/02_intermediates/positional/native_outputs/STUDY_magma_35up_10down \
  --kpops-gene-annotation-file /path/to/postgwas-resources/pops/GRCh37_gene_annot_jun10.txt \
  --kernel-matrix-prefix /path/to/postgwas-resources/kpops/kernels/GRCh37/pops_features_standardized_linear \
  --kpops-genome-build GRCh37 \
  --dataset-id STUDY \
  --output-directory results
```

#### Full model-option example

The following command translates every model option in the upstream v1.0.0
ApoB README example into the PostGWAS CLI. `--seed 42` preserves the upstream
program's default seed, while `--gene-universe-policy strict` prevents
PostGWAS's auditable intersection policy from changing the supplied ApoB gene
universe. The upstream repository does not publish the `ApoB.genes.out`,
`ApoB.genes.raw`, or prepared `test/kernel_linear` inputs, so `/path/to/ApoB`
and `/path/to/ApoB/kernel_linear` must point to copies prepared from the
original study inputs. CUDA also requires a supported NVIDIA GPU.

```console
postgwas kpops \
  --magma-association-prefix /path/to/ApoB \
  --kpops-gene-annotation-file /path/to/postgwas-resources/pops/GRCh37_gene_annot_jun10.txt \
  --kernel-matrix-prefix /path/to/ApoB/kernel_linear \
  --kpops-genome-build GRCh37 \
  --gene-universe-policy strict \
  --use-magma-covariates \
  --training-chromosomes loco \
  --kpops-device cuda \
  --top-contributor-gene-count 5 \
  --anchor-genes PCSK9 ANGPTL3 APOB ABCG5 ALB NPC1L1 GIGYF1 JAK2 A1CF PDE3B APOC3 CETP ASGR1 LDLR ZNF234 ZNF229 NECTIN2 RRBP1 \
  --anchor-gene-type NAME \
  --seed 42 \
  --kpops-verbose \
  --dataset-id ApoB \
  --output-directory results/ApoB
```

Use upstream `prepare_kernel.py` to construct a kernel from PoPS feature
matrices. Kernel type, standardisation, RBF gamma, and polynomial degree are
resource-preparation decisions and must be recorded when the kernel is
created; PostGWAS does not silently rebuild an analysis kernel.

### Pipeline mode

The following command needs no run YAML. Replace paths and uppercase
source-metadata placeholders with the exact reference manifest values; the
source URL must identify the actual gene-location resource over HTTPS. The
Ensembl declaration describes column one; it does not convert identifiers.

```console
postgwas pipeline \
  --modules kpops \
  --vcf study_GRCh37.vcf.gz \
  --magma-ld-reference /path/to/postgwas-resources/magma/functional_mapping/base/ld_reference/g1000_eur/g1000_eur \
  --gene-location-file reference/PoPS_GRCh37_strand_aware.loc \
  --magma-positional-gene-id-type ensembl \
  --magma-positional-source-name GENE_LOCATION_SOURCE \
  --magma-positional-source-version SOURCE_RELEASE \
  --magma-positional-source-url https://example.org/GENE_LOCATION_SOURCE_RECORD \
  --magma-positional-context GENE_LOCATION_CONTEXT \
  --kpops-gene-annotation-file /path/to/postgwas-resources/pops/GRCh37_gene_annot_jun10.txt \
  --kernel-matrix-prefix /path/to/postgwas-resources/kpops/kernels/GRCh37/pops_features_standardized_linear \
  --kpops-genome-build GRCh37 \
  --dataset-id STUDY \
  --output-directory results
```

To keep the same settings in YAML instead, export
`postgwas config export --pipeline kpops --style full --output kpops_pipeline.yaml`,
edit the required inputs and positional mapping declarations, and provide it
with `--run-config`. An unedited export does not supply study-specific
resources.

Pipeline mode runs formatter and MAGMA first, then supplies the validated
MAGMA prefix to K-POPS. The prepared gene-location reference must use the
same GRCh37 Ensembl gene universe as the K-POPS annotation, with columns
`gene_id chromosome start end strand` and an optional symbol; PostGWAS
requires strand to be `+` or `-`. The upstream K-POPS `Ensembl.hg19.gene.loc`
instead contains a numeric TSS in column five and is not directly compatible.
An explicitly audited preparation may derive `+` when the source TSS equals
START and `-` when it equals END, but must reject ambiguous or non-endpoint
TSS values and preserve all source genes and coordinates. An NCBI/Entrez
location file is not compatible with this kernel.

Pipeline-only overrides use `--kpops-gene-universe-policy`,
`--kpops-training-chromosomes`, and `--kpops-use-magma-covariates` /
`--no-kpops-use-magma-covariates`; the corresponding direct-mode names remain
unchanged. This keeps K-POPS settings independent when PoPS is selected in the
same pipeline: unqualified PoPS flags do not override K-POPS, and omitted
options retain each module's canonical YAML values. No configuration keys or
model defaults change.

## CLI options

Run `postgwas pipeline --modules kpops --help` for workflow-specific
options and required inputs. Use the standalone command's `--help` when
running a direct example.

<a id="parameters"></a>

Export the canonical YAML and edit it for reusable runs:

```console
postgwas config export --module kpops --style full --output kpops.yaml
```

| Parameter | CLI option | Default | Description |
|---|---|---|---|
| `genome_build` | `--kpops-genome-build` | `null`, required | Build shared by MAGMA, annotation, and kernel genes |
| `gene_universe_policy` | `--gene-universe-policy` (direct) / `--kpops-gene-universe-policy` (pipeline) | `intersect` | `intersect` retains validated shared genes and writes an audit; `strict` stops before fitting |
| `minimum_gene_count` | — | `10` | Minimum retained gene-universe size |
| `training_chromosomes` | `--training-chromosomes` / `--kpops-training-chromosomes` | `[loco]` | `loco` fits one leave-one-chromosome-out model per chromosome; `all` trains and predicts with all chromosomes; explicit annotation chromosome labels train once on those chromosomes and predict the rest |
| `use_magma_covariates` | `--use-magma-covariates` / `--kpops-use-magma-covariates` (`BooleanOptionalAction`) | `true` | Projects MAGMA gene-size, gene-density, and inverse-MAC covariates out of target Z statistics before fitting |
| `remove_hla_during_covariate_projection` | — | `true` | — |
| `remove_hla_during_training` | — | `true` | — |
| `remove_hla_during_testing` | — | `true` | — |
| `device` | `--kpops-device` | `cpu` | `cpu`, `cuda` (NVIDIA GPU), or `mps` (Apple Silicon) |
| `top_contributor_gene_count` | `--top-contributor-gene-count` | `5` | Highest positive contribution genes shown per prediction's explanation columns; does not change the score |
| `anchor_genes` | `--anchor-genes` | `[]` | Space-separated identifiers enabling `Anchor_Score` evidence |
| `anchor_gene_type` | `--anchor-gene-type` | `ENSGID` | `ENSGID` or `NAME`; ambiguous symbols are rejected |
| `save_attribution_files` | `--save-attribution-files` (`BooleanOptionalAction`) | `false` | Writes the dense contribution matrix and row/column gene-order files; storage grows quadratically with gene count |
| `verbose` | `--kpops-verbose` (`BooleanOptionalAction`) | `false` | Captures upstream K-POPS verbose messages in the log |
| `kernel_validation_chunk_rows` | — | `512` | Row chunk size for kernel symmetry/finite checks |
| `kernel_symmetry_relative_tolerance` | — | `1e-5` | — |
| `kernel_symmetry_absolute_tolerance` | — | `1e-6` | — |
| `reporting.top_gene_count` | — | `10` | Presentation only; does not change the fit |
| `reporting.score_decimal_places` | — | `4` | Presentation only |
| `input_schema.published_gene_id_column` | — | `ENSGID` | Name given to the unnamed upstream prediction-table index |

The upstream program defines its HLA interval internally; PostGWAS exposes
only the upstream keep/remove switches and does not redefine or reinterpret
that interval.

## Outputs

K-POPS results are staged and published only after validation.

| Output | Description | Important columns | Interpretation |
|---|---|---|---|
| `{dataset_id}_kpops.preds` | Canonical predictions | `ENSGID`, `PoPS_Score`, explanation columns | Score ranks genes under the fitted kernel and training design |
| `{dataset_id}_kpops.coefs` | Fitted coefficients | — | Describe kernel-regression training genes, not selected biological features |
| `*.attr`, `*.genes.row`, `*.genes.col` | Optional dense attribution matrix and gene-order files | — | Written only with `--save-attribution-files` |
| `*.gene_compatibility.tsv`, `*.gene_compatibility.yaml` | Gene-level compatibility audit | — | Written only with `gene_universe_policy: intersect` |
| `run_metadata/resolved_config.yaml`, `run_metadata/{dataset_id}_kpops_completion.yaml` | Resolved configuration and completion manifest | — | — |
| `logs/{dataset_id}_kpops.log` | PostGWAS service log | — | — |

After validating the published predictions, PostGWAS prints and logs an
analysis summary with finite-score coverage, MAGMA target count, configured
training design, top-ranked genes, interpretation guidance, and
chromosome-level coverage warnings. Genes without finite scores remain in
the published table but are excluded from the displayed ranking.

### QC and logs

Review finite-score coverage, MAGMA target count, chromosome-level coverage
warnings, and (with `gene_universe_policy: intersect`) the gene-level
compatibility report before comparing rankings.

## Next steps

### Interpretation

`PoPS_Score` ranks genes under the chosen kernel and training design; it is
neither a p-value nor a calibrated causal probability. LOCO predictions
exclude the prediction chromosome from model fitting; `all` and selected
training-chromosome designs answer different prediction questions and
should not be presented as interchangeable validation. Contributor genes
explain the fitted kernel prediction, not a demonstrated regulatory
interaction or a set of selected biological features.

### Common problems

| Problem or error | Likely cause | How to check | Solution |
|---|---|---|---|
| Run stops before fitting under `strict` | A MAGMA gene is absent from the K-POPS annotation or kernel, or a shared gene's chromosome disagrees | Gene-universe validation error | Switch to `intersect`, or reconcile the annotation/MAGMA gene set |
| Ambiguous anchor gene rejected | `--anchor-gene-type NAME` symbol maps to multiple Ensembl IDs | CLI validation error | Supply the Ensembl ID directly with `--anchor-gene-type ENSGID` |
| Pipeline run uses an incompatible gene-location file | Numerically encoded TSS column from upstream `Ensembl.hg19.gene.loc`, or an NCBI/Entrez file | Strand-column validation error | Prepare a strand-aware `gene_id chromosome start end strand` file, auditing any TSS-to-strand derivation |
| Fewer genes scored than expected | `gene_universe_policy: intersect` excluded incompatible MAGMA genes | `.gene_compatibility.tsv`/`.yaml` retained/excluded counts | Review and reconcile the excluded genes, or confirm the exclusion is expected |

### Limitations

Check exact gene identifiers, shared-gene chromosome agreement, kernel row
order and dimensions, declared build, and adequate training genes. A
symbol-based MAGMA file or a numerically encoded TSS in the gene-location
strand column is not repaired by adding an Ensembl metadata label. PostGWAS
does not offer a general gene-location conversion CLI; follow the explicit
resource contract above.

### What the analysis does

K-POPS reads MAGMA gene Z-scores (`ZSTAT`), optionally projects out MAGMA
technical covariates (gene size, gene density, inverse minor-allele count),
and fits a kernel-regression model against a precomputed gene-by-gene kernel
matrix to score every gene in the kernel. PostGWAS runs the pinned upstream
Python implementation and adds explicit, auditable validation and
gene-universe reconciliation around it.

### Processing steps

Direct and pipeline execution report six validated K-POPS stages:

1. validate the two MAGMA gene-association input files (`.genes.out`,
   `.genes.raw`);
2. validate the gene annotation (Ensembl ID, gene name, chromosome, TSS
   columns);
3. validate the kernel matrix, gene-order file, and installed K-POPS script;
4. validate the cross-resource gene universe and apply the configured
   `gene_universe_policy`;
5. run model fitting;
6. validate and publish the outputs.

Each completed validation stage prints the relevant paths, row or gene
counts, declared build, and structural result; the same evidence is retained
in the canonical log. During stage 5, a separate `K-POPS model-fitting
progress` counter reports observed upstream model completions when detailed
progress is enabled: PostGWAS enables the pinned program's verbose messages
internally and captures them rather than printing duplicate native output.
LOCO analysis uses the exact number of distinct chromosomes in the validated
K-POPS annotation as its total; `all` and explicitly selected training
chromosomes each fit one model. This measured counter is distinct from the
six-stage PostGWAS bar — for example, `5/6` identifies the active PostGWAS
stage, while `4/6 67%` means four stages have completed validation. The
measured counter reaches 100% only after the K-POPS process exits
successfully and its declared files pass the checked-command output
contract. A failed run retains its last observed count below 100%. Enabling
verbose capture changes logging only, not the K-POPS scientific arguments or
calculations.

The upstream prediction table is parsed with its literal tab delimiter so
consecutive tabs remain explicit missing fields; this is distinct from the
whitespace-delimited annotation and MAGMA inputs, because treating
predictions as generic whitespace would collapse missing support fields and
corrupt row boundaries. Upstream K-POPS writes its gene identifier as an
unnamed table index; PostGWAS performs one explicit publication
transformation, naming that index with `input_schema.published_gene_id_column`
(default `ENSGID`) without changing scores or gene order, recorded in the
resolved configuration and output manifest.

### Scientific references

- [K-POPS v1.0.0 README](https://github.com/JasonTan-code/k-pops/tree/8acd49ed8c96565b17c2997420f514f24b65e096)
- [Pinned K-POPS implementation](https://github.com/JasonTan-code/k-pops/blob/8acd49ed8c96565b17c2997420f514f24b65e096/k-pops.py)
- [MAGMA documentation and strand-aware annotation format](https://cncr.nl/research/magma/)
