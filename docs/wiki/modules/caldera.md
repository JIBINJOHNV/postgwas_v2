# Run CALDERA

<a id="caldera"></a>

<a id="purpose"></a>

CALDERA prioritises the causal gene within a fine-mapped GWAS locus by
combining PoPS gene-prioritisation scores, genomic distance, coding-variant
posterior inclusion probability, and a trained logistic model. PostGWAS
integrates [CALDERA](https://github.com/kheilbron/caldera/tree/81a8a0308741ae986660f711bbf6a7abbd3bca19)
at pinned upstream commit `81a8a0308741ae986660f711bbf6a7abbd3bca19`.

<a id="when-to-use-it"></a>

Use CALDERA after fine-mapping has produced 95%-credible-set variants and PoPS
has scored candidate genes, to rank genes within each locus by combined
evidence. It is not a substitute for reviewing locus-level evidence directly:
scores reflect the available PoPS, distance, and coding evidence for the
genes considered, not a demonstrated causal mechanism.

Use the [Effector Genes pipeline](effector-genes.md) to run CALDERA
with shared upstream inputs or compare it with the other method.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
  - [Command syntax](#command-syntax)
  - [Direct mode](#direct-mode)
    - [GRCh38 with coding-gene or rsID annotation](#grch38-with-coding-gene-or-rsid-annotation)
  - [Pipeline mode](#pipeline-mode)
    - [FINEMAP instead of SuSiE](#finemap-instead-of-susie)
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

CALDERA consumes:

- PoPS predictions with `ENSGID` and `PoPS_Score` columns;
- one credible-set variant per row, with `locus`, `chr`, `bp`, and `pip`
  columns;
- an explicit `GRCh37` or `GRCh38` genome-build declaration.

| Column | Required value |
|---|---|
| `locus` | Nonempty locus label, consistent across its variants |
| `chr`, `bp` | Chromosome and positive integer position in the declared build |
| `pip` | Fine-mapping PIP between zero and one; required cumulative coverage per locus |
| `rsid` or `c_gene` | GRCh38 additionally needs rsID-based coding annotation or the upstream coding-gene annotation column |

PostGWAS rejects missing required values, non-integer chromosome or position
labels, PIPs outside `[0, 1]`, loci spanning multiple chromosomes, duplicate
PoPS genes, non-finite PoPS scores, and credible sets below 95% cumulative
PIP. This matches the pinned upstream implementation: totals exactly at 0.95
remain valid, while totals above the boundary are retained through the first
row that makes cumulative PIP greater than 0.95. PostGWAS records how many
supplied rows upstream will retain and trim.

`minimum_credible_set_coverage` is schema-locked to `0.95`. It records the
upstream protocol invariant rather than offering an ineffective override: the
pinned CALDERA R function fixes this boundary internally and exposes no
cutoff argument.

The upstream coding-variant position resource is GRCh37. Therefore GRCh37
credible sets may be annotated by chromosome and position, but GRCh38
direct-mode inputs must supply the configured `c_gene` or `rsid` column, and
current pipeline conversion is supported for GRCh37 only, because the shared
fine-mapping interchange does not retain `c_gene` or `rsid`. PostGWAS never
lifts coordinates or treats K-POPS scores as PoPS scores. CALDERA pipeline mode
depends specifically on the PoPS module because the trained CALDERA model was
defined for PoPS evidence, not K-POPS.

Genome build, population/ancestry, variant identifiers, sample size, and
external-software version: not applicable beyond the build declaration above;
CALDERA does not read genotype or sample-level data. Installation places the
pinned CALDERA repository under the active `postgwas` conda environment, and
PostGWAS resolves it relative to that environment's Python; the R adapter is
resolved from the installed PostGWAS package. `--caldera-repository` and
`--caldera-adapter-script` remain optional overrides for nonstandard
development installations.

## Command examples

<a id="command"></a>

### Command syntax

```console
postgwas caldera --help
postgwas pipeline --modules caldera --help
```

### Direct mode

```console
postgwas caldera \
  --pops-file pops/STUDY_pops.preds \
  --credible-set-file finemap/STUDY_credible_sets_GRCh37.tsv \
  --caldera-genome-build GRCh37 \
  --dataset-id STUDY \
  --output-directory results
```

#### GRCh38 with coding-gene or rsID annotation

```console
postgwas caldera \
  --pops-file pops/STUDY_GRCh38_pops.preds \
  --credible-set-file finemap/STUDY_credible_sets_GRCh38_with_rsid.tsv \
  --caldera-genome-build GRCh38 \
  --dataset-id STUDY \
  --output-directory results/caldera_GRCh38
```

Supply correctly mapped identifiers/annotations, not a dummy column to bypass
the build check. Column names are controlled by `input_schema` (Parameters).
The GRCh37 coding-position resource is not a GRCh38 coordinate reference.

### Pipeline mode

This GRCh37/EUR example uses standard LD clumping and SuSiE. It requires a
standard [PostGWAS LD reference bundle](locus-analysis.md#preparing-the-standard-ld-reference),
a PLINK panel, and compatible Ensembl MAGMA/PoPS resources. The MAGMA
gene-location file must use compatible gene identifiers and coordinates; PoPS
validates the gene overlap before fitting. An NCBI/Entrez file cannot replace
an Ensembl reference. Replace the paths, exact feature-chunk count, and
uppercase source-metadata placeholders with values from the resource
manifest; the source URL must be the actual HTTPS gene-location source
record.

```console
postgwas pipeline \
  --modules caldera \
  --vcf study_GRCh37.vcf.gz \
  --genome-build GRCh37 \
  --methods standard \
  --ld-folder reference/ld \
  --population EUR \
  --magma-ld-reference reference/1000G_EUR \
  --gene-location-file reference/pops/PoPS_GRCh37_strand_aware.loc \
  --magma-positional-gene-id-type ensembl \
  --magma-positional-source-name GENE_LOCATION_SOURCE \
  --magma-positional-source-version SOURCE_RELEASE \
  --magma-positional-source-url https://example.org/GENE_LOCATION_SOURCE_RECORD \
  --magma-positional-context GENE_LOCATION_CONTEXT \
  --feature-matrix-prefix reference/pops/features_munged/pops_features \
  --feature-matrix-chunks 116 \
  --pops-gene-location-file reference/pops/GRCh37_gene_annot.tsv \
  --pops-genome-build GRCh37 \
  --finemap-method susie \
  --finemap-ld-reference reference/1000G_EUR \
  --caldera-genome-build GRCh37 \
  --dataset-id STUDY \
  --output-directory results
```

No run YAML is required for this example. For reusable settings, export
`postgwas config export --pipeline caldera --style full --output caldera_pipeline.yaml`,
fill in its inputs and resource declarations, and use `--run-config`. Standard
clumping alone does not require LD-block BED resources; those are needed only
when the additional `region` clumping method is selected.

The plan runs MAGMA and PoPS plus fine-mapping prerequisites. MAGMA output is
consumed by PoPS; CALDERA itself never reads a MAGMA result file. The pinned
upstream `caldera()` call receives only PoPS predictions, credible-set
variants, the genome assembly, and the CALDERA repository. SuSiE and FINEMAP
already publish validated 95% credible sets in the common FLAMES interchange;
CALDERA converts that artifact to `locus/chr/bp/pip` using the configured
index filenames, column names, variant-ID pattern, and locus separator. The
converted table is retained with the result for provenance.

#### FINEMAP instead of SuSiE

This alternative uses the same GRCh37/EUR, gene-identifier, and
resource-manifest assumptions. FINEMAP requires PLINK 2 for its LD
preparation; changing only the engine while retaining `--plink plink` is not
sufficient.

```console
postgwas pipeline \
  --modules caldera \
  --vcf study_GRCh37.vcf.gz \
  --genome-build GRCh37 \
  --methods standard \
  --ld-folder reference/ld \
  --population EUR \
  --magma-ld-reference reference/1000G_EUR \
  --gene-location-file reference/pops/PoPS_GRCh37_strand_aware.loc \
  --magma-positional-gene-id-type ensembl \
  --magma-positional-source-name GENE_LOCATION_SOURCE \
  --magma-positional-source-version SOURCE_RELEASE \
  --magma-positional-source-url https://example.org/GENE_LOCATION_SOURCE_RECORD \
  --magma-positional-context GENE_LOCATION_CONTEXT \
  --feature-matrix-prefix reference/pops/features_munged/pops_features \
  --feature-matrix-chunks 116 \
  --pops-gene-location-file reference/pops/GRCh37_gene_annot.tsv \
  --pops-genome-build GRCh37 \
  --finemap-method finemap \
  --finemap-ld-reference reference/1000G_EUR \
  --plink plink2 \
  --caldera-genome-build GRCh37 \
  --dataset-id STUDY \
  --output-directory results/caldera_finemap
```

## CLI options

Run `postgwas pipeline --modules caldera --help` for workflow-specific
options and required inputs. Use the standalone command's `--help` when
running a direct example.

<a id="parameters"></a>

Export the canonical YAML and edit it for reusable runs:

```console
postgwas config export --module caldera --style full --output caldera.yaml
```

| Parameter | CLI option | Default | Description |
|---|---|---|---|
| `genome_build` | `--caldera-genome-build` | `GRCh37` | Build of credible-set coordinates and CALDERA gene locations |
| `pops_file` | `--pops-file` | `null`, required | PoPS `.preds` file |
| `credible_set_file` | `--credible-set-file` | `null`, required | Annotated credible-set table (direct mode) |
| `minimum_credible_set_coverage` | — | `0.95` | Schema-locked; records the fixed upstream protocol boundary |
| `repository_path` | `--caldera-repository` | `null` (installed path) | Override for a nonstandard CALDERA installation |
| `adapter_script_path` | `--caldera-adapter-script` | `null` (packaged adapter) | Override for a nonstandard PostGWAS R adapter |
| `input_schema.pops_gene_id_column` | — | `ENSGID` | PoPS gene-ID column name |
| `input_schema.pops_score_column` | — | `PoPS_Score` | PoPS score column name |
| `input_schema.credible_set_locus_column` | — | `locus` | — |
| `input_schema.credible_set_chromosome_column` | — | `chr` | — |
| `input_schema.credible_set_position_column` | — | `bp` | — |
| `input_schema.credible_set_probability_column` | — | `pip` | — |
| `input_schema.credible_set_coding_gene_column` | — | `c_gene` | GRCh38 coding-gene annotation column |
| `input_schema.credible_set_rsid_column` | — | `rsid` | GRCh38 rsID column |

## Outputs

| Output | Description | Important columns | Interpretation |
|---|---|---|---|
| `results/{dataset_id}_caldera.tsv` | Gene probabilities and component evidence | `caldera` (normalized probability), `multi` (raw upstream probability), `dist`, `coding`, `pops`, `impute_pops`, `n_genes` | Probabilities validated to sum to one per locus |
| `inputs/{dataset_id}_caldera_credible_sets.tsv` | Pipeline credible-set conversion, when applicable | `locus`, `chr`, `bp`, `pip` | Provenance record of the FLAMES-to-CALDERA conversion |
| `run_metadata/resolved_config.yaml`, `run_metadata/{dataset_id}_caldera_completion.yaml` | Resolved configuration and completion manifest | — | — |
| `logs/{dataset_id}_caldera.log` | PostGWAS service log | — | — |

### QC and logs

Review the declared genome build, input gene/variant/locus counts, upstream
credible-set trimming, selected build, and reference paths reported at each
completed stage, and the canonical log for the same preflight evidence.

## Next steps

### Interpretation

CALDERA `caldera` probabilities are validated to sum to one per locus; `multi`
is the upstream unnormalised probability. Interpret the normalized values
relative to the candidate genes and evidence available in that locus, not as
proof of a causal gene. Review distance, coding evidence, PoPS scores, and the
imputed-PoPS indicator alongside the ranking. Missing or incompatible upstream
gene evidence can affect the result even when its normalization passes.

### Common problems

| Problem or error | Likely cause | How to check | Solution |
|---|---|---|---|
| Run stops before analysis | Credible set below 95% cumulative PIP, or PIP outside `[0, 1]` | Reported row counts | Confirm the fine-mapping output is a valid 95%-credible-set table |
| GRCh38 run fails validation | Missing `c_gene`/`rsid` column | Input-schema validation error | Supply the configured coding-annotation or rsID column; a dummy value does not satisfy the check |
| Pipeline conversion unavailable | GRCh38 pipeline run | Pipeline mode only supports GRCh37 conversion | Run direct mode with a GRCh38 credible-set table carrying `c_gene`/`rsid`, or use GRCh37 |
| Duplicate PoPS gene rejected | Non-unique `ENSGID` in the PoPS predictions file | Input validation error | De-duplicate the PoPS `.preds` file upstream |

### Limitations

The upstream coding-variant position resource is GRCh37-only, so GRCh38
pipeline conversion is not implemented. The trained CALDERA model was fit for
PoPS evidence specifically; K-POPS scores are not accepted as a substitute.

### What the analysis does

CALDERA combines, per locus, the PoPS score of each candidate gene, its
physical distance to credible-set variants, the posterior probability that a
coding variant drives the signal, and a pre-trained logistic model, producing
a normalized probability that each candidate gene is the causal gene at that
locus. PostGWAS runs the pinned upstream R implementation unchanged and
validates its inputs and outputs around it.

### Processing steps

Direct and pipeline execution report five validated CALDERA stages:

1. validate PoPS predictions;
2. validate the direct credible-set table, or every fine-mapping index/source
   file supplied internally by the pipeline;
3. validate CALDERA's repository, upstream script, coding-variant table,
   build-specific gene locations, trained model, PostGWAS adapter, and
   Rscript executable;
4. run the pinned upstream `caldera()` analysis;
5. validate probability, locus, and row-count invariants and publish results.

Completed stages display input paths, gene/variant/locus counts, upstream
credible-set trimming, selected build, and reference paths; the canonical log
records the same preflight evidence. Results are published only after the
stage-5 invariants pass, followed by a concise scientific run summary.

### Scientific references

- [CALDERA README and input/output specification](https://github.com/kheilbron/caldera/tree/81a8a0308741ae986660f711bbf6a7abbd3bca19)
- [Pinned CALDERA implementation](https://github.com/kheilbron/caldera/blob/81a8a0308741ae986660f711bbf6a7abbd3bca19/z_caldera.R)
- [CALDERA preprint](https://www.medrxiv.org/content/10.1101/2024.07.26.24311057v2)
