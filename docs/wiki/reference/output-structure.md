# Output Structure

PostGWAS groups outputs by dataset and analysis stage. Exact filenames and
subdirectories are module configuration, so consult the resolved YAML and the
module page instead of reconstructing paths from memory.

## Where files are written

Harmonisation writes one tree per dataset below the output directory:
`<dataset>/harmonisation/` for the merged GWAS-VCFs, logs, rejected variants and
QC evidence, `<dataset>/run_metadata/` for the resolved configuration,
sample-sheet row and executed command, and a top-level `run_metadata/` holding
the run summary, combined HTML report, and run log. The dataset HTML report is
stored in the harmonisation result root. These reports describe persisted
completion and QC evidence, not an independent reanalysis of the variants.

A pipeline run creates one numbered directory per executed step directly below
`--output-directory`, in the form `NN_<step>`. The number is the step's position
in the plan, so it is not a fixed module identifier: a module that runs twice
receives two numbers, and a different target set renumbers every step. The
directory listing is therefore a record of the plan that actually ran. Some step
names differ from the module name — for example `gene_property` writes
`NN_gene_property`, and filtering writes `NN_filter_pre_imp` or
`NN_filter_post_imp` depending on where it sits relative to imputation.

Within a step, module-owned canonical YAML separates normalised results,
native external-tool output, prepared inputs, logs, and run metadata. MAGMA
numbers those classes as `00_run_metadata` through `05_logs` and places each
mapping under its intermediate and result classes. Other modules retain their
documented unnumbered class names; always use the resolved configuration rather
than reconstructing a path from the class name.

Direct runs do not receive the pipeline's `NN_<step>` wrapper. Their own module
layout is written below the requested output directory. For example, the
[Quick Start](../getting-started/quick-start.md) places the QC report under
`results/qc/`, and its MAGMA pipeline under `results/magma_pipeline/`; the
equivalent direct recipe uses `results/formatted/` and `results/magma_direct/`.

## Output classes

- Primary results: harmonised VCFs, filtered data, formatted tables, clumps,
  fine-mapping results, gene results, prioritization scores, enrichment tables,
  Trait Architecture estimates, or plots.
- Indexes and tool inputs: tabix indexes, converted tables, locus files, LD
  matrices, and external-tool parameter files.
- QC evidence: input and output counts, exclusions by reason, missingness,
  allele-frequency comparisons, validation summaries, and rejected records.
- Provenance: resolved configuration, executed commands, software versions,
  stage metadata, logs, timing, and completion status.
- Failure evidence: actionable error summaries and explicitly incomplete stage
  outputs.

## Find the result and its evidence

There is no universal HTML report or identical directory tree for every module.
The module guide names the required outputs for the selected analysis:

| Analysis | What to inspect first | Detailed output guide |
|---|---|---|
| Harmonisation | Dataset/run HTML, merged VCFs, rejected records and reason matrix | [Harmonisation outputs](../harmonisation/outputs-and-qc.md) |
| Filtering | Passing VCF/index, exclusion counts and optional all-record soft-filter audit | [Filtering outputs](../modules/filtering.md#outputs) |
| QC | Self-contained HTML plus its reconciled machine-readable assessment | [QC outputs](../modules/qc-summary.md#outputs) |
| Formatter | Requested tool-specific tables, schemas and duplicate/reference-matching counts | [Formatter outputs](../modules/formatting.md#outputs) |
| Imputation | Imputation quality evidence and the final re-harmonised VCF, not only raw imputed statistics | [Imputation outputs](../modules/imputation.md#outputs) |
| LD annotation | Annotated VCF/index and block-assignment coverage | [Annotation outputs](../modules/ld-annotation.md#outputs) |
| Locus Analysis | Method-labelled lead signals, loci and retained/excluded variants; methods are not interchangeable | [Clumping outputs](../modules/locus-analysis.md#outputs) |
| Fine-mapping | Per-locus status, PIPs, credible sets and engine diagnostics; successful loci do not imply every locus succeeded | [Fine-mapping outputs](../modules/fine-mapping.md#outputs) |
| MAGMA | Gene/mapping results, native outputs, exclusions, and generated report | [MAGMA outputs](../modules/magma.md#outputs) |
| GCTA gene | Method-specific association tables, native logs and the tested gene/segment/set universe | [GCTA gene outputs](../modules/gcta-gene.md#outputs) |
| GCTA-COJO | Selected/model/conditioned SNPs and their conditional or joint statistics, labelled by mode | [COJO outputs](../modules/gcta-cojo.md#outputs) |
| Gene Property Analysis | Property coefficients/tests, model conditions, tested family and gene overlap | [Gene-property outputs](../modules/gene-property.md#outputs) |
| Single-cell | Tool-labelled cell-type/cell-level results, gene matching and model-specific QC | [Single-cell outputs](../modules/single-cell.md#outputs) |
| Gene Scoring | One HTML report with method results, score and rank comparison, reference inventory, and QC links | [Gene Scoring outputs](../modules/gene-scoring.md#outputs) |
| PoPS | Gene scores, model and gene-universe diagnostics; scores rank genes, not calibrated association p-values | [PoPS outputs](../modules/pops.md#outputs) |
| K-POPS | Gene scores, kernel/training design and gene-universe compatibility | [K-POPS outputs](../modules/kpops.md#outputs) |
| Effector Genes | HTML report and comparison TSV for both methods, with native backend outputs in their stage directories | [Effector Genes outputs](../modules/effector-genes.md#outputs) |
| CALDERA | Locus-relative probabilities and component evidence; inspect candidate genes and missing evidence | [CALDERA outputs](../modules/caldera.md#outputs) |
| FLAMES | Prioritised genes, component evidence, annotation coverage and model/run validation | [FLAMES outputs](../modules/flames.md#outputs) |
| Gene Association | One HTML report with significance counts, overlap plots, file inventories and QC, plus native and normalized method results. | [Gene Association](../modules/gene-association.md) |
| Trait Architecture | One HTML report for the selected methods, plus each selected method's native results, machine-readable summaries, logs, and enabled diagnostics. | [Trait Architecture](../modules/trait-architecture.md) |
| GSA-MiXeR | Baseline and full model outputs, the native enrichment table, and gene-set summaries | [GSA-MiXeR outputs](../modules/mixer.md#outputs) |
| Visualization | Separate Manhattan and QQ figures in PDF, PNG and SVG by default, an R transcript, and optional gzip-compressed point CSVs with `--save-plot-data` | [Visualization outputs](../modules/visualization.md#outputs) |
| Pathway enrichment | The needed providers' tables/network outputs and failures separately | [Enrichment outputs](../modules/pathway-enrichment.md#outputs) |

The pathway-enrichment command runs a fixed provider workflow and tolerates
individual provider failures. Check the provider-specific evidence rather than
interpreting a final command message as confirmation that every service returned
usable results.

### Read harmonisation counts at the correct boundary

The input-row count, final source-build VCF count, lifted-build VCF count and
QC-passed count describe different stages. Earlier validation can reject rows;
liftover can fail or exclude successfully lifted records under the configured
swap policy; the QC assessment reports which variants pass or are flagged by its rules.
Use the stage-specific accounting in the report instead of expecting both builds
to contain all original rows. Individual QC rule counts can overlap.

Retain the rejected records and reason matrix when reviewing loss. Successful
completion means the configured processing and required validations succeeded,
not that every input record survived or every retained record is suitable for
every downstream analysis. The [Quick Start](../getting-started/quick-start.md#5-run-magma-in-pipeline-mode)
names the exact first MAGMA outputs for its two-step plan and explains what to
review before interpreting the gene associations.

## How to interpret completion

The presence of one result file does not prove a stage completed. Confirm the
canonical log reports success and that required companion files and validations
exist. External programs may create partial files before failing.

## Avoiding accidental overwrite

Use a stable dataset identifier and a deliberate output root. Do not reuse an
output directory for scientifically different inputs or configurations unless
the module explicitly supports validated resume behavior. Keep separate runs
when comparing genome builds, populations, reference releases, or thresholds.

## Archiving a run

Archive the original input manifest, resolved configuration, primary outputs,
QC and rejection reports, canonical logs, software/container identity, and a
resource manifest with checksums. Temporary external-tool files can be omitted
only after confirming they are not required to audit or reproduce the result.
