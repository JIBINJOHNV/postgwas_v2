# PostGWAS user guide

Start with the guide that matches your input, or use the full index below.

## Start with your input

| What you have | Where to go |
|---|---|
| Raw summary statistics | [Quick start](getting-started/quick-start.md), then [sample-sheet preparation](harmonisation/sample-sheet.md) and [run harmonisation](harmonisation/run-harmonisation.md) |
| A PostGWAS-harmonised VCF | [Pipeline workflow](core/pipeline-workflow.md) or a VCF-consuming module in the index below |
| Compatible tool-specific results | [Running modules independently](core/running-modules-independently.md), then the selected module's input requirements |
| A prespecified gene list | [Pathway enrichment](modules/pathway-enrichment.md#direct-mode), including provider resources and background assumptions |
| No installation or reference data yet | [Installation](getting-started/installation.md) and [resource setup](getting-started/resource-setup.md) |
| A workflow from the previous repository | [Migration guide](getting-started/migrating-from-v1.md) before reusing old commands or sample sheets |

For harmonisation decisions and their order, see the
[processing guide](harmonisation/processing-order.md). To see the prerequisites
for a downstream analysis, use the
[pipeline execution order](core/pipeline-workflow.md#how-the-execution-order-is-decided).

## Complete documentation index

- [Home](home.md)

### Getting Started

- [Installation](getting-started/installation.md)
- [Quick Start](getting-started/quick-start.md)
- [Migrating from the Previous Version](getting-started/migrating-from-v1.md)
- [Resource Setup](getting-started/resource-setup.md)

### Core Concepts

- [Configuration](core/configuration.md)
- [Pipeline Workflow](core/pipeline-workflow.md)
- [Pipeline Input Validation](core/pipeline-input-validation.md)
- [Input and Output Contracts](core/input-output-contracts.md)
- [Logging and Reproducibility](core/logging-and-reproducibility.md)
- [Analysis Assumptions and Limitations](core/scientific-considerations.md)
- [Running Modules Independently](core/running-modules-independently.md)

### Harmonisation

- [Run Harmonisation](harmonisation/run-harmonisation.md)
- [Harmonisation Sample Sheet](harmonisation/sample-sheet.md)
- [Harmonisation Reference Files](harmonisation/references.md)
- [Harmonisation Configuration](../modules/harmonisation/configuration.md)
- [Optional EAF Replacement Source](../modules/harmonisation/eaf_replacement.md)
- [Harmonisation Workflow and Policy Reference](harmonisation/policies.md)
- [How Harmonisation Processes Your Data](harmonisation/processing-order.md)
- [Harmonisation Outputs and QC](harmonisation/outputs-and-qc.md)

### Analysis Modules

- [Filtering](modules/filtering.md)
- [Formatting](modules/formatting.md)
- [QC Summary](modules/qc-summary.md)
- [Visualization](modules/visualization.md)
- [Imputation](modules/imputation.md)
- [LD Annotation](modules/ld-annotation.md)
- [Locus Analysis](modules/locus-analysis.md)
- [LDSC Heritability](modules/ldsc.md)
- [Fine Mapping](modules/fine-mapping.md)
- [MAGMA](modules/magma.md)
- [GCTA Gene Analysis](modules/gcta-gene.md)
- [GCTA-COJO](modules/gcta-cojo.md)
- [Gene Property Analysis](modules/gene-property.md)
- [Single-Cell Integration](modules/single-cell.md)
- Gene scoring · [PoPS](modules/pops.md) and [K-PoPS](modules/kpops.md)
- Effector gene prioritisation · [CALDERA](modules/caldera.md) and [FLAMES](modules/flames.md)
- [Gene Association](modules/gene-association.md)
- [Trait Architecture](modules/trait-architecture.md). Genome-wide univariate MiXeR can take a day or longer when run serially. See [MiXeR runtime](modules/trait-architecture.md#mixer-runtime).
- [MiXeR](modules/mixer.md)
- [Pathway Enrichment](modules/pathway-enrichment.md)

### Reference

- [Input Data](reference/input-data.md)
- [Reference Resources](reference/reference-resources.md)
- [Configuration Defaults](reference/configuration-defaults.md)
- [Output Structure](reference/output-structure.md)
- [Command Reference](reference/command-reference.md)
- [Validation Reference](reference/validation.md)
- [Method References](reference/scientific-references.md)
- [scDRS Evidence Review](reference/scdrs-evidence-review.md)

### Help

- [Troubleshooting](help/troubleshooting.md)
- [Frequently Asked Questions](help/faq.md)
- [Error Messages](help/error-messages.md)
