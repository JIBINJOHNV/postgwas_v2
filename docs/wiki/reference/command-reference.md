# Command Reference

Use `postgwas --help` from the installed checkout as the authoritative command
inventory. The current public commands map to Wiki pages as follows.

| Command | Purpose | Guide |
|---|---|---|
| `sample_sheet_generator` | Draft study metadata and column mappings from GWAS headers | [Sample-sheet preparation](../harmonisation/sample-sheet.md#option-2-generate-a-draft-sample-sheet-from-the-command-line) |
| `harmonisation` | Raw summary statistics to GWAS-VCF | [Run harmonisation](../harmonisation/run-harmonisation.md) |
| `formatter` | Tool-specific input export | [Formatting](../modules/formatting.md) |
| `annot_ldblock` (pipeline) | LD-block INFO annotation | [LD Annotation](../modules/ld-annotation.md) |
| `locus_analysis` (pipeline) | Independent signals and loci | [Locus Analysis](../modules/locus-analysis.md) |
| `finemap` | SuSiE-RSS or FINEMAP | [Fine Mapping](../modules/fine-mapping.md) |
| `gene_association` (pipeline) | MAGMA, gene-based fastBAT, and mBAT-combo | [Gene Association](../modules/gene-association.md) |
| `magma` | MAGMA gene/gene-set analysis | [MAGMA](../modules/magma.md) |
| `gcta_gene` | GCTA fastBAT/mBAT-combo | [GCTA Gene Analysis](../modules/gcta-gene.md) |
| `gcta_cojo` | GCTA-COJO conditional and joint analysis | [GCTA-COJO](../modules/gcta-cojo.md) |
| `gene_property` (pipeline) | MAGMA gene-property analysis | [Gene Property Analysis](../modules/gene-property.md) |
| `single_cell` | MAGMA cell typing, scDRS, LDSC cell-type analysis | [Single-Cell Integration](../modules/single-cell.md) |
| `gene_scoring` (pipeline) | PoPS, K-POPS, or both with a combined report | [Gene Scoring](../modules/gene-scoring.md) |
| `pops` | PoPS gene scoring | [PoPS](../modules/pops.md) |
| `kpops` | Kernel-based K-PoPS gene scoring | [K-POPS](../modules/kpops.md) |
| `effector_genes` (pipeline) | CALDERA, FLAMES, or both with a combined report | [Effector Genes](../modules/effector-genes.md) |
| `caldera` | Effector gene prioritisation with CALDERA | [CALDERA](../modules/caldera.md) |
| `flames` | Effector gene prioritisation with FLAMES | [FLAMES](../modules/flames.md) |
| `trait_architecture` (pipeline) | LDSC, univariate MiXeR, HDL, SumHer, and SBayesS | [Trait Architecture](../modules/trait-architecture.md) |
| `mixer` | MiXeR/GSA-MiXeR | [MiXeR](../modules/mixer.md) |
| `visualization` (pipeline) | Association plots | [Visualization](../modules/visualization.md) |
| `pathway_enrichment` | Multi-provider gene-list enrichment | [Pathway Enrichment](../modules/pathway-enrichment.md) |
| `pipeline` | Dependency planning and execution | [Pipeline Workflow](../core/pipeline-workflow.md) |
| `config` | Validate/show/export configuration | [Configuration](../core/configuration.md) |
| `resources` | Install and revalidate pinned resource bundles | [Reference Resources](reference-resources.md) |
| `--validate` | Input-to-VCF concordance | [Validation Reference](validation.md) |

## Command, pipeline target and configuration names

The command name is not always the configuration module name. These are the
exceptions; other analysis commands use their name for both. The configuration
column identifies the section below `modules` and the value supplied to
`--module` when exporting configuration with `postgwas config export`.

| Direct command | Pipeline target | Configuration module |
|---|---|---|
| `harmonisation` | Standalone only | `harmonisation` |
| `sumstat_filter` | `sumstat_filter` | `filtering` |
| `formatter` | `formatter` | `formatting` |
| Pipeline only | `annot_ldblock` | `ld_annotation` |
| Pipeline only | `locus_analysis` | `locus_analysis` |
| `finemap` | `finemap` | `fine_mapping` |
| Pipeline only | `imputation` | `imputation` |
| Pipeline only | `gene_association` | `gene_association` (selection and report), `magma` and `gcta_gene` (method settings) |
| Pipeline only | `trait_architecture` | `trait_architecture` (selection, HDL, SumHer and SBayesS), `ldsc` and `mixer` (method settings) |
| Pipeline only | `heritability` (legacy) | `ldsc` |
| Pipeline only | `qc_summary` | `qc_summary` |
| `pathway_enrichment` | Standalone only | `enrichment` |

For any command:

```console
postgwas COMMAND --help
```

For configuration:

```console
postgwas config validate --config run.yaml
postgwas config show --config run.yaml --module mixer
postgwas config export --module mixer --style full --output mixer.yaml
```
