# Gene Association

Use `postgwas pipeline --modules gene_association` to run positional or
functional MAGMA, GCTA gene-based fastBAT, and GCTA mBAT-combo from the same
indexed harmonised GWAS-VCF.

| Selection | Tests |
| --- | --- |
| `--method magma` | MAGMA with the selected mapping definitions and statistical model |
| `--method fastbat_gene` | GCTA gene-based fastBAT |
| `--method mbat_combo` | GCTA gene-based mBAT-combo |
| `--method fastbat_gene mbat_combo` | Both GCTA gene tests |
| `--method all` | MAGMA and both GCTA gene tests |

The canonical default is `modules.gene_association.methods: [magma]`. Supply
`--method` once to override that list. Further combinations can be selected
by listing their methods after the flag. The individual [MAGMA](magma.md),
[GCTA gene](gcta-gene.md), and [MAGMA covariate](gene-property.md) commands remain
available for their own analysis modes.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
- [CLI options](#cli-options)
- [Outputs](#outputs)
- [Next steps](#next-steps)

## Input requirements

Supply an indexed harmonised GWAS-VCF and a shared gene annotation via
`--gene-annotation` or `pipeline.gene_annotation.file`. Use a TSV or CSV
with headers `ENSGID`, `CHR`, `START`, `END`, `STRAND`, `NAME`, and `TSS`
in any order. Header matching is case-insensitive. PostGWAS generates a
headerless MAGMA `.loc` for positional mapping and one headerless GCTA gene
list shared by fastBAT and mBAT-combo.

If the annotation path is omitted or the file is missing or invalid, the
pipeline exits with status 2 before formatting or analysis. Check the screen
log for the reason. By default, generated annotations are recorded under
`run_metadata/gene_annotation/`.

| Test | Required external reference files |
| --- | --- |
| MAGMA | PLINK BED/BIM/FAM prefix via `--magma-ld-reference`. Functional mapping definitions declare their own annotation resources. |
| fastBAT and mBAT-combo | PLINK BED/BIM/FAM prefix via `--gcta-reference-prefix` and compatible `--genome-build` and `--gcta-reference-population` declarations. |

Both tool families can use the same PLINK prefix when it meets each tool's
validation requirements. Supply annotations and LD references compatible
with the GWAS build and population. MAGMA and GCTA use different gene file
layouts. The formatter creates method-compatible input tables and shares a
single GCTA `.ma` and its validation across the two GCTA gene tests. Each
native executable reads the files required by its own analysis.

## Command examples

### Run all three methods

```bash
postgwas pipeline --modules gene_association --method all \
  --vcf study_GRCh37.vcf.gz --dataset-id STUDY \
  --output-directory results/gene_association \
  --gene-annotation genes.tsv \
  --magma-ld-reference reference/GRCh37_EUR \
  --gcta-reference-prefix reference/GRCh37_EUR \
  --genome-build GRCh37 --gcta-reference-population EUR
```

## CLI options

Use `--magma-mapping` to select one or more configured definitions, including
positional, eMAGMA, H-MAGMA, nMAGMA, and chromMAGMA. Use
`--primary-magma-mapping` to select the downstream handoff and `--gene-model`
to choose the MAGMA statistical model. `--method all` uses the selected
mapping list. Each mapping retains its own result family. chromMAGMA reports
a regulatory-element ranking. See [mapping resource setup](../getting-started/resource-setup.md#prepare-magma-functional-mapping-resources).

To add gene-property analysis, select `--modules gene_association gene_property`
and supply `--covariates` and the relevant model options. The primary MAGMA
mapping must produce ordinary gene-level results with identifiers that match
the gene-property table.

## Outputs

PostGWAS publishes one HTML report with the input-preparation audit, the
selected MAGMA mappings, each GCTA method, and any requested MAGMA gene
properties. With both GCTA tests selected, each writes its native outputs,
normalized results, resolved configuration and completion manifest to its
own method directory inside the GCTA stage. Checkpoint-owned presentation
sections are kept with the corresponding stage so the combined report can be
rebuilt without running the scientific tools again. Use method-specific
results for inference. Tests from the same GWAS can share evidence.

Inspect the selected methods' options or export a reusable YAML template.

```bash
postgwas pipeline --modules gene_association --method all --help
postgwas config export --pipeline gene_association --style full \
  --output gene_association.yaml
```

To export settings for all three methods, set
`modules.gene_association.methods: [magma, fastbat_gene, mbat_combo]` in an
input run configuration and pass it to the export command with
`--run-config`.

The report starts with the input VCF record count and each analysis's tested
genes, nominal calls, BH FDR calls, and Bonferroni calls. Counts retain the
original test families and cutoffs. Venn diagrams (two to five analyses) and UpSet plots compare exact matching
gene IDs within the shared tested set on the same genome build, and report
significant genes outside that set separately. Ranking-only results and
unavailable corrections have no significance overlap. The QC section lists
each resolved LD reference once and distinguishes shared preparation from
method-specific reference checks and annotation scope.
Select a Venn count or UpSet bar to open the matching gene IDs in a table.
The overview shows significance cutoffs once, with method labels when they differ.

In the UpSet plot, vertical bars show exclusive intersection sizes, connected
dots mark the participating tests, and the left bars count calls within the
shared tested set. The overview shows the union of distinct tested gene IDs
when the analyses share an identifier system and build. An intersection popup
shows gene names where available and the original P values, adjusted values,
and other reported statistics for each method.

Result links display the filename and open the complete table. The report
lists the source GWAS-VCF, generated method inputs, gene annotations, and
the PLINK LD panel files in dedicated inventories. In quality control,
compare the exported ID type with the observed BIM ID convention and review
the counts removed for missing or duplicate identifiers.

## Next steps

See [reference setup](../getting-started/resource-setup.md) for panel preparation and [Gene Property Analysis](gene-property.md) for downstream gene-property analysis.
