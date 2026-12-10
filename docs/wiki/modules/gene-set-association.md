# Gene-set association

Use `gene_set_association` to run positional MAGMA competitive gene-set
association, GCTA fastBAT, and GCTA mBAT-combo from one harmonized GWAS.
Interpret MAGMA's competitive test separately from the GCTA pathway SNP-set
tests. mBAT-combo includes a fastBAT component, so the component and
standalone fastBAT result provide related evidence.

## Input requirements

Supply an indexed harmonised GWAS-VCF, a pathway GMT, a compatible PLINK LD
reference, and a TSV or CSV gene annotation via `--gene-annotation` or
`pipeline.gene_annotation.file`. The required annotation headers are `ENSGID`,
`CHR`, `START`, `END`, `STRAND`, `NAME`, and `TSS` in any order.
Header matching is case-insensitive. PostGWAS derives the stranded
gene locations used for pathway mapping and keeps the supplied GMT as
the pathway membership source.

If the annotation path is omitted or the file is missing or invalid, the
pipeline exits with status 2 before formatting or analysis. Check the screen
log for the reason. By default, generated annotations are recorded under
`run_metadata/gene_annotation/`.

## Command examples

### Run all methods

```bash
postgwas pipeline --modules gene_set_association --method all \
  --vcf study.vcf.gz \
  --gene-set-file pathways.gmt \
  --gene-annotation genes.tsv \
  --ld-reference reference/1000G_EUR \
  --genome-build GRCh37 \
  --reference-population EUR \
  --window-upstream 35 --window-downstream 10 \
  --dataset-id STUDY --output-directory results/pathways
```

Use `--method magma`, `--method fastbat`, or `--method mbat_combo` to select
one method. Use `--method fastbat mbat_combo` for the two GCTA tests. The default
method is MAGMA. Supply an indexed, single-sample PostGWAS-harmonized VCF, a
GMT, and a PLINK reference prefix with BED, BIM, and FAM companions. The
coordinate inputs must use the declared genome build, and the LD reference
population must be appropriate for the GWAS.

The pipeline derives stranded gene locations from the annotation. Pathway
matching checks Ensembl IDs first, then checks gene symbols if the Ensembl
overlap falls below the configured minimum. An incompatible GMT fails preflight.
The fastBAT stage maps the same identifiers and intervals to BIM variants.
The source GMT is retained.

## Gene windows and outputs

Supply both directional window options to apply one window to both methods.
On the negative strand upstream extends toward higher coordinates and
downstream extends toward lower coordinates. FastBAT clips intervals at
chromosome position 1 and uses the expanded coordinates for both SNP mapping
and gene-level MHC filtering. When both flags are omitted, each method uses
its existing configured window.

Each backend writes its normal results, logs, and checkpoint. MAGMA reports
competitive gene-set associations. fastBAT reports pathway SNP-set
associations and an audit of the gene-to-variant mapping. When either GCTA
method is selected, PostGWAS prepares the pathway SNP sets once. Chromosome
mapping workers use the configured thread and memory budgets. If both
GCTA methods are selected, the native tests run in sequence and each can
use the full thread budget.

Pathway mBAT-combo passes the shared resource to GCTA's `--mBAT-set-list`.
It writes a native `.set.assoc.mbat` table and a corrected
`mbat_combo_results.tsv` under the GCTA stage's `mbat_combo/` folder.
Review retained pathways and variant coverage in each output.

Run `postgwas pipeline --modules gene_set_association --method all --help`
for the available controls. Shared resources, method selection, and
directional windows can also be set under `modules.gene_set_association`
in run YAML.

- [MAGMA documentation](magma.md)
- [GCTA fastBAT documentation](gcta-gene.md)
- [MAGMA manual on strand-aware annotation windows](https://ibg.colorado.edu/cdrom2021/Day10-posthuma/magma_session/manual_v1.09a.pdf#page=6)

## Outputs

The selected MAGMA and GCTA stages publish their pathway association results, logs, and compatibility audits.
