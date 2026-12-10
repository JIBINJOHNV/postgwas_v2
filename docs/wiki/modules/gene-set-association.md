# Gene-set association

Use `gene_set_association` to run positional MAGMA competitive gene-set
association, GCTA fastBAT pathway SNP-set association, or both from one
harmonized GWAS. The tests have different null hypotheses. Interpret and
report each method's statistics and multiple-testing corrections separately.

## Run both methods

```bash
postgwas pipeline --modules gene_set_association --method all \
  --vcf study.vcf.gz \
  --gene-set-file pathways.gmt \
  --gene-location-file genes.loc \
  --ld-reference reference/1000G_EUR \
  --genome-build GRCh37 \
  --reference-population EUR \
  --window-upstream 35 --window-downstream 10 \
  --dataset-id STUDY --output-directory results/pathways
```

Use `--method magma` or `--method fastbat` to select one method. The default
method is MAGMA. Supply an indexed, single-sample PostGWAS-harmonized VCF, a
GMT, and a PLINK reference prefix with BED, BIM, and FAM companions. The
coordinate inputs must use the declared genome build, and the LD reference
population must be appropriate for the GWAS.

The headerless gene-location file lists gene ID, chromosome, start, end,
and strand, followed by an optional alternate gene ID. The pathway workflow
tries the primary ID column first. If it fails the configured minimum overlap,
it checks the alternate ID column. An incompatible GMT fails preflight.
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
associations and an audit of the gene-to-variant mapping. Review retained
pathways and variant coverage in each report.

Run `postgwas pipeline --modules gene_set_association --method all --help`
for the available controls. Shared resources, method selection, and
directional windows can also be set under `modules.gene_set_association`
in run YAML.

- [MAGMA documentation](magma.md)
- [GCTA fastBAT documentation](gcta-gene.md)
- [MAGMA manual on strand-aware annotation windows](https://ibg.colorado.edu/cdrom2021/Day10-posthuma/magma_session/manual_v1.09a.pdf#page=6)
