# Harmonisation Reference Files

Pass the root of this folder to `--resource-directory` when you run harmonisation.
The default preflight checks **GRCh37 and GRCh38** and **chromosomes 1–22**,
subject to the configured chromosome policy.

## Files to prepare

| Reference | What PostGWAS uses it for | What to prepare |
|---|---|---|
| Genome-build check tables | Compare study coordinates and alleles against markers from each build | One TSV per build with the configured `CHROM`, `POS`, `REF`, and `ALT` columns. |
| Chromosome FASTA | Check reference alleles and supply the sequences used during liftover | One `.fa` per chromosome and build, with its `.fai` index beside it. |
| dbSNP VCF | Annotate matching variants with dbSNP identifiers | One BGZF-compressed VCF per chromosome and build, with a `.tbi` or `.csi` index. The default source label is `dbSNP157`. |
| Allele-orientation frequency table | Check strand orientation and assess whether the study frequency is MAF or EAF | One `.tsv.gz` per chromosome and build with `CHROM`, `POS`, `REF`, `ALT`, and the selected population frequency column. The frequency must refer to `ALT`. |
| Comparison frequency VCF | Add population frequencies and compare them with study allele frequencies | One BGZF-compressed VCF per chromosome and build, with a `.tbi` or `.csi` index. The configured population tags must be ALT-specific INFO fields declared as `Number=A,Type=Float`. |
| Gene annotation | Annotate variant consequences using genes and transcripts for that build | One compatible GFF3 file per input build when consequence annotation is enabled. The default layout uses `.gff3.gz`. |
| Liftover chains | Convert coordinates between GRCh37 and GRCh38 | Two directional `.chain` files. Use the file with the correct source and target builds. |

The two frequency references both default to **ALFA EUR** and are configured
independently. Match the population and allele orientation to the intended use.
[Reference settings](../../modules/harmonisation/configuration.md#configure-reference-file-paths)

## Example folder layout

The example shows chromosome 1 for GRCh37. Repeat the chromosome-specific files
for the configured chromosomes in both builds. Use `.tbi` or `.csi` as the
index for each VCF. Pass the `harmonisation` directory itself to
`--resource-directory`.

```text
/project/references/harmonisation/
├── GRCh37/
│   ├── fasta_files/GRCh37_chr1.fa
│   ├── fasta_files/GRCh37_chr1.fa.fai
│   ├── dbSNP/vcf_files/GRCh37_dbSNP157_chr1.vcf.gz
│   ├── dbSNP/vcf_files/GRCh37_dbSNP157_chr1.vcf.gz.tbi
│   ├── default_af/tab_files/GRCh37_ALFA_freq_chr1.tsv.gz
│   ├── external_af/vcf_files/GRCh37_ALFA_freq_chr1.vcf.gz
│   ├── external_af/vcf_files/GRCh37_ALFA_freq_chr1.vcf.gz.tbi
│   └── gff_files/GRCh37_ensembl.gff3.gz
├── GRCh38/
│   └── [matching GRCh38 files]
├── GRCh37_38_check_files/
│   ├── GRCh37_check_file.tsv
│   └── GRCh38_check_file.tsv
└── chain_files/
    ├── GRCh37_to_GRCh38.chain
    └── GRCh38_to_GRCh37.chain
```

## Check the files before running

- Verify the assembly, contig labels, allele orientation, and population column
  against your configuration. Keep every index beside the file it indexes.
- Record the resource releases and checksums. Source downloads may need further
  preparation to meet the expected file layout and schema.
  [Where to obtain the source data](../getting-started/resource-setup.md#acquire-harmonisation-source-data)
- Prepare any additional study-specific EAF or imputation-quality tables only
  if you configure a sample-sheet row to use them.
  [Sample-sheet fields](sample-sheet.md)
- Provide the reviewed sample sheet and reference root to harmonisation. The
  module checks the inventory and file compatibility before processing study
  variants. [Run harmonisation](run-harmonisation.md#command-examples)
