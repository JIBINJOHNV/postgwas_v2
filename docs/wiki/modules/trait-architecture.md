# Trait Architecture

Use `postgwas pipeline --modules trait_architecture` to estimate SNP
heritability and describe the distribution of genetic effects from an indexed
PostGWAS harmonised GWAS-VCF. A run prepares the required method inputs, runs
the selected methods, and writes one HTML report. The report labels each
estimate on its native scale and shows the uncertainty and diagnostics the
method supplied.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
- [CLI options](#cli-options)
- [Outputs](#outputs)
- [Next steps](#next-steps)

## Input requirements

Supply an indexed harmonised GWAS-VCF, a dataset ID, and an output directory.
Choose reference files appropriate for the GWAS genome build, ancestry, and
variant identifiers. The pipeline creates the formatted summary-statistics
tables for the selected methods.

| Method | External reference inputs | What the method estimates |
| --- | --- | --- |
| LDSC | HapMap3 allele list, chromosome-specific reference LD scores, and regression-weight LD scores. | Observed-scale SNP heritability, standard error, and regression diagnostics. For a binary trait, population prevalence and a valid sample case fraction enable liability-scale reporting. |
| Univariate MiXeR | Chromosome-specific BIM and LD files, genome build, and one SNP list per configured fit replicate. The `@` in the default filename patterns stands for chromosome or replicate number, as appropriate. | SNP heritability, polygenicity, and discoverability under the fitted mixture model. |
| HDL | Directory containing one SNP counter, one SNP list, and matching LD eigen-decomposition `.rda` and `.bim` blocks. Supply the actual LD reference sample size. | SNP heritability and standard error on the HDL native scale. |
| SumHer | LDAK tagging file for the intended heritability model and compatible reference predictors. | Total SNP heritability and standard error under that tagging model. |
| SBayesS | GCTB LD-matrix prefix including the format suffix, such as `panel.ldm.sparse`. The prefix must have matching `.info` and `.bin` files. | Posterior SNP heritability, polygenicity, selection parameter S, and chain diagnostics. |

For reference preparation, see the [resource reference](../reference/reference-resources.md),
[LDSC input guide](ldsc.md#input-requirements), and [MiXeR input guide](mixer.md#input-requirements).

## Command examples

The examples assume compatible GRCh37/EUR references wherever those settings
apply. Replace the paths and dataset ID with your study files. The HDL sample
size shown applies to the example UK Biobank reference and must match the
reference you supply.

### LDSC

```bash
postgwas pipeline --modules trait_architecture --method ldsc \
  --vcf study_GRCh37.vcf.gz --dataset-id STUDY --output-directory results/ldsc \
  --merge-alleles reference/w_hm3.snplist \
  --ref-ld-chr reference/eur_w_ld_chr --w-ld-chr reference/eur_w_ld_chr
```

For a binary trait, supply `--pop-prev` and let PostGWAS obtain the sample case
fraction from the harmonised data when available. Use `--samp-prev` when you
have an explicitly established sample case fraction to supply.

### Univariate MiXeR

```bash
postgwas pipeline --modules trait_architecture --method mixer \
  --vcf study_GRCh37.vcf.gz --dataset-id STUDY --output-directory results/mixer \
  --genome-build GRCh37 --bim-file-pattern 'reference/chr@.bim' \
  --ld-file-pattern 'reference/chr@.ld' \
  --mixer-fit-extract-file-pattern 'reference/pruned.rep@.snps'
```

### HDL

```bash
postgwas pipeline --modules trait_architecture --method hdl \
  --vcf study_GRCh37.vcf.gz --dataset-id STUDY --output-directory results/hdl \
  --hdl-ld-directory reference/hdl --hdl-reference-n 335265
```

### SumHer

```bash
postgwas pipeline --modules trait_architecture --method sumher \
  --vcf study_GRCh37.vcf.gz --dataset-id STUDY --output-directory results/sumher \
  --sumher-tagging-file reference/panel.tagging
```

### SBayesS

```bash
postgwas pipeline --modules trait_architecture --method sbayess \
  --vcf study_GRCh37.vcf.gz --dataset-id STUDY --output-directory results/sbayess \
  --sbayess-ld-prefix reference/panel.ldm.sparse
```

### Run a subset of methods

```bash
postgwas pipeline --modules trait_architecture --method ldsc hdl \
  --vcf study_GRCh37.vcf.gz --dataset-id STUDY --output-directory results/ldsc_hdl \
  --merge-alleles reference/w_hm3.snplist \
  --ref-ld-chr reference/eur_w_ld_chr --w-ld-chr reference/eur_w_ld_chr \
  --hdl-ld-directory reference/hdl --hdl-reference-n 335265
```

### Run all methods

```bash
postgwas pipeline --modules trait_architecture --method all \
  --vcf study_GRCh37.vcf.gz --dataset-id STUDY --output-directory results/trait_architecture \
  --merge-alleles reference/w_hm3.snplist \
  --ref-ld-chr reference/eur_w_ld_chr --w-ld-chr reference/eur_w_ld_chr \
  --genome-build GRCh37 --bim-file-pattern 'reference/chr@.bim' \
  --ld-file-pattern 'reference/chr@.ld' \
  --mixer-fit-extract-file-pattern 'reference/pruned.rep@.snps' \
  --hdl-ld-directory reference/hdl --hdl-reference-n 335265 \
  --sumher-tagging-file reference/panel.tagging --sbayess-ld-prefix reference/panel.ldm.sparse
```

### Reuse a YAML configuration

```bash
postgwas config export --pipeline trait_architecture --style full --output trait_architecture.yaml
postgwas pipeline --modules trait_architecture --run-config trait_architecture.yaml \
  --vcf study_GRCh37.vcf.gz --dataset-id STUDY --output-directory results/trait_architecture
```

Fill in the exported file's reference paths before running the second command.
The export uses the resolved method selection. To export all five methods,
supply a run configuration with
`modules.trait_architecture.methods: [ldsc, mixer, hdl, sumher, sbayess]` to
the export command via `--run-config`.

## CLI options

Use help for the methods you intend to run. It shows accepted values and
defaults from the resolved configuration. CLI values override YAML settings.

```bash
postgwas pipeline --modules trait_architecture --method all --help
```

### Shared inputs and run controls

| Option | Use |
| --- | --- |
| `--modules trait_architecture` | Select this workflow. |
| `--method METHOD [METHOD ...]` | Choose any subset of `ldsc`, `mixer`, `hdl`, `sumher`, and `sbayess`, or use `all` by itself. The packaged YAML selects LDSC. |
| `--vcf PATH`, `--dataset-id ID`, `--output-directory PATH` | Specify the indexed study VCF, output name prefix, and run root. |
| `--run-config PATH` | Load reusable method, reference, and execution settings. |
| `--variant-id-type TYPE`, `--duplicate-id-policy POLICY` | Control formatter identifiers and duplicate resolution where compatible with the selected reference contracts. |
| `--threads N`, `--memory-gb GB`, `--seed N` | Set compute parameters used by the selected stages. |
| `--resume`, `--overwrite` | Reuse validated checkpoints or force a restart, respectively. The packaged YAML enables resume and disables overwrite. |
| `--hide-screen` | Suppress terminal output while retaining the screen log. |
| `--apply-filter`, `--apply-imputation`, `--apply-visualization` | Add optional pipeline stages. See the [pipeline workflow](../core/pipeline-workflow.md) for their inputs and execution order. |

### LDSC options

| Options | Use |
| --- | --- |
| `--merge-alleles`, `--ref-ld-chr`, `--w-ld-chr` | HapMap3 allele list, reference LD scores, and weight LD scores. |
| `--ldsc-population`, `--ldsc-genome-build` | Declare the ancestry and assembly of the LDSC reference. |
| `--munge-sumstats-executable` | Override the munging executable. The LDSC executable itself is configured under `resources.executables.ldsc`. |
| `--samp-prev`, `--pop-prev`, `--samp-prev-warning-threshold` | Supply the sample case fraction, population prevalence, and threshold for warning about inferred versus supplied sample fractions. |
| `--info-min` (`--ldsc-minimum-info`), `--maf-min` (`--ldsc-minimum-maf`), `--n-min`, `--chunksize`, `--keep-maf` / `--no-keep-maf` | Configure munging filters, chunk size, and retention of MAF in the munged output. Packaged defaults include INFO ≥ 0.9, MAF ≥ 0.01, and chunks of 5,000,000 rows. |
| `--intercept-h2`, `--two-step`, `--chisq-max`, `--n-blocks`, `--not-M-5-50` | Configure regression intercept, two-step and chi-square thresholds, jackknife block count (default 200), and LDSC's alternate SNP-count option. |
| `--print-cov` / `--no-print-cov`, `--print-delete-vals` / `--no-print-delete-vals` | Control covariance and delete-value diagnostics. |

### MiXeR runtime

Genome-wide univariate MiXeR can take a day or longer on a single machine.
PostGWAS runs the standard 20 fit replicates sequentially, then evaluates the
fitted models on the larger set of reference-compatible SNPs. Each replicate
fits one model jointly across the configured autosomes. Runtime depends on
the number of matched SNPs, the LD reference, optimizer convergence, and the
available CPU and memory. Selecting `--method all` includes this MiXeR work.

The MiXeR developers estimated roughly ten times the total CPU work for the
20-replicate v1.3 workflow compared with the older single-fit workflow. They
document a SLURM job array to run independent replicates concurrently.
[Upstream MiXeR runtime and job-array guidance](https://github.com/precimed/mixer/blob/master/README.md#with-mixer-v13)

### MiXeR options

| Options | Use |
| --- | --- |
| `--genome-build`, `--bim-file-pattern`, `--ld-file-pattern` | Declare the build and resolve the chromosome-specific references. |
| `--mixer-fit-extract-file-pattern` | Resolve the SNP list for each fit replicate. |
| `--mixer-backend`, `--mixer`, `--mixer-figures` | Select the execution backend (default `auto`) or override the fit/test and plotting commands. |
| `--mixer-container-image`, `--mixer-container-runtime`, `--mixer-container-platform` | Configure the container backend when selected. |

MiXeR reports fit and full-data test SNP counts separately. Polygenicity is the
estimated proportion of reference variants with non-zero effects.
Discoverability is the variance of those effects. An across-fit SD describes
variation across replicates.

For the January 2022 ADHD meta-analysis, Demontis et al. reported about 7,300
variants (SD 324) explaining 90% of SNP heritability.
[Published ADHD benchmark](https://pubmed.ncbi.nlm.nih.gov/36702997/)

To show that benchmark in the report for the matching dataset ID, add this
to the run configuration.

```yaml
modules:
  trait_architecture:
    mixer_benchmark:
      dataset_id: ADHD2022_iPSYCH_deCODE_PGC
      citation: "Demontis et al. (2023), Nature Genetics, doi:10.1038/s41588-022-01285-8"
      variants_explaining_90_percent_h2: 7300
      sd: 324
```

### HDL, SumHer, and SBayesS options

| Method | Options and settings |
| --- | --- |
| HDL | `--hdl-ld-directory` and `--hdl-reference-n` select the reference. `--hdl-r-library` optionally selects a custom HDL library. |
| SumHer | `--sumher-tagging-file` selects the tagging file. To override the LDAK executable, set `resources.executables.ldak` in YAML. |
| SBayesS | `--sbayess-ld-prefix` selects the LD matrix. Set `modules.trait_architecture.sbayess.chains`, `chain_length`, and `burn_in` in YAML. The packaged defaults are 4 chains, 25,000 iterations per chain, and 5,000 burn-in iterations. To override GCTB, set `resources.executables.gctb`. |

## Outputs

The pipeline creates the selected stage folders under `--output-directory`.
Step numbers follow the validated execution plan and depend on the selected
methods and optional stages. The completion inventory lists the actual
folders and files from the successful run, including checksum-validated
reused outputs. Paths below are relative to the run root.

| Stage folder or location | Files produced |
| --- | --- |
| `NN_formatter/` | The method-specific tables required by the selected analyses, formatter log, resolved YAML, and completion metadata. HDL and SumHer share the signed-Z export with MiXeR when applicable. SBayesS uses the GCTA-format `.ma` export. |
| `NN_heritability/` | LDSC munged `*.sumstats.gz`, native munging and regression logs, and `<dataset>_heritability_summary.csv`. A liability-scale regression and optional covariance or delete-value outputs appear when enabled. |
| `NN_mixer/` | Native combined fit and test outputs and replicate files, `results/<dataset>_mixer_summary.yaml`, `results/<dataset>_mixer_summary.tsv`, fit/test plots when produced, logs, and resolved YAML. |
| `NN_hdl/` | Native `hdl.tsv`, `summary.yaml`, and `native.log`. |
| `NN_sumher/` | Prepared `sumher.summaries`, native `sumher.hers`, `sumher.cats`, `sumher.cross`, `sumher.enrich`, `sumher.extra`, `sumher.labels`, `sumher.overlap`, `sumher.progress`, `sumher.share`, and `sumher.taus` when produced, plus `summary.yaml` and `native.log`. |
| `NN_sbayess/` | Native `sbayess.parRes`, `sbayess.snpRes`, and `sbayess.skepticalSNPs` when produced, plus `summary.yaml` and `native.log`. |
| `NN_trait_architecture/` | One combined `<dataset>_trait_architecture.html` with method estimates, available uncertainty and diagnostics, and links to outputs. |
| `run_metadata/` | Pipeline input validation audit, screen log, checkpoint manifests, and checkpoint event log. |

Configure the combined report name through
`modules.trait_architecture.html_report_file`. Use `native_output_prefix`,
`native_log_file`, and `native_summary_file` for HDL, SumHer, and SBayesS.
LDSC and MiXeR keep their own `output_layout` settings.

## Next steps

Review reference overlap, sample-size definitions, and method diagnostics
before interpreting estimates. For SBayesS, review the chain diagnostics
alongside posterior estimates. See [LDSC](ldsc.md) and [MiXeR](mixer.md) for
method-specific interpretation. The legacy `heritability` target still
selects LDSC alone. For GSA-MiXeR, use the separate `mixer` target.
