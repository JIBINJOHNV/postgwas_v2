# Run LDSC heritability

Use `postgwas pipeline --modules trait_architecture --method ldsc` to estimate single-trait SNP
heritability from a harmonised GWAS-VCF. The pipeline prepares the LDSC input,
runs munging, and reports observed-scale h². For a binary trait, you can also
report liability-scale h² by supplying the population prevalence.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
  - [Estimate observed-scale heritability](#estimate-observed-scale-heritability)
  - [Report liability-scale heritability using the GWAS case fraction](#report-liability-scale-heritability-using-the-gwas-case-fraction)
  - [Supply an explicit case fraction](#supply-an-explicit-case-fraction)
  - [Export and inspect configuration](#export-and-inspect-configuration)
- [LD-score references](#ld-score-references)
- [CLI options](#cli-options)
  - [Inputs and dataset selection](#inputs-and-dataset-selection)
  - [Run controls](#run-controls)
  - [Workflow selection](#workflow-selection)
  - [Reference resources and executables](#reference-resources-and-executables)
  - [Formatting and munging](#formatting-and-munging)
  - [Regression and additional outputs](#regression-and-additional-outputs)
  - [Liability scale](#liability-scale)
- [Outputs](#outputs)
- [Next steps](#next-steps)

[Export and edit a YAML configuration](#export-and-inspect-configuration)

## Input requirements

- An indexed, single-sample GWAS-VCF from [PostGWAS harmonisation](../harmonisation/run-harmonisation.md).
  Use the same genome build as your LD reference.
- A HapMap3-style merge-alleles file with unique rsIDs and allele pairs. The
  pipeline uses rsIDs automatically and creates the LDSC summary-statistics table.
- Chromosome-split [reference LD scores and regression weights](#ld-score-references).
- An active PostGWAS environment with LDSC installed. The installer exposes
  `ldsc.py` on the environment’s PATH, where PostGWAS finds it automatically.
  [Installation guide](../getting-started/installation.md)

The examples use absolute paths. Replace them with paths on your machine
or with paths visible inside your container.

<a id="pipeline-mode"></a>

## Command examples

### Estimate observed-scale heritability

```console
postgwas pipeline \
  --modules trait_architecture \
  --method ldsc \
  --vcf /project/studies/study.vcf.gz \
  --merge-alleles /project/references/ldsc/w_hm3.snplist \
  --ref-ld-chr /project/references/ldsc/eur_w_ld_chr \
  --w-ld-chr /project/references/ldsc/eur_w_ld_chr \
  --dataset-id STUDY \
  --output-directory /project/results/heritability
```

See [Chi-square cutoff](#chi-square-cutoff) for fixed and automatic SNP filtering.

### Report liability-scale heritability using the GWAS case fraction

For a binary GWAS with valid case and control counts, the formatter calculates
the case fraction and passes it to LDSC. Supply a population prevalence as a
proportion, using a value appropriate for your trait.

```console
postgwas pipeline \
  --modules trait_architecture \
  --method ldsc \
  --vcf /project/studies/study.vcf.gz \
  --merge-alleles /project/references/ldsc/w_hm3.snplist \
  --ref-ld-chr /project/references/ldsc/eur_w_ld_chr \
  --w-ld-chr /project/references/ldsc/eur_w_ld_chr \
  --dataset-id STUDY \
  --output-directory /project/results/heritability_liability \
  --pop-prev 0.01
```

### Supply an explicit case fraction

Supply the study case fraction as a proportion when the study design calls
for an explicit value or the formatter cannot establish it. If the formatter also provides a case fraction,
PostGWAS compares the two values and uses the explicit value.

```console
postgwas pipeline \
  --modules trait_architecture \
  --method ldsc \
  --vcf /project/studies/study.vcf.gz \
  --merge-alleles /project/references/ldsc/w_hm3.snplist \
  --ref-ld-chr /project/references/ldsc/eur_w_ld_chr \
  --w-ld-chr /project/references/ldsc/eur_w_ld_chr \
  --dataset-id STUDY \
  --output-directory /project/results/heritability_explicit_prevalence \
  --samp-prev 0.20 \
  --pop-prev 0.01
```

### Export and inspect configuration

```console
postgwas config export --pipeline trait_architecture --style full --output /project/configs/heritability.yaml
postgwas pipeline --modules trait_architecture --method ldsc --help
```

Edit the exported file and pass it with `--run-config /project/configs/heritability.yaml`.
Explicit CLI values override matching YAML values.

## LD-score references

Choose an LD reference appropriate for the GWAS ancestry and genome build.
Supply directories with chromosome-split files for autosomes 1–22. The
reference directory needs `.l2.ldscore.gz` and `.l2.M_5_50` files for every
chromosome by default. The weights directory needs `.l2.ldscore.gz` files and
can be the same directory. If you use `--not-M-5-50`, provide `.l2.M` files in
the reference directory. [Reference resources](../reference/reference-resources.md)

## CLI options

Run `postgwas pipeline --modules trait_architecture --method ldsc --help` to see the options in
your installed version. Explicit CLI settings take precedence over the
corresponding YAML values. Options marked **Required** must resolve before
the pipeline can start.

<a id="inputs-outputs-and-run-control"></a>

### Inputs and dataset selection

| Option | What it does |
| --- | --- |
| `--vcf PATH` | **Required.** Indexed PostGWAS-harmonised study GWAS-VCF. |
| `--dataset-id NAME` | **Required.** Study label used in output filenames. Use ASCII letters, digits, underscores, or hyphens. |
| `--output-directory PATH` | **Required.** Directory for pipeline results and logs. |
| `--run-config PATH` | Load YAML settings and resources. Explicit CLI values override matching YAML values. |
| `-h`, `--help` | Show options and examples for the selected workflow. |

### Run controls

| Option | What it does |
| --- | --- |
| `--resume` | Reuse validated checkpoints and resume from the first incomplete step. Enabled by default. |
| `--overwrite` | Force a restart and replace eligible PostGWAS-owned outputs. Mutually exclusive with `--resume`. |
| `--hide-screen` | Hide terminal output while retaining the screen transcript. |

### Workflow selection

| Option | What it does |
| --- | --- |
| `--modules trait_architecture` | **Required.** Select the [Trait Architecture workflow](trait-architecture.md). The formatter runs automatically. |
| `--method ldsc` | Select LDSC. This is the default method. |
| `--apply-filter` | Add QC filtering before downstream analysis. [Variant filtering](filtering.md) |
| `--apply-imputation` | Add summary-statistics imputation before downstream analysis. [Imputation](imputation.md) |
| `--apply-visualization` | Add a Manhattan plot. [Manhattan plots](visualization.md) |

### Reference resources and executables

| Option | What it does |
| --- | --- |
| `--merge-alleles PATH` | **Required.** SNP-and-allele list used to select allele-compatible HapMap3 variants for formatting and munging. |
| `--ref-ld-chr PATH` | **Required.** Directory containing reference LD scores and SNP counts. |
| `--w-ld-chr PATH` | **Required.** Directory containing regression-weight LD scores. |
| `--ldsc-population CODE` | Declare the reference population for provenance. Choices are `EUR`, `AFR`, `EAS`, `SAS`, and `AMR`. |
| `--ldsc-genome-build BUILD` | Declare `GRCh37` or `GRCh38`. When supplied, PostGWAS verifies that it matches the GWAS-VCF build. |
| `--munge-sumstats-executable PATH_OR_COMMAND` | Override the CBIIT munging executable, which defaults to `munge_sumstats.py`. |

### Formatting and munging

| Option | What it does |
| --- | --- |
| `--duplicate-id-policy POLICY` | Resolve conflicting rsID records after exact duplicates are collapsed and alleles are matched. `exclude_all` (default) discards ambiguous groups, and `error` stops. `most_significant`, `highest_maf`, and `highest_info` require a unique best record with valid rankings. `lowest_p` ranks by lowest P, breaks ties by input order, and ranks missing values last. |
| `--info-min`, `--ldsc-minimum-info VALUE` | Set the minimum imputation quality during munging. Default is 0.9. |
| `--maf-min`, `--ldsc-minimum-maf VALUE` | Set the minimum minor allele frequency during munging. Default is 0.01. |
| `--n-min N` | Set the minimum per-variant sample size. If omitted, LDSC derives the cutoff from per-variant N as the 90th percentile divided by 1.5. |
| `--chunksize N` | Set rows read per munging chunk. Default is 5,000,000. |
| `--keep-maf`, `--no-keep-maf` | Include or omit the frequency column in the munged output. Omitted by default. |

### Regression and additional outputs

| Option | What it does |
| --- | --- |
| `--intercept-h2 VALUE` | Fix the regression intercept. By default, LDSC estimates it. An explicit constrained intercept cannot be combined with `--two-step`. |
| `--two-step CHI_SQUARE` | Set the chi-square cutoff for the first stage of the two-step estimator. For one LD-score annotation with a free intercept, LDSC defaults to 30 for intercept fitting. Higher-statistic SNPs can still enter the heritability fit. |
| `--chisq-max VALUE\|auto` | Filter SNPs by their GWAS chi-square statistic. Default: unset. See [Chi-square cutoff](#chi-square-cutoff). |
| `--n-blocks N` | Set the block-jackknife block count. Default is 200. |
| `--not-M-5-50` | Use reference `.l2.M` files instead of the default common-SNP `.l2.M_5_50` files. |
| `--print-cov`, `--no-print-cov` | Enable or disable covariance matrix output. Disabled by default. |
| `--print-delete-vals`, `--no-print-delete-vals` | Enable or disable block-jackknife delete-value outputs. Disabled by default. |

#### Chi-square cutoff

For SNP $i$, the regression uses the GWAS statistic $\chi_i^2 = Z_i^2$.

| Setting | SNPs entering the heritability regression |
| --- | --- |
| Unset (PostGWAS default) | Ordinary single-annotation Python LDSC applies no hard cutoff. Multiple-annotation Python LDSC uses its upstream default cutoff. |
| Fixed, e.g. `--chisq-max 40` | Python LDSC keeps SNPs with $Z_i^2 < 40$. |
| Automatic, `--chisq-max auto` | For single-annotation runs, PostGWAS keeps SNPs with $Z_i^2 \le C$ among complete, LD-matched SNPs. |

$$C = \max(80,\; 0.001 \times N_{\max})$$

$N_{\max}$ is the largest per-SNP sample size among complete munged SNPs
matching both the reference LD scores and regression weights. For example,
$N_{\max} = 130{,}644$ gives $C = 130.644$.

Genomic SEM's `ldsc()` uses this automatic cutoff by default. In PostGWAS,
request it with `--chisq-max auto`. Both cutoff settings use the Python LDSC
estimator. [Genomic SEM filter](https://github.com/GenomicSEM/GenomicSEM/blob/master/R/ldsc.R)
· [Pinned Python LDSC estimator](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/ldscore/sumstats.py)

The same regression input and cutoff apply to observed- and liability-scale h².
Automatic mode preserves the original munged file, writes
`<dataset>.chisq_filtered.sumstats.gz`, and records the cutoff and SNP counts
in the LDSC service log.

### Liability scale

| Option | What it does |
| --- | --- |
| `--pop-prev VALUE` | Supply the target-population prevalence as a proportion to activate liability-scale reporting. |
| `--samp-prev VALUE` | Override the study case fraction as a proportion. When population prevalence is supplied and this option is unset, PostGWAS uses the formatter-derived case fraction if available. |
| `--samp-prev-warning-threshold VALUE` | Warn when the absolute difference between the supplied and formatter-derived sample prevalence exceeds this threshold. Default is 0.01, or one percentage point. The supplied value remains in use. |

## Outputs

The LDSC stage writes data and logs beneath the pipeline output directory.
[Trait Architecture](trait-architecture.md) assembles the HTML report after
all selected methods finish.

| File | What to review |
| --- | --- |
| `<dataset>_trait_architecture.html` | Single HTML report with LDSC estimates, confidence intervals, diagnostics, and any other selected Trait Architecture method. The legacy `heritability` target retains `<dataset>_heritability_report.html`. |
| `<dataset>_heritability_summary.csv` | One row for the dataset with the same fields. Blank cells indicate unavailable or inapplicable values. |
| `<dataset>.sumstats.gz` | Original munged summary statistics. |
| `<dataset>.chisq_filtered.sumstats.gz` | Regression input written by `--chisq-max auto`. |
| `<dataset>_h2.log` | Observed-scale h² and standard error, intercept, attenuation ratio, and SNP counts. |
| `<dataset>_liability_h2.log` | Liability-scale h² and standard error when prevalence was supplied. The intercept and attenuation ratio describe the same fitted regression. |
| `logs/<dataset>_ldsc_service.log` and `run_metadata/resolved_config.yaml` | Commands, validation, warnings, and effective settings. |

The HTML opens with observed and, when available, liability-scale h²,
standard errors, p-values, and the LDSC intercept. The QC table shows
approximate 95% confidence intervals, h² Z-scores, diagnostics, and warnings.
The p-value tests whether SNP heritability is zero. It uses a two-sided
normal approximation with Z = h² / SE, calculated from the unrounded
observed-scale LDSC estimate and standard error when available. Liability conversion
rescales both by the same factor and shares the test. The CSV includes both
scale-specific p-value fields.
The completeness count checks the arrays passed to the observed-scale fit
after LD matching and χ² filtering. A complete row has finite χ², reference
LD scores, and regression weight, and a finite positive sample size. The
CSV includes the same audit counts, sample-size range, and warning values.

If enabled, `.cov`, `.delete`, and `.part_delete` files contain regression-scale
quantities. Liability conversion applies to the reported h² and its standard error.

## Next steps

Review the formatter and munging retention counts, mean chi-square, h² standard
error, intercept, and warnings before interpreting the estimate. If the
sample-prevalence warning appears, check the study ascertainment and the
formatter-derived case fraction. [Output structure](../reference/output-structure.md)
· [Troubleshooting](../help/troubleshooting.md)
· [Pinned LDSC implementation](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/ldscore/sumstats.py)
