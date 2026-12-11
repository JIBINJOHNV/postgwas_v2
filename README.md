# PostGWAS

[![Validate installation](https://github.com/JIBINJOHNV/postgwas_v2/actions/workflows/installation.yml/badge.svg)](https://github.com/JIBINJOHNV/postgwas_v2/actions/workflows/installation.yml)
[![Validate user documentation](https://github.com/JIBINJOHNV/postgwas_v2/actions/workflows/wiki-docs.yml/badge.svg)](https://github.com/JIBINJOHNV/postgwas_v2/actions/workflows/wiki-docs.yml)

PostGWAS harmonises GWAS summary statistics into indexed GWAS-VCFs and runs
downstream analyses. In each GWAS-VCF, the reported effects and allele
frequencies refer to the alternate allele (`ALT`).
[Browse the user guide](docs/wiki/home.md). See the [command reference](docs/wiki/reference/command-reference.md)
for public command and configuration names.

## Contents

- [Workflow at a Glance](#workflow-at-a-glance)
- [Requirements](#requirements)
- [Installation](#installation)
  - [Install locally with Mamba](#install-locally-with-mamba)
  - [Verify the local installation](#verify-the-local-installation)
  - [Build and run with Docker](#build-and-run-with-docker)
- [Analysis Modules](#analysis-modules)
  - [Harmonisation](#harmonisation)
  - [Downstream analyses](#downstream-analyses)
- [Quick Start](#quick-start)
  - [Start from raw GWAS summary statistics](#start-from-raw-gwas-summary-statistics)
  - [Start from harmonised GWAS summary statistics](#start-from-harmonised-gwas-summary-statistics)
  - [Inspect a workflow or export its YAML](#inspect-a-workflow-or-export-its-yaml)
- [Citing PostGWAS](#citing-postgwas)
- [License](#license)

## Workflow at a Glance

[![PostGWAS workflow at a glance](docs/assets/postgwas-workflow-at-a-glance.png)](#analysis-modules)

## Requirements

- **Local install:** Use [Miniforge with Mamba](https://github.com/conda-forge/miniforge) on an Apple-silicon Mac with Command Line Tools and Rosetta 2, or on a glibc-based x86-64 Linux system.
- **Container install:** Use [Docker Desktop](https://docs.docker.com/desktop/setup/install/mac-install/) on macOS or [Docker Engine](https://docs.docker.com/engine/install/) on Linux. Docker Desktop works on both Apple-silicon and Intel Macs, and is the only supported route on Intel ones.
- **Reference data:** Prepare the reference files separately from the software. Choose files that match the genome build, population, and method for each analysis. See [Resource setup](docs/wiki/getting-started/resource-setup.md).
- **Storage and compute:** Choose an output folder you can write to with room for results, intermediate files, and logs. Set the thread count and memory limit to fit your computer or container.

## Installation

You can install PostGWAS locally with Mamba or build the Linux Docker image.
Whichever route you choose, prepare the reference data for your analyses separately.

### Install locally with Mamba

On Apple-silicon Macs and glibc-based x86-64 Linux systems, the installer sets
up PostGWAS and all supported analysis tools by default. Before you start,
install and initialise [Miniforge with Mamba](https://github.com/conda-forge/miniforge).
On an Apple-silicon Mac, also install Apple Command Line Tools and Rosetta 2.

```bash
git clone https://github.com/JIBINJOHNV/postgwas_v2.git
cd postgwas_v2
bash tools/setup/install_postgwas.sh --name postgwas --jobs 2
conda activate postgwas
```

Source builds use two parallel jobs by default. If more CPUs are available to
you, change `--jobs 2` to `--jobs 4` or another value within your CPU allocation.

To update PostGWAS later, run these commands from the repository folder and
use the Conda environment where you installed it.

```bash
git pull --ff-only origin main
bash tools/setup/install_postgwas.sh --update --name postgwas --jobs 2
conda activate postgwas
```

Let active PostGWAS jobs finish before updating. If your Conda environment has a
different name, replace `postgwas` after `--name` with that name. [Update details](docs/wiki/getting-started/installation.md#update-an-existing-installation)

Intel Mac users can use the Linux Docker image. [Supported platforms](docs/wiki/getting-started/installation.md#supported-platforms)

### Verify the local installation

The installer checks PostGWAS and its tools before reporting success. To run
a few checks yourself, activate the environment and use these commands.

```bash
postgwas --help
postgwas harmonisation --help
python -m pip check
bcftools --version
```

For the full set of software checks, see [Verify the local installation](docs/wiki/getting-started/installation.md#verify-the-local-installation).

### Build and run with Docker

Install and start [Docker Desktop on macOS](https://docs.docker.com/desktop/setup/install/mac-install/)
or [Docker Engine on Linux](https://docs.docker.com/engine/install/). Then use
the [Dockerfile](Dockerfile) in a clean checkout to build the image.

```bash
docker build --platform linux/amd64 --load --tag postgwas:local .
docker run --rm --platform linux/amd64 postgwas:local postgwas --help
```

Docker runs without a Mamba environment on the host. The image targets
x86-64 Linux, so Docker falls back to amd64 emulation on Apple-silicon Macs,
which can be slower — see [Docker’s platform guidance](https://docs.docker.com/build/building/multi-platform/).
Building the image runs software checks, but not end-to-end analysis tests,
and the current CI workflow skips the Docker image entirely.

When you run an analysis, mount your input and reference folders and a writable
output folder. Use paths as they appear inside the container in commands, sample
sheets, and YAML. The [Docker setup and running analyses](docs/wiki/getting-started/installation.md#docker-installation)
guide explains how to keep results, manage permissions, protect files in the
build context, and check restrictions on redistributing third-party software
in the image.

[Installation guide](docs/wiki/getting-started/installation.md) ·
[Resource setup](docs/wiki/getting-started/resource-setup.md) ·
[Troubleshooting](docs/wiki/help/troubleshooting.md)

## Analysis Modules

### Harmonisation

Harmonisation runs in two blocks for each study:

1. **Study-wide decisions.** Check and clean the input, resolve the genome
   build, strand evidence, statistic scales and frequency source, then prepare
   one file per chromosome. Separate EAF and INFO files are joined by
   chromosome, position, and alleles before their study-wide checks.
   In Dataset Step 03, `--remove-mhc` can exclude
   chromosome 6 at 25–35 Mb in the input genome build. Use `--mhc-chrom`,
   `--mhc-start`, and `--mhc-end` to select a different interval.
   [Region exclusion](docs/wiki/harmonisation/run-harmonisation.md#exclude-a-genomic-region)
2. **Chromosome-wise analysis.** Run the same 16 steps on each chromosome.
   Step 04 aligns effects and frequencies for each reported allele pair.
   For an allele swap, PostGWAS uses the exact frequency of the new effect
   allele when supplied, or inverts EAF when the two-allele contrast supports
   it. Under the default retain policy, rows with a supported effect orientation
   and unresolved EAF can continue with missing EAF.
   Use `--remove-palindromic` to exclude palindromic SNPs with missing EAF or
   minor allele frequency (MAF) at or above 0.40. Set `--palindromic-maf-min` to
   change the cutoff, or set it to `0` to remove all remaining palindromic SNPs.
   [Palindromic SNP filtering](docs/wiki/harmonisation/run-harmonisation.md#exclude-palindromic-snps-from-a-run)
   Step 14 exports the adapter input. Step 15 runs the bundled `gwas2vcf`
   adapter against the source-build FASTA. Step 16 normalizes, annotates, lifts
   over, and indexes the chromosome VCFs. Corrected allele swaps are kept by
   default. Use `--liftover-swap exclude` to exclude them. PostGWAS publishes
   both builds by default. Use `--output-builds GRCh37` or
   `--output-builds GRCh38` to select one build, or `--no-liftover` for the
   input build. Use `--no-consequence-annotation` to skip BCFtools consequence
   annotation. [Harmonisation output controls](docs/wiki/harmonisation/run-harmonisation.md#liftover)
   [Step 15 — GWAS-to-VCF conversion](docs/wiki/harmonisation/processing-order.md#chromosome-step-15--gwas-to-vcf-conversion)

The optional `--remove-multiallelic [VALUE]` filter uses only the validated
GWAS chromosome, position, effect allele, and other allele. A site is
multiallelic when the GWAS reports at least three distinct allele sequences.
The default is `off`. The flag alone selects `any`, which removes all rows at
qualifying sites, including mixed SNP and indel sites. Use `snp-only` or
`indel-only` to limit removal to sites where every reported pair is of that
type. This filter runs before `--remove-indels`. QC Summary and Variant
Filtering use the same option on GWAS-VCFs, including split rows and
comma-separated ALT alleles. QC Summary reports failures. Variant Filtering
removes the selected sites and can tag them in a separate audit VCF.
[Multiallelic filtering](docs/wiki/harmonisation/run-harmonisation.md#exclude-multiallelic-sites-from-a-run)

After chromosome processing, PostGWAS merges the VCFs and writes the QC
reports. [Full processing order and decisions](docs/wiki/harmonisation/processing-order.md)
· [Workflow diagram](docs/wiki/harmonisation/harmonisation-processing-order.svg)
· [Harmonisation policies](docs/wiki/harmonisation/policies.md)

### Downstream analyses

Select an analysis to open its PostGWAS guide. Tool names link to their original documentation or repositories.

| Analysis | Purpose and output |
| --- | --- |
| [Summary-statistics imputation](docs/wiki/modules/imputation.md) | Uses [PRED-LD](https://github.com/pbagos/PRED-LD) to predict association results for variants absent from the input GWAS using LD with observed variants. Produces indexed, re-harmonised GWAS VCFs containing observed and eligible imputed variants, plus an imputation QC report. |
| [Quality-control summary](docs/wiki/modules/qc-summary.md) | Checks P values, minor allele frequency, study–reference allele-frequency differences, imputation quality, missing values, and configured exclusions. Reports how many variants pass, why others are flagged, and how failures overlap. Compares variant metrics, including effective sample size, for all input variants and those passing QC. |
| [Variant filtering](docs/wiki/modules/filtering.md) | Applies the selected QC filters. Produces an indexed VCF of retained variants and a filtering summary. |
| [Visualization](docs/wiki/modules/visualization.md) | Shows genome-wide association signals and the distribution of association P values. Produces Manhattan and QQ plots. |
| [Input preparation for analysis tools](docs/wiki/modules/formatting.md) | Converts a harmonised GWAS VCF into the formats required by selected downstream methods. Produces method-specific input tables and a formatting audit. |
| [LD-block annotation](docs/wiki/modules/ld-annotation.md) | Uses [bcftools](https://samtools.github.io/bcftools/bcftools.html) to assign variants to population-specific LD blocks. Produces an indexed, annotated VCF and an annotation report. |
| [Trait architecture](docs/wiki/modules/trait-architecture.md) | Estimates SNP heritability and characterises genetic effects. [LDSC](https://github.com/bulik/ldsc) provides regression-based heritability and diagnostics. [HDL](https://github.com/zhenin/HDL) provides likelihood-based heritability. [LDAK SumHer](https://dougspeed.com/sumher/) estimates heritability under a specified tagging model. [Univariate MiXeR](https://github.com/precimed/mixer) estimates heritability, polygenicity, and discoverability. [GCTB SBayesS](https://gctbhub.cloud.edu.au/software/gctb/) estimates posterior heritability, polygenicity, and how effect-size variance relates to allele frequency through the selection parameter *S*. Produces method-specific estimates and a combined report. See the [MiXeR runtime guidance](docs/wiki/modules/trait-architecture.md#mixer-runtime) for genome-wide runs. |
| [Locus Analysis](docs/wiki/modules/locus-analysis.md) | Identifies representative association signals and groups them into loci using LD-block pruning, [FUMA-style clumping](https://fuma.ctglab.nl/tutorial), or [GCTA-COJO](https://yanglab.westlake.edu.cn/software/gcta/#COJO) selection. Select one or more methods with `--methods`. Produces method-specific signal and locus tables and a combined report. See the [CLI option reference](docs/wiki/modules/locus-analysis.md#cli-options). |
| [Conditional and joint association](docs/wiki/modules/gcta-cojo.md) | Uses [GCTA-COJO](https://yanglab.westlake.edu.cn/software/gcta/#COJO) to estimate SNP effects conditional on selected variants or to estimate selected SNP effects jointly. Produces conditional or joint association tables. |
| [Fine-mapping](docs/wiki/modules/fine-mapping.md) | Uses [SuSiE-RSS](https://stephenslab.github.io/susieR/reference/susie_rss.html) or [FINEMAP](https://www.christianbenner.com/) to assess which variants may explain an association signal. Produces variant posterior inclusion probabilities and credible sets. |
| [Gene association](docs/wiki/modules/gene-association.md) | Combines GWAS evidence across variants assigned to each gene using [MAGMA](https://ctg.cncr.nl/software/magma), [GCTA fastBAT](https://yanglab.westlake.edu.cn/software/gcta/#fastBAT), or [GCTA mBAT-combo](https://yanglab.westlake.edu.cn/software/gcta/#mBAT-combo). Produces gene association tables and a combined report. |
| [Gene-set and pathway association](docs/wiki/modules/gene-set-association.md) | Tests predefined gene sets with competitive [MAGMA](https://ctg.cncr.nl/software/magma) analysis or pathway SNP sets with [GCTA fastBAT](https://yanglab.westlake.edu.cn/software/gcta/#fastBAT) or [GCTA mBAT-combo](https://yanglab.westlake.edu.cn/software/gcta/#mBAT-combo). Produces method-specific pathway association tables. |
| [Gene-set heritability enrichment](docs/wiki/modules/mixer.md#gsa-gene-set-analysis-1) | Uses [GSA-MiXeR](https://github.com/precimed/gsa-mixer) to estimate the magnitude of heritability enrichment in gene sets. Produces enrichment estimates and a summary of model support. |
| [Gene Property Analysis](docs/wiki/modules/gene-property.md) | Select `postgwas pipeline --modules gene_property --method magma`. Uses [MAGMA](https://ctg.cncr.nl/software/magma) to test whether properties such as tissue expression are related to the strength of gene-level GWAS associations. Produces gene-property association tables. |
| [Cell-type and single-cell analysis](docs/wiki/modules/single-cell.md) | Evaluates trait relevance across cell types or individual cells using [MAGMA gene-property analysis](https://ctg.cncr.nl/software/magma), [scDRS](https://martinjzhang.github.io/scDRS/), or [LDSC-SEG](https://github.com/bulik/ldsc/wiki/Cell-type-specific-analyses). Produces cell-type association estimates or single-cell trait-relevance scores, depending on the method. |
| **[Gene scoring](docs/wiki/modules/gene-scoring.md)** | Uses [PoPS](https://github.com/FinucaneLab/pops) or [K-PoPS](https://github.com/JasonTan-code/k-pops) to combine genome-wide GWAS evidence with gene features. Produces trait-specific gene scores. |
| **[Effector Genes](docs/wiki/modules/effector-genes.md)** | Uses [CALDERA](https://github.com/kheilbron/caldera) or [FLAMES](https://github.com/Marijn-Schipper/FLAMES) to combine fine-mapping with gene-level evidence. Produces method-specific results and a combined report when both methods run. |
| [Pathway enrichment from a gene list](docs/wiki/modules/pathway-enrichment.md) | Tests a supplied list of human genes for enrichment using [Enrichr](https://maayanlab.cloud/Enrichr/), [g:Profiler](https://biit.cs.ut.ee/gprofiler/), [DAVID](https://davidbioinformatics.fredhutch.org/), and [ToppGene](https://toppgene.cchmc.org/). Uses [WebGestalt](https://www.webgestalt.org/) for drug-signature enrichment when a [DSigDB](https://dsigdb.tanlab.org/DSigDBv1.0/) GMT is supplied. Retrieves interaction evidence from [OmniPath](https://omnipathdb.org/), [BioGRID](https://thebiogrid.org/), [DGIdb](https://www.dgidb.org/), and [STRING](https://string-db.org/), which also reports enrichment. Produces provider-specific enrichment and interaction tables, plus network outputs where available. |

### Shared gene annotation

The Gene Association, Gene-set Association, Gene Scoring, and Effector Genes pipelines require
a shared gene annotation. Pass it with `--gene-annotation genes.tsv` or set
`pipeline.gene_annotation.file` in the run YAML.

The input can be TSV or CSV. Include the headers `ENSGID`, `CHR`, `START`,
`END`, `STRAND`, `NAME`, and `TSS` in any order. Header matching is
case-insensitive. Use one row per Ensembl gene ID and coordinates from the same
genome build as the study and selected references.

PostGWAS validates the file at startup and generates the native gene annotation
files for the selected methods. A missing path or an invalid file stops the
pipeline before formatting or analysis. The screen log records the reason.
See the inputs and commands for [Gene Association](docs/wiki/modules/gene-association.md#input-requirements),
[Gene-set Association](docs/wiki/modules/gene-set-association.md#input-requirements),
[Gene Scoring](docs/wiki/modules/gene-scoring.md#input-requirements),
and [Effector Genes](docs/wiki/modules/effector-genes.md#input-requirements).

## Quick Start

### Start from raw GWAS summary statistics

1. **Prepare the sample sheet.** Run the generator on the folder that contains your GWAS files.

   ```bash
   postgwas sample_sheet_generator \
     --input-directory raw \
     --output studies.draft.csv
   ```

   **Review `studies.draft.csv` and `studies.draft.csv.mapping_review.tsv` before continuing.**
   The generator uses file headers to suggest column mappings. Check each mapping
   against the original GWAS file and study documentation, and check the mapped
   columns for missing values. Complete the dataset ID, file path, coordinates,
   effect and other alleles, effect estimate or signed Z, P-value, frequency
   source, INFO source or documented alternative, and sample size.

   For **effect-allele frequency (EAF)**, PostGWAS uses
   `effect_allele_frequency_column` first. If that mapping is absent, it uses
   `external_eaf_file` with `external_eaf_column`. If the selected values are
   confirmed as MAF, a validated file and column supplied with
   `--eaf-replacement-file` and `--eaf-replacement-column` provide the applied
   EAF. For **INFO**, an inline column takes priority over a separate file and
   column. The report records the source used for each value.

   For quantitative traits, use the total number of participants analysed. For
   case-control traits, provide the documented numbers of cases and controls,
   either as columns in the input file or as fixed counts. Use only ASCII
   letters, digits, underscores (`_`), and hyphens (`-`) in dataset IDs.
   Save the reviewed sheet as `studies.csv`. [Sample-sheet guide and column requirements](docs/wiki/harmonisation/sample-sheet.md#sample-sheet-column-requirements)

2. **Prepare the harmonisation references.** Follow the folder layout in the
   [Harmonisation reference guide](docs/wiki/harmonisation/references.md)
   to organise the required reference files and indexes.

3. **Run harmonisation.** This command processes every study in the reviewed sample sheet using the packaged defaults. Replace the paths with your own.

   ```bash
   postgwas harmonisation \
     --sample-sheet studies.csv \
     --resource-directory reference/harmonisation \
     --output-directory results/harmonisation
   ```

   The orientation and comparison panels both default to ALFA EUR. The
   applied EAF comes from the selected study input or validated replacement.
   PostGWAS checks eligible variants against the genome FASTA when reference
   orientation is unresolved. The rejection audit records rows that fail
   those checks. Variants that pass the other checks can be exported with
   missing EAF or INFO. Finite out-of-range INFO values are kept and logged.
   [Default settings and example commands](docs/wiki/harmonisation/run-harmonisation.md#run-every-study-using-the-defaults)

4. **Review the harmonisation outputs.** Start with
   `run_metadata/harmonisation_run_report.html`. It brings all selected datasets
   together in one report. **Dataset outcomes** and **P-value counts by stage**
   show SNPs and indels separately. **Study-wide decisions before GWAS-to-VCF**
   shows the applied EAF, the INFO source, and genome-build and strand evidence.
   **Pre-VCF checks and outcomes** includes the detected multiallelic sites and
   removed rows by type. Review **VCF quality control** and, if you used
   `--validate`, the input-to-VCF concordance results.

   - **Analysis files:** A successfully harmonised dataset has
     `<dataset>_GRCh37_merged.vcf.gz` and `<dataset>_GRCh38_merged.vcf.gz`,
     each with an index.
   - **Other report formats:** Use the run summary CSV for a spreadsheet view
     or open the standalone HTML report for an individual dataset.
   - **Audit files:** The rejected-variants table lists individual exclusions,
     and the rejection-reason summary gives their counts. The logs and dataset
     manifest record the run and its outputs.

   For details on what each output file contains, where it is saved, and which
   settings affect it, see the [harmonisation outputs and QC guide](docs/wiki/harmonisation/outputs-and-qc.md).

5. **Run a downstream analysis.** Browse the [downstream analyses](#downstream-analyses)
   to find a module that fits your research question and see what it produces.
   The module’s guide shows which reference files you’ll need and how to run
   the analysis. Use the harmonised GWAS-VCF that matches the genome build of
   those reference files, and keep its index in the same folder.

### Start from harmonised GWAS summary statistics

If you already have an indexed PostGWAS-harmonised GWAS-VCF, browse the
[downstream analyses](#downstream-analyses) to choose a module and find out which
reference files it needs. The [pipeline guide](docs/wiki/core/pipeline-workflow.md)
explains how PostGWAS runs the required steps and passes files between them.

Use `qc_summary` to review how many variants pass or fail your QC rules. Use
`sumstat_filter` to write an indexed GWAS-VCF containing the variants that pass.
Both offer `--missing-study-af-action` and `--missing-reference-af-action` so
you can decide separately what happens when the study or reference allele
frequency is missing. Both settings default to `remove`. For example, set
`--missing-reference-af-action keep` to allow a variant with no reference
frequency to pass the allele-frequency difference check. All other rules
still apply. See the [QC options](docs/wiki/modules/qc-summary.md#qc-options)
and [filtering options](docs/wiki/modules/filtering.md#filtering-options).

If you’ve already prepared the input files for a specific tool, you can run just
that module in **direct mode**. The
[guide to running modules independently](docs/wiki/core/running-modules-independently.md)
lists which modules support direct mode and shows what files to provide and
which commands to run.

### Highlight coding variants on a Manhattan plot

Run this with an indexed harmonised GWAS-VCF. The Manhattan plot highlights
coding-sequence consequences in red. The pipeline can also generate a separate
QQ plot in the same run. Choose figures with `--plot-type`. Images are saved as
PDF, PNG, and SVG by default. Visualization uses the sole sample in the VCF;
`--dataset-id` names the run and its outputs.

```bash
postgwas pipeline \
  --modules visualization \
  --plot-type both \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory results/visualization \
  --highlight-terms coding
```

- Use `--highlight-terms coding` for the full coding-consequence preset. It
  includes synonymous, missense, frameshift, in-frame changes, and start and
  stop codon changes recorded in the VCF. For variants with only splice-site
  consequences, add `--highlight-terms coding splice_acceptor splice_donor`.
- Replace `coding` with the exact terms you want for a custom set, for example
  `--highlight-terms missense synonymous`. Separate terms with spaces.
  PostGWAS lists the available terms if a requested term is absent.
- The default annotation field is `INFO/BCSQ`, written by harmonisation. For a
  compatible VCF with `INFO/CSQ`, add `--consequence-info-field CSQ` and use that
  annotation's term names. Omit `--highlight-terms` to leave highlighting off.

By default, highlights require genome-wide significance (`P ≤ 5 × 10⁻⁸`).
Add `--highlight-min-lp 5` to use `P ≤ 1 × 10⁻⁵`, or use
`--highlight-min-lp 0` to highlight every matching variant shown in the plot.
Use `--point-size 0.08` to make Manhattan dots smaller.

The preset matches coding-sequence consequences. Transcript biotype is a
separate annotation that can also label intronic or UTR variants as part of a
protein-coding transcript. Add `--save-plot-data` to retain one compressed CSV
per plot. The Manhattan export records the consequence and which plotted
variants were highlighted. [Visualization guide](docs/wiki/modules/visualization.md)

### Inspect a workflow or export its YAML

Every pipeline run requires `--modules` with at least one target, including
runs that load YAML with `--run-config`. Select your analysis and method to
see the options and reference files the workflow requires. PostGWAS schedules
the prerequisites and passes their outputs to later steps.

```bash
postgwas harmonisation --help
postgwas pipeline --modules locus_analysis --methods region standard cojo-slct --help
postgwas pipeline --modules finemap --methods standard --finemap-method susie --help
postgwas config export --pipeline finemap --style full --output finemap.yaml
postgwas config validate --config finemap.yaml
```

## Citing PostGWAS

Please cite the methods, software, and data you used in your analysis. [Methods and software references](docs/wiki/reference/scientific-references.md)

## License

The [PolyForm Noncommercial License 1.0.0](LICENSE) allows academic, research, and other noncommercial use of PostGWAS. For commercial use, arrange a separate agreement with the author. Third-party tools and datasets have their own terms.
