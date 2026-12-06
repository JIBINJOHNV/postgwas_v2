# PostGWAS

PostGWAS is a command-line toolkit for preparing and analysing GWAS summary statistics. Harmonisation standardises variant coordinates, alleles and statistics, checks them against references, and converts between genome builds. In the resulting GWAS-VCFs, the alternative allele (`ALT`) is the effect allele. The reported frequency and effect size refer to `ALT`, and the signed Z score follows the same direction. PostGWAS writes indexed GRCh37 and GRCh38 GWAS-VCFs with QC reports and records of variant exclusions. [How harmonisation processes your data](docs/wiki/harmonisation/processing-order.md)

[Downstream analyses](#downstream-analyses) include summary-statistics imputation, variant filtering, fine-mapping, gene and gene-set tests, cell-type analyses, gene prioritisation, SNP heritability, polygenicity and plotting. Gene lists can also be analysed with standalone pathway enrichment.

[Installation](#installation) · [Analysis Modules](#analysis-modules) · [Quick Start](#quick-start) · [Full User Guide](#full-user-guide)

## Workflow at a glance

[![PostGWAS workflow at a glance](docs/assets/postgwas-workflow-at-a-glance.png)](docs/assets/postgwas-workflow.html)

Download the [interactive workflow](docs/assets/postgwas-workflow.html) and open it in a browser to click individual modules and tutorials.

## Installation

Choose a local Mamba installation or build the Linux Docker image. Both routes
require the reference data for your selected analyses separately.

### Option 1: install locally with Mamba

The full installer installs PostGWAS and its analysis tools on Apple-silicon
Macs and glibc-based x86-64 Linux systems. Before running it, install and
initialise [Miniforge with Mamba](https://github.com/conda-forge/miniforge).
Apple-silicon Macs also require Apple Command Line Tools and Rosetta 2.

```bash
git clone https://github.com/JIBINJOHNV/postgwas_v2.git
cd postgwas_v2
bash tools/setup/install_postgwas.sh --all-tools --name postgwas
conda activate postgwas
```

For later updates, keep the same environment and run from the repository:

```bash
git pull --ff-only origin main
bash tools/setup/install_postgwas.sh --all-tools --update --name postgwas --jobs 2
conda activate postgwas
```

Replace `postgwas` with your existing environment name. This refreshes PostGWAS
and resolves the current dependency requirements, reusing native tools whose
build records and installed files still match. Older installations without
these records need a one-time rebuild of those tools. Stop running analyses
before updating; the installer does not rerun analyses or regenerate inputs.
See [update details](docs/wiki/getting-started/installation.md#update-an-existing-installation).

Without `--update`, the installer requires a new environment name. You activate
one environment; tools with incompatible dependencies use managed internal
environments. Not every tool runs natively on Apple silicon.

Intel macOS supports the portable subset, not the complete installer. Native
Windows and Linux ARM64 are not supported by these installation paths.

### Verify the local installation

The single installer command explicitly installs the pip requirements from
`environment.yml` using the selected environment's Python, then installs
PostGWAS. This includes `polars-lts-cpu`, which provides the `polars` module;
no separate pip installation is required. It exercises every registered public
command's help entry point (including harmonisation), checks Python dependency
consistency, and runs the native software verifier before reporting success.
Failed checks stop installation with a nonzero exit and a diagnostic. Command
checks run before native builds and again afterwards to catch later changes.

Software checks are not an analysis-readiness certificate. Reference panels,
expression data, annotation caches and service credentials must be prepared
separately for the analyses you select.

After activating the installed environment, run:

```bash
postgwas --help
postgwas harmonisation --help
python -m pip check
bcftools --version
```

The help commands should display the command options, pip should report no broken requirements, and bcftools should print its version. For an `--all-tools` installation, the [complete software check](docs/wiki/getting-started/installation.md#verify-the-local-installation) also tests external programs.

### Option 2: build and run with Docker

Install and start [Docker Desktop on macOS](https://docs.docker.com/desktop/setup/install/mac-install/)
or [Docker Engine on Linux](https://docs.docker.com/engine/install/). From a
clean checkout of this repository, build the supplied [Dockerfile](Dockerfile):

```bash
docker build --platform linux/amd64 --load --tag postgwas:local .
docker run --rm --platform linux/amd64 postgwas:local postgwas --help
```

No host Mamba environment is needed for this route. The image targets Linux
x86-64; Apple-silicon Macs require amd64 emulation, which can be slower. It is
not a native ARM64 image. See [Docker's platform guidance](https://docs.docker.com/build/building/multi-platform/).
The Dockerfile runs software checks during the build; these are not end-to-end
analysis tests, and current CI does not build or test the Docker image.

Mount input/reference folders and a writable output folder when running an
analysis. Paths in commands, sample sheets and YAML must refer to locations
inside the container. The guide explains persistent results, permissions,
build-context privacy and third-party image redistribution restrictions:

[Docker setup and running analyses](docs/wiki/getting-started/installation.md#docker-installation)

[Complete installation guide and platform table](docs/wiki/getting-started/installation.md) ·
[Resource setup](docs/wiki/getting-started/resource-setup.md) ·
[Troubleshooting](docs/wiki/help/troubleshooting.md)

### Before your first analysis

- **Software:** complete one installation route and its software checks.
- **Study inputs:** keep the original statistics and study documentation; review
  a sample sheet for raw inputs, or check the existing VCF's provenance and index.
- **References:** prepare the build-, population- and method-matched resources
  listed in the selected module guides. They are separate from the software.
- **Storage and compute:** use a writable output location with room for results,
  intermediates and logs, and fit thread/memory settings to the host or container.

The [resource checklist](docs/wiki/getting-started/resource-setup.md#preflight-checklist)
and [connected tutorial](docs/wiki/getting-started/quick-start.md) take you from
installation to a first analysis using your own data.

## Analysis Modules

### Harmonisation

If you have raw GWAS summary statistics, **harmonise them before running
downstream analyses**. PostGWAS aligns variants to the reference genome and uses
the **alternate allele (`ALT`) as the effect allele** in the output GWAS-VCF.
Both the effect size and the reported effect-allele frequency refer to `ALT`.

1. **Prepare the sample sheet.** Create a CSV with one row per study dataset.
   Include the summary-statistics file path, column mappings, and study
   metadata, including total sample size for quantitative traits or case and
   control counts for case-control traits.
   [Prepare and verify the sample sheet](docs/wiki/harmonisation/sample-sheet.md)
2. **Prepare the harmonisation references.** Set up the reference files and
   indexes required by the module.
   [Set up the harmonisation references](docs/wiki/getting-started/resource-setup.md#harmonisation-resource-tree)
3. **Run harmonisation.** Provide the reviewed sample sheet and reference
   directory, then check the QC reports and variant exclusions before
   proceeding. [Run the harmonisation module](docs/wiki/harmonisation/run-harmonisation.md#command-examples)
   · [Review the outputs and QC](docs/wiki/harmonisation/outputs-and-qc.md#what-to-review-before-downstream-use)

[Harmonisation guide](docs/wiki/harmonisation/run-harmonisation.md) ·
[Validation and policy reference](docs/wiki/harmonisation/policies.md)

### Downstream analyses

Click an analysis or tool to open its guide for input requirements, commands, and examples.

| Module | What it does |
| --- | --- |
| [Summary-statistics imputation](docs/wiki/modules/imputation.md) | Uses **PRED-LD** and a compatible linkage disequilibrium (LD) reference to infer missing GWAS summary statistics, then re-harmonises the imputed results. |
| [Quality-control summary](docs/wiki/modules/qc-summary.md) | Reports GWAS-VCF quality metrics and how many variants pass each configured rule and the combined criteria. |
| [Variant filtering](docs/wiki/modules/filtering.md) | Applies the selected variant-level rules, such as minor allele frequency and imputation quality, and writes a new indexed GWAS-VCF containing the passing variants. |
| [Manhattan plot visualization](docs/wiki/modules/manhattan.md) | Plots GWAS association strength across chromosomes and saves the figure as PNG or PDF. |
| [Tool-specific input preparation](docs/wiki/modules/formatting.md) | Exports harmonised summary statistics in formats used by **MAGMA, GCTA gene analysis, SuSiE, FINEMAP, PRED-LD, LDSC,** and **MiXeR**. |
| [LD-block annotation](docs/wiki/modules/ld-annotation.md) | Uses **bcftools** and population-specific LD-block intervals to label each GWAS-VCF variant that falls within a block with that block’s identifier. |
| [SNP heritability](docs/wiki/modules/ldsc.md) and [polygenic architecture](docs/wiki/modules/mixer.md) | **LDSC** estimates the proportion of trait variance explained by SNPs. **Univariate MiXeR** models the polygenicity and discoverability of a trait’s genetic associations. |
| [Locus discovery](docs/wiki/modules/ld-clumping.md) and [conditional association analysis](docs/modules/gcta_cojo/README.md) | Three methods identify signals and loci. **Region** selects the most significant variant in each annotated population-specific LD block. **Standard** uses two LD r² clumping passes and merges nearby LD boundaries into risk loci. **COJO selection** uses **GCTA-COJO** to select signals stepwise and then groups nearby selected signals into loci. GCTA-COJO also estimates conditional and joint SNP effects. |
| [Fine-mapping](docs/wiki/modules/fine-mapping.md) | Uses **SuSiE-RSS** or **FINEMAP** to estimate variant posterior inclusion probabilities and identify credible sets within associated loci. |
| [Gene-based association testing](docs/wiki/modules/magma.md#positional-gene-association) | Combines evidence from variants assigned to a gene to test whether the gene is associated with the trait. Uses **MAGMA**, [**GCTA fastBAT** in gene-based mode](docs/wiki/modules/gcta-gene.md#gene-based-fastbat), or [**GCTA mBAT-combo**](docs/wiki/modules/gcta-gene.md#gene-based-mbat-combo). |
| [Gene-set and pathway association testing](docs/wiki/modules/magma.md#positional-gene-and-gene-set-association) | **MAGMA** uses gene-level association results to test whether genes in a set are more strongly associated than other genes. [**GCTA fastBAT**](docs/wiki/modules/gcta-gene.md#pathway-fastbat-from-a-gmt) tests SNP sets defined by pathways. [**GSA-MiXeR**](docs/wiki/modules/mixer.md#gsa-gene-set-analysis-1) estimates heritability enrichment for gene sets. Native GCTA also supports [**mBAT-combo** for pathway SNP sets](https://github.com/JianYang-Lab/GCTA/blob/master/main/option.cpp#L978-L989) via `--mBAT-set-list`. PostGWAS currently exposes mBAT-combo for gene-based testing. |
| [Gene property analysis](docs/wiki/modules/magmacovar.md) | Runs **MAGMA gene-property analysis** (`postgwas magmacovar`) to test whether continuous properties such as tissue expression are associated with gene-level GWAS signals, accounting for gene–gene correlation. |
| [Cell-type analysis](docs/wiki/modules/single-cell.md) | **MAGMA cell typing** tests whether genes with higher expression in a cell type show stronger GWAS association. **scDRS** scores individual cells for trait relevance. **LDSC-SEG** tests SNP heritability enrichment in annotations derived from specifically expressed genes. |
| [Genome-wide candidate gene prioritisation](docs/wiki/modules/pops.md) | Ranks genes using patterns in genome-wide association results. **PoPS** learns which gene features predict stronger association. [**K-POPS**](docs/modules/kpops.md) models similarities between genes with kernel ridge regression. |
| [Effector gene prioritisation within loci](docs/modules/caldera.md) | **CALDERA** combines evidence from fine-mapped credible sets with PoPS scores, distance, and coding evidence. [**FLAMES**](docs/wiki/modules/flames.md) integrates fine-mapping, variant-to-gene annotations, MAGMA gene and tissue evidence, and PoPS scores. |
| [Gene-list pathway enrichment](docs/wiki/modules/pathway-enrichment.md) | Uses a list of human gene symbols for enrichment with **Enrichr, g:Profiler, DAVID, ToppGene, STRING,** and **DSigDB** (via **WebGestaltR**, with a GMT file). Also queries **OmniPath, BioGRID, STRING,** and **DGIdb** for interaction evidence. |

## Quick Start

### Start from raw GWAS summary statistics

1. **Prepare the sample sheet.** Point the generator at the folder containing your GWAS files.

   ```bash
   postgwas sample_sheet_generator \
     --input-directory raw \
     --output studies.draft.csv
   ```

   **Open `studies.draft.csv` and `studies.draft.csv.mapping_review.tsv` straight away.** The generator suggests mappings from the file headers, so they can be wrong or incomplete, and the mapped source columns can still contain missing values. Check every row against the GWAS file and study documentation, and complete all required fields: dataset ID and file path, coordinates, effect and other alleles, effect estimate or signed Z, P value, frequency source, INFO source or documented alternative, and sample size. Use total analysed N for a quantitative study and provide both the documented case and control counts for a case-control study, either as source columns or fixed counts. Dataset IDs must start with an ASCII letter and use only `A–Z`, `a–z`, underscores (`_`), and hyphens (`-`). Save the reviewed draft as `studies.csv`. [Sample-sheet guide and column requirements](docs/wiki/harmonisation/sample-sheet.md#sample-sheet-column-requirements)

2. **Prepare the harmonisation references.** Assemble the reference files and indexes expected in the resource directory. [Harmonisation reference setup](docs/wiki/getting-started/resource-setup.md#harmonisation-resource-tree)

3. **Run harmonisation.** Replace the example paths with your own.

   ```bash
   postgwas harmonisation \
     --sample-sheet studies.csv \
     --resource-directory reference/harmonisation \
     --output-directory results/harmonisation
   ```

   See [additional command options](docs/wiki/harmonisation/run-harmonisation.md#cli-options) for dataset selection, concordance validation and run configuration. The [step-by-step processing guide](docs/wiki/harmonisation/processing-order.md) explains what harmonisation does internally and why variants may be excluded.

4. **Review the harmonisation outputs.** A successful run produces:

   - **Indexed GWAS-VCFs:** `<dataset>_GRCh37_merged.vcf.gz` and `<dataset>_GRCh38_merged.vcf.gz`, with their index files.
   - **Reports:** `run_metadata/harmonisation_run_report.html`, the run summary CSV, and a dataset HTML report. Check status, QC, and liftover results.
   - **Rejection and provenance files:** The per-dataset rejected-variants table, the rejection-reason summary, logs, and the run manifest. [Output paths and interpretation](docs/wiki/harmonisation/outputs-and-qc.md)

5. **Run the downstream analysis.** Choose the indexed GWAS-VCF whose build matches your downstream references. Follow your [analysis module’s guide](#downstream-analyses), or use the [connected tutorial](docs/wiki/getting-started/quick-start.md) for a complete MAGMA example.

### Start from harmonised GWAS summary statistics

If you already have an indexed PostGWAS-harmonised GWAS-VCF, choose an [analysis module](#downstream-analyses) and follow the [pipeline guide](docs/wiki/core/pipeline-workflow.md#how-the-execution-order-is-decided). If you have the files required by a particular tool, see [running modules independently](docs/wiki/core/running-modules-independently.md).

## Full User Guide

[Documentation index](docs/wiki/home.md) · [Configuration](docs/wiki/core/configuration.md) · [Command reference](docs/wiki/reference/command-reference.md) · [Troubleshooting](docs/wiki/help/troubleshooting.md) · [Migrating from the previous version](docs/wiki/getting-started/migrating-from-v1.md)

Cite the methods, software, and references used in your analysis. [Scientific references](docs/wiki/reference/scientific-references.md)

The repository currently has no published project licence. Third-party tools and datasets have their own terms.
