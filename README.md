# PostGWAS

PostGWAS is a command-line toolkit for preparing and analysing GWAS summary statistics. Harmonisation standardises variant coordinates, alleles and statistics, checks them against references, and converts between genome builds. In the resulting GWAS-VCFs, the alternative allele (`ALT`) is the effect allele. The reported frequency and effect size refer to `ALT`, and the signed Z score follows the same direction. PostGWAS writes indexed GRCh37 and GRCh38 GWAS-VCFs with QC reports and records of variant exclusions. [How harmonisation processes your data](docs/wiki/harmonisation/processing-order.md)

[Downstream analyses](#downstream-analyses) include variant filtering, fine-mapping, gene and gene-set tests, cell-type analyses, gene prioritisation, SNP heritability, polygenicity and plotting. Gene lists can also be analysed with standalone pathway enrichment.

[Installation](#installation) · [Analysis Modules](#analysis-modules) · [Quick Start](#quick-start) · [CLI Options](#cli-options-and-required-inputs) · [Full User Guide](#full-user-guide)

## Workflow at a glance

[![PostGWAS workflow at a glance](docs/assets/postgwas-workflow-at-a-glance.png)](#analysis-modules)

## Installation

Choose a local Mamba installation or build the Linux Docker image. Both routes
require the reference data for your selected analyses separately.

### Install locally with Mamba

The installer sets up PostGWAS and all supported analysis tools by default on
Apple-silicon Macs and glibc-based x86-64 Linux systems. Before running it, install and
initialise [Miniforge with Mamba](https://github.com/conda-forge/miniforge).
Apple-silicon Macs also require Apple Command Line Tools and Rosetta 2.

```bash
git clone https://github.com/JIBINJOHNV/postgwas_v2.git
cd postgwas_v2
bash tools/setup/install_postgwas.sh --name postgwas
conda activate postgwas
```

To use more parallel jobs when building software from source, add `--jobs 4`
(or another value within your CPU allocation). The default is two jobs.

For later updates, keep the same environment and run from the repository:

```bash
git pull --ff-only origin main
bash tools/setup/install_postgwas.sh --update --name postgwas --jobs 2
conda activate postgwas
```

Stop running analyses before updating. Replace `postgwas` with your existing
environment name. [Update details](docs/wiki/getting-started/installation.md#update-an-existing-installation)

Intel Mac users can use the Linux Docker image. [Supported platforms](docs/wiki/getting-started/installation.md#supported-platforms)

### Verify the local installation

The installer verifies PostGWAS and its tools before reporting success. Run
these checks in the activated environment.

```bash
postgwas --help
postgwas harmonisation --help
python -m pip check
bcftools --version
```

For the full set of software checks, see [Verify the local installation](docs/wiki/getting-started/installation.md#verify-the-local-installation).

### Build and run with Docker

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

[Installation guide](docs/wiki/getting-started/installation.md) ·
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
| [Summary-statistics imputation](docs/wiki/modules/imputation.md) | See the module guide for commands and options. |
| [Quality-control summary](docs/wiki/modules/qc-summary.md) | Check an indexed, harmonised GWAS-VCF in the pipeline. Set P-value and minor allele frequency bounds, optionally flag variants in the MHC, and review counts by rule. |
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

   See the [CLI options and required inputs](#cli-options-and-required-inputs) for dataset selection, concordance validation and run configuration. The [step-by-step processing guide](docs/wiki/harmonisation/processing-order.md) explains what harmonisation does internally and why variants may be excluded.

4. **Review the harmonisation outputs.** A successful run produces:

   - **Indexed GWAS-VCFs:** `<dataset>_GRCh37_merged.vcf.gz` and `<dataset>_GRCh38_merged.vcf.gz`, with their index files.
   - **Reports:** `run_metadata/harmonisation_run_report.html`, the run summary CSV, and a dataset HTML report. Check status, QC, and liftover results.
   - **Rejection and provenance files:** The per-dataset rejected-variants table, the rejection-reason summary, logs, and the run manifest. [Output paths and interpretation](docs/wiki/harmonisation/outputs-and-qc.md)

5. **Run the downstream analysis.** Choose the indexed GWAS-VCF whose build matches your downstream references. Follow your [analysis module’s guide](#downstream-analyses), or use the [connected tutorial](docs/wiki/getting-started/quick-start.md) for a complete MAGMA example.

### Start from harmonised GWAS summary statistics

If you already have an indexed PostGWAS-harmonised GWAS-VCF, choose an [analysis module](#downstream-analyses) and follow the [pipeline guide](docs/wiki/core/pipeline-workflow.md#how-the-execution-order-is-decided). If you have the files required by a particular tool, see [running modules independently](docs/wiki/core/running-modules-independently.md).

## CLI options and required inputs

Use a command's `--help` for its options and examples. See the
[wiki command reference](docs/wiki/reference/command-reference.md) for module guides.
Options marked **Required** must have a value in the selected mode. Supply it on
the command line or through the corresponding YAML key where supported.
Explicit CLI values override matching run YAML values. The sample sheet and
study VCF are supplied through the CLI in the Quick Start. Settings that
have no CLI option go in YAML.
See [configuration precedence and export](docs/wiki/core/configuration.md).

### What you need and why

| Workflow | Inputs and why PostGWAS needs them |
| --- | --- |
| Draft a sample sheet | `--input-directory` locates the raw GWAS files whose headers are inspected. `--output` names the draft sample sheet and determines where its review reports are written. |
| Harmonise raw data | `--sample-sheet` identifies the studies and maps their alleles, coordinates, statistics, and sample sizes. The reference root, supplied with `--resource-directory` or `resources.root`, provides the genome, liftover, and allele-frequency resources. `--dataset-id` selects one row. Omit it to process all rows. `--output-directory` overrides the configured destination. |
| Audit harmonisation | The standalone `--validate` command needs the original `--sample-sheet`, the exact `--dataset-id` from that sheet, and an unfiltered merged `--vcf` in the study's original genome build. These inputs let PostGWAS compare original and harmonised records. The `--validate` option on `harmonisation` selects the corresponding VCF automatically. |
| Start a pipeline | `--vcf` supplies the indexed harmonised study. `--modules` selects the analyses in the example below. `--dataset-id` identifies the dataset in output names and `--output-directory` locates the results, logs, and checkpoints. Dataset ID and output directory can also come from `run.dataset_id` and `run.output_directory`. |
| Run a downstream module directly | Supply its prepared inputs and external references. For example, direct MAGMA uses SNP locations and P values plus a reference-genotype prefix for LD and gene coordinates for SNP-to-gene mapping. The MAGMA pipeline generates the study inputs and still needs the reference genotype and gene-location files. |

For harmonisation, frequency references have separate roles. The **orientation
panel** supports allele alignment and study EAF/MAF checks. The **comparison
panel** supplies a population ALT frequency for annotation and QC. An optional
**replacement table** is used only when an internal frequency column is
confirmed as MAF. Supply its file and column together. `--fixed-info` is for
datasets without an internal INFO column or external INFO file and is recorded
as a user-assigned value. See the [harmonisation policies](docs/wiki/harmonisation/policies.md)
and the [reference directory layout](docs/wiki/getting-started/resource-setup.md#harmonisation-resource-tree).

### Inspect a workflow or export its YAML

Choose the analysis and method before opening pipeline help to see which
reference inputs and options apply. The pipeline schedules prerequisites and
supplies the intermediate files they generate.

```bash
postgwas harmonisation --help
postgwas pipeline --modules finemap --clumping-methods standard --finemap-method susie --help
postgwas config export --pipeline finemap --style full --output finemap.yaml
postgwas config validate --config finemap.yaml
```

## Full User Guide

[Documentation index](docs/wiki/home.md) · [Configuration](docs/wiki/core/configuration.md) · [Command reference](docs/wiki/reference/command-reference.md) · [Troubleshooting](docs/wiki/help/troubleshooting.md) · [Migrating from the previous version](docs/wiki/getting-started/migrating-from-v1.md)

Cite the methods, software, and data used in your analysis. [Methods and software references](docs/wiki/reference/scientific-references.md)

The repository currently has no published project licence. Third-party tools and datasets have their own terms.
