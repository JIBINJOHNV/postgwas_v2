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

Run standalone `postgwas harmonisation` to prepare raw GWAS summary statistics for analysis. Begin with the sample sheet and harmonisation references, then check the output VCFs and QC. [Harmonisation guide](docs/wiki/harmonisation/overview.md) · [Validation and policy reference](docs/wiki/harmonisation/policies.md)

### Downstream analyses

Choose an analysis below to open its guide for inputs, commands, and outputs.

| What you want to do | Module guides |
| --- | --- |
| Impute summary statistics | [Summary-statistics imputation](docs/wiki/modules/imputation.md) |
| Assess data quality or filter variants | [Quality control](docs/wiki/modules/qc-summary.md) · [Variant filtering](docs/wiki/modules/filtering.md) |
| Plot associations across the genome | [Manhattan plots](docs/wiki/modules/manhattan.md) |
| Prepare input files for specific tools | [Tool-specific input preparation](docs/wiki/modules/formatting.md) |
| Annotate LD blocks | [LD-block annotation](docs/wiki/modules/ld-annotation.md) |
| Estimate heritability or model polygenicity | [LDSC heritability](docs/wiki/modules/ldsc.md) · [MiXeR](docs/wiki/modules/mixer.md) |
| Clump loci or run conditional and joint analyses | [LD clumping](docs/wiki/modules/ld-clumping.md) · [GCTA-COJO](docs/modules/gcta_cojo/README.md) |
| Fine-map association signals | [Fine-mapping with SuSiE-RSS or FINEMAP](docs/wiki/modules/fine-mapping.md) |
| Test genes and gene sets | [MAGMA](docs/wiki/modules/magma.md) · [GCTA gene analysis](docs/wiki/modules/gcta-gene.md) |
| Analyse gene properties | [MAGMAcovar](docs/wiki/modules/magmacovar.md) |
| Analyse cell types | [Single-cell analyses](docs/wiki/modules/single-cell.md) |
| Prioritise candidate genes | [PoPS](docs/wiki/modules/pops.md) · [K-POPS](docs/modules/kpops.md) |
| Combine evidence to prioritise genes | [CALDERA](docs/modules/caldera.md) · [FLAMES](docs/wiki/modules/flames.md) |
| Test a gene list for pathway enrichment | [Pathway enrichment](docs/wiki/modules/pathway-enrichment.md) |

## Quick Start

### Start from raw GWAS summary statistics

1. **Prepare the sample sheet.** Point the generator at the folder containing your GWAS files.

   ```bash
   postgwas sample_sheet_generator \
     --input-directory raw \
     --output studies.draft.csv
   ```

   **Open `studies.draft.csv` and `studies.draft.csv.mapping_review.tsv` straight away.** The generator suggests mappings from the file headers, so they can be wrong or incomplete, and the mapped source columns can still contain missing values. Check every row against the GWAS file and study documentation, and complete all required fields: dataset ID and file path, coordinates, effect and other alleles, effect estimate or signed Z, P value, frequency source, INFO source or documented alternative, and sample size. Use total analysed N for a quantitative study and provide both the documented case and control counts for a case-control study, either as source columns or fixed counts. Save the reviewed draft as `studies.csv`. [Required sample-sheet fields and examples](docs/wiki/harmonisation/sample-sheet.md#required-choices)

2. **Prepare the harmonisation references.** Assemble the reference files and indexes expected in the resource directory. [Harmonisation reference setup](docs/wiki/getting-started/resource-setup.md#harmonisation-resource-tree)

3. **Run harmonisation.** Replace the example paths with your own.

   ```bash
   postgwas harmonisation \
     --sample-sheet studies.csv \
     --resource-directory reference/harmonisation \
     --output-directory results/harmonisation
   ```

   See [additional command options](docs/wiki/harmonisation/overview.md#direct-mode) for dataset selection, concordance validation and run configuration. The [step-by-step processing guide](docs/wiki/harmonisation/processing-order.md) explains what harmonisation does internally and why variants may be excluded.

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
