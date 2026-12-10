# Installation

The installer sets up PostGWAS and all supported analysis tools. Prepare the
reference data for your selected analyses separately. [Resource setup](resource-setup.md)

## Supported platforms

| Platform | Local installation support |
| --- | --- |
| **Linux x86-64 with glibc** | Complete installation with Mamba. |
| **Apple-silicon macOS** | Complete installation with Mamba, Apple Command Line Tools, and Rosetta 2. |
| **Intel macOS** | Use the Linux `amd64` Docker image. |
| **Windows** | Use the complete Linux installation inside a glibc-based x86-64 WSL2 distribution. |
| **Linux ARM64** | The native installer supports x86-64 Linux. |

## Installation methods

- **Install locally with Mamba.** The installer sets up PostGWAS and all supported analysis tools on compatible systems. [Local installation](#install-the-complete-software-stack)
- **Build a Docker image.** The repository's Dockerfile installs the same software in a Linux `amd64` container. Apple-silicon Macs use emulation. [Docker installation](#docker-installation)

## Install the complete software stack

### Before you start

1. Install Git and [Miniforge with Mamba](https://github.com/conda-forge/miniforge).
   Initialise your shell as described by Miniforge, then open a new terminal
   and check that `conda --version` and `mamba --version` both work.
2. On Apple silicon, install Apple Command Line Tools and Rosetta 2 if needed.
   Run `xcode-select --install` for the command-line tools and
   `softwareupdate --install-rosetta` for Rosetta. Rosetta runs the Intel-only
   components used by some tools.
3. Allow space for the installed environment, tool builds, and temporary
   downloads. The installer needs network access to Conda channels and
   upstream software archives. FINEMAP and LDstore use their upstream HTTP
   downloads, which the installer checks against pinned SHA-256 hashes.

### Install and activate

Run this from the directory where you want to keep the repository checkout.

```bash
git clone https://github.com/JIBINJOHNV/postgwas_v2.git
cd postgwas_v2
bash tools/setup/install_postgwas.sh --name postgwas
conda activate postgwas
```

`--name postgwas` names the Conda environment. For a separate installation,
choose a new name and use it in both commands. If that environment already
exists, use the [update instructions](#update-an-existing-installation).
Activate the environment again whenever you open a new terminal to run PostGWAS.

**Parallel build jobs.** The installer uses two jobs for source builds by
default. To use four jobs, run the following instead of the install command
above. Set `--jobs` within the CPU allocation available to you.

```bash
bash tools/setup/install_postgwas.sh --name postgwas --jobs 4
conda activate postgwas
```

The installer creates the environment, installs PostGWAS and its supported
tools, then verifies the installation. After activation, PostGWAS starts any
managed tool runtimes it needs. [External tools by module](#external-tools-by-module)

## Verify the local installation

Wait for **PostGWAS software installation completed successfully**. After
activating the environment, run the following checks.

```bash
command -v postgwas
postgwas --help
postgwas harmonisation --help
python -m pip check
bcftools --version
bcftools plugin -l | grep -x liftover
```

The first command should show `postgwas` inside the environment you activated.
The help commands should display their options, pip should report no broken
requirements, and the last command should print `liftover`.

The complete installer runs its full software verifier before reporting
success. To repeat that check, run this from the checkout with the complete
environment active.

```bash
bash tools/setup/verify_mamba_installation.sh
```

After the software checks pass, prepare the inputs and references for your
analysis. [Resource setup](resource-setup.md)

## Docker installation

Install and start [Docker Desktop on macOS](https://docs.docker.com/desktop/setup/install/mac-install/)
or [Docker Engine on Linux](https://docs.docker.com/engine/install/). Check that
`docker info` works. The repository's [Dockerfile](https://github.com/JIBINJOHNV/postgwas_v2/blob/main/Dockerfile) builds
with the same complete installer and packages it in a Linux `amd64` image.
Apple-silicon hosts use amd64 emulation. Allow extra time for the build and
analyses on those hosts. [Docker platform guidance](https://docs.docker.com/build/building/multi-platform/)

### Build and check the image

Use a clean checkout. Keep private study files and credentials outside the
build directory. `.gitignore` does not control the Docker build context. Review
the [Docker build context rules](https://docs.docker.com/build/concepts/context/#dockerignore-files).

```bash
git clone https://github.com/JIBINJOHNV/postgwas_v2.git
cd postgwas_v2
docker build --platform linux/amd64 --load --tag postgwas:local .
docker run --rm --platform linux/amd64 postgwas:local postgwas --help
```

`postgwas:local` is your local build, not a published image to pull. Docker
starts commands inside the installed PostGWAS environment. To repeat the
verifier after building, run:

```bash
docker run --rm --platform linux/amd64 postgwas:local \
  bash /opt/postgwas/tools/setup/verify_mamba_installation.sh
```

Current installation CI tests the Mamba route, not Docker builds or full module
analyses. Verify the image on your host before a full run. Review the upstream
licences before sharing a built image, including the [MAGMA redistribution terms](https://cncr.nl/research/magma/).

### Mount files and run an analysis

Replace the three host paths below with your own directories. Create the
output directory first and make sure it is writable. Keep inputs and references
read-only in the container.

```bash
docker run --rm -it --platform linux/amd64 \
  --user "$(id -u):$(id -g)" \
  --mount "type=bind,src=/absolute/path/to/inputs,dst=/input,readonly" \
  --mount "type=bind,src=/absolute/path/to/references,dst=/reference,readonly" \
  --mount "type=bind,src=/absolute/path/to/outputs,dst=/output" \
  --workdir /output \
  postgwas:local bash
```

Use the container paths `/input`, `/reference`, and `/output` in your commands,
sample sheets, and run configurations. [PostGWAS quick start](quick-start.md)

Results under `/output` stay in the host output directory after the container
exits. Set the PostGWAS thread and memory limits within the resources available
to Docker. [Docker bind mounts](https://docs.docker.com/engine/storage/bind-mounts/)

For MiXeR inside the full image, select `--mixer-backend native` to use the
installed runtime. A local Mamba installation can use `--mixer-backend docker`
for MiXeR alone. [MiXeR guide](../modules/mixer.md)

## Update an existing installation

Stop running analyses that use the environment. From your existing checkout,
update the repository and pass the **same environment name** to the installer.
This example updates a complete installation.

```bash
git pull --ff-only origin main
bash tools/setup/install_postgwas.sh --update --name postgwas --jobs 2
conda activate postgwas
```

For Docker, update your checkout, rebuild the image, and run the checks again.

During an update, the installer reuses dependencies and tools whose installed
files and build records still match. It updates or rebuilds what changed, then
runs the software checks again. If a previous install failed, address the
reported error and rerun with `--update` and the same environment name. An
environment can remain activatable after a failed update. Use the final success
message and verification checks to confirm it is ready. Installer updates
apply to software. Analysis inputs and references are managed separately.

## Installation troubleshooting

| Symptom | What to check |
| --- | --- |
| `mamba` or `conda` is unavailable | Initialise the Miniforge shell and open a fresh terminal. The complete installation requires Mamba. |
| Apple-silicon installation reports an Intel runtime error | Check Rosetta 2 with `/usr/bin/arch -x86_64 /usr/bin/true` and confirm Apple Command Line Tools are installed. |
| `No space left on device` | Use `df -h` and `df -i` to check both the temporary build filesystem and the Conda environment filesystem. |
| `postgwas` or `bcftools` resolves to another installation | Reactivate the intended environment and repeat the software checks. |
| `liftover` is missing from `bcftools plugin -l` | Check which bcftools is active and inspect the installer output for the plugin build. Repair the environment before using build conversion. |
| A module reports missing FASTA, LD data, or annotation | Prepare the required data using [Resource setup](resource-setup.md) and the module guide. |

Use `--work-directory` if the default temporary filesystem is too small.
For example, to create the complete environment using a workspace under your
home directory:

```bash
bash tools/setup/install_postgwas.sh --name postgwas \
  --work-directory "$HOME/postgwas-install-work"
```

If `postgwas` already exists, add `--update`. This changes where the installer
keeps temporary caches and builds. The final Conda environment still needs
space in its normal location. `--jobs N` controls source-build jobs and
starts at two by default. Run `bash tools/setup/install_postgwas.sh --help` for
cache and rebuild options. See also [Troubleshooting](../help/troubleshooting.md).

## External tools by module

| Module or task | Main external tools |
| --- | --- |
| **Harmonisation** | [bcftools](https://samtools.github.io/bcftools/bcftools.html), [tabix](https://www.htslib.org/doc/tabix.html), [bcftools `+liftover`](https://github.com/freeseek/score#liftover-vcfs) |
| **QC and filtering** | [bcftools](https://samtools.github.io/bcftools/bcftools.html) |
| **Summary-statistics formatting and LD-block annotation** | [bcftools](https://samtools.github.io/bcftools/bcftools.html) |
| **Summary-statistics imputation** | [bcftools](https://samtools.github.io/bcftools/bcftools.html), [tabix](https://www.htslib.org/doc/tabix.html) for harmonising the imputed results |
| **Genotype preparation and PCA** | [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/), [PLINK 2.0](https://www.cog-genomics.org/plink/2.0/strat#pca) |
| **Visualization** | [R](https://www.r-project.org/), [ggplot2](https://ggplot2.tidyverse.org/) |
| **Locus discovery with COJO and conditional analysis** | [GCTA-COJO](https://yanglab.westlake.edu.cn/software/gcta/#COJO) |
| **Fine-mapping** | [susieR](https://stephenslab.github.io/susieR/), [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/), [PLINK 2.0](https://www.cog-genomics.org/plink/2.0/), [FINEMAP](https://www.christianbenner.com/), [LDstore](https://www.christianbenner.com/), [BGENIX](https://enkre.net/cgi-bin/code/bgen/dir?ci=tip) |
| **Gene, gene-set, and gene-property analysis** | [MAGMA](https://cncr.nl/research/magma/), [GCTA](https://yanglab.westlake.edu.cn/software/gcta/) |
| **[Trait Architecture](../modules/trait-architecture.md)** | LDSC, MiXeR, HDL, LDAK SumHer, and GCTB SBayesS are included in the default tool stack. Supply the selected methods’ analysis references when running the workflow. |
| **Single-cell analysis** | [MAGMA](https://cncr.nl/research/magma/), [LDSC](https://github.com/CBIIT/ldsc), [scDRS](https://github.com/martinjzhang/scDRS) |
| **Gene scoring** | [PoPS](https://github.com/FinucaneLab/pops), [K-PoPS](https://github.com/JasonTan-code/k-pops) |
| **Effector gene prioritisation** | [CALDERA](https://github.com/kheilbron/caldera), [FLAMES](https://github.com/Marijn-Schipper/FLAMES), [Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/index.html) for local FLAMES annotation |
| **Pathway and interaction enrichment** | Online services include [Enrichr](https://maayanlab.cloud/Enrichr/), [g:Profiler](https://biit.cs.ut.ee/gprofiler/), [DAVID](https://davidbioinformatics.nih.gov/), [ToppGene](https://toppgene.cchmc.org/), [STRING](https://string-db.org/), [OmniPath](https://omnipathdb.org/), [BioGRID](https://thebiogrid.org/), and [DGIdb](https://dgidb.org/). [WebGestaltR](https://github.com/bzhanglab/WebGestaltR) runs drug-signature enrichment using the [DSigDB GMT file](https://dsigdb.tanlab.org/DSigDBv1.0/download.html). |

## Next steps

Prepare the [references for your analysis](resource-setup.md) and follow the
[quick-start tutorial](quick-start.md). For raw summary statistics, start with
[the sample-sheet guide](../harmonisation/sample-sheet.md).
