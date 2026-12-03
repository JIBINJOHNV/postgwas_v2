# Installation

PostGWAS has three separate readiness layers:

1. the PostGWAS package and its Python/R libraries;
2. third-party command-line programs used by selected modules; and
3. genome-build-, population-, and method-specific reference resources.

The complete Mamba installer installs and checks the first two layers. A
successful installation is not a test of every analysis on your study data.
Reference resources remain explicit inputs because build, ancestry, release,
allele convention, credentials, and licensing differ by analysis. A module is
ready only after every item in its row of the
[module requirements table](#module-requirements) is present and compatible.

## Supported installation paths

The table describes local Mamba/Conda installations. The repository also supplies
a [Linux-amd64 Docker build recipe](#docker-installation), with separate
platform requirements and validation limits described below.

| Host | Portable environment | Complete Mamba environment |
|---|---|---|
| glibc Linux x86-64 | Supported | Supported and recommended |
| Linux ARM64 | Not supported | Not supported |
| macOS Apple Silicon | Supported for the portable stack | Supported with Rosetta 2 and Apple Command Line Tools |
| macOS Intel | Supported for the portable stack | Not supported |
| Windows | Not supported natively | Use a glibc Linux x86-64 WSL2 distribution |

The environment uses [CEP-24 platform selectors](https://conda.org/learn/ceps/cep-0024/).
Use a current Mamba or Conda release that understands dictionary selectors;
older clients may reject entries such as `sel(linux)`.

## Prerequisites for local installation

- Git and a complete checkout of this repository.
- [Miniforge](https://github.com/conda-forge/miniforge) with Mamba for the
  complete installation.
- Apple-silicon macOS with Apple Command Line Tools and Rosetta 2, or a
  glibc-based Linux x86-64 distribution such as Ubuntu, Debian, Rocky Linux,
  or Fedora, for `--all-tools`.
- Enough storage for the main environment, isolated compatibility runtimes, source
  builds, and temporary downloads. Scientific reference data require
  substantially more space.
- Outbound HTTPS access. FINEMAP and LDstore are served by their official site
  over HTTP; the pinned SHA-256 checksums remain mandatory for those archives.

Do not use the system Python. The all-module environment is pinned to Python
3.10 because the current scanpy/scDRS/Numba stack is not compatible with
Python 3.12 or later.

## Install the complete software stack

After installing and initialising Miniforge with Mamba, clone the repository
and run the installer on Apple-silicon macOS or glibc Linux x86-64:

```console
git clone https://github.com/JIBINJOHNV/postgwas_v2.git
cd postgwas_v2
bash tools/setup/install_postgwas.sh \
  --all-tools \
  --name postgwas
conda activate postgwas
```

`--all-tools` requires Mamba. Without `--update`, it creates a new environment
and refuses to alter an existing one. Choose another name for a separate
installation, or use the [update command](#update-an-existing-installation):

```console
bash tools/setup/install_postgwas.sh \
  --all-tools \
  --name postgwas-study
```

Source compilation uses two jobs by default. Set an explicit bounded value for
the host or scheduler allocation:

```console
bash tools/setup/install_postgwas.sh \
  --all-tools \
  --name postgwas-study \
  --jobs 8
```

The installer performs these operations in order:

1. resolves the operating-system selectors in `environment.yml` and creates
   the named Mamba environment with all applicable Conda packages in one solve;
2. explicitly installs the canonical Python dependencies and the checkout
   through that environment's Python, then checks every public command import;
3. downloads, checksum-verifies, builds, and installs bcftools plus its
   liftover plugin;
4. downloads verified MAGMA, FINEMAP, and LDstore distributions and, on
   macOS, official PLINK 2 plus verified GCTA and BGENIX sources;
5. installs immutable LDSC, K-POPS, CALDERA, and MiXeR upstream revisions;
6. creates dependency-isolated LDSC, pathway-enrichment, and VEP runtimes
   beneath the main environment, plus GCTA, Intel-tool and MiXeR runtimes on macOS;
7. exposes their commands through the activated PostGWAS environment; and
8. runs the complete installation verifier.

The installation exits non-zero when a download, checksum, environment solve,
source build, import, executable, native library, or version check fails. The
version, URL, commit, and checksum source of truth is
`tools/setup/software_versions.env`.

Environment creation and updates first try the native `--yes` option. If the
client exits with an argument-parser error rejecting only `--yes`, the installer
reports the compatibility retry and runs the same command once without that
option. It sets `CONDA_ALWAYS_YES=true` and `MAMBA_ALWAYS_YES=true` for that
retry, following the documented [Conda configuration interface](https://www.anaconda.com/blog/conda-configuration-engine-power-users)
and [Mamba configuration interface](https://mamba.readthedocs.io/en/latest/user_guide/configuration.html).
This applies to the main environment and isolated runtimes. Other failures stop
installation immediately. The script resolves the canonical inline
`sel(linux)`, `sel(osx)`, `sel(unix)` and `sel(win)` dependency entries before
calling the client. Older Mamba/Conda clients therefore receive ordinary package
strings instead of mistaking `sel(linux)` for an installer name. Package versions,
channels, environment variables and pip requirements still come from the same
canonical YAML. Unknown selector syntax fails before environment creation.
See the [CEP-24 selector specification](https://conda.org/learn/ceps/cep-0024/#dictionary-based-selectors).

Existing isolated runtimes are updated without the create-only `--platform`
argument. When a recipe requests an architecture, the shared helper passes it
through `CONDA_SUBDIR` for that update process only. The setting does not change
the caller's shell or other runtimes. New runtimes retain the explicit
`--platform` creation argument. This preserves the Intel runtime on Apple silicon
while supporting Mamba versions whose `env update` rejects that flag. See
[Conda platform selection](https://conda-forge.org/docs/user/tipsandtricks/).

Each installation uses a fresh temporary Conda/Mamba package cache shared by
its main and private runtimes. It does not reuse or delete the caller's shared
cache, including corrupted cached packages. Package safety checks remain enabled,
and package files are copied into environments so post-link scripts cannot
alter cached files reused by another runtime. Removing that cache cannot break
the installed environment. The temporary workspace is removed on exit.
Its parent is selected by `--work-directory`, otherwise an existing `TMPDIR`
setting, otherwise the checkout directory. The installer creates the parent
directory if needed and prints the workspace path. Only its uniquely named
workspace is removed; other files in the parent directory are preserved.

On a server with a small `/tmp` filesystem, select a larger filesystem explicitly:

```console
bash tools/setup/install_postgwas.sh \
  --all-tools --name postgwas-v2-home --jobs 2 \
  --work-directory "$HOME/postgwas-install-work"
```

This single command places the Conda package cache, temporary Python/pip files
and native builds on the selected filesystem. Linux pip download caches also
follow the workspace's `XDG_CACHE_HOME`. These temporary settings apply only to
the installer process. The final environments still use the normal Conda
environment location; both filesystems need sufficient space and inodes.
`No space left on device` during extraction is a storage failure; a subsequent
`incorrect download` message does not establish a bad upstream package. Check
`df -h` and `df -i` for the workspace and environment locations. Package sizes
vary with platform and dependency resolution, so no fixed free-space figure
guarantees completion. See the [Python temporary-directory rules](https://docs.python.org/3/library/tempfile.html#tempfile.gettempdir)
and [pip cache locations](https://pip.pypa.io/en/stable/topics/caching/#default-paths).
See [Conda cache and linking settings](https://docs.conda.io/projects/conda/en/stable/configuration.html).

If an earlier installation failed, an environment that can be activated may
still be incomplete. Correct the reported cause, then retry with the same name
and `--update`, or choose a new name for a separate installation. An update is
not transactional: a failed attempt can leave changed packages. Only the final
success message confirms that the selected software checks passed.
Use `postgwas --help` after the installer reports successful verification.

FLaMEs 1.1.2-compatible code, its model, and PoPS are packaged PostGWAS
modules, so they do not require a second external executable. The verifier
imports both modules and checks the surrounding numerical stack. Analysis
still requires the method-specific data listed below.

No separate `gwas2vcf` package or executable is downloaded. The protected
adapter code already shipped inside PostGWAS remains available to the
harmonisation implementation.

## Why some runtimes are isolated

Users activate only the main environment and run ordinary commands such as
`postgwas heritability` or `postgwas pathway_enrichment`. Internally, the
installer places these runtimes under `$CONDA_PREFIX/share/postgwas/environments`:

- LDSC uses its upstream-pinned NumPy, pandas, SciPy, pysam, and bitarray
  versions. `ldsc.py` and `munge_sumstats.py` in the main environment point to
  that compatible runtime.
- Pathway enrichment uses an isolated Python/R environment containing rpy2,
  OmniPath, WebGestaltR, and the remaining provider clients. The dispatcher
  invokes its installed Python directly.
- Ensembl VEP uses a separate Bioconda environment. The `vep` command is
  exposed in the main environment; VEP cache and FASTA data are not installed.
- On Apple silicon, FINEMAP and LDstore use a small Intel library runtime, and
  MiXeR uses its pinned Intel Python/native stack. Their public commands remain
  in the main environment and dispatch through Rosetta automatically.
- Apple-silicon GCTA is built from pinned upstream source against its own ARM
  numerical-library environment. Its main-environment command requires no
  additional activation.

Combining these dependency sets with the main single-cell and numerical stack
would make the environment inconsistent. This is one user-facing activation,
not one dependency environment. Isolation is an installation detail, not a
second user activation step.

Each created environment clears inherited `PYTHONPATH` and disables per-user
Python site packages. The installation verifier confirms that PostGWAS,
FLaMEs, and PoPS resolve from the new environment or the selected current
checkout, never from a sibling or retired repository. Old checkouts may remain
on disk, but the installed commands do not search or execute them.

## Update an existing installation

Stop analyses using the environment before updating; do not run concurrent
installers against the same environment. From your existing checkout:

```bash
git pull --ff-only origin main
bash tools/setup/install_postgwas.sh \
  --all-tools --update --name postgwas --jobs 2
conda activate postgwas
```

Use your actual existing environment name, for example `postgwas-v2-clean`.
The same `--work-directory PATH` option can place temporary caches and builds
on a filesystem with enough free space. No separate pip command is needed.

Updates are incremental. For each existing runtime, the installer checks the
canonical Conda constraints, pip requirements (including extras and pinned Git
revisions), requested architecture and declared environment variables. A satisfied
runtime skips the dependency solver. A changed or missing requirement invokes
the normal environment update; a missing runtime is created. This targets the
repository's requirements, not every upstream latest version. Exact pins remain
pinned; a required solve can change packages within declared ranges. If Conda's
base Python is unavailable in portable mode, the installer conservatively falls
back to the normal solver. See the official
[Conda MatchSpec reference](https://docs.conda.io/projects/conda/en/stable/dev-guide/api/conda/models/match_spec/index.html).

PostGWAS itself is checked by source bytes, packaged data and metadata rather
than the `1.0.0` label alone. Unchanged code skips pip installation. Changed code
builds one content-keyed wheel, shared by the main and enrichment runtimes;
only PostGWAS is reinstalled with `--no-deps`. Editable mode verifies the checkout
location and packaging inputs. Native versions and artifact checksums remain in
`tools/setup/software_versions.env`; focused build functions live in
`tools/setup/recipes/`. No scientific algorithms or reference data are updated
by these reuse checks.

Native components require matching per-tool recipes, relevant dependency records,
build settings and installed output bytes. Unrelated orchestration/helper changes
and moving an identical checkout do not trigger native rebuilds. Missing or
changed declared outputs, relevant dependencies, recipes or pinned artifacts
invalidate the affected component. Older records migrate only for explicitly
reviewed equivalent recipes with unchanged dependencies and outputs; unknown
records require a rebuild. The migration fingerprints in
`tools/setup/component_recipes.json` are compatibility evidence, not version pins.

Completed native builds survive a later installation failure in
`$CONDA_PREFIX/share/postgwas/install-pending`. A retry verifies their bytes before
reuse and labels them **final verification pending**. Installed component records
are published to `install-state` only after the complete software verifier passes.
Package-only receipts describe package content and do not establish overall
installation success. Every update retains full final verification; the dependency
preflight does not audit every Conda-owned file. A damaged dependency can therefore
still fail the final verifier and require repair before retrying.

Verified native downloads and built wheels persist separately from the temporary
Conda extraction cache. The default is
`${XDG_CACHE_HOME:-$HOME/.cache}/postgwas/downloads`; `POSTGWAS_DOWNLOAD_CACHE` or
`--cache-directory PATH` can select another location. Every cached artifact is
SHA-256 checked before reuse; corrupt downloads are fetched again. Source checkouts
and mutable build trees are not cached. To deliberately bypass matching native
records, add `--rebuild-tools`:

```console
bash tools/setup/install_postgwas.sh --all-tools --update --name postgwas --jobs 8 \
  --cache-directory "$HOME/.cache/postgwas/downloads"
# Explicit native rebuild, only when required:
bash tools/setup/install_postgwas.sh --all-tools --update --name postgwas --rebuild-tools
```

The installer prints reuse/update reasons. Changed CALDERA trees are retained
beside the replacement as `caldera.previous.*`; scientific reference data are
not rebuilt. Do not run concurrent installers against the same environment.

The installer does not run scientific analyses, rewrite sample sheets, change
run configurations, or remove analysis results. After updating, rerun your
analysis command when ready. Existing analysis checkpoint validation determines
whether results can be reused with the new software and configuration.

## Portable installation

Use portable mode when the complete third-party stack is not needed:

```console
bash tools/setup/install_postgwas.sh --name postgwas-portable
conda activate postgwas-portable
```

The script uses Mamba when available and otherwise Conda. Portable mode
supports macOS arm64/x86-64 and glibc Linux x86-64. It installs the package,
Python/R dependencies, portable Conda programs, bcftools, and the liftover
plugin. It does not install MAGMA, LDSC, FINEMAP/LDstore, MiXeR, K-POPS,
CALDERA, VEP, or pathway enrichment.

For repository development, request an editable installation:

```console
bash tools/setup/install_postgwas.sh \
  --name postgwas-development \
  --editable
```

Portable mode also supports updates to an existing environment:

```console
bash tools/setup/install_postgwas.sh \
  --name postgwas-portable \
  --update
```

The bootstrap installs canonical requirements first, then uses the target
environment's `python -m pip` to install a verified wheel (or `-e` with
`--editable`). Builds use the environment's declared build dependencies with
`--no-build-isolation`; package installation uses `--no-deps` because requirements
have already been handled. Absolute checkout paths avoid working-directory
ambiguity. Before native-tool builds, the installer runs the installed
sample-sheet generator's help through isolated Python (`-I`); a package-install
or module-import failure stops installation immediately.

The installer invokes `$CONDA_PREFIX/bin/python` inside the named environment,
checks that Python and pip both belong to that prefix, and prints the interpreter
path. Python `-I` and pip `--isolated` exclude caller Python settings and
user-level pip settings/environment overrides from the installation step.


The environment isolates its R library from per-user R packages, preventing an
incompatible package in `~/Library/R` or an equivalent user library from
shadowing the tested R stack.

## Harmonisation configuration after installation

Export a current module configuration from the installed command:

```bash
postgwas config export --module harmonisation --style full --output harmonisation.yaml
postgwas config validate --module harmonisation --config harmonisation.yaml
```

Both module-only and full-run YAML files are accepted by `--run-config`.
Harmonisation uses the resolved global `execution.threads` and
`execution.memory_gb`, including `--threads` and `--memory-gb` overrides.
Null library-call budgets in a full module export do not override those values.
For example, `--memory-gb 230` means 230 GB; supply a number without a `G` suffix.
Study allele, effect and p-value declarations still need to match the source data.

## Docker installation

The repository includes a [Dockerfile](https://github.com/JIBINJOHNV/postgwas_v2/blob/main/Dockerfile)
that starts from pinned Ubuntu 24.04 and runs the same
`install_postgwas.sh --all-tools` used for native installation, including its
verification. Software definitions are shared rather than maintained in a second
Docker installation recipe. You do not need Mamba, Python or R installed on the host for this route.
Reference panels, annotation/cache data and service credentials are not included.

### Prepare Docker and choose the platform

Install and start [Docker Desktop on macOS](https://docs.docker.com/desktop/setup/install/mac-install/)
or [Docker Engine on Linux](https://docs.docker.com/engine/install/), then check
that `docker info` succeeds. Git is needed to obtain the build sources.

The recipe targets **Linux x86-64 (`linux/amd64`)**, including its MiXeR
compiler settings and FINEMAP/LDstore binaries. It is not a native ARM64 build.
Apple-silicon Macs require amd64 emulation; Docker supports this, but compilation
and analyses can be slower and need platform-specific testing. See
[Docker's emulation guidance](https://docs.docker.com/build/building/multi-platform/).
Allocate sufficient RAM, CPU and disk space to Docker for the build and study;
PostGWAS compute settings must fit within those allocations.

### Build and check the image

Use a clean checkout with no private study files, credentials or local notes.
The Dockerfile copies the package source, tools and installation manifests;
`.gitignore` does not replace [Docker's `.dockerignore` rules](https://docs.docker.com/build/concepts/context/#dockerignore-files).
Keep study data outside the checkout and mount it only when running analyses.

```console
git clone https://github.com/JIBINJOHNV/postgwas_v2.git
cd postgwas_v2
docker build --platform linux/amd64 --load --tag postgwas:local .
docker run --rm --platform linux/amd64 postgwas:local postgwas --help
```

`postgwas:local` is the image you build, not a published image to pull. Record
the source commit and resulting image ID with the analysis. Rebuild after
updating the checkout; an existing image does not change when local files change.
The entrypoint activates the installed Conda environment. Commands after the
image name include `postgwas`, as above; `bash` also starts inside that environment.

The build runs `tools/setup/verify_mamba_installation.sh`, checking program availability,
selected imports, dependency consistency, versions and required model/library
files. You can repeat those checks after a successful build:

```console
docker run --rm --platform linux/amd64 postgwas:local \
  bash /opt/postgwas/tools/setup/verify_mamba_installation.sh
```

Current installation CI tests the Mamba route, not Docker builds or full module
analyses in the image. A Docker build recipe and passing software checks are
not a guarantee that every analysis works on every host; validate a representative
study before a full run. Review all third-party licences before sharing the
image, especially the [MAGMA redistribution terms](https://cncr.nl/research/magma/).

### Mount files and run an analysis

Replace the three host paths below with existing directories. The input folder
must contain the indexed PostGWAS-harmonised VCF used in the example. Prepare
reference files and their indexes before mounting them read-only. Create a
separate writable output directory on the host first.

Start an interactive container shell from a macOS or Linux terminal:

```console
docker run --rm -it --platform linux/amd64 \
  --user "$(id -u):$(id -g)" \
  --mount "type=bind,src=/absolute/path/to/inputs,dst=/input,readonly" \
  --mount "type=bind,src=/absolute/path/to/references,dst=/reference,readonly" \
  --mount "type=bind,src=/absolute/path/to/outputs,dst=/output" \
  --workdir /output \
  postgwas:local bash
```

Inside that shell, run ordinary PostGWAS commands. For example, assess the VCF
through pipeline mode (QC itself does not use the mounted reference folder):

```console
postgwas pipeline --modules qc_summary \
  --vcf /input/STUDY_GRCh37_merged.vcf.gz \
  --dataset-id STUDY \
  --output-directory /output/qc
```

Use `/input`, `/reference` and `/output` paths in commands, sample sheets and
run YAML. Host paths such as `/Users/...` are unavailable unless mounted at
those same locations. Use absolute container paths to avoid differences in
command, sample-sheet and configuration path resolution.
The host user/group selection avoids root-owned output on Linux; ensure that
user can read the inputs and write the output folder. Docker Desktop must be
allowed to share the selected folders. See [Docker bind mounts](https://docs.docker.com/engine/storage/bind-mounts/).

Results and logs written under `/output` remain in the host output directory
when you exit. `--rm` removes the container, so do not store required results
only in its unmounted filesystem. Use the module guides for additional inputs,
references and parameters; the image does not remove those requirements.

### Full image versus MiXeR's Docker backend

The full PostGWAS image already includes a MiXeR runtime. Use
`--mixer-backend native` when selecting MiXeR inside this image; “native” here
means inside the running container. Do not request nested Docker execution.

A host-installed PostGWAS can separately select `--mixer-backend docker` to run
only MiXeR in the configured GSA-MiXeR image. That backend does not install or
containerise the other PostGWAS modules. See the [MiXeR guide](../modules/mixer.md).

## Verify the local installation

The complete installer runs this automatically after every tool is installed:

```console
bash tools/setup/verify_mamba_installation.sh
```

Useful manual checks are:

```console
python -m pip check
postgwas --help
postgwas config --help
bcftools --version
bcftools plugin -l | grep -x liftover
magma --version
ldsc.py --help
munge_sumstats.py --help
command -v finemap ldstore bgenix
k-pops.py --help
mixer.py --version
vep --help
```

Every command must resolve inside the activated environment and exit
successfully. `postgwas --help` only proves that the public interface imports;
it does not prove that scientific resources for a selected module are ready.

The repository includes focused installer regressions. Additional historical
tests may exist only in maintainer copies. Run the published checks with pytest
installed in a development environment; tests requiring Conda skip when it is
unavailable. These checks complement the real installed-software verifier.

```console
PYTHONDONTWRITEBYTECODE=1 \
python -m pytest -q -p no:cacheprovider tests/test_incremental_installer.py tests/test_installer_platform.py
```

If scanpy reports that a Numba cache has no writable locator on a restricted
cluster, assign a writable job-local cache before starting PostGWAS:

```console
export NUMBA_CACHE_DIR="${TMPDIR:-/tmp}/postgwas-numba-${USER}"
mkdir -p "$NUMBA_CACHE_DIR"
```

## Module requirements

“Installed” below means supplied by the complete Mamba installer. Reference
files are never inferred: build, chromosome naming, allele convention, and
population must agree with the study.

| Module or engine | Software status after `--all-tools` | Scientific resources or access |
|---|---|---|
| `harmonisation` | bcftools, tabix, and the liftover plugin installed | Reference FASTA/index, dbSNP and frequency resources/indexes, GFF annotation, chain files, and configured build-check files |
| `sumstat_filter`, `formatter`, `qc` | Installed | Harmonised GWAS-VCF; formatter targets may require downstream metadata |
| `annot_ldblock` | Installed | Build- and population-matched LD-block BED files |
| `ld_clump` (`standard`) | Installed | Prepared manifest-validated, indexed pairwise-LD reference and variant inventories |
| `ld_clump` (`region`) | Installed | Population-specific LD-block annotation in the VCF, or BED files for pipeline preparation |
| `ld_clump` (`cojo-slct`) | GCTA installed | Matching PLINK BED/BIM/FAM reference; see the method-specific clumping guide |
| `imputation` (`pred_ld`) | Installed | Matching PRED-LD reference plus the full harmonisation resource tree, because imputed output is re-harmonised |
| `manhattan` | R and plotting packages installed | Harmonised GWAS-VCF |
| `finemap` (`susie`) | PLINK 1.9, R, and `susieR` installed | Matching PLINK genotypes; pipeline mode also needs the standard-clumping pairwise-LD bundle |
| `finemap` (`finemap`) | PLINK 2, BGENIX, LDstore 2, and FINEMAP 1.4.2 installed | Matching PLINK genotypes; pipeline mode also needs the standard-clumping pairwise-LD bundle |
| `magma`, `magmacovar`, single-cell MAGMA | MAGMA 1.10 installed | PLINK LD reference, gene locations, and analysis-specific gene sets/covariates |
| `gcta_cojo` | GCTA installed | Matching PLINK reference and method-specific SNP lists when required |
| `gcta_gene` | GCTA installed | Matching PLINK reference; gene coordinates for gene tests or GMT conversion, a native set list or GMT for set tests, and no gene list for fixed-segment tests |
| `heritability`, single-cell LDSC | Isolated CBIIT LDSC installed | Matching LD scores, regression weights, HapMap3 alleles, and optional `.ldcts` resources |
| `pops` | Packaged module and dependencies installed | PoPS feature chunks, row/column files, and gene annotation |
| `kpops` | Pinned `k-pops.py` installed | K-POPS kernel and gene annotation matching the MAGMA/PoPS build |
| `caldera` | Pinned CALDERA runner/model installed | PoPS results and fine-mapped credible sets; pipeline mode currently requires GRCh37 |
| `flames` | Packaged code/model and VEP command installed; API mode remains available | FLAMES annotation bundle plus compatible fine-mapping, MAGMA, MAGMAcovar, and PoPS results; local modes require VEP/CADD data |
| `mixer` | Native MiXeR/GSA-MiXeR runtime installed | Matching BIM/LD patterns and GO tables for GSA |
| `single_cell` (`scdrs`) | scDRS and Python stack installed | H5AD atlas, gene-ID mapping, gene set, covariates, and configured annotations |
| `pathway_enrichment` | Isolated Python/R provider runtime installed | Network access, BioGRID key, DAVID-registered email, and DSigDB GMT |

## External program provenance and licensing

- [bcftools and HTSlib](https://github.com/samtools/bcftools/releases) are
  built from the pinned official release. The liftover plugin is built from a
  pinned `freeseek/score` revision.
- [PLINK 1.9 and PLINK 2](https://www.cog-genomics.org/plink/) are separate
  programs installed through the canonical Mamba environment.
- [GCTA](https://yanglab.westlake.edu.cn/software/gcta/) and BGENIX use their
  Bioconda packages on Linux. Apple-silicon GCTA 1.95.3 is built from
  [official source commit 21a0151](https://github.com/JianYang-Lab/GCTA/tree/21a0151af7a5741766a511704f2cda9469945135),
  including its pinned PLINK submodule, using the upstream ARM implementation.
  The build redirects Homebrew dependency paths into a private Conda runtime
  and links compression libraries statically; it does not alter analysis code.
  This avoids the lab download site's browser challenge and the older Intel
  binary's MKL failure under Rosetta. Linux retains its canonical GCTA 1.94.1
  package. BGENIX is checksum-verified and built from its official source release.
- [MAGMA](https://cncr.nl/research/magma/) 1.10 is downloaded from a pinned
  commit of the [author's repository](https://github.com/cadeleeuw/MAGMA/tree/dbaa4ff9e17853a1a82131666e5a1549b28a9baf/program)
  and verified against the platform-specific SHA-256. MAGMA states that
  post-v1.0 binaries and source may not be
  redistributed or modified, so the repository stores only the downloader,
  version, and checksum—not the binary.
- [LDSC](https://github.com/CBIIT/ldsc) is installed from an immutable commit in
  its own environment because its numerical requirements conflict with the
  main stack.
- [FINEMAP and LDstore](https://www.christianbenner.com/) are downloaded from
  their official distributions and checksum-verified.
- [FLaMEs](https://github.com/Marijn-Schipper/FLAMES) and
  [PoPS](https://github.com/FinucaneLab/pops) are integrated package modules.
- [MiXeR](https://github.com/precimed/gsa-mixer),
  [K-POPS](https://github.com/JasonTan-code/k-pops), and
  [CALDERA](https://github.com/kheilbron/caldera) are installed from immutable
  upstream revisions.

Review every upstream licence before copying or redistributing an environment.

## Prepare K-POPS scientific resources

The complete installer supplies the K-POPS command and CALDERA software. To
validate and prepare K-POPS scientific resources later, provide the resource
root containing the expected PoPS GRCh37 gene annotation:

```console
conda activate postgwas
bash tools/resource_preparation/prepare_kpops_caldera_resources.sh \
  --resource-root /absolute/path/to/resources \
  --python "$CONDA_PREFIX/bin/python"
```

Add `--prepare-linear-kernel` only after the documented PoPS munged feature
chunks exist. The script validates checksums and refuses to replace an
unrecognised existing installation.

## Scientific resource readiness

No universal reference bundle ships with the package. The repository does not
currently publish one complete authoritative bundle URL and checksum manifest,
so installing software alone cannot reproduce every module. Follow
[Resource Setup](resource-setup.md) and
[Reference Resources](../reference/reference-resources.md), and retain for each
file:

- source URL and retrieval date;
- release/version and checksum;
- genome build and chromosome naming;
- population/reference-panel provenance;
- allele and variant-ID convention; and
- every preparation command.

Do not substitute a reference from a different build or ancestry simply to
make preflight pass. That can change LD, allele alignment, fine-mapping,
heritability, gene association, and prioritisation results.

## Installation acceptance checklist

A user installation is ready for a selected analysis only when all of these
are true:

- the clean environment solve and software installation complete without error;
- `python -m pip check` reports no broken requirements in every relevant runtime;
- the public command and selected module help pages exit successfully;
- every required executable resolves to the intended version;
- the bcftools liftover plugin is present when build conversion is requested;
- every required R/Python library imports;
- all input and reference files exist with their indexes;
- build, population, alleles, IDs, and sample-size definitions are compatible;
- the module preflight succeeds; and
- a representative run produces and validates every required output.

Configuration validation alone is not an end-to-end installation test. Never
interpret a result until the module's required outputs, QC, log, and completion
status all confirm success.

## Next steps

1. [Prepare the references required by your selected analyses](resource-setup.md).
2. [Follow the connected harmonisation, QC, and MAGMA tutorial](quick-start.md).
3. If a check fails, use [Troubleshooting](../help/troubleshooting.md) before
   starting a full analysis.
