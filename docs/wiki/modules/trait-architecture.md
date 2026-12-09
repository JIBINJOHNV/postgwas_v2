# Trait Architecture

Use this workflow to estimate SNP heritability and characterize genetic effects from GWAS summary statistics.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
- [CLI options](#cli-options)
- [Outputs](#outputs)
- [Next steps](#next-steps)

## Input requirements

Supply an indexed PostGWAS harmonised GWAS-VCF and references that match the
study ancestry and build. Selecting both LDSC and MiXeR requires the [LDSC files](ldsc.md#input-requirements)
and the [univariate MiXeR files](mixer.md#input-requirements). HDL requires an
HDL LD directory and its reference sample size. SumHer requires a tagging file with
compatible predictors. SBayesS requires a GCTB LD matrix prefix. Specify paths on the
command line or through the run configuration. The formatter generates the
intermediate summary-statistics tables.

## Command examples

```text
postgwas pipeline --modules trait_architecture --method ldsc --help
postgwas pipeline --modules trait_architecture --method mixer --help
postgwas pipeline --modules trait_architecture --method all --help
postgwas config export --pipeline trait_architecture --style full --output trait_architecture.yaml
```

Earlier releases exposed the LDSC-only workflow as `--modules heritability`.
Existing invocations remain accepted.

## CLI options

### Choose methods

| Selection | Analysis outputs |
| --- | --- |
| `--method ldsc` | LDSC estimates, CSV summary and native logs. The report has observed-scale estimates, standard errors and 95% confidence intervals. Population prevalence activates liability-scale reporting when a sample case fraction is available. |
| `--method mixer` | MiXeR fit and test results, plots and machine-readable YAML and TSV summaries. |
| `--method hdl` | SNP heritability and standard error from `HDL.h2`. |
| `--method sumher` | SNP heritability and standard error from LDAK SumHer for the model represented by the tagging file. |
| `--method sbayess` | Posterior SNP heritability, polygenicity, selection parameter S, and multi-chain convergence statistics from GCTB. |
| `--method ldsc mixer` | Both named methods. |
| `--method all` | LDSC, univariate MiXeR, HDL, SumHer, and SBayesS. |

Each run writes one Trait Architecture HTML report after the selected methods
finish. The top comparison table shows each method on its native scale with the available uncertainty. Raw method outputs, machine-readable summaries and logs remain available.

LDSC is the default. Set `modules.trait_architecture.methods` to a YAML list to
reuse a selection. The pipeline formats the harmonised VCF once and writes the
exports needed by the selected analyses. GSA-MiXeR has its own gene-set workflow.

### Shared workflow and method files

| Component | Package location | Responsibility |
| --- | --- | --- |
| Method selection | `postgwas.modules.trait_architecture.cli` | Resolve `--method` or YAML and plan the selected method stages. |
| Shared preparation | `postgwas.modules.formatting.service` | Read the GWAS-VCF once and reuse the in-memory data to write the required method inputs. |
| LDSC | `postgwas.modules.ldsc.service` and `reporting` | Run LDSC munging and regression, then provide the LDSC tables and CSV to the report stage. |
| Combined report | `postgwas.modules.trait_architecture.reporting` | Assemble one HTML from completed method outputs without reading the VCF again. |
| Univariate MiXeR | `postgwas.modules.mixer.service` and `results` | Run native univariate fitting and testing, then validate and summarize MiXeR outputs. |
| HDL | `trait_architecture/hdl.py` and `hdl_h2.R` | Validate the HDL reference and run the single-trait R analysis. |
| SumHer | `trait_architecture/sumher.py` | Adapt the signed Z-score table to LDAK and validate the total heritability row. |
| SBayesS | `trait_architecture/sbayess.py` | Reuse the formatter's `.ma` table and validate posterior results and convergence fields. |
| Shared native execution | `trait_architecture/native.py` | Resolve references, check their identities, run native commands, and publish logs and summaries. |

## Outputs

Change the dataset ID to change the default output filename prefix. To set
specific method filenames, edit the exported configuration under
`modules.ldsc.output_layout` or `modules.mixer.output_layout`.
Set `modules.trait_architecture.html_report_file` to name the single HTML report.
MiXeR's `summary_tsv` controls the path of its TSV summary. For HDL, SumHer,
and SBayesS, use `native_output_prefix`, `native_log_file`, and
`native_summary_file` under `modules.trait_architecture`.

Native script names and paths are set in `resources.executables`. Use the
`ldsc` and `munge_sumstats` keys for LDSC, and `mixer` and `mixer_figures`
for MiXeR. These are executable paths or command names. The formatter creates
the inputs expected by each method and passes their paths to the existing
services.

## Next steps

### Install HDL, SumHer and SBayesS

Run the optional native installer from the repository. It installs HDL, the
LDAK executable for SumHer, and GCTB for SBayesS into the named prefix. It
requires R with dplyr, a C++ compiler, Boost headers, and on macOS an OpenMP
library. The installer downloads the pinned HDL, LDAK, GCTB, and Eigen sources
or executable.

```bash
BOOST_LIB=/path/to/boost/include bash tools/setup/install_trait_architecture.sh   "$HOME/.local/share/postgwas/trait-architecture"
```

The installer writes `native-runtime.yaml` in the installation prefix. Include
it in a run configuration or set the executable paths explicitly. Replace the reference paths
with files validated for the study population, genome build and variant identifiers.

```yaml
resources:
  executables:
    rscript: /path/to/Rscript
    ldak: /path/to/install/bin/ldak
    gctb: /path/to/install/bin/gctb
modules:
  trait_architecture:
    methods: [ldsc, mixer, hdl, sumher, sbayess]
    hdl:
      r_library: /path/to/install/R
      ld_directory: /path/to/hdl_reference
      reference_n: 335265
    sumher:
      tagging_file: /path/to/panel.tagging
    sbayess:
      ld_prefix: /path/to/panel.ldm.sparse
```

The HDL example sample size applies to the corresponding published UK
Biobank reference. Set it to the actual sample size when using a different
panel. A shared PLINK reference can be used to prepare these three
method-specific resources. Review ancestry, alleles, sample-size definitions,
reference coverage, and convergence before interpreting results. [HDL reference guide](https://github.com/zhenin/HDL/wiki/Reference-panels) · [LDAK tagging guide](https://dougspeed.com/calculate-taggings/) · [GCTB manual](https://gctbhub.cloud.edu.au/software/gctb/)
