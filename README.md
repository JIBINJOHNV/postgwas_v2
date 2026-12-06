# PostGWAS

PostGWAS is a command-line toolkit for preparing and analysing GWAS summary statistics. Harmonisation standardises variant coordinates, alleles and statistics, checks them against references, and converts between genome builds. In the resulting GWAS-VCFs, the alternative allele (`ALT`) is the effect allele. The reported frequency and effect size refer to `ALT`, and the signed Z score follows the same direction. PostGWAS writes indexed GRCh37 and GRCh38 GWAS-VCFs with QC reports and records of variant exclusions. [How harmonisation processes your data](docs/wiki/harmonisation/processing-order.md)

[Downstream analyses](#downstream-analyses) include summary-statistics imputation, variant filtering, fine-mapping, gene and gene-set tests, cell-type analyses, gene prioritisation, SNP heritability, polygenicity and plotting. Gene lists can also be analysed with standalone pathway enrichment.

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
| [Summary-statistics imputation](docs/wiki/modules/imputation.md) | Uses **PRED-LD** to infer missing GWAS summary statistics from LD-linked variants. Supports optional LD-aligned estimates of ALT allele frequency and re-harmonises the results. |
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

### Impute missing summary statistics

PRED-LD uses observed variants linked by LD to infer missing associations.
The default donor-frequency method is `donor_mean`. To opt into alignment by
LD sign, save this configuration as `imputation.yaml`.

```yaml
run:
  dataset_id: Study
  output_directory: results/imputation
resources:
  root: reference/harmonisation
modules:
  imputation:
    ld_reference_directory: reference/pred_ld
    genome_build: GRCh38
    population: EUR
    allele_frequency:
      method: signed_ld_donor_mean
```

Use matching genome builds and populations for the study VCF and the reference
resources. The signed-LD method requires TOP-LD allele identifiers for both
endpoints and an indexed comparison AF reference. For a panel with
coordinate-and-allele identifiers, add `--variant-id-type unique`.

```bash
postgwas pipeline \
  --modules imputation \
  --vcf Study_GRCh38_merged.vcf.gz \
  --run-config imputation.yaml
```

The run YAML controls the AF method. The canonical module configurations
supply the LD and MAF thresholds, the comparison frequency panel and
population, and the AF difference cutoff. PostGWAS verifies the linked alleles
and uses the complement of a donor's frequency for negative LD before averaging.
For imputed rows, PostGWAS averages the linked variants' per-variant control
counts and total sample sizes, then subtracts controls from total to derive cases.
Review the combined TSV for the estimated AF,
reference AF, and QC status before using the re-harmonised VCF.
[Imputation CLI options](#imputation-cli-options) ·
[Imputation outputs](docs/wiki/modules/imputation.md)

## CLI options and required inputs

Use the [command and option tables](#options-by-command) for individual flags.
Options marked **Required** must have a value in the selected mode. Supply it on
the command line or through the corresponding YAML key where supported.
Explicit CLI values override matching run YAML values. The sample sheet and
study VCF are supplied through the CLI in the Quick Start. Settings that
have no CLI option, such as the PRED-LD allele-frequency method, go in YAML.
See [configuration precedence and export](docs/wiki/core/configuration.md).

### What you need and why

| Workflow | Inputs and why PostGWAS needs them |
| --- | --- |
| Draft a sample sheet | `--input-directory` locates the raw GWAS files whose headers are inspected. `--output` names the draft sample sheet and determines where its review reports are written. |
| Harmonise raw data | `--sample-sheet` identifies the studies and maps their alleles, coordinates, statistics, and sample sizes. The reference root, supplied with `--resource-directory` or `resources.root`, provides the genome, liftover, and allele-frequency resources. `--dataset-id` selects one row. Omit it to process all rows. `--output-directory` overrides the configured destination. |
| Audit harmonisation | The standalone `--validate` command needs the original `--sample-sheet`, the exact `--dataset-id` from that sheet, and an unfiltered merged `--vcf` in the study's original genome build. These inputs let PostGWAS compare original and harmonised records. The `--validate` option on `harmonisation` selects the corresponding VCF automatically. |
| Start a pipeline | `--vcf` supplies the indexed harmonised study. `--modules` selects the analyses in the example below. `--dataset-id` identifies the dataset in output names and `--output-directory` locates the results, logs, and checkpoints. Dataset ID and output directory can also come from `run.dataset_id` and `run.output_directory`. |
| Impute missing statistics | `--imputation-ld-reference` supplies the LD links PRED-LD uses to infer missing statistics. `--genome-build` identifies the LD coordinates and must match the study. `--resource-directory` supplies the resources for re-harmonising and checking the augmented results. Direct `imputation` additionally needs `--pred-ld-input-directory` containing formatted per-chromosome inputs. The pipeline creates those inputs from the VCF. |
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
postgwas pipeline --modules imputation --help
postgwas pipeline --modules finemap --clumping-methods standard --finemap-method susie --help
postgwas config export --pipeline imputation --style full --output imputation.yaml
postgwas config validate --config imputation.yaml
```

### Options by command

Expand the relevant command below. **Required** applies to the mode stated in
the description or accompanying notes. Defaults and the working option set for
a particular install are shown by that command's help. The
[module guides](#analysis-modules) cover input formats, outputs, and additional
examples.

<details>
<summary>Shared run and compute options</summary>

| Option | Purpose |
| --- | --- |
| `-h`, `--help` | Show options and examples for the selected command. |
| `--resume` | Reuse validated checkpoints and continue at the first incomplete step. |
| `--overwrite` | Restart and replace eligible outputs from the previous run. Mutually exclusive with `--resume`. |
| `--threads` | Set the total CPU thread budget. |
| `--memory-gb` | Set the total memory budget in GB. |
| `--seed` | Set the seed for supported randomized analyses. scDRS 1.0.3 uses its own fixed seed. |
| `--hide-screen` | Suppress terminal display while keeping the screen log. |

</details>

#### Study preparation and validation

<details>
<summary><code>postgwas sample_sheet_generator</code></summary>

| Option | Purpose |
| --- | --- |
| `--input-directory` | **Required.** Directory containing summary-statistics files. |
| `--output` | **Required.** CSV sample sheet to create atomically. |
| `--run-config` | Optional harmonisation or full-run YAML overriding header aliases. |
| `--external-eaf-file` | External EAF file used only when its internal mapping is missing. Requires `--external-eaf-column`. Supports {build} and {chromosome}. |
| `--external-eaf-column` | External EAF column used only when its internal mapping is missing. Requires `--external-eaf-file`. |
| `--external-info-file` | External INFO file used only when its internal mapping is missing. Requires `--external-info-column`. Supports {build} and {chromosome}. |
| `--external-info-column` | External INFO column used only when its internal mapping is missing. Requires `--external-info-file`. |

</details>

<details>
<summary><code>postgwas harmonisation</code></summary>

The resource directory is required unless `resources.root` is set. The sample sheet is always supplied with `--sample-sheet`. The harmonisation section above explains the frequency-reference and INFO options.

| Option | Purpose |
| --- | --- |
| `--sample-sheet` | **Required.** CSV or TSV file listing each GWAS dataset and the names of its columns. See examples/configs/harmonisation for templates. |
| `--dataset-id` | Process only this dataset_id from the sample sheet. Without this option, all rows are processed. |
| `--run-config` | Optional YAML file with settings for this run. Command-line values override values in this file. |
| `--resource-directory` | **Required.** Root of the harmonisation reference tree unless `resources.root` is set in run YAML. |
| `--output-directory` | Folder where results, logs, and the resolved configuration will be saved. |
| `--keep_gwas2vcf_intermediate` | Keep the merged raw GWAS-to-VCF adapter VCF and its index after successful final validation. Without this option, that intermediate is deleted. The final GRCh37 and GRCh38 VCFs are always retained. |
| `--exclude-chr-x` | Exclude chromosome X after configured label normalization, before quality checks and study-wide decisions. Excluded rows are counted with their original provenance. X-specific references are not required. |
| `--eaf-replacement-file` | Optional ALT-frequency table used when the orientation reference supports a MAF interpretation for the selected study or external frequency. Accepts {build} and {chromosome}. Supply `--eaf-replacement-column` together. The replacement must pass its own frequency checks. |
| `--eaf-replacement-column` | ALT-frequency column in `--eaf-replacement-file`. Both replacement options must be supplied together. The replacement is never used as comparison evidence. |
| `--orientation-af-source` | Choose the per-chromosome frequency table for allele orientation and study-frequency checks. Choices are ALFA, wgs_ukb, panukb, 1000G, and fingen. |
| `--orientation-af-column` | Population ALT-frequency column in the orientation reference, such as EUR, AFR, or EAS. |
| `--comparison-af-source` | Choose the reference VCF for frequency annotation and QC independently of the orientation panel. Choices are ALFA and 1000G. |
| `--comparison-af-column` | Population ALT-frequency column in the comparison reference, such as EUR, AFR, or EAS. |
| `--validate` | After harmonisation, compare each input dataset with its automatically selected same-build merged VCF. Disabled by default. |
| `--fixed-info` | Explicitly assign one INFO value to every variant only for datasets that provide neither an internal INFO column nor an external INFO file. Must be between 0 and 1. Internal INFO has first priority and external INFO has second priority. The assigned value is logged as user-provided, not measured per variant. |
| `--zero-p-action` | Handle raw P = 0. recover estimates a two-sided P from supplied Z or beta and SE when study agreement supports it, then applies the configured LP ceiling. reject removes the variant. force-cap assigns the ceiling directly and bypasses the agreement gate. Available options: recover, reject, force-cap. |
| `--z-p-tolerance-log10` | Maximum absolute difference between reported and Z-based -log10(P) for a pair to agree. An LP difference of 1 corresponds to a tenfold difference in P. |
| `--zero-p-min-agreement-percent` | Minimum share of valid positive P rows that must agree for recovery. Includes rows with no usable Z in the denominator. Applies to the study and relevant strong-signal band. Enter a value greater than 0 and at most 100. |
| `--raw-p-output-action` | Choose how to write positive P-values in the raw-P compatibility table. floor raises values below the cutoff to that cutoff. preserve writes the canonical decimal value. GWAS-VCF conversion uses the harmonised values. Available options: floor, preserve. |
| `--raw-p-floor` | Minimum raw P written in floor mode. Use a positive probability below one whose half stays in the normal Float64 range. |

</details>

<details>
<summary><code>postgwas --validate</code></summary>

This is the standalone concordance audit. The direct harmonisation audit switch has the same spelling and takes no additional inputs.

| Option | Purpose |
| --- | --- |
| `--sample-sheet` | **Required.** CSV or TSV sample sheet used for harmonisation. |
| `--dataset-id` | **Required.** Dataset row to validate. Matching is exact and case-sensitive. |
| `--vcf` | **Required.** Unfiltered merged GWAS-VCF in the input summary statistics genome build. |
| `--run-config` | Optional YAML configuration controlling concordance tolerances, strand matching, palindromic variants, and failure thresholds. |
| `--output-directory` | Root output folder. |

</details>

<details>
<summary><code>postgwas sumstat_filter</code></summary>

| Option | Purpose |
| --- | --- |
| `--run-config` | YAML file containing filtering settings or a complete PostGWAS run configuration. |
| `--vcf` | **Required.** Harmonised GWAS-VCF file to analyse. |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--minimum-neglog10-p` | Set a P-value cutoff and count variants with P values above it. Enter -log10(P). For example, 6 allows P values up to 0.000001. |
| `--minimum-maf` | Count variants with a study minor allele frequency below this minimum. |
| `--reference-af-column` | Choose the VCF INFO field that supplies the reference allele frequency for comparison with your study. |
| `--maximum-af-difference` | Count variants whose study and reference allele frequencies differ by more than this amount. |
| `--minimum-info` | Count variants with an imputation quality score below this minimum. |
| `--maximum-info` | Count variants with an imputation quality score above this maximum. |
| `--missing-pvalue-action` | With a P-value cutoff set, count variants with missing P values and choose whether they pass or fail that check. Available options: keep, remove. |
| `--missing-af-action` | Count missing allele frequencies and choose whether affected variants pass or fail the MAF or reference comparison check. Available options: keep, remove. |
| `--missing-info-action` | Count missing imputation quality scores and choose whether affected variants pass or fail the score check. Available options: keep, remove. |
| `--include-indels` | Let indels and other non-SNP variants pass if they meet the other rules. |
| `--remove-palindromic` | Count A/T and C/G SNPs that fail because their study allele frequency falls within the bounds below. |
| `--palindromic-af-lower` | Set the inclusive lower frequency bound for `--remove-palindromic`. |
| `--palindromic-af-upper` | Set the inclusive upper frequency bound for `--remove-palindromic`. |
| `--remove-mhc` | Count variants that fail because they fall in the MHC region for your VCF's genome build. |
| `--mhc-chrom` | Override the MHC chromosome for the genome build inferred from the input VCF. Otherwise use mhc_regions. |
| `--mhc-start` | Override the one-based inclusive MHC start for the genome build inferred from the input VCF. Otherwise use mhc_regions. |
| `--mhc-end` | Override the one-based inclusive MHC end for the genome build inferred from the input VCF. Otherwise use mhc_regions. |
| `--write-soft-filter-vcf` | Also retain every input variant in an indexed audit VCF and add configured FILTER IDs for each active removal rule it fails. |

</details>

<details>
<summary><code>postgwas formatter</code></summary>

| Option | Purpose |
| --- | --- |
| `--vcf` | **Required.** Harmonised GWAS-VCF file to analyse. |
| `--format` | One or more downstream inputs to create. Available options: magma, gcta_gene, susie, finemap, pred_ld, ldsc, mixer. Format details: magma MAGMA gcta_gene GCTA COJO / fastBAT / mBAT-combo susie SuSiE-RSS finemap FINEMAP pred_ld PRED-LD ldsc LDSC mixer MiXeR (univariate) If omitted, modules.formatting.formats is read from `--run-config`. |
| `--run-config` | YAML file containing run and module settings. Command-line values override the matching YAML values. |
| `--variant-id-type` | Identifier convention written to every explicitly selected format. Use 'rsid' to extract an rsID from the VCF ID field or 'unique' to construct the configured chromosome-position-REF-ALT identifier. Per-target YAML settings can use different conventions. Available options: rsid, unique. |
| `--duplicate-id-policy` | Action for conflicting duplicate IDs after collapsing exact repeated records and applying supported reference matching (currently LDSC `--merge-alleles`). exclude_all removes every ambiguous record. Error stops. Most_significant, highest_maf, and highest_info retain only a unique best-ranked row. A missing ranking value or tied best rank excludes the whole group. Per-target YAML settings can use different policies. Available options: exclude_all, error, lowest_p, most_significant, highest_maf, highest_info. |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--merge-alleles` | HapMap3 SNP-and-allele table (for example w_hm3.snplist). The direct formatter uses it optionally to select one rsID-and-allele compatible LDSC record. Without it, the selected duplicate-ID policy handles duplicated rsIDs. Heritability workflows require it and reuse the same file during munge_sumstats. |
| `--custom-output` | Relative output filename for the additional custom table. |
| `--id` | Variant ID selected by `--variant-id-type` (required). |
| `--chr` | Chromosome. |
| `--pos` | One-based position. |
| `--ref` | Other/non-effect allele. |
| `--alt` | Effect allele. |
| `--beta` | Effect estimate. |
| `--se` | Standard error. |
| `--z` | Z statistic. |
| `--lp` | Input -log10(P). |
| `--p` | Raw P derived from -log10(P). |
| `--eaf` | Effect-allele frequency. |
| `--maf` | Minor-allele frequency derived as min(EAF, 1-EAF). |
| `--n` | Total sample size. |
| `--neff` | Effective sample size. |
| `--n-case` | Case sample size. |
| `--n-control` | Control sample size. |
| `--info` | Imputation INFO score. |

</details>

<details>
<summary><code>postgwas annot_ldblock</code></summary>

| Option | Purpose |
| --- | --- |
| `--run-config` | YAML file containing LD-annotation settings or a complete PostGWAS run configuration. |
| `--vcf` | **Required.** Harmonised GWAS-VCF file to analyse. |
| `--ld-block-populations` | Populations to annotate (e.g., EUR AFR). One exactly named BED file is required for each selected population. Available options: EUR, AFR, EAS, SAS, AMR. |
| `--ld-region-dir` | **Required.** Directory of BED files with build- and population-matched LD-block coordinates. Each file is named `&lt;BUILD&gt;_&lt;POPULATION&gt;_ldetect.bed.gz`. See the [BED format and reference contract](docs/wiki/modules/ld-annotation.md). |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |

</details>

<details>
<summary><code>postgwas imputation</code></summary>

The signed donor-frequency method is set with `modules.imputation.allele_frequency.method` in YAML. See the [imputation example](#impute-missing-summary-statistics) for the reference frequency and allele-ID requirements.

| Option | Purpose |
| --- | --- |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--population` | Population represented by the reference data. Available options: EUR, AFR, EAS, SAS, AMR. |
| `--imputation-engine` | Choose the configured imputation tool. Available options: pred_ld. |
| `--imputation-ld-reference` | **Required.** Directory containing the LD reference panel for PRED-LD. Ensure that the genome build of the LD reference matches the genome version of your summary statistics (e.g., both GRCh38). |
| `--imputation-r2-threshold` | LD r² tagging threshold. |
| `--imputation-minimum-maf` | Minor allele frequency threshold. |
| `--ref` | Reference panel name label. Available options: TOP_LD. |
| `--correlation-method` | Correlation method used in QC/post-processing. Available options: pearson, spearman. |
| `--resource-directory` | **Required.** PostGWAS resource directory. |
| `--genome-build` | **Required.** Genome build explicitly declared for the PRED-LD reference. It must match the harmonised GWAS-VCF. Available options: GRCh37, GRCh38. |
| `--pred-ld-input-directory` | **Required.** Directory containing per-chromosome formatted summary stats in PRED-LD compatible format (generated by postgwas formatter). |
| `--run-config` | YAML file containing imputation or full-run settings. Explicit command-line values override matching YAML values. |

</details>

#### Association, locus and trait analysis

<details>
<summary><code>postgwas ld_clump</code></summary>

Region clumping uses LD-block annotations already present in the direct input VCF. Standard clumping needs `--ld-folder` for LD partners and boundaries. COJO selection needs `--cojo-reference-prefix` for genotype-based LD.

| Option | Purpose |
| --- | --- |
| `--run-config` | YAML file containing LD-clumping settings or a complete PostGWAS run configuration. |
| `--tabix` | Full path or command name for tabix. |
| `--vcf` | **Required.** Harmonised GWAS-VCF file to analyse. |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--genome-build` | Genome build used by the input VCF and all reference files. Do not mix resources from different builds. Available options: GRCh37, GRCh38. |
| `--population` | Population represented by the reference data. Available options: EUR, AFR, EAS, SAS, AMR. |
| `--cojo-reference-prefix` | **Required** when cojo-slct is selected. Prefix shared by the ancestry-matched PLINK BED, BIM, and FAM LD-reference files. |
| `--cojo-minimum-reference-overlap` | Minimum fraction of GCTA .ma variants that must be usable with the BIM: both SNP ID and complete allele pair must match. |
| `--cojo-p` | Genome-wide significance threshold used by cojo-slct. |
| `--cojo-window-kb` | LD-window distance beyond which GCTA assumes complete linkage equilibrium. This is not a genomic locus boundary. |
| `--cojo-collinear` | Multiple-regression R-squared collinearity cutoff. |
| `--cojo-diff-freq` | Maximum A1-frequency difference between GWAS and LD reference. |
| `--cojo-maf` | Minimum MAF retained from the LD reference. |
| `--cojo-gc` | Enable GCTA genomic control for summary-statistic p-values. Omit this flag to leave genomic control disabled. |
| `--cojo-gc-lambda` | Explicit genomic-inflation factor. Supplying it enables `--cojo-gc`. |
| `--cojo-chromosome` | Numeric chromosome code from 1 through 100 passed to GCTA `--chr`. |
| `--gcta` | GCTA executable path or command name. |
| `--clumping-methods` | Analyses to run: region selects one association per annotated LD block. Standard performs two-stage r² clumping against the tabix LD reference. Cojo-slct runs GCTA stepwise selection and groups the selected signals into physical loci. Available options: region, standard, cojo-slct. |
| `--lead-p` | P-value threshold for lead SNPs. |
| `--candidate-p` | Maximum P-value for GWAS variants included as candidate SNPs. |
| `--remove-mhc`, `--no-remove-mhc` | Exclude the build-specific MHC interval before each selected analysis. |
| `--ld-folder` | **Required** when standard clumping is selected: directory containing the configured LD manifest, variant inventories, and orientation-specific tabix-indexed files. |
| `--r2-clump` | Minimum r² for defining independent significant SNPs. |
| `--r2-lead` | Minimum r² for the second clumping step that defines lead SNPs. |
| `--ld-window-kb` | Maximum distance from an index SNP for assigning LD partners. |
| `--merge-dist` | Maximum distance between independent-significant-SNP LD blocks that are merged into one genomic locus. |
| `--missing-index-action` | Action when a significant index SNP is absent from, allele-incompatible with, or below the configured MAF threshold of the LD-reference inventory. warning_skip excludes and audits the index. Error stops the analysis. A verified index without LD pairs is always retained as self-only. Available options: error, warning_skip. |
| `--missing-chromosome-action` | Action when a chromosome containing significant variants has no required LD, reverse-index, inventory, or tabix resource. warning skips that chromosome and records the excluded variant count. Error stops the analysis. Available options: error, warning. |
| `--cojo-merge-dist` | Maximum consecutive distance between GCTA-selected signals grouped into one physical locus after model fitting. |

</details>

<details>
<summary><code>postgwas finemap</code></summary>

Supply the locus table and a compatible genotype LD reference for the selected method. SuSiE-RSS uses `--susie-input-file` to read formatted summary statistics. FINEMAP uses `--finemap-in-files` for its input manifest. Supply the input for the selected engine.

| Option | Purpose |
| --- | --- |
| `--finemap-skip-mhc` | Skip the configured extended MHC region. |
| `--finemap-include-mhc` | Include loci in the configured extended MHC region for this run. |
| `--sss` | Fine-mapping with shotgun stochastic search. Use either `--sss` or `--cond`, not both. |
| `--cond` | Fine-mapping with stepwise conditional search. Use either `--sss` or `--cond`, not both. |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--finemap-method` | Fine-mapping method to use. Available options: susie, finemap. |
| `--locus-file` | **Required.** Path to a predefined locus file. - If locus_type is 'range': Must contain CHR, START, END, LP columns. Use `--window-kb` 0 to preserve START/END as the exact fine-mapping boundaries. - If locus_type is 'point': Must contain CHR, POS, LP columns. |
| `--locus-type` | Choose `range` to use the START and END columns or `point` to centre the window on the POS column. |
| `--window-kb` | Flank in kilobases. In `point` mode it extends on both sides of POS. In `range` mode it extends both boundaries. Set it to zero to keep the supplied START and END coordinates. |
| `--lp-threshold` | Minus log10(P) threshold used to include a locus for fine-mapping. The locus file must contain an LP column representing −log10(P) values. |
| `--minimum-memory-per-worker-gb` | Minimum RAM (in GB) reserved per worker when running fine-mapping in parallel. Used for auto-detecting optimal worker count. |
| `--maximum-variants-per-locus` | Maximum harmonized variants permitted in one primary or joint fine-mapping locus before dense LD construction. Increase only when sufficient memory is available. |
| `--finemap-mhc-chromosome` | Chromosome containing the MHC region. |
| `--finemap-mhc-start` | Start coordinate for the MHC region. |
| `--finemap-mhc-end` | End coordinate for the MHC region. |
| `--genome-build` | Genome build used by locus coordinates, summary statistics, and LD. Available options: GRCh37, GRCh38. |
| `--finemap-ld-reference` | **Required.** Prefix of the PLINK LD reference panel (e.g., 1000G EUR). Should correspond to files: PREFIX.bed, PREFIX.bim, PREFIX.fam. |
| `--susie-input-file` | **Required** for SuSiE-RSS. Formatter-produced summary-statistics table. |
| `--L` | Maximum number of SuSiE credible sets per locus. Increasing this may increase runtime and memory usage. |
| `--minimum-purity` | Minimum absolute within-set correlation required for a SuSiE credible set. |
| `--ld-timeout-seconds` | Maximum time (in seconds) allowed for PLINK LD-matrix computation per locus. Execution aborts for loci exceeding this limit. |
| `--susie-timeout-seconds` | Maximum time (in seconds) allowed for SuSiE model fitting per locus. Loci exceeding the limit are skipped with a warning. |
| `--susie-main-max-iter` | Maximum iterations for the primary SuSiE fit. |
| `--susie-recovery-max-iter` | Maximum iterations for a recovery fit. |
| `--susie-repaired-max-iter` | Maximum iterations for a fit using repaired and revalidated LD. |
| `--susie-reduced-l-max` | Maximum causal components used by reduced-L recovery. |
| `--susie-ld-eigenvalue-tolerance` | Negative-eigenvalue tolerance used to classify LD as non-PSD. |
| `--susie-ld-mismatch-warning-threshold` | SuSiE-RSS LD/z mismatch lambda that produces a warning. |
| `--susie-ld-mismatch-failure-threshold` | SuSiE-RSS LD/z mismatch lambda that invalidates a locus. |
| `--susie-ld-repair-maximum-change` | Largest absolute correlation change permitted during LD repair. |
| `--susie-plink-timeout-seconds` | Hard timeout for each PLINK subprocess invoked by the R worker. |
| `--susie-memory-used-threshold-percent` | System memory-use percentage that activates the R memory throttle. |
| `--susie-memory-maximum-wait-seconds` | Maximum time an R worker waits for memory pressure to subside. |
| `--ldstore-timeout-seconds` | Maximum total runtime for LDstore processing within one locus. |
| `--finemap-timeout-seconds` | Maximum FINEMAP model-fitting runtime for one locus. |
| `--finemap-termination-grace-seconds` | Grace period after timeout before the external process tree is force-killed. |
| `--n-iter` | Maximum number of SSS iterations. |
| `--n-conv-sss` | Consecutive iterations for which added posterior mass must stay below `--prob-conv-sss-tol`. |
| `--prob-conv-sss-tol` | Added-posterior-mass tolerance used to terminate SSS. |
| `--n-configs-top` | Number of top causal configurations to save. |
| `--n-causal-snps` | Maximum, rather than exact, number of causal SNPs per locus. |
| `--prior-k`, `--no-prior-k` | Use prior probabilities for the number of causal SNPs from FINEMAP K files. This requires K-file input support. |
| `--prior-std` | Prior standard deviation for causal effect sizes. |
| `--corr-config` | Set a causal configuration's posterior probability to zero when it contains a SNP pair with absolute correlation above this threshold. |
| `--force-n-samples`, `--no-force-n-samples` | Allow BCOR LD and GWAS sample sizes to differ. |
| `--pvalue-snps` | Marginal p-value threshold for including SNPs. |
| `--cond-pvalue` | Significance threshold for conditional search. |
| `--prob-cred-set` | Posterior coverage target for each credible set. |
| `--std-effects`, `--no-std-effects` | Print posterior effect-size means and standard deviations for standardized dosages. |
| `--finemap-in-files` | **Required** for FINEMAP. Manifest produced by the formatter with FINEMAP output selected. |
| `--plink` | Full path or command name for the PLINK executable used for LD. |
| `--run-config` | YAML file containing fine-mapping settings. Explicit command-line values override matching YAML values. |

</details>

<details>
<summary><code>postgwas gcta_cojo</code></summary>

Provide a matched genotype reference and its build and population. Conditional analysis needs `--condition-snps` to specify which SNPs to condition on. Joint analysis needs `--joint-snps` to specify the joint model. Stepwise selection estimates the signals from the input association statistics.

| Option | Purpose |
| --- | --- |
| `--dataset-id` | Short, unique name used in output filenames. |
| `--output-directory` | Folder where PostGWAS saves COJO results, metadata, and logs. |
| `--cojo-file` | **Required.** Existing GCTA summary-statistics .ma file with columns SNP, A1, A2, freq, b, se, p, and N. |
| `--cojo-reference-prefix` | **Required.** Prefix shared by the ancestry-matched PLINK BED, BIM, and FAM LD-reference files. |
| `--condition-snps` | **Required** for cond mode. Known SNPs to adjust for, with one BIM SNP ID per line. GCTA tests the other included SNPs conditional on these variants. Supplying this option selects cond mode when `--cojo-mode` is omitted. Any explicit mode must be cond. |
| `--joint-snps` | **Required** for joint mode. SNPs whose effects are estimated together in one multiple-SNP model, with one BIM SNP ID per line. Supplying this option selects joint mode when `--cojo-mode` is omitted. Any explicit mode must be joint. |
| `--cojo-extract` | Only test or select SNPs listed in this file, with one BIM SNP ID per line. GCTA still reads the full .ma file. In cond mode, the list must also contain every conditioning SNP. It cannot be combined with joint mode because `--joint-snps` defines that mode's GCTA `--extract` list. |
| `--cojo-exclude` | Do not test or select SNPs listed in this file, with one BIM SNP ID per line. |
| `--genome-build` | **Required.** Shared genome build of the GWAS summary statistics and PLINK LD reference. Available options: GRCh37, GRCh38. |
| `--cojo-reference-population` | **Required.** Population represented by the LD reference. Ancestry is never inferred. Available options: EUR, AFR, EAS, SAS, AMR. |
| `--cojo-minimum-reference-overlap` | Minimum fraction of GCTA .ma variants that must be usable with the BIM: both SNP ID and complete allele pair must match. |
| `--cojo-mode` | Analysis mode: stepwise selection, fixed-count top SNPs, joint estimation, or conditional association. Available options: slct, top_snps, joint, cond. |
| `--cojo-top-snps` | Maximum number of independent signals requested from GCTA. Fewer can be returned after eligibility and collinearity checks. Supplying this option selects top_snps mode when `--cojo-mode` is omitted. |
| `--cojo-p` | Genome-wide significance threshold used by cojo-slct. |
| `--cojo-window-kb` | LD-window distance beyond which GCTA assumes complete linkage equilibrium. This is not a genomic locus boundary. |
| `--cojo-collinear` | Multiple-regression R-squared collinearity cutoff. |
| `--cojo-diff-freq` | Maximum A1-frequency difference between GWAS and LD reference. |
| `--cojo-maf` | Minimum MAF retained from the LD reference. |
| `--cojo-gc` | Enable GCTA genomic control for summary-statistic p-values. Omit this flag to leave genomic control disabled. |
| `--cojo-gc-lambda` | Explicit genomic-inflation factor. Supplying it enables `--cojo-gc`. |
| `--cojo-chromosome` | Numeric chromosome code from 1 through 100 passed to GCTA `--chr`. |
| `--gcta` | GCTA executable path or command name. |
| `--cojo-top-results` | Number of lowest COJO P-value findings displayed at completion (pJ for slct/top_snps/joint. PC for cond). |
| `--cojo-finding-threshold` | COJO P-value threshold used only for the terminal findings summary. It does not change GCTA model fitting. |
| `--cojo-p-value-digits` | Significant digits used for p-values in the terminal summary. |
| `--run-config` | YAML settings. Explicit CLI values override matching keys. |
| `--dry-run` | Validate existing COJO inputs and record the command without running GCTA. |

</details>

<details>
<summary><code>postgwas gcta_gene</code></summary>

All methods need association statistics and a matched LD reference. Gene-based fastBAT, mBAT-combo, and GMT conversion need gene locations. Fixed-segment fastBAT uses genomic segments. For a custom SNP-set analysis, supply exactly one of `--fastbat-set-list` and `--gmt`. GMT conversion also needs `--gene-list`.

| Option | Purpose |
| --- | --- |
| `--dataset-id` | Short, unique name used in output filenames. |
| `--output-directory` | Folder where PostGWAS saves results and logs. |
| `--gcta-input-file` | **Required.** Formatter-created GCTA summary-statistics input for the selected method. |
| `--fastbat-set-list` | Optional prepared custom fastBAT set file containing a set ID, SNP IDs, and END. Use this or `--gmt`, not both. |
| `--gmt` | Optional GMT pathway file converted to a fastBAT set list using `--gene-list` and the reference BIM. Mutually exclusive with `--fastbat-set-list`. |
| `--gcta-reference-prefix` | **Required.** LD-reference prefix with configured companion files: .bed, .bim, .fam. |
| `--gene-list` | **Required** for gene-based tests and GMT conversion. Gene coordinates assign SNPs to genes. |
| `--genome-build` | **Required.** Shared genome build of the harmonised GWAS, PLINK LD reference, and gene list when used. All coordinate-bearing inputs must match. Available options: GRCh37, GRCh38. |
| `--gcta-reference-population` | **Required.** Population represented by the LD reference. No ancestry is inferred. Available options: EUR, AFR, EAS, SAS, AMR. |
| `--method` | Choose the tested unit and GCTA procedure: fastbat_gene: Test SNPs assigned to each gene and its configured window with LD-aware fastBAT. fastbat_segment: Test consecutive fixed-size genomic segments with LD-aware fastBAT. fastbat_set: Test custom SNP sets supplied through `--fastbat-set-list` or converted from `--gmt` pathways. mbat_combo: Test each gene by combining signed mBAT and unsigned fastBAT evidence. Available options: fastbat_gene, fastbat_segment, fastbat_set, mbat_combo. |
| `--gene-window-kb` | Window added to both sides of each gene boundary. |
| `--fastbat-segment-size-kb` | Fixed segment size. |
| `--gcta-reference-maf-min` | Minimum MAF retained from the LD reference. |
| `--fastbat-ld-cutoff` | LD r-squared pruning cutoff used by fastBAT. |
| `--mbat-svd-gamma` | Minimum LD variance retained by mBAT principal components. |
| `--frequency-difference-max` | Maximum A1-frequency difference between GWAS and LD reference. |
| `--print-component-p-values`, `--no-print-component-p-values` | Include mBAT and fastBAT component p-values. |
| `--write-snpset`, `--no-write-snpset` | Write the SNP sets included in the selected fastBAT or mBAT analysis. |
| `--mhc-policy` | MHC handling: include keeps all MHC SNPs and coordinate-defined genes. Exclude_snps removes MHC SNPs before testing. Exclude_genes removes overlapping genes from gene tests and GMT-derived pathway sets. Exclude_both applies both exclusions. Gene-only exclusion is unavailable for fixed segments and prepared SNP-set files because they contain no gene identities. Available options: include, exclude_snps, exclude_genes, exclude_both. |
| `--mhc-chrom` | Override the MHC chromosome. Supply all three MHC override options together. When omitted, use resources.genomes.&lt;BUILD&gt;.regions.mhc. |
| `--mhc-start` | Override the one-based inclusive MHC start position. Supply all three MHC override options together. When omitted, use resources.genomes.&lt;BUILD&gt;.regions.mhc. |
| `--mhc-end` | Override the one-based inclusive MHC end position. Supply all three MHC override options together. When omitted, use resources.genomes.&lt;BUILD&gt;.regions.mhc. |
| `--exclude-chromosomes` | Chromosomes excluded from LD-reference variants, gene tests, and GMT-derived pathway sets. X is retained unless explicitly listed. |
| `--gcta-chromosome-label-policy` | How PLINK-reference and gene-coordinate chromosome labels are normalized before compatibility checks. Available options: exact, strip_chr_prefix. |
| `--gcta-allow-strand-complement`, `--no-gcta-allow-strand-complement` | Allow complementary single-nucleotide allele pairs when only direct ID matching is available. |
| `--gmt-chromosome-label-policy` | How GMT conversion reconciles gene-list and BIM chromosome labels. Available options: exact, strip_chr_prefix. |
| `--gmt-duplicate-gene-policy` | How repeated gene symbols within a GMT pathway are handled. Available options: error, deduplicate. |
| `--gmt-unmapped-gene-policy` | Whether GMT genes absent from the coordinate file fail or are reported. Available options: error, report. |
| `--minimum-gene-id-overlap` | Minimum fraction of gene-coordinate identifiers that must occur exactly among the unique GMT genes. GMT-side mappability is reported but is not thresholded. |
| `--gmt-empty-pathway-policy` | Whether pathways with no usable variants after BIM/GWAS intersection fail or are omitted. Available options: error, omit. |
| `--fastbat-oversized-set-policy` | How sets above the configured GCTA limit of 20000 variants are handled. Available options: error, omit. |
| `--gcta-top-results` | Number of lowest-p-value associations shown in the terminal summary. |
| `--gcta-nominal-alpha` | Nominal p-value threshold reported for individual associations. |
| `--gcta-reporting-alpha` | Family-wise alpha used only to report the Bonferroni threshold. Results are never filtered by this value. |
| `--gcta-fdr-alpha` | Benjamini-Hochberg false-discovery-rate threshold. |
| `--gcta-p-value-digits` | Significant digits used to display association p-values. |
| `--run-config` | YAML settings. Explicit command-line values override matching keys. |
| `--dry-run` | Validate inputs and record the exact command without running analysis. |

</details>

<details>
<summary><code>postgwas heritability</code></summary>

| Option | Purpose |
| --- | --- |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--ldsc-input` | **Required.** Formatter-created summary-statistics table consumed by direct LDSC analysis. |
| `--run-config` | YAML file containing LDSC or full-run settings. Explicit command-line values override matching YAML values. |
| `--merge-alleles` | **Required.** HapMap3 SNP-and-allele table (for example w_hm3.snplist) used to retain allele-compatible variants and passed to munge_sumstats. |
| `--ref-ld-chr` | **Required.** Directory containing chromosome-split reference LD scores. |
| `--w-ld-chr` | **Required.** Directory containing chromosome-split LDSC regression weights. This is often the same directory as `--ref-ld-chr`. |
| `--ldsc-population` | Population represented by the supplied LDSC reference files. Available options: EUR, AFR, EAS, SAS, AMR. |
| `--ldsc-genome-build` | Declared genome build of the supplied LDSC reference release. Available options: GRCh37, GRCh38. |
| `--ldsc-executable` | CBIIT ldsc.py executable path or command name. |
| `--munge-sumstats-executable` | CBIIT munge_sumstats.py executable path or command name. |
| `--samp-prev` | Sample prevalence for liability-scale h². Direct mode requires it from `--samp-prev` or YAML together with population prevalence. PostGWAS does not calculate or infer it. |
| `--pop-prev` | Population prevalence for liability-scale h². Direct mode also requires sample prevalence from `--samp-prev` or YAML. Omit population prevalence to run observed-scale h² only. |
| `--intercept-h2` | Constrain the single-trait LDSC intercept to this value. |
| `--two-step` | Two-step estimator chi-square cutoff. When unset, LDSC applies its data-dependent single-annotation behaviour. |
| `--chisq-max` | Maximum chi-square statistic retained by LDSC. |
| `--n-blocks` | Number of block-jackknife blocks. |
| `--not-M-5-50` | Use .l2.M files instead of .l2.M_5_50 files, matching the original LDSC flag. This switch is not used by default. |
| `--print-cov`, `--no-print-cov` | Write the covariance matrix of LDSC estimates. |
| `--print-delete-vals`, `--no-print-delete-vals` | Write block-jackknife delete values. |
| `--info-min`, `--ldsc-minimum-info` | Minimum INFO score during munge_sumstats. |
| `--maf-min`, `--ldsc-minimum-maf` | Minimum MAF during munge_sumstats. |
| `--n-min` | Minimum per-variant sample size. When unset, upstream LDSC uses the 90th percentile divided by 1.5. |
| `--chunksize` | Rows read per munge_sumstats chunk. |
| `--keep-maf`, `--no-keep-maf` | Retain the frequency column in munged statistics. |

</details>

<details>
<summary><code>postgwas mixer</code></summary>

Supply the reference BIM pattern for all analyses. Univariate fitting also needs its SNP extraction inputs. GSA needs the corresponding LD annotations and baseline, model, and test gene-set definitions. See the [MiXeR guide](docs/wiki/modules/mixer.md) for native and container modes and the LD inputs each uses.

| Option | Purpose |
| --- | --- |
| `--genome-build` | Genome build used by the input VCF and all reference files. Do not mix resources from different builds. Available options: GRCh37, GRCh38. |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--mixer-input-file` | **Required.** MiXeR input created by postgwas formatter. Configured filename pattern: {dataset_id}_mixer.sumstats.gz. |
| `--bim-file-pattern` | **Required** for every MiXeR analysis. Per-chromosome BIM path containing @, for example reference/chr@.bim. |
| `--ld-file-pattern` | Per-chromosome MiXeR LD path containing @, for example reference/chr@.ld. |
| `--mixer-fit-extract-file-pattern` | **Required** for univariate/all. MiXeR random, MAF/LD-pruned SNP-list pattern containing @ as the replicate index, for example reference/pruned.rep@.snps. PostGWAS applies each list to fit1 only and evaluates test1 on the full reference-compatible SNP set. |
| `--gsa-annotation-file-pattern` | **Required** for gsa/all. Per-chromosome SNP annotation path containing @. |
| `--gsa-loadlib-file-pattern` | Optional precomputed GSA load-library path containing @. When omitted, GSA-MiXeR uses `--ld-file-pattern`. |
| `--gsa-baseline-go-file` | **Required** for gsa/all. GSA-MiXeR baseline annotation table. |
| `--gsa-model-go-file` | **Required** for gsa/all. GSA-MiXeR full-model gene annotation table. |
| `--gsa-test-go-file` | **Required** for gsa/all. GSA-MiXeR gene-set test annotation table. |
| `--analysis` | Single-trait analysis to run: architecture only (univariate), gene-set enrichment only (gsa), or both (all). Available options: univariate, gsa, all. |
| `--mixer-backend` | How MiXeR is started. 'auto' uses a local installation when available, otherwise the configured GSA-MiXeR container. Available options: auto, native, docker. |
| `--mixer` | Path to the official mixer.py script. |
| `--mixer-figures` | Path to mixer_figures.py, required to combine replicated univariate results and generate official diagnostics. |
| `--mixer-container-image` | GSA-MiXeR container image. |
| `--mixer-container-runtime` | Container command. |
| `--mixer-container-platform` | Container platform. |
| `--run-config` | YAML settings for MiXeR, references, software paths, and execution. |
| `--dry-run` | Validate argument structure and log commands without executing MiXeR. |

</details>

<details>
<summary><code>postgwas manhattan</code></summary>

| Option | Purpose |
| --- | --- |
| `--pdf` | Output PDF file (e.g., result.pdf). |
| `--png` | Output PNG file (e.g., result.png). |
| `--vcf` | **Required.** Harmonised GWAS-VCF file to analyse. |
| `--genome-build` | Optional assertion of the build declared by the VCF header. If omitted, the validated VCF declaration supplies the build. Available options: GRCh37, GRCh38. |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--pheno` | Phenotype name to extract from GWAS-VCF file. |
| `--allelic-shift` | Input VCF contains allelic-shift annotation. |
| `--csq` | Flag coding variants from CSQ annotation in red. |
| `--nauto` | Number of autosomes. |
| `--min-af` | Minimum allele frequency filter. |
| `--min-lp` | Minimum −log10(P) threshold. |
| `--loglog-pval` | −log10(P) threshold for switching to log-log scale. |
| `--cyto-ratio` | Plot-height to cytoband-height ratio. |
| `--max-height` | Maximum raw -log10(P), before the log-log display transformation. |
| `--spacing` | Spacing between chromosomes. |
| `--width` | Plot width in inches. |
| `--height` | Plot height in inches. |
| `--fontsize` | Font size. |

</details>

#### Gene and cell-type analysis

<details>
<summary><code>postgwas magma</code></summary>

Gene-set analysis also requires the set definition because it tests specified groups of genes. See [MAGMA analysis modes](docs/wiki/modules/magma.md) for gene-only, pathway, and combined runs.

| Option | Purpose |
| --- | --- |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--snp-location-file` | **Required.** Formatter-created SNP location table consumed by direct MAGMA analysis. |
| `--p-value-file` | **Required.** Formatter-created SNP, raw p-value and per-variant sample-size table. The SNP identifiers must correspond to `--snp-location-file`. |
| `--magma-ld-reference` | **Required.** LD-reference prefix with configured companion files: .bed, .bim, .fam. |
| `--gene-location-file` | **Required.** MAGMA gene-location file used to map reference SNPs to genes. |
| `--gene-set-file` | Optional standard GMT or native MAGMA set-annotation file for competitive gene-set analysis. |
| `--magma-positional-gene-id-type` | Identifier system stored in column 1 of the positional MAGMA gene-location file. Available options: entrez, ensembl, symbol, mixed. |
| `--magma-positional-source-name` | Name of the source that supplied the positional gene-location file. |
| `--magma-positional-source-version` | Version of the positional gene-location source. |
| `--magma-positional-source-url` | Provenance URL for the positional gene-location source. |
| `--magma-positional-context` | Gene or tissue context represented by the positional gene-location file. |
| `--magma-mapping` | One or more mapping definitions from modules.magma.mapping.definitions. Each is analysed as a separate hypothesis family. The generated functional-resource YAML lists every available tissue and cell context. |
| `--primary-magma-mapping` | Mapping designated as the primary MAGMA result. Use positional, eMAGMA, H-MAGMA, or nMAGMA rather than chromMAGMA when subsequent analyses require ordinary MAGMA gene units. |
| `--window-upstream` | Kilobases added upstream of each gene. |
| `--window-downstream` | Kilobases added downstream of each gene. |
| `--gene-model` | MAGMA model supported with SNP p-value input, for example snp-wise=mean, snp-wise=top or multi=snp-wise. |
| `--sample-size-column` | Per-variant total-sample-size column in the p-value table. |
| `--minimum-snp-overlap` | Minimum fraction of unique formatter variants that must have exact BIM field-2 matches when `--resolve-variants-to-reference` is enabled. |
| `--minimum-gene-id-overlap` | Minimum gene-ID overlap required between tested MAGMA units and a gene-set file unless a mapping definition supplies its own validated floor. |
| `--gene-set-identifier-mismatch` | Action when gene-set identifiers are incompatible with the selected gene mapping: skip preserves gene-association analysis and omits competitive pathway analysis. Error stops the complete MAGMA run. Available options: skip, error. |
| `--alternate-gene-id-duplicate-policy` | Handling when gene-location column 6 is selected for positional MAGMA but one alternate identifier labels multiple intervals: longest_interval retains the longest interval and error stops pathway-compatible reference preparation. Available options: longest_interval, error. |
| `--gene-location-alternate-id-type` | Identifier system stored in the optional alternate gene-location column and used by a derived positional MAGMA reference when it matches the pathway file. Available options: entrez, ensembl, symbol, mixed. |
| `--duplicate-policy` | Handling for repeated SNP IDs after optional LD-reference filtering: err stops, lowest_p retains one row with the lowest valid p-value, and remove excludes every row in each duplicated-ID group. Available options: err, lowest_p, remove. |
| `--resolve-variants-to-reference`, `--no-resolve-variants-to-reference` | Compare formatter-created variant IDs with the configured BIM variant-ID field and retain only exact identifier matches. When disabled, use the formatter files directly without reference filtering. |
| `--magma-memory-per-worker-gb` | Memory budget assigned to each concurrent MAGMA gene-association worker. PostGWAS limits the worker count using this value and the total `--memory-gb` budget. It does not impose a memory limit on MAGMA. |
| `--run-config` | YAML settings. Explicit command-line values override matching keys. |
| `--mhc-policy` | MHC handling: include keeps all MHC SNPs and genes. Exclude_snps removes MHC SNPs before annotation and gene testing. Exclude_genes removes overlapping annotated units from gene and competitive gene-set analysis. Exclude_both applies both exclusions. Available options: include, exclude_snps, exclude_genes, exclude_both. |
| `--mhc-chrom` | Override the MHC chromosome. Supply all three MHC override options together. |
| `--mhc-start` | Override the one-based inclusive MHC start position. Supply all three MHC override options together. |
| `--mhc-end` | Override the one-based inclusive MHC end position. Supply all three MHC override options together. |
| `--exclude-chromosomes` | Chromosomes excluded from SNP, gene, and competitive gene-set analysis. X is retained unless explicitly listed. |

</details>

<details>
<summary><code>postgwas magmacovar</code></summary>

| Option | Purpose |
| --- | --- |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--covariates` | **Required.** Gene-level covariate table with a header, gene IDs in column one, numeric property columns, and missing values encoded as NA. |
| `--covariate-model` | Choose how MAGMA tests the properties in the covariate table. Accepted modifiers: analyse, correct, condition, condition-hide, condition-residualize, joint, joint-pairs. Omit this option to test every property separately. |
| `--covariate-direction` | Testing direction passed through MAGMA's direction-covar model modifier. Greater and smaller are one-sided tests. Two-sided is MAGMA's default for any gene property. The original FLAMES README relies on that default, while tissue-specific analysis uses greater. Available options: two-sided, greater, smaller. |
| `--minimum-genes` | Minimum overlapping genes required before execution and in every published COVAR result. |
| `--covariate-missing-values` | How MAGMA handles NA values after a property passes max-miss. Drop excludes genes having any NA in the loaded table. Median and mean replace each NA using that property's observed values. Available options: drop, median, mean. |
| `--covariate-max-miss` | Largest permitted missing fraction for every property. Values must be between 0 and MAGMA's maximum 0.2. Equality is accepted. |
| `--covariate-missing-genes` | How MAGMA handles eligible .genes.raw genes absent from the covariate table. Drop excludes them. Fill counts them as missing for every property before applying max-miss. Available options: drop, fill. |
| `--magma-gene-results-file` | **Required.** MAGMA .genes.raw file produced by a completed gene-association run. |
| `--run-config` | YAML settings. Explicit command-line values override matching keys. |

</details>

<details>
<summary><code>postgwas single_cell</code></summary>

MAGMA cell typing needs gene results and the cell-type expression covariate matrix. Direct scDRS needs an H5AD atlas and native gene sets, or MAGMA inputs if constructing the gene set from those results. LDSC cell typing needs formatted summary statistics, an LDCTS file, baseline LD scores, and regression weights.

| Option | Purpose |
| --- | --- |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--magma-gene-results-file` | **Required.** MAGMA .genes.raw file produced by a completed gene-association run. |
| `--tools` | One or more single-cell integration tools to run. Available options: magma_celltype, scdrs, ldsc_celltype. |
| `--single-cell-covariates` | **Required.** Whitespace-delimited MAGMA gene-covariate matrix with gene IDs in column one, one average-expression column, and one or more cell-type columns. |
| `--average-property` | Exact covariate column containing expression averaged across cell types. |
| `--cell-type-correction` | Corrections applied across all tested cell types in this dataset. Available options: bonferroni, sidak, holm, fdr_bh. |
| `--primary-cell-type-correction` | Primary adjusted-p method recorded for downstream reporting. Available options: bonferroni, sidak, holm, fdr_bh. |
| `--cell-type-significance-threshold` | Adjusted-p reporting threshold. It does not filter result rows. |
| `--scdrs-h5ad-file` | AnnData H5AD file whose adata.X matrix contains the expression values declared by `--scdrs-matrix-state`. |
| `--scdrs-gene-set-file` | Native scDRS two-column TRAIT/GENESET .gs file. |
| `--scdrs-magma-gene-results-file` | Headered MAGMA gene result containing configured gene IDs and ZSTAT values. Used when `--scdrs-gene-set-source` magma is selected. |
| `--scdrs-gene-id-map` | Pinned one-to-one identifier crosswalk from MAGMA genes to the identifiers in adata.var_names. |
| `--scdrs-covariate-file` | Optional tab-delimited numeric scDRS covariates keyed by exact adata.obs_names and containing the configured constant column. |
| `--scdrs` | scDRS executable path or command name. |
| `--scdrs-h5ad-species` | Species of identifiers in the H5AD file. Available options: human, hsapiens, mouse, mmusculus. |
| `--scdrs-gene-set-source` | Use an exact .gs file or construct it from MAGMA Z statistics. Available options: file, magma. |
| `--scdrs-source-gene-id-type` | Declared MAGMA gene-identifier namespace. |
| `--scdrs-target-gene-id-type` | Declared adata.var_names identifier namespace. |
| `--scdrs-gene-set-species` | Species of identifiers in the scDRS gene sets. Available options: human, hsapiens, mouse, mmusculus. |
| `--scdrs-matrix-state` | Declared state of adata.X. Raw counts are normalized by scDRS. Available options: raw_counts, normalized_log1p. |
| `--scdrs-group-analysis` | One or more categorical adata.obs columns for group analysis. |
| `--scdrs-correlation-analysis` | One or more numeric adata.obs columns for correlation analysis. |
| `--scdrs-gene-analysis`, `--no-scdrs-gene-analysis` | Correlate gene expression with scDRS disease scores. |
| `--scdrs-control-gene-sets` | Number of matched control gene sets used by scDRS. |
| `--ldsc-celltype-sumstats-file` | Pre-munged LDSC .sumstats.gz consumed by direct cell-type analysis. |
| `--ldsc-celltype-ldcts-file` | Two-column .ldcts manifest: cell-type label and comma-delimited tested/control LD-score prefixes. |
| `--ldsc-celltype-baseline-prefix` | One or more chromosome-aware baseline-model LD-score prefixes. |
| `--ldsc-celltype-weights-prefix` | Chromosome-aware LDSC regression-weights prefix. |
| `--ldsc-celltype-merge-alleles-file` | HapMap3 SNP list used when formatter output must be munged. |
| `--ldsc` | LDSC executable path or command name. |
| `--munge-sumstats` | LDSC munge_sumstats executable path or command name. |
| `--ldsc-celltype-sumstats-source` | Whether the supplied statistics are already munged or formatter output. Available options: munged, formatter. |
| `--ldsc-celltype-genome-build` | Declared genome build shared by GWAS and LD-score resources. Available options: GRCh37, GRCh38. |
| `--ldsc-celltype-population` | Declared ancestry of the LD-score resources. Available options: EUR, AFR, EAS, SAS, AMR. |
| `--run-config` | YAML settings. Explicit command-line values override matching keys. |

</details>

<details>
<summary><code>postgwas pops</code></summary>

Supply a MAGMA association prefix with `--magma-association-prefix` or a prepared gene target-score table with `--target-score-file`. PoPS fits those scores using the matched feature matrix and gene annotation.

| Option | Purpose |
| --- | --- |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--save-matrix-files` | Write upstream PoPS training and prediction matrices. |
| `--no-save-matrix-files` | Do not write upstream PoPS matrix files. |
| `--magma-association-prefix` | Prefix shared by MAGMA .genes.out and .genes.raw files. Mutually exclusive with `--target-score-file`. |
| `--magma-annotated-results-file` | Optional annotated MAGMA gene-results TSV to add gene symbols, corrected p-values, and positional fields to the integrated PoPS results. Requires `--magma-association-prefix`. |
| `--target-score-file` | Custom gene-score table containing the configured gene-ID and score columns. Mutually exclusive with `--magma-association-prefix`. The option name is retained for compatibility. |
| `--target-covariates-file` | Optional covariate table aligned to the custom gene scores. |
| `--target-error-covariance-file` | Optional SciPy NPZ or NumPy NPY covariance for custom gene scores. |
| `--feature-matrix-prefix` | **Required.** standard-PoPS prefix shared by its matrix, column, and row files. |
| `--pops-gene-location-file` | **Required.** standard-PoPS gene annotation containing the configured Ensembl gene, chromosome, and TSS columns. |
| `--feature-subset-file` | Optional file containing the only feature names eligible for selection. |
| `--control-features-file` | Optional file listing features retained in the model. The official PoPS example and FUMA FLAMES workflow supply this file. |
| `--genome-build` | **Required.** Declared genome build shared by MAGMA and the PoPS gene annotation. PostGWAS does not infer it. Available options: GRCh37, GRCh38. |
| `--feature-matrix-chunks` | Number of consecutively numbered feature-matrix chunks. This must match the files below `--feature-matrix-prefix`. |
| `--gene-universe-policy` | How MAGMA genes with Z-scores absent from PoPS resources are handled: strict fails before fitting. Intersect explicitly derives aligned compatible and excluded MAGMA files with a full audit report. Available options: strict, intersect. |
| `--use-magma-covariates` | Project out technical covariates read from MAGMA .genes.raw, such as gene size and density, before fitting. This does not consume a MAGMACOVAR .gsa.out file or use `--covariate-model`. |
| `--ignore-magma-covariates` | Do not project out MAGMA covariates. |
| `--use-magma-error-covariance` | Use the MAGMA gene-error covariance during fitting. |
| `--ignore-magma-error-covariance` | Do not use the MAGMA gene-error covariance. |
| `--covariate-projection-chromosomes` | Chromosomes used to estimate covariate effects. Omit to use all annotated chromosomes. |
| `--remove-hla-during-covariate-projection` | Apply upstream PoPS HLA exclusion during covariate projection. |
| `--keep-hla-during-covariate-projection` | Keep HLA-region genes during covariate projection. |
| `--feature-selection-chromosomes` | Chromosomes used for marginal feature selection. Omit to use all annotated chromosomes. |
| `--feature-selection-p-cutoff` | Strict marginal-association p-value cutoff for feature selection. |
| `--maximum-selected-features` | Optional positive maximum excluding configured control features. |
| `--forward-selected-features` | Optional positive number selected by upstream forward stepwise selection. |
| `--remove-hla-during-feature-selection` | Apply upstream PoPS HLA exclusion during feature selection. |
| `--keep-hla-during-feature-selection` | Keep HLA-region genes during feature selection. |
| `--training-chromosomes` | Chromosomes used to fit coefficients. Omit to use all annotated chromosomes. |
| `--remove-hla-during-training` | Apply upstream PoPS HLA exclusion during coefficient fitting. |
| `--keep-hla-during-training` | Keep HLA-region genes during coefficient fitting. |
| `--method` | Upstream PoPS coefficient model: ridge, lasso or linreg. Available options: ridge, lasso, linreg. |
| `--verbose`, `--no-verbose` | Enable verbose messages from upstream PoPS. |
| `--run-config` | YAML settings. Explicit command-line values override matching keys. |

</details>

<details>
<summary><code>postgwas kpops</code></summary>

| Option | Purpose |
| --- | --- |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--save-attribution-files`, `--no-save-attribution-files` | Write the dense gene-by-gene contribution matrix and its row and column gene-order files. Storage grows quadratically with gene count. |
| `--magma-association-prefix` | **Required.** MAGMA output prefix before the .genes.out and .genes.raw suffixes. Both files must come from the same gene-association run and have identical gene order. |
| `--kpops-gene-annotation-file` | **Required.** Gene annotation for the declared build. It must contain the configured ENSGID, NAME, CHR, and TSS columns. Gene IDs must be unique. |
| `--kernel-matrix-prefix` | **Required.** Kernel prefix before the .bin matrix and .genes gene-order suffixes. The float32 matrix must be square, finite, symmetric, and ordered exactly like the gene file. |
| `--kpops-genome-build` | **Required.** Genome build shared by MAGMA coordinates, the gene annotation, and kernel genes. PostGWAS validates this declaration but does not infer or lift coordinates. Available options: GRCh37, GRCh38. |
| `--gene-universe-policy` | How MAGMA genes absent from the K-POPS annotation or kernel are handled: intersect retains the validated shared genes and writes an audit. Strict stops before fitting. Available options: strict, intersect. |
| `--training-chromosomes` | Training design: 'loco' fits one leave-one-chromosome-out model per chromosome. 'all' trains and predicts with all chromosomes. Explicit annotation chromosome labels train once on those chromosomes and predict the remaining chromosomes. |
| `--kpops-device` | PyTorch compute device: cpu for general use, cuda for a supported NVIDIA GPU, or mps for supported Apple Silicon. Available options: cpu, cuda, mps. |
| `--top-contributor-gene-count` | Number of highest positive kernel-contribution genes reported for each prediction. This changes explanation columns, not the K-POPS score. |
| `--anchor-genes` | Known genes used to calculate each prediction's Anchor_Score. Supply space-separated identifiers in the format selected by `--anchor-gene-type`. |
| `--anchor-gene-type` | Identifier format used by `--anchor-genes`: ENSGID for Ensembl gene IDs or NAME for gene symbols. Ambiguous annotation symbols are rejected. Available options: ENSGID, NAME. |
| `--use-magma-covariates`, `--no-use-magma-covariates` | Project MAGMA gene-size, gene-density, and inverse-MAC covariates derived from the .genes.raw file out of target Z statistics before kernel fitting. Use `--no-use-magma-covariates` to fit unadjusted targets. |
| `--kpops-verbose`, `--no-kpops-verbose` | Include verbose messages from the upstream K-POPS program in the captured command log. |
| `--kpops-script` | Executable name or path for the pinned K-POPS program. Installation normally provides it. Override only for a nonstandard installation. |
| `--run-config` | YAML file containing K-POPS and shared run settings. Explicit command-line values override matching YAML keys. |

</details>

<details>
<summary><code>postgwas caldera</code></summary>

| Option | Purpose |
| --- | --- |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--pops-file` | **Required.** PoPS .preds file containing the gene-prioritisation scores. |
| `--credible-set-file` | **Required.** Annotated credible-set table consumed by direct CALDERA analysis. |
| `--caldera-repository` | Optional CALDERA repository override. When omitted, PostGWAS uses the installed repository location configured in YAML. |
| `--caldera-genome-build` | Genome build of credible-set coordinates and CALDERA gene locations. Available options: GRCh37, GRCh38. |
| `--caldera-adapter-script` | Optional PostGWAS CALDERA R adapter override. When omitted, the packaged adapter is used. |
| `--run-config` | YAML file with CALDERA settings and resource locations. |

</details>

<details>
<summary><code>postgwas flames</code></summary>

| Option | Purpose |
| --- | --- |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--credible-sets-directory` | **Required.** PostGWAS fine-mapping interchange directory containing the configured index and credible-set tables. |
| `--magma-gene-results-file` | **Required.** MAGMA gene-association .genes.out file using compatible Ensembl IDs. |
| `--magma-covariate-results-file` | **Required.** MAGMA gene-property .gsa.out used as FLAMES tissue-relevance weights. The original FLAMES README generates it from the 54-specific-tissue GTEx v8 table using marginal two-sided MAGMA defaults. |
| `--pops-scores-file` | **Required.** PoPS .preds file using the same Ensembl gene annotation as MAGMA. |
| `--run-config` | YAML settings. Explicit command-line values override matching keys. |
| `--dry-run` | Validate configuration, inputs, resources, and commands without executing FLAMES. |
| `--flames-annotation-directory` | **Required.** Directory containing the pinned upstream FLAMES annotation bundle. PostGWAS validates its configured structure before execution. |
| `--flames-genome-build` | Genome build shared by credible-set coordinates and upstream gene evidence. PostGWAS does not infer it. Available options: GRCh37, GRCh38. |
| `--flames-model-directory` | Directory containing the configured upstream model and feature manifest. If omitted, the packaged model resource declared in YAML is used. |
| `--flames-vep-mode` | Use the upstream Ensembl VEP API or a configured local VEP installation. Available options: api, local. |
| `--vep-command` | **Required** when `--flames-vep-mode` local is selected. VEP executable. |
| `--vep-cache` | **Required** when `--flames-vep-mode` local is selected. Build-compatible VEP cache directory. |
| `--vep-cache-genome-build` | **Required** when `--flames-vep-mode` local is selected. Genome build explicitly declared for the local VEP cache Available options: GRCh37, GRCh38. |
| `--flames-cadd-mode` | Use the upstream CADD API or a configured local tabix-indexed CADD file. Available options: api, local. |
| `--cadd-file` | **Required** when `--flames-cadd-mode` local is selected. Genome-build-matched tabix-indexed CADD file. |
| `--cadd-genome-build` | **Required** when `--flames-cadd-mode` local is selected. Genome build explicitly declared for the local CADD file Available options: GRCh37, GRCh38. |
| `--tabix` | Full path or command name for tabix. |

</details>

<details>
<summary><code>postgwas pathway_enrichment</code></summary>

| Option | Purpose |
| --- | --- |
| `--gene-input-file` | **Required.** Gene file (first column = gene symbols). |
| `--biogrid-key` | **Required.** BioGRID API key. Used to fetch protein–protein interactions from BioGRID. Register and obtain a key at: https://webservice.thebiogrid.org/. |
| `--david-email` | **Required.** Registered email for DAVID enrichment. Must be the same email used to register with DAVID. Register at: https://david.ncifcrf.gov/webservice/register.html. |
| `--dsigdb-gmt` | Optional DSigDB GMT file downloaded from dsigdb.tanlab.org. |
| `--reference-set` | WebGestalt reference-set name used for DSigDB enrichment. |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |

</details>

#### Configuration and reference resources

<details>
<summary><code>postgwas config validate</code></summary>

Inspect this action with `postgwas config validate --help`.

| Option | Purpose |
| --- | --- |
| `--config` | YAML configuration to validate or resolve. Omit to use packaged defaults. |
| `--module` | Restrict validation or display to one module. Available options: allele_orientation, caldera, enrichment, filtering, fine_mapping, flames, formatting, gcta_cojo, gcta_gene, harmonisation, imputation, kpops, ld_annotation, ld_clumping, ldsc, magma, magmacovar, manhattan, mixer, pops, qc_summary, single_cell. |

</details>

<details>
<summary><code>postgwas config show</code></summary>

Inspect this action with `postgwas config show --help`.

| Option | Purpose |
| --- | --- |
| `--config` | YAML configuration to validate or resolve. Omit to use packaged defaults. |
| `--module` | Restrict validation or display to one module. Available options: allele_orientation, caldera, enrichment, filtering, fine_mapping, flames, formatting, gcta_cojo, gcta_gene, harmonisation, imputation, kpops, ld_annotation, ld_clumping, ldsc, magma, magmacovar, manhattan, mixer, pops, qc_summary, single_cell. |
| `--output` | Write the complete resolved configuration to this file. |

</details>

<details>
<summary><code>postgwas config export</code></summary>

Select one module or pipeline to export. The `--config` top-level shorthand accepts the same export options. `--format` narrows a formatting-module export and `--scope common` is available for harmonisation.

Inspect this action with `postgwas config export --help`.

| Option | Purpose |
| --- | --- |
| `--module` | Export one standalone module. Available modules: allele_orientation, caldera, enrichment, filtering fine_mapping, flames, formatting, gcta_cojo gcta_gene, harmonisation, imputation, kpops ld_annotation, ld_clumping, ldsc, magma magmacovar, manhattan, mixer, pops qc_summary, single_cell Available options: allele_orientation, caldera, enrichment, filtering, fine_mapping, flames, formatting, gcta_cojo, gcta_gene, harmonisation, imputation, kpops, ld_annotation, ld_clumping, ldsc, magma, magmacovar, manhattan, mixer, pops, qc_summary, single_cell. |
| `--format` | With `--module` formatting, export only the selected downstream formatter settings and schemas. Available formats: magma, susie, finemap, pred_ld ldsc, mixer, gcta_gene Available options: magma, susie, finemap, pred_ld, ldsc, mixer, gcta_gene. |
| `--pipeline` | Export one or more final analyses. PostGWAS automatically includes every required preceding module in execution order. Available pipeline targets: sumstat_filter, annot_ldblock, formatter, imputation ld_clump, finemap, magma, gcta_cojo gcta_gene, magmacovar, single_cell, pops kpops, caldera, flames, heritability manhattan, qc_summary, mixer Available options: sumstat_filter, annot_ldblock, formatter, imputation, ld_clump, finemap, magma, gcta_cojo, gcta_gene, magmacovar, single_cell, pops, kpops, caldera, flames, heritability, manhattan, qc_summary, mixer. |
| `--scope` | all exports every module setting. common, available with `--module` harmonisation, exports a short run configuration and preserves non-default values from `--run-config`. `--style` controls comments independently of scope. Available options: all, common. |
| `--style` | full: detailed explanations. minimal: short comments. values: key-value pairs only. Settings remain identical across styles. Available options: full, minimal, values. |
| `--run-config` | Optional existing run configuration whose values should be resolved. |
| `--output` | Write directly to this file instead of standard output. |

</details>

<details>
<summary><code>postgwas resources prepare</code></summary>

The positional bundle name is required. The currently exposed bundle is `magma`.

| Option | Purpose |
| --- | --- |
| `--output-directory` | Override the packaged installation directory for the bundle. |
| `--cache-directory` | Override the download cache used for the resource bundle. |

</details>

<details>
<summary><code>postgwas resources refresh</code></summary>

The positional bundle name is required. The currently exposed bundle is `magma`.

| Option | Purpose |
| --- | --- |
| `--output-directory` | Point to the installed bundle to revalidate if it is outside the packaged location. |

</details>

#### Pipeline options

<details>
<summary><code>postgwas pipeline</code> shared workflow options</summary>

Formatter-based workflows expose the variant-ID and duplicate-ID settings.

| Option | Purpose |
| --- | --- |
| `--modules` | Select one or more of the supported targets listed below. |
| `--apply-filter` | Run quality-control filtering before downstream analyses. |
| `--apply-imputation` | Impute missing summary statistics before downstream analyses. |
| `--apply-manhattan` | Create a Manhattan plot. |
| `--heritability` | Estimate SNP heritability with LDSC. |
| `--vcf` | **Required.** Harmonised GWAS-VCF file to analyse. |
| `--dataset-id` | **Required.** Short, unique name for the dataset, such as PGC3_SCZ_EUR. It is used in output file names. |
| `--output-directory` | **Required.** Folder where PostGWAS will save results and logs. |
| `--run-config` | YAML file containing settings and reference resources for every selected module. |
| `--variant-id-type` | Identifier convention written to every explicitly selected format. Use 'rsid' to extract an rsID from the VCF ID field or 'unique' to construct the configured chromosome-position-REF-ALT identifier. Per-target YAML settings can use different conventions. Available options: rsid, unique. |
| `--duplicate-id-policy` | Action for conflicting duplicate IDs after collapsing exact repeated records and applying supported reference matching (currently LDSC `--merge-alleles`). exclude_all removes every ambiguous record. Error stops. Most_significant, highest_maf, and highest_info retain only a unique best-ranked row. A missing ranking value or tied best rank excludes the whole group. Per-target YAML settings can use different policies. Available options: exclude_all, error, lowest_p, most_significant, highest_maf, highest_info. |

</details>

<details>
<summary><code>--modules sumstat_filter</code></summary>

See the direct `sumstat_filter` table for settings shared with this workflow.

</details>

<details>
<summary><code>--modules annot_ldblock</code></summary>

The LD-region directory supplies population-matched block boundaries for annotating variants.

See the direct `annot_ldblock` table for settings shared with this workflow.

</details>

<details>
<summary><code>--modules formatter</code></summary>

When selected explicitly, choose the output format or formats you need. Analysis pipelines otherwise select their formatter outputs for you.

See the direct `formatter` table for settings shared with this workflow.

</details>

<a id="imputation-cli-options"></a>

<details>
<summary><code>--modules imputation</code></summary>

The signed donor-frequency method is set with `modules.imputation.allele_frequency.method` in YAML. See the [imputation example](#impute-missing-summary-statistics) for the reference frequency and allele-ID requirements.

See the direct `imputation` table for settings shared with this workflow.

For the default donor-frequency method, the required inputs can also be supplied directly.

```bash
postgwas pipeline \
  --modules imputation \
  --vcf Study_GRCh38_merged.vcf.gz \
  --imputation-ld-reference reference/pred_ld \
  --resource-directory reference/harmonisation \
  --genome-build GRCh38 \
  --dataset-id Study \
  --output-directory results/imputation
```

| Option | Purpose |
| --- | --- |
| `--imputation-ld-reference` | **Required.** Directory containing the LD reference panel for PRED-LD. Ensure that the genome build of the LD reference matches the genome version of your summary statistics (e.g., both GRCh38). |
| `--resource-directory` | **Required.** PostGWAS resource directory. |
| `--genome-build` | **Required.** Genome build explicitly declared for the PRED-LD reference. It must match the harmonised GWAS-VCF. Available options: GRCh37, GRCh38. |

</details>

<details>
<summary><code>--modules ld_clump</code></summary>

Pipeline region clumping adds LD-block annotation and needs the population-specific interval directory. Standard and COJO clumping use the method-specific references listed under direct clumping.

See the direct `ld_clump` table for settings shared with this workflow.

The clumping method determines which of the reference inputs marked required applies.

| Option | Purpose |
| --- | --- |
| `--ld-block-populations` | Populations to annotate (e.g., EUR AFR). One exactly named BED file is required for each selected population. Available options: EUR, AFR, EAS, SAS, AMR. |
| `--ld-region-dir` | **Required.** Directory of BED files with build- and population-matched LD-block coordinates. Each file is named `&lt;BUILD&gt;_&lt;POPULATION&gt;_ldetect.bed.gz`. See the [BED format and reference contract](docs/wiki/modules/ld-annotation.md). |
| `--cojo-reference-prefix` | **Required** when cojo-slct is selected. Prefix shared by the ancestry-matched PLINK BED, BIM, and FAM LD-reference files. |
| `--ld-folder` | **Required** when standard clumping is selected: directory containing the configured LD manifest, variant inventories, and orientation-specific tabix-indexed files. |

</details>

<details>
<summary><code>--modules finemap</code></summary>

Choose `standard` clumping to produce the loci and either `susie` or `finemap` to analyse them. Both need a standard clumping LD bundle and a fine-mapping genotype reference. Add the LD-block intervals only for `region`, and the COJO genotype prefix only for `cojo-slct`.

See the direct `finemap` table for settings shared with this workflow.

The workflow also uses settings from `ld_clump`, `annot_ldblock`.

Here the options marked required include inputs specific to the chosen clumping method.

| Option | Purpose |
| --- | --- |
| `--clumping-methods` | **Required** unless `--run-config` supplies modules.ld_clumping.methods. Choose one or more analyses. standard defines the loci passed to fine-mapping. Region and cojo-slct add parallel locus summaries. Available options: region, standard, cojo-slct. |
| `--finemap-method` | **Required** unless `--run-config` supplies modules.fine_mapping.engine. Choose the Bayesian fine-mapping engine. Available options: susie, finemap. |
| `--ld-folder` | **Required** when standard clumping is selected: directory containing the configured LD manifest, variant inventories, and orientation-specific tabix-indexed files. |
| `--finemap-ld-reference` | **Required.** Prefix of the PLINK LD reference panel (e.g., 1000G EUR). Should correspond to files: PREFIX.bed, PREFIX.bim, PREFIX.fam. |
| `--cojo-reference-prefix` | **Required** when cojo-slct is selected. Prefix shared by the ancestry-matched PLINK BED, BIM, and FAM LD-reference files. |

</details>

<details>
<summary><code>--modules magma</code></summary>

Gene-set analysis also requires the set definition because it tests specified groups of genes. See [MAGMA analysis modes](docs/wiki/modules/magma.md) for gene-only, pathway, and combined runs.

See the direct `magma` table for settings shared with this workflow.

| Option | Purpose |
| --- | --- |
| `--magma-ld-reference` | **Required.** LD-reference prefix with configured companion files: .bed, .bim, .fam. |
| `--gene-location-file` | **Required.** MAGMA gene-location file used to map reference SNPs to genes. |

</details>

<details>
<summary><code>--modules gcta_cojo</code></summary>

Provide a matched genotype reference and its build and population. Conditional analysis needs `--condition-snps` to specify which SNPs to condition on. Joint analysis needs `--joint-snps` to specify the joint model. Stepwise selection estimates the signals from the input association statistics.

See the direct `gcta_cojo` table for settings shared with this workflow.

| Option | Purpose |
| --- | --- |
| `--cojo-reference-prefix` | **Required.** Prefix shared by the ancestry-matched PLINK BED, BIM, and FAM LD-reference files. |
| `--condition-snps` | **Required** for cond mode. Known SNPs to adjust for, with one BIM SNP ID per line. GCTA tests the other included SNPs conditional on these variants. Supplying this option selects cond mode when `--cojo-mode` is omitted. Any explicit mode must be cond. |
| `--joint-snps` | **Required** for joint mode. SNPs whose effects are estimated together in one multiple-SNP model, with one BIM SNP ID per line. Supplying this option selects joint mode when `--cojo-mode` is omitted. Any explicit mode must be joint. |
| `--genome-build` | **Required.** Shared genome build of the GWAS summary statistics and PLINK LD reference. Available options: GRCh37, GRCh38. |
| `--cojo-reference-population` | **Required.** Population represented by the LD reference. Ancestry is never inferred. Available options: EUR, AFR, EAS, SAS, AMR. |

</details>

<details>
<summary><code>--modules gcta_gene</code></summary>

All methods need association statistics and a matched LD reference. Gene-based fastBAT, mBAT-combo, and GMT conversion need gene locations. Fixed-segment fastBAT uses genomic segments. For a custom SNP-set analysis, supply exactly one of `--fastbat-set-list` and `--gmt`. GMT conversion also needs `--gene-list`.

See the direct `gcta_gene` table for settings shared with this workflow.

| Option | Purpose |
| --- | --- |
| `--fastbat-set-list` | **Required.** Optional prepared custom fastBAT set file containing a set ID, SNP IDs, and END. Use this or `--gmt`, not both. |
| `--gmt` | **Required.** Optional GMT pathway file converted to a fastBAT set list using `--gene-list` and the reference BIM. Mutually exclusive with `--fastbat-set-list`. |
| `--gcta-reference-prefix` | **Required.** LD-reference prefix with configured companion files: .bed, .bim, .fam. |
| `--gene-list` | **Required** for fastbat_gene, mbat_combo, or fastbat_set with `--gmt`. Gene-coordinate file with configured columns: chromosome, start, end, gene. |
| `--genome-build` | **Required.** Shared genome build of the harmonised GWAS, PLINK LD reference, and gene list when used. All coordinate-bearing inputs must match. Available options: GRCh37, GRCh38. |
| `--gcta-reference-population` | **Required.** Population represented by the LD reference. No ancestry is inferred. Available options: EUR, AFR, EAS, SAS, AMR. |
| `--gcta-minimum-reference-overlap` | Minimum fraction of unique pipeline variants that must resolve to exact PLINK BIM IDs. |

</details>

<details>
<summary><code>--modules magmacovar</code></summary>

The covariate table contains the gene properties tested against the gene associations produced by MAGMA.

See the direct `magmacovar` table for settings shared with this workflow.

The workflow also uses settings from `magma`.

| Option | Purpose |
| --- | --- |
| `--magma-ld-reference` | **Required.** LD-reference prefix with configured companion files: .bed, .bim, .fam. |
| `--gene-location-file` | **Required.** MAGMA gene-location file used to map reference SNPs to genes. |
| `--covariates` | **Required.** Gene-level covariate table with a header, gene IDs in column one, numeric property columns, and missing values encoded as NA. |

</details>

<details>
<summary><code>--modules single_cell</code></summary>

MAGMA cell typing needs a covariate table. Pipeline scDRS needs an H5AD atlas and uses MAGMA results to derive its gene set. Supply the gene ID map when crosswalk mapping is configured. LDSC cell typing needs an LDCTS file, baseline scores, regression weights, and an allele list for its pipeline-formatted summary statistics.

See the direct `single_cell` table for settings shared with this workflow.

The workflow also uses settings from `magma`.

The selected tool determines which required inputs apply.

| Option | Purpose |
| --- | --- |
| `--magma-ld-reference` | **Required.** LD-reference prefix with configured companion files: .bed, .bim, .fam. |
| `--gene-location-file` | **Required.** MAGMA gene-location file used to map reference SNPs to genes. |
| `--single-cell-covariates` | **Required.** Whitespace-delimited MAGMA gene-covariate matrix with gene IDs in column one, one average-expression column, and one or more cell-type columns. |
| `--scdrs-h5ad-file` | **Required.** AnnData H5AD file whose adata.X matrix contains the expression values declared by `--scdrs-matrix-state`. |
| `--scdrs-gene-id-map` | **Required.** Pinned one-to-one identifier crosswalk from MAGMA genes to the identifiers in adata.var_names. |
| `--ldsc-celltype-ldcts-file` | **Required.** Two-column .ldcts manifest: cell-type label and comma-delimited tested/control LD-score prefixes. |
| `--ldsc-celltype-baseline-prefix` | **Required.** One or more chromosome-aware baseline-model LD-score prefixes. |
| `--ldsc-celltype-weights-prefix` | **Required.** Chromosome-aware LDSC regression-weights prefix. |
| `--ldsc-celltype-merge-alleles-file` | **Required.** HapMap3 SNP list used when formatter output must be munged. |

</details>

<details>
<summary><code>--modules pops</code></summary>

Gene locations and the matching feature matrix align MAGMA gene associations with the features used to prioritise genes. Declare the coordinate build for the PoPS resources.

See the direct `pops` table for settings shared with this workflow.

The workflow also uses settings from `magma`.

| Option | Purpose |
| --- | --- |
| `--magma-ld-reference` | **Required.** LD-reference prefix with configured companion files: .bed, .bim, .fam. |
| `--gene-location-file` | **Required.** MAGMA gene-location file used to map reference SNPs to genes. |
| `--feature-matrix-prefix` | **Required.** standard-PoPS prefix shared by its matrix, column, and row files. |
| `--pops-gene-location-file` | **Required.** standard-PoPS gene annotation containing the configured Ensembl gene, chromosome, and TSS columns. |
| `--pops-genome-build` | **Required.** Genome build shared by MAGMA and PoPS resources. Available options: GRCh37, GRCh38. |

</details>

<details>
<summary><code>--modules kpops</code></summary>

The gene annotation, matching build and kernel matrices align MAGMA gene results to the genes represented in the kernel.

See the direct `kpops` table for settings shared with this workflow.

The workflow also uses settings from `magma`.

| Option | Purpose |
| --- | --- |
| `--magma-ld-reference` | **Required.** LD-reference prefix with configured companion files: .bed, .bim, .fam. |
| `--gene-location-file` | **Required.** MAGMA gene-location file used to map reference SNPs to genes. |
| `--kpops-gene-annotation-file` | **Required.** Gene annotation for the declared build. It must contain the configured ENSGID, NAME, CHR, and TSS columns. Gene IDs must be unique. |
| `--kernel-matrix-prefix` | **Required.** Kernel prefix before the .bin matrix and .genes gene-order suffixes. The float32 matrix must be square, finite, symmetric, and ordered exactly like the gene file. |
| `--kpops-genome-build` | **Required.** Genome build shared by MAGMA coordinates, the gene annotation, and kernel genes. PostGWAS validates this declaration but does not infer or lift coordinates. Available options: GRCh37, GRCh38. |
| `--kpops-gene-universe-policy` | How MAGMA genes absent from the K-POPS annotation or kernel are handled: intersect retains the validated shared genes and writes an audit. Strict stops before fitting. Available options: strict, intersect. |
| `--kpops-training-chromosomes` | Training design: 'loco' fits one leave-one-chromosome-out model per chromosome. 'all' trains and predicts with all chromosomes. Explicit annotation chromosome labels train once on those chromosomes and predict the remaining chromosomes. |
| `--kpops-use-magma-covariates`, `--no-kpops-use-magma-covariates` | Project MAGMA gene-size, gene-density, and inverse-MAC covariates derived from the .genes.raw file out of target Z statistics before kernel fitting. Use `--no-kpops-use-magma-covariates` to fit unadjusted targets. |

</details>

<details>
<summary><code>--modules caldera</code></summary>

CALDERA consumes fine-mapping credible sets and PoPS scores produced by those pipeline stages. Supply the external clumping and fine-mapping LD references, MAGMA genotype and gene-location references, and the PoPS feature matrix and gene annotation.

See the direct `caldera` table for settings shared with this workflow.

The workflow also uses settings from `finemap`, `pops`, `ld_clump`, `magma`, `annot_ldblock`.

The LD region and COJO references apply only when the corresponding clumping methods are selected.

| Option | Purpose |
| --- | --- |
| `--magma-ld-reference` | **Required.** LD-reference prefix with configured companion files: .bed, .bim, .fam. |
| `--gene-location-file` | **Required.** MAGMA gene-location file used to map reference SNPs to genes. |
| `--feature-matrix-prefix` | **Required.** standard-PoPS prefix shared by its matrix, column, and row files. |
| `--pops-gene-location-file` | **Required.** standard-PoPS gene annotation containing the configured Ensembl gene, chromosome, and TSS columns. |
| `--cojo-reference-prefix` | **Required** when cojo-slct is selected. Prefix shared by the ancestry-matched PLINK BED, BIM, and FAM LD-reference files. |
| `--ld-folder` | **Required** when standard clumping is selected: directory containing the configured LD manifest, variant inventories, and orientation-specific tabix-indexed files. |
| `--finemap-ld-reference` | **Required.** Prefix of the PLINK LD reference panel (e.g., 1000G EUR). Should correspond to files: PREFIX.bed, PREFIX.bim, PREFIX.fam. |
| `--pops-genome-build` | **Required.** Genome build shared by MAGMA and PoPS resources. Available options: GRCh37, GRCh38. |

</details>

<details>
<summary><code>--modules flames</code></summary>

Credible sets, MAGMA results and PoPS scores come from preceding steps. Provide the FLAMES annotations. Local VEP requires the executable and a build-matched cache. Local CADD requires the indexed file and its declared build.

See the direct `flames` table for settings shared with this workflow.

The workflow also uses settings from `finemap`, `pops`, `ld_clump`, `magma`, `magmacovar`, `annot_ldblock`.

The LD region and COJO references apply only when the corresponding clumping methods are selected.

| Option | Purpose |
| --- | --- |
| `--cojo-reference-prefix` | **Required** when cojo-slct is selected. Prefix shared by the ancestry-matched PLINK BED, BIM, and FAM LD-reference files. |
| `--ld-folder` | **Required** when standard clumping is selected: directory containing the configured LD manifest, variant inventories, and orientation-specific tabix-indexed files. |
| `--finemap-ld-reference` | **Required.** Prefix of the PLINK LD reference panel (e.g., 1000G EUR). Should correspond to files: PREFIX.bed, PREFIX.bim, PREFIX.fam. |
| `--magma-ld-reference` | **Required.** LD-reference prefix with configured companion files: .bed, .bim, .fam. |
| `--gene-location-file` | **Required.** MAGMA gene-location file used to map reference SNPs to genes. |
| `--covariates` | **Required.** Gene-level covariate table with a header, gene IDs in column one, numeric property columns, and missing values encoded as NA. |
| `--feature-matrix-prefix` | **Required.** standard-PoPS prefix shared by its matrix, column, and row files. |
| `--pops-gene-location-file` | **Required.** standard-PoPS gene annotation containing the configured Ensembl gene, chromosome, and TSS columns. |
| `--pops-genome-build` | **Required.** Genome build shared by MAGMA and PoPS resources. Available options: GRCh37, GRCh38. |
| `--flames-annotation-directory` | **Required.** Directory containing the pinned upstream FLAMES annotation bundle. PostGWAS validates its configured structure before execution. |
| `--vep-command` | **Required** when `--flames-vep-mode` local is selected. VEP executable. |
| `--vep-cache` | **Required** when `--flames-vep-mode` local is selected. Build-compatible VEP cache directory. |
| `--vep-cache-genome-build` | **Required** when `--flames-vep-mode` local is selected. Genome build explicitly declared for the local VEP cache Available options: GRCh37, GRCh38. |
| `--cadd-file` | **Required** when `--flames-cadd-mode` local is selected. Genome-build-matched tabix-indexed CADD file. |
| `--cadd-genome-build` | **Required** when `--flames-cadd-mode` local is selected. Genome build explicitly declared for the local CADD file Available options: GRCh37, GRCh38. |

</details>

<details>
<summary><code>--modules heritability</code></summary>

The allele list limits and aligns the SNPs used by LDSC. The reference LD scores and regression weight scores provide the predictors and weights for the heritability regression.

See the direct `heritability` table for settings shared with this workflow.

| Option | Purpose |
| --- | --- |
| `--merge-alleles` | **Required.** HapMap3 SNP-and-allele table (for example w_hm3.snplist) used to retain allele-compatible variants and passed to munge_sumstats. |
| `--ref-ld-chr` | **Required.** Directory containing chromosome-split reference LD scores. |
| `--w-ld-chr` | **Required.** Directory containing chromosome-split LDSC regression weights. This is often the same directory as `--ref-ld-chr`. |
| `--samp-prev-warning-threshold` | Absolute difference above which an explicit sample prevalence and the formatter-derived value produce a warning. Values are expressed as proportions. |

</details>

<details>
<summary><code>--modules manhattan</code></summary>

See the direct `manhattan` table for settings shared with this workflow.

</details>

<details>
<summary><code>--modules qc_summary</code></summary>

Uses the indexed study VCF and the active QC policy to report per-rule failures and total passing variants.

| Option | Purpose |
| --- | --- |
| `--minimum-neglog10-p` | Set a P-value cutoff and count variants with P values above it. Enter -log10(P). For example, 6 allows P values up to 0.000001. |
| `--minimum-maf` | Count variants with a study minor allele frequency below this minimum. |
| `--reference-af-column` | Choose the VCF INFO field that supplies the reference allele frequency for comparison with your study. |
| `--maximum-af-difference` | Count variants whose study and reference allele frequencies differ by more than this amount. |
| `--minimum-info` | Count variants with an imputation quality score below this minimum. |
| `--maximum-info` | Count variants with an imputation quality score above this maximum. |
| `--missing-pvalue-action` | With a P-value cutoff set, count variants with missing P values and choose whether they pass or fail that check. Available options: keep, remove. |
| `--missing-af-action` | Count missing allele frequencies and choose whether affected variants pass or fail the MAF or reference comparison check. Available options: keep, remove. |
| `--missing-info-action` | Count missing imputation quality scores and choose whether affected variants pass or fail the score check. Available options: keep, remove. |
| `--include-indels` | Let indels and other non-SNP variants pass if they meet the other rules. |
| `--remove-palindromic` | Count A/T and C/G SNPs that fail because their study allele frequency falls within the bounds below. |
| `--palindromic-af-lower` | Set the inclusive lower frequency bound for `--remove-palindromic`. |
| `--palindromic-af-upper` | Set the inclusive upper frequency bound for `--remove-palindromic`. |
| `--remove-mhc` | Count variants that fail because they fall in the MHC region for your VCF's genome build. |
| `--maximum-neglog10-p` | Count variants with -log10(P) above this maximum. Higher -log10(P) means a smaller P value. |
| `--maximum-maf` | Count variants with a study minor allele frequency above this maximum. |
| `--qc-mhc-chrom` | Override the chromosome used by `--remove-mhc` for the VCF's build. |
| `--qc-mhc-start` | Override the one-based inclusive start used by `--remove-mhc` for the VCF's build. |
| `--qc-mhc-end` | Override the one-based inclusive end used by `--remove-mhc` for the VCF's build. |
| `--sample-size-reference-quantile` | Choose the percentile of effective sample sizes in your input that QC uses as its benchmark. |
| `--sample-size-minimum-fraction` | Count variants with an effective sample size below this fraction of the benchmark. These variants can still pass QC. |

</details>

<details>
<summary><code>--modules mixer</code></summary>

Supply the reference BIM pattern for all analyses. Univariate fitting also needs its SNP extraction inputs. GSA needs the corresponding LD annotations and baseline, model, and test gene-set definitions. See the [MiXeR guide](docs/wiki/modules/mixer.md) for native and container modes and the LD inputs each uses.

See the direct `mixer` table for settings shared with this workflow.

| Option | Purpose |
| --- | --- |
| `--bim-file-pattern` | **Required** for every MiXeR analysis. Per-chromosome BIM path containing @, for example reference/chr@.bim. |
| `--mixer-fit-extract-file-pattern` | **Required** for univariate/all. MiXeR random, MAF/LD-pruned SNP-list pattern containing @ as the replicate index, for example reference/pruned.rep@.snps. PostGWAS applies each list to fit1 only and evaluates test1 on the full reference-compatible SNP set. |
| `--gsa-annotation-file-pattern` | **Required** for gsa/all. Per-chromosome SNP annotation path containing @. |
| `--gsa-baseline-go-file` | **Required** for gsa/all. GSA-MiXeR baseline annotation table. |
| `--gsa-model-go-file` | **Required** for gsa/all. GSA-MiXeR full-model gene annotation table. |
| `--gsa-test-go-file` | **Required** for gsa/all. GSA-MiXeR gene-set test annotation table. |

</details>

## Full User Guide

[Documentation index](docs/wiki/home.md) · [Configuration](docs/wiki/core/configuration.md) · [Command reference](docs/wiki/reference/command-reference.md) · [Troubleshooting](docs/wiki/help/troubleshooting.md) · [Migrating from the previous version](docs/wiki/getting-started/migrating-from-v1.md)

Cite the methods, software, and data used in your analysis. [Methods and software references](docs/wiki/reference/scientific-references.md)

The repository currently has no published project licence. Third-party tools and datasets have their own terms.
