# Run Locus Analysis

<a id="ld-clumping"></a>

<a id="purpose"></a>

Locus Analysis identifies approximately independent association signals and
groups them into genomic loci using population-matched linkage disequilibrium
(LD) information.

<a id="when-to-use-it"></a>

Use LD clumping after harmonisation to identify approximately independent
signals. The `region` method requires LD-block annotations, normally produced
by [LD Annotation](ld-annotation.md). LD clumping is a required pipeline step
for [Fine Mapping](fine-mapping.md). Use reference data whose ancestry and
genome build match the study. Fine-mapping pipelines consume the `standard`
FUMA-style loci; `region` is an alternative block-based summary and its loci
should not be combined with the standard locus definition.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
  - [Pipeline mode](#pipeline-mode)
    - [Region-based pruning](#region-based-pruning)
    - [Standard r² clumping](#standard-r²-clumping)
    - [GCTA-COJO selection](#gcta-cojo-selection)
    - [Region and standard clumping together](#region-and-standard-clumping-together)
    - [All three methods](#all-three-methods)
- [CLI options](#cli-options)
  - [Inputs and workflow selection](#inputs-and-workflow-selection)
  - [Run controls and compute](#run-controls-and-compute)
  - [LD-block annotation for region pruning](#ld-block-annotation-for-region-pruning)
  - [Formatter options for GCTA-COJO](#formatter-options-for-gcta-cojo)
  - [Standard LD clumping](#standard-ld-clumping)
  - [MHC exclusion](#mhc-exclusion)
  - [GCTA-COJO selection and physical loci](#gcta-cojo-selection-and-physical-loci)
  - [Allele handling](#allele-handling)
- [Outputs](#outputs)
  - [Output directory](#output-directory)
  - [What the files contain](#what-the-files-contain)
- [Next steps](#next-steps)
  - [Interpretation](#interpretation)
  - [Common problems](#common-problems)
  - [Limitations](#limitations)
  - [What the analysis does](#what-the-analysis-does)
  - [Processing steps](#processing-steps)

## Input requirements

All methods require an indexed, harmonised, biallelic GWAS-VCF containing the
configured effect, standard-error, allele-frequency, and LP fields. The index
must support `bcftools index -n`, which PostGWAS uses to validate and report the
exact input record count before reference validation. The genome build in the
VCF header must match `modules.locus_analysis.genome_build`.

VCF chromosome, allele, and variant identifiers are read as text before numeric
fields are converted and validated. This preserves contig labels such as `X`,
`Y`, and `MT` even when the schema-inference window contains only autosomes.

When Locus Analysis runs on its own, the selected methods determine the
prerequisites. By default, `region` reads the selected population's existing
LD-block INFO tag from the input VCF. If the tag is absent and you supply
`--ld-region-dir`, the pipeline adds the annotation stage. Select
`--ld-block-annotation refresh` to annotate every time the stage runs,
regardless of which tags are present in the input. Refresh requires
`--ld-region-dir` or `modules.ld_annotation.inputs.ld_region_dir`.
`cojo-slct` adds the formatter stage to prepare GCTA input. `standard` alone
reads the harmonised VCF and its pairwise-LD reference directly. Other
requested pipeline targets may add their own prerequisites.

For `region` in `refresh` mode, supply the build- and
population-matched BED directory. Include the pruning `--population` in
`--ld-block-populations`. To reuse annotations directly, supply a VCF with
the selected population's LD-block INFO declaration and usable values on
variant records. PostGWAS matches the tag by text regardless of its position
in the header or its letter case, then queries the exact spelling stored in
the VCF. The tag must declare `Number=1` and `Type=String`, and the VCF build
must match the run configuration. If the tag is missing and no BED directory
is supplied, the pipeline stops before locus analysis. If the tag is declared
but has no usable values, supply the BEDs and use `refresh`.

The `standard` method requires a prepared LD-reference directory containing:

- six files per chromosome that contains a variant passing `lead_pvalue` under
  the default `upper_triangle_dual_index` contract: the forward LD table and
  `.tbi`, reverse LD table and `.tbi`, and allele-aware variant inventory and
  `.tbi`; and
- `ld_reference.yaml`, whose format version, build, population, window,
  minimum r²/MAF, column order, allele-order flag, inventory, and endpoint
  orientation match the run.

The configured missing-chromosome policy determines whether an absent
chromosome file produces a partial-reference warning or a strict error.

Reference contig labels are read from the tabix index, so a reference built
with `chr`-prefixed contigs works without configuration. A chromosome the index
does not contain is reported as an explicit naming mismatch rather than as a
missing index SNP.

Every `region` and `standard` output filename includes the population, so two
populations can share one output directory without overwriting each other.

PLINK 1.9 normally stores each LD pair once. The default
`upper_triangle_dual_index` contract retains that forward table and stores a
reverse tabix sidecar. PostGWAS batches exact index positions against both
files, so a variant is found whether PLINK wrote it as endpoint A or B. The
alternative `symmetric_first_endpoint` contract remains supported and needs
only one symmetrised table.

The `cojo-slct` method requires `--cojo-reference-prefix` naming a matched
PLINK 1 binary prefix with non-empty `.bed`, `.bim`, and `.fam` files. The
reference population is the LD-clumping `--population`, and its genome build is
the LD-clumping `--genome-build`; PostGWAS passes those same resolved values to
the existing GCTA-COJO service. Before formatting the VCF, PostGWAS inspects the
BIM identifier convention so the canonical GCTA `.ma` export uses matching SNP
IDs. GCTA's exact ID, allele, frequency, overlap, sample-count, executable, and
version checks remain unchanged.

## Command examples

### Pipeline mode

Every recipe starts from an indexed, single-sample PostGWAS-harmonised VCF.
Choose the method explicitly. For these Locus Analysis-only runs, the
planner schedules the following steps.

| Selected methods | Execution order | Method-specific reference |
| --- | --- | --- |
| `region` | LD-block annotation → Locus Analysis | Build- and population-matched BED directory |
| `standard` | Locus Analysis | Indexed pairwise-LD directory with its manifest and inventories |
| `cojo-slct` | Formatter → Locus Analysis | PLINK BED/BIM/FAM prefix |
| `region standard` | LD-block annotation → Locus Analysis | BED directory and indexed pairwise-LD directory |
| `all` | LD-block annotation → Formatter → Locus Analysis | All three references |

#### Region-based pruning

```console
postgwas pipeline \
  --methods region \
  --modules locus_analysis \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --ld-block-annotation refresh \
  --ld-region-dir reference/ld_blocks \
  --ld-block-populations EUR \
  --genome-build GRCh37 \
  --population EUR \
  --dataset-id STUDY \
  --output-directory results/region_pipeline
```

#### Standard r² clumping

```console
postgwas pipeline \
  --methods standard \
  --modules locus_analysis \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --ld-folder reference/pairwise_ld \
  --genome-build GRCh37 \
  --population EUR \
  --dataset-id STUDY \
  --output-directory results/standard_pipeline
```

#### GCTA-COJO selection

```console
postgwas pipeline \
  --methods cojo-slct \
  --modules locus_analysis \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --cojo-reference-prefix reference/EUR_plink \
  --genome-build GRCh37 \
  --population EUR \
  --dataset-id STUDY \
  --output-directory results/cojo_clumping_pipeline
```

#### Region and standard clumping together

```console
postgwas pipeline \
  --methods region standard \
  --modules locus_analysis \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --ld-block-annotation refresh \
  --ld-region-dir reference/ld_blocks \
  --ld-block-populations EUR \
  --ld-folder reference/pairwise_ld \
  --genome-build GRCh37 \
  --population EUR \
  --dataset-id STUDY \
  --output-directory results/combined_clumping_pipeline
```

#### Region-based pruning with existing LD-block annotations

```console
postgwas pipeline \
  --methods region \
  --ld-block-annotation reuse \
  --modules locus_analysis \
  --vcf STUDY_GRCh37_ldblock.vcf.gz \
  --genome-build GRCh37 \
  --population EUR \
  --dataset-id STUDY \
  --output-directory results/loci
```

For all three methods with an annotated VCF, add `--ld-block-annotation reuse`
to the all-methods command below in place of `--ld-block-annotation refresh` and omit the LD-block BED options. Keep the
pairwise LD reference and COJO PLINK prefix. `--overwrite` controls whether
previous pipeline outputs are replaced. It can be combined with `reuse`.

#### All three methods

This example spells out the packaged standard LD clumping and COJO defaults.

```console
postgwas pipeline \
  --methods region standard cojo-slct \
  --modules locus_analysis \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --ld-block-annotation refresh \
  --ld-region-dir reference/ld_blocks \
  --ld-block-populations EUR \
  --ld-folder reference/pairwise_ld \
  --cojo-reference-prefix reference/EUR_plink \
  --genome-build GRCh37 \
  --population EUR \
  --dataset-id STUDY \
  --output-directory results/loci \
  --tabix tabix \
  --lead-p 5e-8 \
  --candidate-p 0.05 \
  --r2-clump 0.6 \
  --r2-lead 0.1 \
  --ld-window-kb 250 \
  --merge-dist 250000 \
  --missing-index-action warning_skip \
  --missing-chromosome-action warning \
  --cojo-minimum-reference-overlap 0.7 \
  --cojo-p 5e-8 \
  --cojo-window-kb 10000 \
  --cojo-collinear 0.9 \
  --cojo-diff-freq 0.2 \
  --cojo-maf 0.01 \
  --cojo-merge-dist 250000 \
  --remove-mhc \
  --resume
```

Use `--methods all` to run all three, or list the methods you want. Use
`all` on its own. The packaged defaults are `region`
and `standard`. When both are selected, they use one projection of the
annotated GWAS-VCF. COJO uses the shared formatter's GCTA input table, which
also provides sample sizes and reference-compatible variant IDs. PostGWAS
writes method-specific results and one combined summary. For this command,
the stage order is LD-block annotation, formatter, then locus analysis.

Export the canonical pipeline configuration with this command.

```console
postgwas config export --pipeline locus_analysis --style full --output locus_analysis.yaml
```

For an existing recipe, replace the pipeline target `ld_clump` with
`locus_analysis`, the option `--clumping-methods` with `--methods`, and the
YAML section `modules.ld_clumping` with `modules.locus_analysis`.

## CLI options

Run the following command to see the options for all three methods. Help
for a specific method combination reflects the pipeline steps it selects.

```console
postgwas pipeline --methods all --modules locus_analysis --help
```

The tables show packaged defaults. Explicit CLI values override the matching
run YAML settings. Required inputs may be supplied through the CLI or run
YAML. Select the pipeline target with `--modules locus_analysis`.

### Inputs and workflow selection

| Option | What it does | Default or requirement |
| --- | --- | --- |
| `--methods METHOD [METHOD ...]` | Selects `region` for LD-block pruning, `standard` for FUMA-style LD clumping, and `cojo-slct` for GCTA stepwise selection and physical locus grouping. Supply a space-separated list or use `all` on its own. | `region standard` |
| `--vcf PATH` | Reads the indexed, harmonised single-sample GWAS-VCF. | Required. |
| `--dataset-id NAME` | Labels outputs. Use ASCII letters, digits, underscores, and hyphens. | Required. |
| `--output-directory PATH` | Sets the destination for results, reports, and logs. | Required. |
| `--genome-build BUILD` | Selects `GRCh37` or `GRCh38`. The input GWAS-VCF and reference files must use that build. | Resolved from the selected modules' configuration. Locus Analysis ships with `GRCh37`. |
| `--population CODE` | Selects the LD reference population and, for `region`, the population-specific LD-block annotation used for pruning. Choices are `EUR`, `AFR`, `EAS`, `SAS`, and `AMR`. | `EUR` |
| `--run-config PATH` | Loads run settings and resource paths from YAML. Use the [configuration export example](#all-three-methods) to start from the canonical settings. | Unset. |
| `--apply-filter` | Adds [variant filtering](filtering.md) to the workflow. | Off. |
| `--apply-imputation` | Adds [summary-statistics imputation](imputation.md) to the workflow. The imputation step has its own required resources. | Off. |
| `--apply-visualization` | Adds the [visualization](visualization.md) step. | Off. |
| `-h`, `--help` | Shows the options, required resources, and examples for the selected workflow and exits. | Off. |

### Run controls and compute

| Option | What it does | Default |
| --- | --- | --- |
| `--resume` | Reuses completed stages after validating their checkpoints. Mutually exclusive with `--overwrite` on the CLI. | Enabled. |
| `--overwrite` | Restarts the workflow and replaces eligible PostGWAS-owned outputs. Mutually exclusive with `--resume` on the CLI. | Disabled. |
| `--threads N` | Sets the total CPU-thread budget across concurrent work. | Resolved from the host when automatic. |
| `--memory-gb GB` | Sets the total memory budget in GB. | Automatic, using up to 90% of available physical memory. |
| `--seed N` | Sets the random seed for pipeline steps that use randomization. | `10` |
| `--hide-screen` | Hides terminal output and retains the saved screen log. | Off. |

<a id="ld-block-annotation-and-formatter"></a>

### LD-block annotation for region pruning

When the pipeline runs annotation, it requires the BED directory and a
resolved list of populations. Supply `--ld-region-dir` and, if needed,
`--ld-block-populations`, or set
`modules.ld_annotation.inputs.ld_region_dir` and
`modules.ld_annotation.populations` in the run YAML. These settings also
apply when LD-block annotation is requested separately in a larger pipeline.

| Option | What it does | Default or requirement |
| --- | --- | --- |
| `--ld-block-annotation {reuse,refresh}` | Reuses an existing tag, or annotates from supplied BED files when the tag is absent. `refresh` always annotates from the BED files. Applies when `region` is selected. Set `modules.locus_analysis.ld_block_annotation` in YAML for the same behavior. | `reuse` |
| `--ld-region-dir PATH` | Supplies the LD-block BED directory for pipeline annotation. The files must match the build and populations, for example `GRCh37_EUR_ldetect.bed.gz`. See [LD Annotation](ld-annotation.md). | Required when `region` is selected and the pipeline runs LD-block annotation. |
| `--ld-block-populations POPULATION [POPULATION ...]` | Selects which populations to annotate. Supply a BED file for each chosen population and include the `--population` used for region pruning. | Required for annotation. Packaged default `EUR AFR EAS`. |

The region audit lists variants that pass `--lead-p` but lack the selected
population's LD-block annotation after the configured MHC exclusion. These
variants cannot become block leads. A missing annotation alone provides no
evidence about LD independence.

### Formatter options for GCTA-COJO

When `cojo-slct` is selected, the formatter prepares the GCTA `.ma` input.
PostGWAS inspects the PLINK BIM file to choose a compatible SNP ID convention.

When COJO runs with region-based analysis or standard clumping, the formatter
uses one annotated-VCF query for both the GCTA `.ma` file and a shared locus
input table. The table retains the original VCF values before COJO applies its
variant-ID and duplicate rules. PostGWAS checkpoints both files for resume.
If the formatter and locus analysis are configured with different VCF
inclusion expressions, they use separate extractions to preserve each filter.

| Option | What it does | Default |
| --- | --- | --- |
| `--variant-id-type {rsid,unique}` | Sets the ID convention for explicitly selected formatter formats. The pipeline checks the GCTA input convention against the BIM for `cojo-slct`. | Formatter default `rsid`. |
| `--duplicate-id-policy POLICY` | Sets the formatter policy for conflicting IDs after identical records are collapsed. Choices are `exclude_all`, `error`, `lowest_p`, `most_significant`, `highest_maf`, and `highest_info`. See [Formatter options](formatting.md#cli-options). | `exclude_all` |

<a id="parameters"></a>

### Standard LD clumping

| Option | What it does | Default or requirement |
| --- | --- | --- |
| `--lead-p P` | Sets the significance threshold for index SNPs in `standard` and for reporting significant block leads in `region`. | `5e-8` |
| `--candidate-p P` | Sets the maximum GWAS P value for candidate SNPs in standard clumping. | `0.05` |
| `--remove-mhc`, `--no-remove-mhc` | Enables or disables build-specific MHC exclusion for the selected locus methods. | Enabled. |
| `--ld-folder PATH` | Supplies the indexed pairwise LD directory, including its manifest, variant inventories, and any reverse LD indexes required by its orientation. | Required for `standard`. |
| `--tabix PATH` | Selects the tabix executable used to query the standard LD reference. | `tabix` |
| `--r2-clump R2` | Sets the LD threshold for identifying independent significant SNPs. | `0.6` |
| `--r2-lead R2` | Sets the LD threshold for the second pass, which identifies lead SNPs. | `0.1` |
| `--ld-window-kb KB` | Sets the maximum distance from an index SNP for assigning LD partners, in kilobases. | `250` kb |
| `--merge-dist BP` | Sets the maximum gap between LD boundaries for merging them into a genomic risk locus, in base pairs. | `250000` bp |
| `--missing-index-action ACTION` | Uses `warning_skip` to exclude and audit significant index SNPs that fail LD-reference inventory checks, or `error` to stop. A verified index with no qualifying LD partners is retained as a self row. | `warning_skip` |
| `--missing-chromosome-action ACTION` | Uses `warning` to skip a chromosome with significant variants and an incomplete LD reference, or `error` to stop. | `warning` |

The allele-aware reference inventory checks each significant index. The
default `warning_skip` policy excludes indexes that are missing,
allele-incompatible, or below the standard-reference MAF floor. The packaged
value is `0.00001` in `modules.locus_analysis.minimum_reference_maf` and also
applies to LD partners. A verified index without a qualifying partner is
retained as a self row with r² = 1.

The default missing-chromosome policy skips a chromosome with significant
variants when its required LD resources are missing or empty. The result
is marked `partial_reference`. A chromosome without variants passing
`--lead-p` does not require those chromosome files.

### MHC exclusion

When `remove_mhc: true`, the configured Genome Reference Consortium coordinates
are applied and the excluded-row count is logged:

- GRCh37: chromosome 6, 28,477,797–33,448,354.
- GRCh38: chromosome 6, 28,510,120–33,480,577.

For `cojo-slct`, PostGWAS derives the MHC exclusion IDs directly from the
matched BIM and passes the resulting configured file to GCTA before stepwise
selection. A selected MHC signal is therefore treated as a failed invariant,
not silently removed after model fitting.

### GCTA-COJO selection and physical loci

The GCTA settings use `modules.gcta_cojo`. The post-selection grouping
distance uses `modules.locus_analysis.cojo.merge_distance_bp`. PostGWAS
resolves the configured GCTA executable automatically. By default it looks
for `gcta64` on `PATH`.

| Option | What it does | Default or requirement |
| --- | --- | --- |
| `--cojo-reference-prefix PREFIX` | Supplies the shared prefix of the build- and ancestry-matched PLINK `.bed`, `.bim`, and `.fam` files. | Required for `cojo-slct`. |
| `--cojo-minimum-reference-overlap FRACTION` | Sets the minimum fraction of formatted GWAS variants with both the SNP ID and complete allele pair matching the BIM. | `0.7` |
| `--cojo-p P` | Sets the significance threshold for GCTA stepwise selection. | `5e-8` |
| `--cojo-window-kb KB` | Sets the GCTA model window in kilobases. GCTA assumes complete linkage equilibrium beyond this distance. | `10000` kb |
| `--cojo-collinear R2` | Sets the multiple-regression R² collinearity cutoff for testing a candidate against selected SNPs. | `0.9` |
| `--cojo-diff-freq FRACTION` | Sets the maximum absolute difference in A1 frequency between the GWAS and LD reference. | `0.2` |
| `--cojo-maf FRACTION` | Sets the minimum MAF in the GCTA LD reference. | `0.01` |
| `--cojo-gc` | Enables GCTA genomic control. | Off. |
| `--cojo-gc-lambda LAMBDA` | Supplies an explicit genomic-inflation factor and enables genomic control. | Unset. |
| `--cojo-chromosome NUMBER` | Restricts GCTA candidate selection to a numeric chromosome code from 1 through 100. | Unset. |
| `--cojo-merge-dist BP` | Sets the maximum gap between consecutive selected signals grouped in the same physical locus. Applied after model fitting. | `250000` bp |

**GCTA selection and physical grouping.** When chromosome-parallel selection
is available, each worker receives the complete GCTA `.ma` file and uses
GCTA's `--chr` option to restrict candidate selection. The live progress bar
updates as chromosomes finish and leaves one completion or failure line.
Chromosome details remain in the run log. After GCTA finishes,
PostGWAS groups consecutive selected signals on the same chromosome. A gap
of up to `--cojo-merge-dist` stays in the same locus, including a gap exactly
at the cutoff.

**Index signal.** The default uses the smallest marginal GWAS P value within
each physical locus. Set `modules.locus_analysis.cojo.index_pvalue: joint`
to use the joint P value instead. Both statistics remain in the result tables.

**Native outputs.** The default
`modules.locus_analysis.cojo.parallel_output_contract: selection_only`
retains the validated joint selection results and LD matrix when GCTA selects
signals. For chromosome-parallel runs, select `complete` to also run the
separate conditional analysis and retain its `.cma.cojo` table. See
[Outputs](#outputs) for the file layout.

### Allele handling

The GWAS conversion keeps VCF `REF` as the non-effect allele, VCF `ALT` as the
effect allele, and leaves effect size and effect-allele frequency unchanged.
An allele-order-independent ID is used only for matching GWAS and LD records;
it never changes the scientific allele columns. Duplicate canonical variants
with opposite effect-allele orientation cause a hard error. No automatic allele
flip, beta sign change, or frequency transformation is performed.

## Outputs

Start with the **Locus Analysis HTML report** to compare the selected methods,
inspect searchable locus and signal tables, and review reference coverage.
The summary CSV records the method and chromosome counts and the paths to
the complete result files.

### Output directory

The example below uses the packaged filenames for dataset `STUDY`,
population `EUR`, and all three methods. `NN` is the Locus Analysis stage
number, so this all-method example writes `03_locus_analysis/`. The tree
shows the main files and groups subordinate COJO files
by directory. Only selected methods produce their corresponding outputs.

```text
results/loci/
└── 03_locus_analysis/
    ├── reports/
    │   ├── STUDY_EUR_Locus_Analysis_Report.html
    │   └── STUDY_EUR_Locus_Analysis_Summary.csv
    ├── STUDY_EUR_vcf.tsv.gz
    ├── STUDY_LDpruned_EUR.tsv
    ├── STUDY_LDpruned_EUR_sig.tsv
    ├── STUDY_EUR_GenomeWideSignificant_Outside_LD_Regions.tsv
    ├── STUDY_EUR_formatted.tsv
    ├── STUDY_EUR_GenomicRiskLoci_Summary.txt
    ├── STUDY_EUR_GenomicRiskLoci_Hierarchy.txt
    ├── STUDY_EUR_IndSig_Clusters_Boundaries.txt
    ├── STUDY_EUR_Lead_Clusters_LD_Only.txt
    ├── STUDY_EUR_LD_Reference_Exclusions.tsv
    ├── STUDY_EUR_COJO_Selected_Signals.tsv
    ├── STUDY_EUR_COJO_Loci.tsv
    ├── STUDY_EUR_COJO_Excluded_Variants.txt
    ├── cojo/
    │   ├── formatter/
    │   ├── raw/
    │   ├── results/
    │   ├── logs/
    │   ├── run_metadata/
    │   └── chromosomes/
    ├── logs/
    │   ├── STUDY_EUR_locus_analysis.log
    │   ├── STUDY_EUR_ld_clump_region.log
    │   └── STUDY_EUR_ld_clump_standard.log
    └── run_metadata/
        └── STUDY_EUR_locus_analysis_resolved.yaml
```

### What the files contain

| Method | File or directory | Use it to |
| --- | --- | --- |
| All | `*_Locus_Analysis_Report.html` and `*_Locus_Analysis_Summary.csv` | Compare method and chromosome counts, inspect searchable loci and signals, and find the source tables. The HTML also shows thresholds, warnings, and reference coverage. |
| Region | `*_vcf.tsv.gz`, `*_LDpruned_EUR.tsv`, and `*_LDpruned_EUR_sig.tsv` | Trace the extracted GWAS records, all retained representatives, and the subset that reached genome-wide significance. |
| Region | `*_GenomeWideSignificant_Outside_LD_Regions.tsv` | Find genome-wide significant variants without the configured population LD-block annotation. The table has a header even when no variants qualify. |
| Standard | `*_formatted.tsv` | Inspect the formatted association records used for standard clumping. |
| Standard | `*_GenomicRiskLoci_Summary.txt` and `*_GenomicRiskLoci_Hierarchy.txt` | Find merged genomic risk loci and trace the lead and independent significant SNPs assigned to each locus. |
| Standard | `*_IndSig_Clusters_Boundaries.txt` and `*_Lead_Clusters_LD_Only.txt` | Inspect each independent signal’s LD-defined boundaries and the lead clusters. The lead-cluster table is written when loci exist. |
| Standard | `*_LD_Reference_Exclusions.tsv` | See which candidate index variants or chromosomes were excluded and why. A coordinate overlap with a reported locus does not establish LD membership. The table has a header even when there are no exclusions. |
| COJO | `*_COJO_Selected_Signals.tsv` | Review the normalized GCTA statistics, selected signal IDs, locus assignments, and index signal markers. |
| COJO | `*_COJO_Loci.tsv` | Find physical locus bounds, representative signals, marginal and joint P values, and all selected members. |
| COJO | `*_COJO_Excluded_Variants.txt` | Identify the exact excluded variants when the run requires an exclusion list. |
| COJO | `cojo/formatter/` and `cojo/results/` | Find the GCTA-ready `.ma` input, formatter report, and normalized GCTA results. |
| COJO | `cojo/raw/` | Inspect the GCTA log and, when signals are selected, the raw joint results and LD matrix. The `.cma.cojo` file is retained only under the `complete` parallel-output contract. |
| COJO | `cojo/chromosomes/`, `cojo/logs/`, and `cojo/run_metadata/` | Review per-chromosome artifacts when parallel selection runs, plus the GCTA service log and run metadata. |
| All | `logs/` and `run_metadata/` | Check the commands, resolved settings, runtime, and warnings for the selected methods. |

A standard result marked `partial_reference` can contain valid loci, but
some significant candidates or chromosomes were excluded. Check the reference
exclusion table before interpreting coverage. The run fails if every
significant variant is excluded. File locations can be configured through
`modules.locus_analysis.output_layout`.

## Next steps

### Interpretation

Lead and independent variants represent association structure under the
selected thresholds and reference panel. A lead variant is not necessarily the
causal variant. Compare the locus summaries with the method-specific log before
using the results for fine-mapping or gene prioritisation.

COJO-selected signals are conditionally independent under GCTA's approximate
joint model and the supplied PLINK panel. They are not FUMA lead SNPs or FUMA
independent significant SNPs. COJO physical loci are a reporting layer over the
unchanged selected set; they are not LD-expanded FUMA boundaries. The current
fine-mapping pipeline continues to consume only the `standard` result.

### Common problems

- Region pruning requires the selected population’s LD-block INFO field. If it
  is missing after annotation, check that `--ld-block-populations` includes the
  pruning `--population`.
- The `standard` method marks results `partial_reference` when a required
  chromosome LD table, reverse sidecar, inventory, or tabix index is absent
  under the default warning policy; strict `error` mode fails instead. A
  missing or incompatible `ld_reference.yaml` is always fatal.
- Low study/reference variant overlap commonly indicates mismatched build,
  ancestry, identifiers, or allele representation.
- Many `allele_mismatch` exclusions usually indicate that the LD panel uses the
  opposite genomic strand; check the panel's build and strand rather than
  flipping study effects automatically.
- Opposite effect-allele orientations for duplicate canonical variants are
  rejected rather than silently flipped.
- `cojo-slct` fails before VCF formatting when the PLINK prefix is missing,
  incomplete, build-incompatible, or uses an unsupported BIM identifier
  convention. A low GWAS/BIM overlap usually indicates an ID or build mismatch.
- A small `.fam` panel is allowed with the existing prominent GCTA warning;
  selected signals should be interpreted cautiously because LD estimates are
  less stable.

### Limitations

Results depend on ancestry matching, genome build, reference coverage,
P/r²/distance thresholds, and the selected method. Region blocks and
FUMA-style standard loci use different definitions and should not be treated
as interchangeable. COJO signals and physical intervals are a third definition
and must also remain labelled separately. LD clumping identifies representative
signals; it does not establish causality.

### What the analysis does

PostGWAS supports one or more configured methods:

- `region` keeps the strongest variant in each population-specific annotated
  LD block.
- `standard` performs two r² clumping passes and merges nearby LD boundaries
  into genomic risk loci.
- `cojo-slct` uses the existing GCTA-COJO stepwise-selection implementation,
  preserves every selected signal and its marginal and joint statistics, and
  groups nearby selected signals into physical loci after model fitting.

The `region` and `standard` methods rank variants by `LP` (-log10 P) rather than
by a recovered P value. For sufficiently large LP, conversion to a Float64 raw
P value underflows to `0.0`. Ranking directly by LP preserves distinctions
between those extreme associations instead of creating artificial ties.

Every selected method is required to succeed. A failed method makes the command
fail, and analysis outputs created or changed during the attempt are renamed
with a `.partial.<run-id>` suffix.

### Processing steps

1. Validate the input GWAS-VCF fields, embedded sample, genome build, and
   indexed record count.
2. Validate the selected reference contracts. For `region`, this is the
   population LD-block INFO declaration in the VCF. For `standard`, this is
   the versioned manifest, build, population, LD window, r²/MAF floors,
   orientation, and allele-order contract. For `cojo-slct`, this is the PLINK
   BED/BIM/FAM set, complete BIM scan and identifier convention, reference
   sample count, and supported GCTA runtime. Standard per-chromosome files are
   checked after the significant chromosomes are known because chromosomes
   without a variant at `lead_pvalue` do not require a reference file.
3. Extract the configured biallelic GWAS fields without changing allele
   orientation or effect statistics.
4. For `region`, audit genome-wide-significant variants without the configured
   population LD-block annotation, select the strongest-LP variant per
   annotated LD block, and write both complete and genome-wide-significant
   pruned results.
5. For `standard`, process chromosomes in a memory-bounded worker pool,
   validate indexes against the inventory, batch both LD endpoint directions,
   and apply the two configured FUMA-style r² clumping stages.
6. For `cojo-slct`, create the canonical GCTA `.ma` file through the existing
   formatter, run the existing GCTA `--cojo-slct` service, merge and validate
   each chromosome's selected signals and joint statistics, and group those
   signals using `cojo.merge_distance_bp`. Under the packaged
   `selection_only` output contract, do not run the scientifically separate
   genome-wide `--cojo-cond` analysis or publish its `.cma.cojo` table.
7. Define standard association boundaries, merge loci within the configured distance,
   renumber loci, and validate method outputs.
8. Render one reconciled terminal summary, machine-readable CSV, and
   self-contained HTML report from the validated in-memory method results, then
   finalise the canonical log. Reporting does not reread the VCF or LD files and
   does not recalculate variants, LD, or loci.

The subordinate `LD clumping analysis progress` display uses the shared
PostGWAS stage-progress system. It reports input GWAS-VCF validation and
method-specific reference validation as separate timed stages, followed by each
selected clumping method and report publication. Their aligned outcomes show
the validated input and reference evidence described above. A failed method
leaves the progress below 100% and identifies the failed stage; report
publication reaches 100% only after both report files have been written
successfully.

The final terminal summary identifies each selected method by its CLI name
(`region`, `standard`, or `cojo-slct`) and places its main result first.
Partial LD-reference coverage is identified as a standard-clumping limitation.
COJO warning counts and key reference diagnostics appear in its section, with
the full warning text and model settings in the detailed reports.

Standard LD clumping shows live stage progress and one final terminal summary
with GWS variants supplied, retained, and excluded, plus independent significant
SNPs, lead SNPs, and genomic risk loci. Exclusions are grouped by LD-reference
reason. If any GWS variants were excluded, the summary explains that missing
usable LD prevented them from being clumped. Chromosome-level counts and
diagnostics remain in the logs. The HTML report includes the relationship
between excluded variants and the reported locus boundaries.

After final locus merging and global locus numbering, PostGWAS compares every
excluded significant index with the inclusive `CHR:START-END` boundaries of
the reported loci. The audit distinguishes
`inside_reported_locus_boundary` from
`outside_all_reported_locus_boundaries` and records an overlapping genomic
locus ID when present. This is coordinate containment only: because the index
failed reference validation, it is never relabelled as an LD member and did not
contribute to clumping, locus boundaries, or locus seeding. Missing-reference
chromosomes necessarily classify outside all reported boundaries because no
locus is created for a skipped chromosome.
