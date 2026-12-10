# Run GCTA-COJO

<a id="gcta-cojo"></a>

<a id="purpose"></a>

GCTA-COJO identifies which signals within a GWAS locus are independently
associated after accounting for linkage disequilibrium (LD) between nearby
variants, using only summary statistics and an LD reference. PostGWAS wraps the
official GCTA `--cojo-*` analyses.

<a id="when-to-use-it"></a>

Use GCTA-COJO to resolve how many independent signals exist within an
associated region, to test SNPs conditional on known lead variants, or to fit a
pre-specified SNP set jointly. These modes condition on variants within one
GWAS; they are not mtCOJO, which conditions one trait on the genetically
predicted effects of other traits, and they are not COJO-SBLUP.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
  - [Command syntax](#command-syntax)
  - [Direct mode](#direct-mode)
    - [Stepwise selection (`slct`, the default)](#stepwise-selection-slct-the-default)
    - [Fixed-count selection (`top_snps`)](#fixed-count-selection-top_snps)
    - [Joint model for a specified SNP list (`joint`)](#joint-model-for-a-specified-snp-list-joint)
    - [Conditional association (`cond`)](#conditional-association-cond)
  - [Pipeline mode](#pipeline-mode)
    - [Stepwise selection](#stepwise-selection)
    - [Fixed-count selection](#fixed-count-selection)
    - [Joint model for a specified SNP list](#joint-model-for-a-specified-snp-list)
    - [Conditional association](#conditional-association)
- [CLI options](#cli-options)
- [Outputs](#outputs)
  - [QC and logs](#qc-and-logs)
- [Next steps](#next-steps)
  - [Interpretation](#interpretation)
  - [Common problems](#common-problems)
  - [Limitations](#limitations)
  - [What the analysis does](#what-the-analysis-does)
  - [Processing steps](#processing-steps)
  - [Scientific references](#scientific-references)

## Input requirements

- A GCTA `.ma` file (direct mode) or a harmonised, single-sample PostGWAS VCF
  (pipeline mode).
- An ancestry-matched PLINK BED/BIM/FAM LD reference sharing the GWAS's genome
  build, variant IDs, and compatible alleles. PostGWAS requires the build and
  reference population to be declared explicitly and does not infer ancestry
  from filenames.
- Optional SNP-list files for `condition_snps`, `joint_snps`, `cojo_extract`,
  and `cojo_exclude` (Parameters). Each is a plain-text file with one SNP ID
  per line, using the same identifier convention as the PLINK BIM and the `.ma`
  `SNP` column.

Genome build and chromosome convention: declared explicitly, never inferred.
Population/ancestry/LD-reference compatibility: the LD reference population
must match the GWAS ancestry; PostGWAS reports a warning rather than silently
changing the analysis when the configured reference-sample-size threshold is
not met. Variant identifiers and allele convention: SNP ID plus complete
unordered allele pair, checked against the BIM as above. Sample-size
definition: GCTA reads `N` as a numeric value, so per-SNP effective sample
sizes may be non-integer; `N` must be at least `minimum_summary_sample_size`
(default 10, GCTA's own floor, not configurable below it). File schema: direct
mode accepts either GCTA's official `.ma` header or the canonical formatter
header recorded in the resolved configuration, and rejects non-finite
statistics, frequencies outside `(0, 1)`, non-positive standard errors, and
p-values outside `[0, 1]` before starting COJO.

When the GCTA-usable fraction is below `minimum_reference_overlap_fraction`
(default 0.70), the run stops with separate counts for absent IDs and shared
IDs with incompatible alleles. When it is at or above the threshold, absent
BIM IDs are reported and excluded; shared IDs with incompatible allele pairs
are written to a checksummed exclusion artifact, merged with any user
`cojo_exclude` list, and supplied through one GCTA `--exclude` argument. The
original complete `.ma` file is never modified, because GCTA uses the full
summary-statistic set to estimate phenotypic variance. Every explicitly
requested conditioning, joint, or extract SNP must be GCTA-usable even when the
overall usable fraction passes.

## Command examples

<a id="command"></a>

### Command syntax

```console
postgwas gcta_cojo --help
postgwas pipeline --modules gcta_cojo --help
```

### Direct mode

Each example consumes a complete `.ma` file and a matching PLINK BED/BIM/FAM
prefix.

#### Stepwise selection (`slct`, the default)

Runs `--cojo-slct` and selects independently associated signals by stepwise
regression.

```console
postgwas gcta_cojo \
  --cojo-file study.ma \
  --cojo-reference-prefix reference/EUR_ld \
  --genome-build GRCh37 \
  --cojo-reference-population EUR \
  --dataset-id STUDY \
  --output-directory results/cojo_slct
```

#### Fixed-count selection (`top_snps`)

Runs `--cojo-top-SNPs N` without a p-value stopping threshold. Supplying
`--cojo-top-snps` implies this mode when `--cojo-mode` is omitted; `10` below
is the requested maximum number of selected signals, not a significance
threshold.

```console
postgwas gcta_cojo \
  --cojo-file study.ma \
  --cojo-mode top_snps \
  --cojo-top-snps 10 \
  --cojo-reference-prefix reference/EUR_ld \
  --genome-build GRCh37 \
  --cojo-reference-population EUR \
  --dataset-id STUDY \
  --output-directory results/cojo_top_snps
```

#### Joint model for a specified SNP list (`joint`)

Requires `--joint-snps` and fits that extracted set together with
`--cojo-joint`.

```console
postgwas gcta_cojo \
  --cojo-file study.ma \
  --cojo-mode joint \
  --joint-snps model_snps.txt \
  --cojo-reference-prefix reference/EUR_ld \
  --genome-build GRCh37 \
  --cojo-reference-population EUR \
  --dataset-id STUDY \
  --output-directory results/cojo_joint
```

#### Conditional association (`cond`)

Requires `--condition-snps` and runs `--cojo-cond` for all included SNPs
conditional on that list. Supplying `--condition-snps` implies `cond` mode when
`--cojo-mode` is omitted.

```console
postgwas gcta_cojo \
  --cojo-file study.ma \
  --cojo-mode cond \
  --condition-snps lead_snps.txt \
  --cojo-reference-prefix reference/EUR_ld \
  --genome-build GRCh37 \
  --cojo-reference-population EUR \
  --dataset-id STUDY \
  --output-directory results/cojo_cond
```

A conditioning or joint-model SNP must not also occur in `--cojo-exclude`.
PostGWAS verifies the SNPs GCTA actually writes after fitting: the
`.given.cojo` set must exactly equal `condition_snps`, and the joint
`.jma.cojo` set must exactly equal `joint_snps`. This catches silent loss
caused by MAF, frequency, chromosome, extract/exclude, allele, or
LD-reference filters.

### Pipeline mode

Supply an indexed, single-sample PostGWAS-harmonised VCF, the compatible PLINK
reference, and any analysis-specific SNP list. The pipeline inspects the PLINK
BIM, selects its homogeneous `rsid` or configured coordinate-and-allele
identifier convention, and asks the formatter to write the shared GCTA `.ma`
file with that identifier type before running COJO; do not pass `--cojo-file`
in this mode. The formatter runs once, and because the `.ma` schema is shared
across COJO modes, its columns do not change by analysis.

#### Stepwise selection

```console
postgwas pipeline \
  --modules gcta_cojo \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --cojo-reference-prefix reference/EUR_ld \
  --genome-build GRCh37 \
  --cojo-reference-population EUR \
  --dataset-id STUDY \
  --output-directory results/cojo_slct_pipeline
```

#### Fixed-count selection

```console
postgwas pipeline \
  --modules gcta_cojo \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --cojo-mode top_snps \
  --cojo-top-snps 10 \
  --cojo-reference-prefix reference/EUR_ld \
  --genome-build GRCh37 \
  --cojo-reference-population EUR \
  --dataset-id STUDY \
  --output-directory results/cojo_top_snps_pipeline
```

#### Joint model for a specified SNP list

```console
postgwas pipeline \
  --modules gcta_cojo \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --cojo-mode joint \
  --joint-snps model_snps.txt \
  --cojo-reference-prefix reference/EUR_ld \
  --genome-build GRCh37 \
  --cojo-reference-population EUR \
  --dataset-id STUDY \
  --output-directory results/cojo_joint_pipeline
```

#### Conditional association

```console
postgwas pipeline \
  --modules gcta_cojo \
  --vcf STUDY_GRCh37_merged.vcf.gz \
  --cojo-mode cond \
  --condition-snps lead_snps.txt \
  --cojo-reference-prefix reference/EUR_ld \
  --genome-build GRCh37 \
  --cojo-reference-population EUR \
  --dataset-id STUDY \
  --output-directory results/cojo_cond_pipeline
```

In pipeline mode, the progress title, formatter table, terminal summary,
canonical log, and HTML report identify the resolved downstream analysis — for
example, `GCTA-COJO top-SNP selection (10 SNPs requested)` — instead of
showing only the generic GCTA schema name.

## CLI options

Run `postgwas pipeline --modules gcta_cojo --help` for workflow-specific
options and required inputs. Use the standalone command's `--help` when
running a direct example.

<a id="parameters"></a>

Export the canonical YAML and edit it for reusable runs:

```console
postgwas config export --module gcta_cojo --style full --output gcta_cojo.yaml
```

| Parameter | CLI option | Default | Description |
|---|---|---|---|
| `mode` | `--cojo-mode` | `slct` | `slct`, `top_snps`, `joint`, or `cond` |
| `analysis.top_snp_count` | `--cojo-top-snps` | `10` | Maximum independent signals requested in `top_snps` mode |
| `analysis.significance_threshold` | `--cojo-p` | `5e-8` | Genome-wide significance threshold used by `cojo-slct` |
| `analysis.window_kb` | `--cojo-window-kb` | `10000` | LD-window distance beyond which GCTA assumes complete linkage equilibrium |
| `analysis.collinearity_cutoff` | `--cojo-collinear` | `0.9` | Multiple-regression R² collinearity cutoff |
| `analysis.frequency_difference_max` | `--cojo-diff-freq` | `0.2` | Maximum A1-frequency difference between GWAS and LD reference |
| `analysis.reference_maf_min` | `--cojo-maf` | `0.01` | Minimum MAF retained from the LD reference |
| `analysis.genomic_control` | `--cojo-gc` | `false` | Enable GCTA genomic control for p-values (opt-in) |
| `analysis.genomic_control_lambda` | `--cojo-gc-lambda` | `null` | Explicit inflation factor; supplying it enables `--cojo-gc` |
| `analysis.chromosome` | `--cojo-chromosome` | `null` | Numeric chromosome code (1–100) passed to GCTA `--chr` |
| `input_validation.minimum_reference_overlap_fraction` | `--cojo-minimum-reference-overlap` | `0.70` | Minimum fraction of `.ma` variants that must be GCTA-usable |
| `input_validation.minimum_summary_sample_size` | — | `10` | GCTA's own floor; not configurable below it |
| `reference.prefix` | `--cojo-reference-prefix` | `null`, required | PLINK BED/BIM/FAM LD-reference prefix |
| `reference.population` | `--cojo-reference-population` | `null`, required | LD-reference population code |
| `inputs.condition_snps` | `--condition-snps` | `null` | Required for `cond` mode |
| `inputs.joint_snps` | `--joint-snps` | `null` | Required for `joint` mode |
| `inputs.extract_snps` | `--cojo-extract` | `null` | Cannot combine with `joint` mode |
| `inputs.exclude_snps` | `--cojo-exclude` | `null` | — |
| `chromosome_execution.enabled` | — | `true` | Automatic per-chromosome execution for genome-wide `slct` |
| `chromosome_execution.max_workers` | — | `auto` | See Processing steps |
| `chromosome_execution.minimum_memory_gb_per_worker` | — | `1.0` | Memory floor per chromosome worker |
| `chromosome_execution.memory_safety_factor` | — | `1.25` | Multiplier applied to the measured memory pilot |
| `chromosome_execution.failed_chromosome_retries` | — | `1` | Retries for a failed chromosome |
| `chromosome_execution.retry_max_workers` | — | `1` | Worker cap during a retry |
| `reporting.top_result_count` | `--cojo-top-results` | `10` | Lowest-P findings shown at completion |
| `reporting.finding_threshold` | `--cojo-finding-threshold` | `5e-8` | Threshold for the terminal findings summary only |
| `minimum_gcta_version` | `--gcta` (executable) | `1.94.1` | Minimum accepted GCTA version |

GCTA's supported parameter ranges are schema-validated, including `--cojo-p`
`(0, 0.05]`, `--cojo-top-snps` `1..10000`, `--cojo-window-kb` `1..100000`,
`--cojo-collinear` `[0.01, 0.99]`, an explicit genomic-control lambda
`[1, 10]`, `--cojo-diff-freq` `[0, 1]`, `--cojo-maf` `[0, 0.5]`, and numeric
chromosome codes `1..100`. The generic `--seed` is retained for the common
PostGWAS interface, but native COJO is deterministic for fixed inputs,
parameters, LD reference, and GCTA version, and does not consume it.

GCTA advises using all available GWAS summary variants because COJO uses them
to estimate phenotypic variance; restrict the tested region with
`--cojo-extract` or `--cojo-chromosome` instead of pre-filtering the `.ma`
input. GCTA also recommends an LD reference drawn from the GWAS cohort or a
large participating cohort, and suggests more than 4,000 reference samples; it
does not recommend HapMap or 1000 Genomes panels for COJO because their sample
sizes are small. Genomic inflation can reflect polygenicity as well as
confounding, so genomic control is not enabled by default; enable it only when
justified for the supplied GWAS.

## Outputs

| Output | Description | Important columns | Interpretation |
|---|---|---|---|
| `results/{dataset_id}_{mode}_gcta_cojo.tsv` | Normalized result table | `bJ`/`bJ_se`/`pJ` (slct/top_snps/joint) or `bC`/`bC_se`/`pC` (cond); `estimation_status` | `not_estimable_collinearity` marks rows GCTA could not estimate because of excess multivariate correlation with the conditioning set |
| `raw/{dataset_id}_{mode}.jma.cojo` | GCTA joint-fit results | `bJ`, `bJ_se`, `pJ` | Retained for stepwise, fixed-count, and joint runs |
| `raw/{dataset_id}_{mode}.cma.cojo` | GCTA conditional results | `bC`, `bC_se`, `pC` | Retained for standalone stepwise/fixed-count runs and conditional runs; omitted for an internal `selection_only` run |
| `raw/{dataset_id}_{mode}.ldr.cojo` | GCTA LD-correlation matrix | — | Retained alongside `.jma.cojo` |
| `raw/{dataset_id}_{mode}.given.cojo` | Conditioning SNPs GCTA actually used | — | Verified to exactly equal `condition_snps` |
| `raw/{dataset_id}_{mode}.allele_mismatch.exclude.txt` | Deterministic union of allele-incompatible IDs and any user exclusion list | — | Written only when allele-incompatible shared IDs are found |
| `raw/{dataset_id}_{mode}.log` | Native GCTA log | — | — |
| `run_metadata/resolved_config.yaml`, `run_metadata/{dataset_id}_{mode}_gcta_cojo_completion.yaml` | Resolved configuration and checksummed completion manifest | — | Completion identity includes the GCTA version and checksummed executable plus PostGWAS, Python, and platform identity |

A stepwise or fixed-count run for which GCTA explicitly reports that no SNP
was selected is a valid zero-row result, not a missing-output failure; its
normalized table, log, warning, metrics, and completion manifest remain
resumable.

### QC and logs

The final terminal block reports mode, reference population and sample size,
BIM ID type, input/reference overlap, main findings, warnings, output paths,
and any failure reason. For conditional output, GCTA documents `NA`
conditional estimates when the multivariate correlation with the
conditioning variants exceeds its collinearity rule; PostGWAS preserves these
rows, labels them `not_estimable_collinearity`, and reports their count. When
`--cojo-gc` is enabled, PostGWAS validates and preserves GCTA's native
`p_GC`, `pJ_GC`, and `pC_GC` column names instead of relabelling them.

## Next steps

### Interpretation

`bJ`/`bJ_se`/`pJ` describe the joint multi-SNP model fit on the selected or
supplied SNP set; `bC`/`bC_se`/`pC` describe each tested SNP's association
conditional on the supplied conditioning set. Neither statistic is a marginal
(single-SNP) association estimate. A `not_estimable_collinearity` row reflects
excess correlation with the conditioning SNPs, not evidence against
association.

### Common problems

| Problem or error | Likely cause | How to check | Solution |
|---|---|---|---|
| Run stops before GCTA starts | GCTA-usable overlap below `minimum_reference_overlap_fraction` | Reported counts of absent IDs and incompatible-allele IDs | Confirm the GWAS and LD reference share genome build, ancestry, and variant-ID convention |
| `.given.cojo` or `.jma.cojo` SNP set does not match the requested list | MAF, frequency, chromosome, extract/exclude, allele, or LD-reference filters silently dropped a requested SNP | PostGWAS verification step (fails the run) | Relax the dropping filter or remove the SNP from the requested list |
| Many `not_estimable_collinearity` rows | Conditioning SNPs are in high LD with the tested region | `--cojo-collinear` cutoff and LD reference | Expected GCTA behavior; not a PostGWAS error |
| `--cojo-extract` combined with `joint` mode rejected | `--joint-snps` already defines that mode's GCTA `--extract` list | CLI validation error | Use only one of `--cojo-extract` or `--joint-snps` in `joint` mode |

### Limitations

GCTA-COJO assumes the supplied LD reference accurately represents the GWAS
cohort's LD structure; a mismatched or underpowered reference (fewer than
roughly 4,000 samples, per GCTA's own guidance) can bias both selection and
conditional estimates. The module does not implement mtCOJO (cross-trait
conditioning) or COJO-SBLUP.

### What the analysis does

PostGWAS builds or accepts a GCTA summary-statistics `.ma` file (`SNP A1 A2 freq
b se p N`), checks it against a PLINK LD reference, and runs one of four native
GCTA COJO analyses. `A1` is the effect allele, `A2` is the other allele, `freq`
is the `A1` frequency, and `b` is the regression coefficient; for a case-control
GWAS, `b` must be `log(OR)`, not the odds ratio. In pipeline mode the effect
allele is always VCF `ALT`. Direct mode cannot infer whether `A1` is REF or ALT
and records it only as the supplied effect allele.

Reference compatibility is assessed across all `.ma` rows before GCTA starts. A
variant is **GCTA-usable** only when its SNP ID occurs in the BIM and its
complete unordered allele pair matches the BIM allele pair. PostGWAS does not
strand-complement or relabel alleles during this check: the pipeline contract is
a harmonised GWAS-VCF and a build-matched, standardised reference, so
widespread strand disagreement indicates incompatible inputs rather than
something to guess away. GCTA's own COJO reader checks only the summary-statistic
A1 against the genotype alleles and does not validate the complete A1/A2 pair;
the PostGWAS full-pair check and exclusion prevent a partial allele match from
being accepted ambiguously.

### Processing steps

Genome-wide `slct` runs use automatic chromosome execution by default. This
applies only when `analysis.chromosome` is unset and the GCTA-usable
`.ma`/BIM overlap contains more than one unique positive numeric chromosome.
`top_snps`, `joint`, `cond`, an explicitly selected chromosome, and non-numeric
or mixed chromosome labels retain the single-command path, because an
unrecognised chromosome label must never be silently omitted.

1. Every chromosome worker receives the complete `.ma` file and the same PLINK
   reference, exclusions, thresholds, and analysis settings; only GCTA's
   `--chr` candidate restriction differs, following GCTA's recommendation to
   retain all available summary variants for phenotypic-variance estimation
   while selecting chromosome by chromosome.
2. PostGWAS starts the chromosome with the largest GCTA-usable variant count
   alone as a memory pilot and samples the GCTA process plus descendant
   processes where the operating system exposes them. Planned memory per
   worker is the larger of the configured floor and the measured peak times
   the configured safety factor.
3. Worker count is the smallest of: the number of remaining chromosomes;
   `execution.threads / chromosome_execution.threads_per_worker`; available
   `execution.memory_gb` after subtracting the PostGWAS parent process; and
   `chromosome_execution.max_workers` (unless `auto`). If neither the GCTA
   root process nor its tree can be measured, execution continues
   conservatively with one chromosome worker at a time.
4. A failed chromosome is retried without rerunning successful chromosomes,
   bounded by `failed_chromosome_retries` and `retry_max_workers`; an
   exhausted chromosome fails the run, and staged files are not published.
5. Results are merged in numeric chromosome order. Per-chromosome LD matrices
   are combined as a block-diagonal matrix, because variants on different
   chromosomes do not share physical LD.
6. Standalone `postgwas gcta_cojo` then runs one genome-wide `--cojo-cond`
   analysis using the merged selected-SNP list, so its public output contract
   also includes the separate `.cma.cojo` conditional table, including tested
   variants on chromosomes where no signal was selected.

An internal consumer may request the narrower `selection_only` output
contract when it uses only the stepwise-selection results. Locus Analysis does
this by default, because it reads the normalized `.jma.cojo` for selected
signals, joint statistics, and physical loci, and never consumes
`.cma.cojo`. Skipping the separate `--cojo-cond` analysis cannot alter
`.jma.cojo`, the selected signal set, or downstream locus grouping. The
contract, reconstruction status, commands, memory measurements, worker
limits, attempts, and retry decisions are recorded in the canonical log and
completion manifest, so a selection-only run cannot be mistaken for a
complete conditional-output run.

```yaml
chromosome_execution:
  enabled: true
  max_workers: auto
  threads_per_worker: 1
  minimum_memory_gb_per_worker: 1.0
  memory_safety_factor: 1.25
  memory_poll_interval_seconds: 0.1
  failed_chromosome_retries: 1
  retry_max_workers: 1
```

`enabled: false` restores one genome-wide GCTA command. Increasing
`threads_per_worker` can reduce the number of simultaneous chromosomes, because
the scheduler always respects the resolved total thread budget. Raising the
memory floor or safety factor is conservative; lowering either allows more
workers but increases the risk of memory pressure. When the complete output
contract is requested, the final genome-wide conditional reconstruction is
deliberately sequential.

### Scientific references

- [Official GCTA documentation and COJO option contract](https://yanglab.westlake.edu.cn/software/gcta/)
- [GCTA upstream option parsing and validation](https://github.com/JianYang-Lab/GCTA/blob/main/main/option.cpp)
- [GCTA upstream COJO output implementation](https://github.com/JianYang-Lab/GCTA/blob/main/main/joint_meta.cpp)
- [Yang et al. 2012, conditional and joint analysis](https://doi.org/10.1038/ng.2213)
