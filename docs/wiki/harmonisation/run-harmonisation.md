# Run harmonisation

Use `postgwas harmonisation` to turn raw GWAS summary statistics into
reference-aligned GWAS-VCFs. The command reads the studies in your sample
sheet, checks their declared columns and statistics, determines their genome
build, and harmonises variants against the reference data. In the final
GWAS-VCF, the alternate allele (`ALT`) is the effect allele. Effect sizes and
reported effect-allele frequencies refer to `ALT`.

Harmonisation runs as a standalone command. Use its output VCF for
[downstream analyses](../core/pipeline-workflow.md) after reviewing the
harmonisation results.

[Command examples](#command-examples) · [CLI options](#cli-options) ·
[Allele-frequency references](#allele-frequency-references) ·
[Edit a YAML configuration](../../modules/harmonisation/configuration.md#create-a-run-configuration)

## Input requirements

- A [reviewed sample sheet](sample-sheet.md) and the GWAS files it lists.
  Each dataset needs exactly one EAF source and either an INFO source or an
  explicitly assigned `--fixed-info` value.
- The [harmonisation reference directory](../getting-started/resource-setup.md#harmonisation-resource-tree),
  including build-check tables, chromosome FASTA and dbSNP files, frequency
  panels, gene annotation, liftover chains, and the required indexes.
- The [installed software](../getting-started/installation.md), including
  `bcftools`, `tabix`, and the configured `bcftools liftover` plugin.

The examples use absolute paths. Replace them with paths on your machine
or with paths visible inside your container.

## Command examples

### Run every study using the defaults

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation
```

### Set the options on the command line

This example selects the `height` row, sets both reference panels explicitly,
and runs an accuracy check against the final VCF in the study's genome
build. It keeps the raw merged GWAS-to-VCF intermediate and uses the packaged
P-value policies explicitly. Adjust the reference population and computing
limits for your study and machine.

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --dataset-id height \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation \
  --orientation-af-source ALFA \
  --orientation-af-column EUR \
  --comparison-af-source ALFA \
  --comparison-af-column EUR \
  --threads 8 \
  --memory-gb 32 \
  --seed 10 \
  --zero-p-action recover \
  --z-p-tolerance-log10 1.0 \
  --zero-p-min-agreement-percent 95 \
  --raw-p-output-action floor \
  --raw-p-floor 1e-307 \
  --keep_gwas2vcf_intermediate \
  --validate \
  --resume
```

See [Create and edit `harmonisation.yaml`](../../modules/harmonisation/configuration.md#create-a-run-configuration)
when you want to save these settings or change an option available only in
YAML.

### Use a replacement frequency table when the input may be MAF

Supply both replacement options for a dataset whose selected study or
external frequency source may represent minor-allele frequency (MAF). PostGWAS
uses the replacement only when its reference checks support the MAF
interpretation and the replacement passes its own checks. This is separate
from supplying the dataset's initial frequency source in the sample sheet.
[Optional EAF replacement](../../modules/harmonisation/eaf_replacement.md)

```console
postgwas harmonisation \
  --sample-sheet /project/studies.csv \
  --dataset-id height \
  --resource-directory /project/references/harmonisation \
  --output-directory /project/results/harmonisation \
  --eaf-replacement-file '/project/references/replacement/{build}/panel_chr{chromosome}.tsv.gz' \
  --eaf-replacement-column EUR
```

The replacement file can also be a single table. Quote a path with
`{build}` or `{chromosome}` so PostGWAS can expand those placeholders. The
value column must contain the frequency of the allele declared by
`external_eaf_mapping.effect_allele`, which is `ALT` by default.

## Allele-frequency references

The two panel selectors serve different steps. They are independent, and both
default to **ALFA EUR** when you use the packaged settings.

| Reference | What it does | Available source names |
| --- | --- | --- |
| Orientation table | Supports allele orientation and checks whether the selected study frequency behaves like EAF or MAF. | `ALFA`, `wgs_ukb`, `panukb`, `1000G`, `fingen` |
| Comparison VCF | Supplies population-frequency annotations for the output VCF and reference frequencies for comparison. | `ALFA`, `1000G` |

Select the panel with `--orientation-af-source` or `--comparison-af-source`.
Then give the exact population column or VCF INFO field using the corresponding
column option. For
example, `--comparison-af-source ALFA --comparison-af-column EUR` selects the
ALFA comparison VCF and its `EUR` field. The path belongs in
`--resource-directory`. With the standard layout, the chromosome 1 files
for GRCh37 are:

```text
/project/references/harmonisation/GRCh37/default_af/tab_files/GRCh37_ALFA_freq_chr1.tsv.gz
/project/references/harmonisation/GRCh37/external_af/vcf_files/GRCh37_ALFA_freq_chr1.vcf.gz
```

Keep the index alongside each comparison VCF. Choose panels with the build,
alleles, and population coverage appropriate for the GWAS. The sample sheet
still supplies the study's initial allele-frequency source. For ALFA downloads
and preparation, see [Acquire harmonisation source data](../getting-started/resource-setup.md#acquire-harmonisation-source-data).
For custom file locations under the resource root, see
[Configure reference file paths](../../modules/harmonisation/configuration.md#configure-reference-file-paths).

## CLI options

Run `postgwas harmonisation --help` to see the options in your installed
version. Explicit CLI settings take precedence over the corresponding YAML
values.

### Inputs, outputs, and run control

| Option | What it does |
| --- | --- |
| `--sample-sheet PATH` | Required. Reads the reviewed CSV or TSV. |
| `--dataset-id ID` | Runs only the row with this exact ID. Omit it to run all rows. |
| `--resource-directory PATH` | Sets the reference root. Required unless `resources.root` is set in the run YAML. |
| `--output-directory PATH` | Sets the destination for results, logs, and the resolved configuration. The packaged default is `results`. |
| `--run-config PATH` | Loads a YAML file for this run. See [Create a run configuration](../../modules/harmonisation/configuration.md#create-a-run-configuration). |
| `--resume` | Reuses completed work after validating its checkpoint. Enabled by default. |
| `--overwrite` | Starts again and replaces previous run outputs covered by the overwrite policy. Takes precedence over resume. |
| `--hide-screen` | Hides PostGWAS progress in the terminal and keeps the saved screen log. |
| `--keep_gwas2vcf_intermediate` | Keeps the merged raw converter VCF and its index after successful validation. The final build-specific VCFs are retained either way. |
| `--exclude-chr-x` | Excludes chromosome X before study-wide QC and decisions. Excluded rows are counted, and X-specific references are no longer required for this run. |
| `--validate` | Compares each original study with its automatically selected same-build final VCF. Off by default. |
| `-h`, `--help` | Prints command help. |

### Computing resources

| Option | What it does |
| --- | --- |
| `--threads N` | Sets the total CPU-thread budget across concurrent tasks. The default is resolved from the host. |
| `--memory-gb GB` | Sets the run's memory budget in GB. The automatic default uses up to 90% of available physical memory. |
| `--seed N` | Sets the seed used by randomized steps. Reuse it when reproducing a run. |

### Frequency and INFO options

| Option | What it does |
| --- | --- |
| `--orientation-af-source SOURCE` | Selects the named tabular orientation panel, such as `ALFA`. |
| `--orientation-af-column COLUMN` | Selects its ALT-frequency column, such as `EUR`. |
| `--comparison-af-source SOURCE` | Selects the named comparison VCF panel, such as `ALFA` or `1000G`. |
| `--comparison-af-column COLUMN` | Selects its ALT-frequency INFO field, such as `EUR`. |
| `--eaf-replacement-file PATH` | Supplies the replacement frequency table or path template for an input supported as MAF by the reference comparison. |
| `--eaf-replacement-column COLUMN` | Names the frequency column in that replacement table. Supply it with the file option. |
| `--fixed-info VALUE` | Assigns one INFO value from 0 to 1 to variants in datasets with neither study nor external INFO. The run records it as user-assigned. For example, add `--fixed-info 0.90` only when that constant is appropriate. |

### Reported zero P values and raw P-value output

| Option | What it does |
| --- | --- |
| `--zero-p-action ACTION` | Handles reported raw P = 0. `recover` uses supplied Z or beta and SE when the study's agreement checks support recovery. `reject` drops those variants. `force-cap` assigns the configured −log₁₀(P) ceiling without the agreement gate. |
| `--z-p-tolerance-log10 LP` | Sets the largest allowed difference between reported and Z-based −log₁₀(P) for a pair to agree. A difference of 1 means a tenfold difference in P. |
| `--zero-p-min-agreement-percent PERCENT` | Sets the required agreement percentage for recovery. Enter a number greater than 0 and at most 100. The denominator includes valid positive P rows even when they lack usable Z. The study and the relevant strong-signal band are checked. |
| `--raw-p-output-action ACTION` | Controls the raw-P compatibility table. `floor` raises very small positive P values to the configured cutoff, while `preserve` writes the canonical decimal values. GWAS-VCF conversion uses the canonical harmonised values. |
| `--raw-p-floor P` | Sets the cutoff for `floor` mode. Use a positive probability below 1 whose half remains within the normal Float64 range. The packaged value is `1e-307`. |

## Outputs

For each successful dataset, PostGWAS writes indexed GRCh37 and GRCh38
GWAS-VCFs, QC reports, variant rejection evidence, logs, and a run manifest.
The VCFs may contain different numbers of variants because harmonisation
and build conversion can remove records. The QC assessment reports which
variants pass or are flagged by its rules. Flagged variants remain in the
delivered VCFs. Start with the run summary, review the dataset status and
rejected variants, then choose the VCF that matches your downstream references. [Review outputs and QC](outputs-and-qc.md#what-to-review-before-downstream-use)

The [processing guide](processing-order.md) explains the sequence and where
each decision is recorded. The [troubleshooting guide](../help/troubleshooting.md)
covers sample-sheet, resource, and execution errors.

See [scientific references](../reference/scientific-references.md) for the methods and formats used by PostGWAS.
