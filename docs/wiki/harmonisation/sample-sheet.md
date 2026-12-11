# Prepare a PostGWAS sample sheet

A sample sheet tells PostGWAS which GWAS summary-statistics file to harmonise
and which columns to use. It is a CSV or TSV with a header and **one row per
dataset**. Each row records the file path, source column names, and study
details such as trait type and sample counts.

Fill in a template in Excel or use the command-line generator to draft the
sheet. In either case, check the entries against the original GWAS files and
study documentation before running harmonisation.

## On this page

- [Before you start](#before-you-start)
- [Create the sheet](#create-the-sheet)
  - [Option 1. Fill in a template manually in Excel](#option-1-fill-in-a-template-manually-in-excel)
  - [Option 2. Generate a draft sample sheet from the command line](#option-2-generate-a-draft-sample-sheet-from-the-command-line)
    - [Review the generated files](#review-the-generated-files)
    - [Generator CLI options](#generator-cli-options)
    - [Add external frequencies or INFO](#add-external-frequencies-or-info)
      - [Use one file per chromosome](#use-one-file-per-chromosome)
      - [Use one combined file per source](#use-one-combined-file-per-source)
      - [Let PostGWAS select files for the detected build](#let-postgwas-select-files-for-the-detected-build)
    - [Customise header matching with a YAML file](#customise-header-matching-with-a-yaml-file)
- [Sample-sheet column requirements](#sample-sheet-column-requirements)
  - [Study details and variant locations](#study-details-and-variant-locations)
  - [Alleles, effects, and P values](#alleles-effects-and-p-values)
  - [Sample size](#sample-size)
  - [Imputation quality and external tables](#imputation-quality-and-external-tables)
  - [GWAS file separator](#gwas-file-separator)
  - [Optional columns and declarations](#optional-columns-and-declarations)
  - [Which EAF and INFO fields to fill in](#which-eaf-and-info-fields-to-fill-in)
  - [External frequency and INFO files](#external-frequency-and-info-files)
  - [When INFO is unavailable](#when-info-is-unavailable)
  - [A case-control file containing only precomputed Neff](#a-case-control-file-containing-only-precomputed-neff)
- [Worked examples](#worked-examples)
  - [Quantitative trait with per-variant N](#quantitative-trait-with-per-variant-n)
  - [Case-control trait with per-variant case and control counts](#case-control-trait-with-per-variant-case-and-control-counts)
- [Review and save](#review-and-save)
  - [Authoritative input mappings](#authoritative-input-mappings)
- [Run harmonisation](#run-harmonisation)

## Before you start

Before you fill in the sheet, gather the information for each dataset.

- A unique dataset ID and the path to its GWAS summary-statistics file.
- The exact source headers for variant coordinates, both alleles, the P
  value, and an effect estimate or signed Z score. Include the header for a
  reported standard error, if there is one.
- The trait type and the analysed sample counts: total N for a quantitative
  trait, or both case and control counts for a case-control trait. Map
  per-variant count columns when the GWAS file has them, or record a
  documented study-wide count when one count applies to the whole dataset.
- One allele-frequency source and one imputation-quality (INFO) source: a
  suitable column in the GWAS file, or an external table for either or both.
  With no INFO source at all, you can supply a justified constant instead
  when you run harmonisation — see
  [When INFO is unavailable](#when-info-is-unavailable).
- The genome build, if you know it. When you plan to use build-specific
  external files and don't know the study's build, see
  [Let PostGWAS select files for the detected build](#let-postgwas-select-files-for-the-detected-build).

## Create the sheet

### Option 1. Fill in a template manually in Excel

Download the [quantitative template](https://github.com/JIBINJOHNV/postgwas_v2/blob/main/examples/configs/harmonisation/sample_sheet_quantitative.csv)
or the [case-control template](https://github.com/JIBINJOHNV/postgwas_v2/blob/main/examples/configs/harmonisation/sample_sheet_case_control.csv)
and open it in Excel.

[See which sample-sheet columns are required](#sample-sheet-column-requirements)
before editing the template.

1. Keep the template header and replace the example entries. Add one row per
   dataset.
2. Copy source column names exactly, including any leading `#`. For example,
   enter `BP` in `position_column` if the position column in your GWAS file
   is named `BP`. Enter fixed sample counts as numbers.
3. Use absolute paths or paths relative to the folder where you will save
   the sample sheet.
4. Choose **File → Save As**, select **CSV UTF-8 (Comma delimited)**, and save
   the sheet as `studies.csv`.

### Option 2. Generate a draft sample sheet from the command line

The generator scans the specified directory for supported GWAS files and
suggests column mappings from their headers. Run this command from your
project directory. Replace `raw` with the folder containing your GWAS
files. Put the files directly in that folder.

```bash
postgwas sample_sheet_generator \
  --input-directory raw \
  --output studies.draft.csv
```

#### Review the generated files

Open the draft and check every row. Header matching can choose the wrong
column, miss a required field, or select a column that contains missing
values. Check the mappings even when the review report marks a row `ready`.

| File | What to check |
| --- | --- |
| `studies.draft.csv` | Confirm that all intended datasets are present. Correct the mappings and complete the required study details. |
| `studies.draft.csv.mapping_review.tsv` | Check missing fields, alternative column matches, and whether PostGWAS created a prepared input copy to handle inconsistent whitespace. |
| `studies.draft.csv.rejected_files.tsv` | Check why any file was skipped. If the proposed dataset ID was invalid, add the study with a valid ID and the original file path. Verify its mappings before using it. |

Use the [column requirements](#sample-sheet-column-requirements) and the
[final checklist](#authoritative-input-mappings) before saving the reviewed
draft as `studies.csv`.

#### Generator CLI options

| Option | When to use it | What to provide |
| --- | --- | --- |
| `--input-directory PATH` | Required | Directory containing the GWAS files. The generator scans that directory only. |
| `--output PATH` | Required | Filename and path for the draft CSV. The generator writes the two reports beside it. |
| `--run-config PATH` | Optional | Path to a harmonisation module YAML or a full run YAML. Use it to customise generator settings such as recognised column names. |
| `--external-eaf-file PATH` | Optional, paired with `--external-eaf-column` | Frequency-table path. Supports `{build}` and `{chromosome}` templates — the expanded path must point to an existing file; see [how PostGWAS expands build templates](#let-postgwas-select-files-for-the-detected-build). The generator adds it to datasets where it finds no internal frequency mapping. |
| `--external-eaf-column NAME` | Required with `--external-eaf-file` | Exact header of the frequency column in the external table, such as `EUR` in `GRCh37_fingen_freq_chr1.tsv.gz`. |
| `--external-info-file PATH` | Optional, paired with `--external-info-column` | Imputation-quality table path. Supports `{build}` and `{chromosome}` templates — the expanded path must point to an existing file; see [how PostGWAS expands build templates](#let-postgwas-select-files-for-the-detected-build). The generator adds it to datasets where it finds no internal INFO mapping. |
| `--external-info-column NAME` | Required with `--external-info-file` | Exact header of the imputation-quality column in the external table, such as `INFO` in `GRCh37_fingen_infoscore_chr1.tsv.gz`. |
| `-h`, `--help` | To see the exact options and defaults for your installed version | Nothing to provide — run `postgwas sample_sheet_generator --help`. |

#### Add external frequencies or INFO

Supply a file-and-column pair for each external source you want the generator
to suggest. A pair is added only when the generator finds no corresponding
column in the GWAS file. Review each suggested source for the dataset's
build, population, and study provenance.

Choose the command that matches your files:

- If you know the study build, use [one file per chromosome](#use-one-file-per-chromosome)
  or [one combined file per source](#use-one-combined-file-per-source).
- If the study build is unknown, use a
  [build-specific path template](#let-postgwas-select-files-for-the-detected-build).

The chromosome examples use the installed FinnGen tables. Their filenames
contain `fingen`, with `EUR` for ALT frequency and `INFO` for imputation
quality. Set `reference_root` to the folder containing your reference builds
and `gwas_directory` to the folder containing the GWAS files.

```bash
reference_root="$HOME/Documents/software_resources/resourses/postgwas/gwas2vcf"
gwas_directory=raw
```

##### Use one file per chromosome

This example uses GRCh37 tables for a GRCh37 study. Keep `{chromosome}`
in each path. For chromosome 1, PostGWAS selects
`GRCh37_fingen_freq_chr1.tsv.gz` for EAF and
`GRCh37_fingen_infoscore_chr1.tsv.gz` for INFO.

```bash
postgwas sample_sheet_generator \
  --input-directory "$gwas_directory" \
  --output studies.per-chromosome.draft.csv \
  --external-eaf-file "${reference_root}/GRCh37/default_af/tab_files/GRCh37_fingen_freq_chr{chromosome}.tsv.gz" \
  --external-eaf-column EUR \
  --external-info-file "${reference_root}/GRCh37/default_infoscore/tab_files/GRCh37_fingen_infoscore_chr{chromosome}.tsv.gz" \
  --external-info-column INFO
```

##### Use one combined file per source

If your existing frequency and INFO tables each cover all chromosomes in
the study, supply the full path to each table. Both tables must include
a chromosome column and use the study's genome build. Replace `AF` and
`INFO` with the exact value headers in your tables.

```bash
postgwas sample_sheet_generator \
  --input-directory "$gwas_directory" \
  --output studies.combined.draft.csv \
  --external-eaf-file /path/to/existing/study_af_all_chromosomes.tsv.gz \
  --external-eaf-column AF \
  --external-info-file /path/to/existing/study_info_all_chromosomes.tsv.gz \
  --external-info-column INFO
```

##### Let PostGWAS select files for the detected build

If you do not know whether your GWAS uses GRCh37 or GRCh38, enter a path
template with `{build}` in the external EAF or INFO option. The generator
copies the template into the draft CSV. When you run harmonisation with
the default build setting (`auto`), PostGWAS first infers the build from
the GWAS summary statistics, then replaces `{build}` with `GRCh37` or
`GRCh38` to select the matching file.

**Match the expanded path exactly.** `{build}` is replaced with the literal
label `GRCh37` or `GRCh38` wherever it appears. If the template includes it in
both the folder and the filename, both must use the corresponding build label.

For each external source you use, the files for the detected or declared
study build must exist at the exact expanded paths. Providing both builds
lets the same template work for either. PostGWAS never falls back to files
for the other build.

If the expanded path for a required source and chromosome does not point to
an existing file, resource validation reports the missing file and stops
harmonisation for that whole dataset, before any chromosome processing
starts. For example: if a dataset is detected as GRCh37 but you have only
supplied GRCh38 reference files, the dataset fails preflight before any
chromosome processing begins. An ambiguous build also stops that dataset —
other, independent datasets in the same batch still run — so confirm the
study's build before setting it explicitly in the harmonisation YAML (see
[genome-build settings](policies.md#complete-harmonisation-policy-registry)).

For one file per chromosome and build, use both placeholders. This example
uses the installed FinnGen files. For chromosome 1, the frequency template
expects `GRCh37/default_af/tab_files/GRCh37_fingen_freq_chr1.tsv.gz` for a
GRCh37 study or
`GRCh38/default_af/tab_files/GRCh38_fingen_freq_chr1.tsv.gz` for a GRCh38
study, under `reference_root`. The INFO template follows the same build and
chromosome naming rule.

```bash
postgwas sample_sheet_generator \
  --input-directory "$gwas_directory" \
  --output studies.build-aware.per-chromosome.draft.csv \
  --external-eaf-file "${reference_root}/{build}/default_af/tab_files/{build}_fingen_freq_chr{chromosome}.tsv.gz" \
  --external-eaf-column EUR \
  --external-info-file "${reference_root}/{build}/default_infoscore/tab_files/{build}_fingen_infoscore_chr{chromosome}.tsv.gz" \
  --external-info-column INFO
```

If you already have one all-chromosome table per build for each source, use
`{build}` alone. In this example the build appears only in the folder name.
The frequency file is named `study_af_all_chromosomes.tsv.gz` in both the
`GRCh37` and `GRCh38` folders. Use paths and value-column names that match
your files. The value header must be the same in both files matched by a
template.

```bash
postgwas sample_sheet_generator \
  --input-directory "$gwas_directory" \
  --output studies.build-aware.combined.draft.csv \
  --external-eaf-file '/path/to/existing/{build}/study_af_all_chromosomes.tsv.gz' \
  --external-eaf-column AF \
  --external-info-file '/path/to/existing/{build}/study_info_all_chromosomes.tsv.gz' \
  --external-info-column INFO
```

You can supply either file-and-column pair on its own or use both. The
two sources can use different layouts. See
[External frequency and INFO files](#external-frequency-and-info-files)
for the equivalent entries in the CSV.

#### Customise header matching with a YAML file

For example, save this as `harmonisation.yaml` if your GWAS uses
`EFFECT_ESTIMATE` for its beta coefficient. List the candidate headers in
your preferred order.

```yaml
sample_sheet_generator:
  column_aliases:
    beta_effect_column: [EFFECT_ESTIMATE, BETA, B]
```

```bash
postgwas sample_sheet_generator \
  --input-directory /project/raw \
  --output /project/studies.draft.csv \
  --run-config /project/harmonisation.yaml
```

If you also supply the external-file or column options on the command line,
those values take priority over the corresponding YAML settings.

## Sample-sheet column requirements

The tables follow the template order. Enter the exact source headers in
mapping fields. Leave optional fields you do not use blank or enter `NA`.

### Study details and variant locations

| Column | When to fill it | What to enter |
| --- | --- | --- |
| `dataset_id` | Every row | A unique study label, ignoring case. Use only ASCII letters, digits, underscores (`_`), and hyphens (`-`). Examples include `ADHD2022_EUR` and `type-two-diabetes`. |
| `input_file` | Every row | Path to the GWAS file, such as `raw/height.tsv.gz`. Use an absolute path or a path relative to the sample sheet. Each row must point to a different readable, non-empty file. |
| `trait_type` | When the study design is known | Enter `quantitative` for a trait such as height or `case_control` for a case-control study, or leave blank or use `auto` for automatic handling. |
| `chromosome_column` | When coordinates are in separate columns | Header for the chromosome, such as `CHR`. Also complete `position_column`. |
| `position_column` | When coordinates are in separate columns | Header for the 1-based base-pair position, such as `BP` or `POS`. |
| `chromosome_position_column` | When one column contains both coordinates | Header such as `CHR_POS` for values like `22:35001234`. This field can supply both coordinates in place of the separate columns. |
| `variant_id_column` | If the study supplies variant IDs | Header such as `SNP` or `RSID`. PostGWAS can construct an identifier when one is unavailable. |

`chromosome_position_column` and `variant_id_column` may name the same
source column. For a file whose `SNP` values look like `10:10000018`, set
both fields to `SNP`: PostGWAS reads the column once, derives the
coordinates, and keeps the original values as the variant identifier too.
[Details](../../modules/harmonisation/configuration.md#sample-sheet)

### Alleles, effects, and P values

| Column | When to fill it | What to enter |
| --- | --- | --- |
| `effect_allele_column` | Every row | Header for the allele the GWAS effect estimate refers to, such as `EA` or `A1`. Use the study documentation to identify it. |
| `other_allele_column` | Every row | Header for the other allele, such as `OA` or `A2`. |
| `effect_allele_frequency_column` | When a suitable frequency is in the GWAS file | Header for the frequency of the study's reported effect allele, such as `EAF`. Exactly one source is required: leave this blank if you use the external frequency fields instead. |
| `effect_column` | When the study supplies an effect estimate | Header such as `BETA`, `LOG_ODDS`, or `OR`. Supply an effect estimate, a signed Z score, or both. |
| `effect_type` | When the effect scale is known | Enter `beta` for a regression coefficient, including log odds, or `odds_ratio` for a raw odds ratio, or leave blank or use `auto` for automatic handling. |
| `standard_error_column` | If supplied | Header for the reported standard error, such as `SE`. If the effect is an odds ratio, check the study documentation for the SE scale. |
| `z_score_column` | Required when no effect estimate is mapped | Header for the signed Z score relative to the effect allele, such as `Z`. You can also map it alongside the effect estimate. |
| `p_value_column` | Every row | Header for the association P value or its transformed value, such as `P` or `NEG_LOG10_P`. |
| `p_value_type` | When the P-value scale is known | Enter `raw` for ordinary P values or `neglog10` for −log₁₀(P), or leave blank or use `auto` for automatic handling. |

### Sample size

Use the counts from the GWAS analysis. For a quantitative study, supply total
analysed N and leave the case fields blank. For a case-control study, supply
the actual counts of both cases and controls. Total N alone cannot tell you
how many participants were cases and how many were controls. A quantitative
dataset must leave both case-count fields blank; a case-control dataset must
provide one of `case_count_column` or `case_count`.

| Column | When to fill it | What to enter |
| --- | --- | --- |
| `control_count_column` | When total N or control count varies by variant | Header for total analysed N in a quantitative study, such as `N`, or controls in a case-control study, such as `N_CONTROL`. |
| `case_count_column` | When case count varies by variant | Header for the number of cases, such as `N_CASE`. |
| `control_count` | When one total N or control count applies to the dataset | A positive whole number giving total analysed N for a quantitative study or the number of controls for a case-control study. |
| `case_count` | When one case count applies to the dataset | A positive whole number giving the number of cases. |

### Imputation quality and external tables

| Column | When to fill it | What to enter |
| --- | --- | --- |
| `imputation_info_column` | When the GWAS file supplies a documented imputation-quality score | Header such as `INFO` or `RSQ`. Internal INFO takes priority when both are listed; see below. |
| `external_info_file` | When you use a separate INFO table | Path to the table containing the variant-level quality scores. Fill in `external_info_column` on the same row. If the dataset also has `imputation_info_column` set, PostGWAS uses that internal column instead and ignores this external source. |
| `external_info_column` | When `external_info_file` is set | Header for the quality score in that table, such as `INFO` in `GRCh37_fingen_infoscore_chr1.tsv.gz`. |
| `external_eaf_file` | When you use a separate frequency table | Path to the table containing the variant-level frequencies. Fill in `external_eaf_column` when using this source. If `effect_allele_frequency_column` is set, the inline column takes priority. |
| `external_eaf_column` | When `external_eaf_file` is set | Header for the frequency in that table, such as `EUR` in `GRCh37_fingen_freq_chr1.tsv.gz`. The default column mapping treats the values as frequencies for the table's `ALT` allele. |

When a sample-sheet row selects separate EAF or INFO files, PostGWAS resolves the
study build and strand, validates the selected files, and attaches the selected
columns by chromosome, position, and alleles during study preparation. The file
must express alleles on the same strand as the study. EAF is assigned to the
study effect allele. INFO is copied unchanged for direct and swapped matches.
The joined columns enter the same study-wide and chromosome checks as inline
columns. Unmatched or unusable values are handled by the configured missing and
range policies. The report records the original filename and column, matched
and unmatched rows, and conflicting source keys.

**Applied EAF priority.** Start with the inline EAF column when configured.
Otherwise, use the external EAF file and column from the sample sheet. If
the selected input is confirmed as MAF and a replacement file and column
were configured, the validated replacement supplies the applied EAF. A
configured inline column with missing cells still uses the ordinary missing
EAF policy. The population comparison panel remains a QC input.

### GWAS file separator

| Column | When to fill it | What to enter |
| --- | --- | --- |
| `delimiter` | When the GWAS file's separator is known | Enter `tab`, `comma`, `semicolon`, `space`, or `whitespace`, or leave blank or use `auto` for detection. This field describes the GWAS file. The sample sheet can be comma- or tab-separated. |

### Optional columns and declarations

Leave `trait_type`, `effect_type`, `p_value_type`, and `delimiter` blank, or
enter `NA`, to use automatic handling — PostGWAS treats a missing value for
any of these as `auto`. Each table above also lists that field's other
accepted values; common aliases (for example `case-control`, `continuous`,
`odds ratio`, `-log10`, `csv`) are recognised case-insensitively. An
unrecognised declaration fails sample-sheet validation and reports the row,
field, value, and accepted choices.

Three of those four fields — `effect_type`, `p_value_type`, and `delimiter`
— get an extra cross-check: an explicit, non-`auto` declaration still has
final say over the generic YAML defaults, but PostGWAS also runs its own
automatic inspection of the GWAS file and compares it against what you
declared. By default, a mismatch is reported as a warning and the run
continues with your declaration. To stop the dataset when a mismatch is
detected, add the following to your harmonisation YAML:

```yaml
policies:
  validation:
    declaration_mismatch_action: fail
```

`trait_type` has no equivalent automatic cross-check.
[Declaration cross-checks](../../modules/harmonisation/configuration.md#sample-sheet)

You can keep extra metadata columns, such as a study citation, alongside the
fields PostGWAS uses.

### Which EAF and INFO fields to fill in

The second column lists the exact sample-sheet headers. The third shows
what to enter in those cells.

| Where the value is reported | Sample-sheet columns to fill in | Example entries |
| --- | --- | --- |
| EAF in the GWAS file | `effect_allele_frequency_column` | `EAF` |
| EAF in a separate table | `external_eaf_file` and `external_eaf_column` | The frequency table's path or template, and `EUR` for the installed FinnGen table |
| INFO in the GWAS file | `imputation_info_column` | `INFO` |
| INFO in a separate table | `external_info_file` and `external_info_column` | The INFO table's path or template, and `INFO` for the installed FinnGen table |

For example, when a file labels its score column `INFO`, enter that
text in the `imputation_info_column` cell for a GWAS column or the
`external_info_column` cell for an external column.

See [External frequency and INFO files](#external-frequency-and-info-files)
for path examples and the folder and filename requirements when using
`{build}` or `{chromosome}`.

### External frequency and INFO files

On the dataset's row, choose the example that matches your file layout and
build. Replace the example paths with your own paths. Keep the placeholders
your layout uses.

| What you have | `external_eaf_file` | `external_info_file` |
| --- | --- | --- |
| One file covering all chromosomes, known study build | `/references/GRCh37/study_af_all_chromosomes.tsv.gz` | `/references/GRCh37/study_info_all_chromosomes.tsv.gz` |
| One file covering all chromosomes per build, unknown study build | `/references/{build}/study_af_all_chromosomes.tsv.gz` | `/references/{build}/study_info_all_chromosomes.tsv.gz` |
| Separate chromosome files, known study build | `/references/GRCh37/study_af_chr{chromosome}.tsv.gz` | `/references/GRCh37/study_info_chr{chromosome}.tsv.gz` |
| Separate chromosome files per build, unknown study build | `/references/{build}/study_af_chr{chromosome}.tsv.gz` | `/references/{build}/study_info_chr{chromosome}.tsv.gz` |

Enter the exact value header in `external_eaf_column` and
`external_info_column`, for example `AF` and `INFO`. The installed FinnGen
frequency files use `EUR`. A combined table still needs a chromosome column
so PostGWAS can select the relevant rows. If one table contains both values,
enter the same path or template in both file fields and give each value
header separately. You can also use a combined file for one source and
chromosome files for the other.

Enter `{build}` and `{chromosome}` literally in the CSV. PostGWAS expands
them the same way here as for the generator's CLI flags — see
[Let PostGWAS select files for the detected build](#let-postgwas-select-files-for-the-detected-build)
for exactly what must match between your folders and filenames, and what
happens when an expanded path doesn't exist. Relative paths are resolved
from the sample sheet's directory.

[External-file CLI examples](#add-external-frequencies-or-info) ·
[Build-aware CLI examples](#let-postgwas-select-files-for-the-detected-build)

Check the source's build, population, and allele coding. By default,
PostGWAS matches variants using `CHROM`, `POS`, `REF`, and `ALT`, and
interprets the external frequency as the frequency of `ALT`. The column
you enter in the sheet identifies the value to read. If your external file
uses different coordinate or allele headers, set `external_eaf_mapping`
or `external_info_mapping` in the run YAML. [External-source configuration](../../modules/harmonisation/configuration.md#sample-sheet)
· [External EAF checks](../../modules/harmonisation/eaf_replacement.md)

### When INFO is unavailable

Some sequencing studies and files released after study-level QC provide
summary statistics without a per-variant imputation score. If the study has
no INFO column and you have no suitable external INFO, leave
`imputation_info_column`, `external_info_file`, and `external_info_column`
blank. If a constant is appropriate for your analysis, pass
`--fixed-info` with a value from 0 to 1 when you run harmonisation.

For example, the following assigns `0.90` to retained variants in the
`height` dataset, assuming its INFO fields are blank. Choose a value you can
justify for your analysis:

```bash
postgwas harmonisation \
  --sample-sheet studies.csv \
  --dataset-id height \
  --resource-directory reference/harmonisation \
  --output-directory results/harmonisation \
  --fixed-info 0.90
```

PostGWAS records this as a user-assigned constant. The value applies only
when the dataset has neither study INFO nor external INFO. A fixed INFO
value cannot supply missing allele frequencies.

### A case-control file containing only precomputed Neff

Use actual case and control counts when you can obtain them. If a file
reports only precomputed effective N (Neff), the sheet has no dedicated
field for it. When the sample-size policy accepts a lone count, you can
map documented Neff with `trait_type=auto` and
`control_count_column=NEFF`, leaving the case fields blank. The default
count policy rounds fractional values. The output may report the value
as total N or controls, and downstream tools may classify the study as
quantitative. Use this mapping only with a downstream method that expects
Neff and can handle those limitations.

## Worked examples

The examples include the columns needed for each dataset. The downloadable
templates include all available fields.

### Quantitative trait with per-variant N

The GWAS header is `CHR BP A1 A2 BETA SE P EAF N INFO`. BETA and EAF both
refer to `A1`, and `N` is the number of participants analysed for each
variant.

```csv
dataset_id,input_file,trait_type,chromosome_column,position_column,effect_allele_column,other_allele_column,effect_allele_frequency_column,effect_column,effect_type,standard_error_column,p_value_column,p_value_type,control_count_column,imputation_info_column,delimiter
height,raw/height.tsv.gz,quantitative,CHR,BP,A1,A2,EAF,BETA,beta,SE,P,raw,N,INFO,tab
```

### Case-control trait with per-variant case and control counts

The GWAS header is `CHR BP EA OA LOG_ODDS SE P EAF N_CASE N_CONTROL INFO`.
`LOG_ODDS` is the effect of `EA`, and `SE` is on the log-odds scale.

```csv
dataset_id,input_file,trait_type,chromosome_column,position_column,effect_allele_column,other_allele_column,effect_allele_frequency_column,effect_column,effect_type,standard_error_column,p_value_column,p_value_type,control_count_column,case_count_column,imputation_info_column,delimiter
type-two-diabetes,raw/t2d.tsv.gz,case_control,CHR,BP,EA,OA,EAF,LOG_ODDS,beta,SE,P,raw,N_CONTROL,N_CASE,INFO,tab
```

If your source reports raw odds ratios, map that column and use
`effect_type=odds_ratio`. Check the scale of the SE in the study documentation.

## Review and save

### Authoritative input mappings

Before saving `studies.csv`, verify these details against the source files and
study documentation:

- **Files and headers.** Check that each dataset appears once, all paths
  are correct, and each mapping matches the source header exactly. Rename
  reserved GWAS headers that start with `__` or are named `_pval_safe`, then
  update the mappings.
- **Alleles and scales.** Check that the effect estimate, signed Z, and
  study EAF refer to the mapped effect allele. Confirm the scales of the
  effect estimate, P value, and SE against the study documentation.
- **Sample counts and reference files.** Confirm that N or the case and
  control counts represent the analysed samples, and that quantitative
  datasets carry no case-count fields. Check which EAF and INFO source each
  dataset uses, and that no dataset sets both an internal and an external
  EAF column. When using external files, verify the headers, build, and
  chromosome coverage. Record the basis for any fixed INFO value.

## Run harmonisation

Use the reviewed `studies.csv` to [run harmonisation](run-harmonisation.md#command-examples).
