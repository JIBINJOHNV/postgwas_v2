# Prepare a PostGWAS sample sheet

Before harmonising raw GWAS summary statistics, create a sample sheet that tells
PostGWAS which files to read and how to interpret them. Save it as a CSV or TSV
with a header and **one row per dataset**. Each row gives the file path, names
the GWAS columns to use, and records details such as the trait type and sample
size. The harmonisation command uses this information to produce the
reference-aligned GWAS-VCFs for downstream analyses.

[Create the sheet](#create-the-sheet) · [Look up a column](#sample-sheet-columns)
· [Add external EAF or INFO](#external-frequency-and-info-files)
· [See completed rows](#worked-examples)

## Create the sheet

### Fill in a template manually

Download the [quantitative template](https://github.com/JIBINJOHNV/postgwas_v2/blob/main/examples/configs/harmonisation/sample_sheet_quantitative.csv)
or the [case-control template](https://github.com/JIBINJOHNV/postgwas_v2/blob/main/examples/configs/harmonisation/sample_sheet_case_control.csv).
Keep the header and replace the example row with your study's values. Add a
row for each additional dataset.

Copy each source column name exactly, including any leading `#`. For example,
if your GWAS file labels the position column `BP`, enter `BP` in the sample
sheet's `position_column`. For a fixed sample count, enter the number itself.

### Generate a draft from GWAS headers

Run this from your project directory, replacing `raw` with the folder
containing your GWAS files:

```bash
postgwas sample_sheet_generator \
  --input-directory raw \
  --output studies.draft.csv
```

**Open the draft and verify every row.** The generator suggests mappings
from header names. It can pick the wrong column, miss a required field, or
select a column that contains missing values. Use the original GWAS file and
its study documentation to check the mappings, even when a row is marked
`ready`.

| File | How to use it |
| --- | --- |
| `studies.draft.csv` | Confirm that all intended datasets are present. Correct the mappings and fill in missing study details. |
| `studies.draft.csv.mapping_review.tsv` | Review the flags for missing fields, alternative column matches, and any prepared copy that the generator created to fix inconsistent whitespace. |
| `studies.draft.csv.rejected_files.tsv` | Check why each excluded file was skipped. You can add an excluded study manually after verifying its mappings. |

The generator uses the filename to propose a dataset ID. If it skips a file
because the proposed ID is invalid, add that study manually with a valid ID
and keep the original file path. Run `postgwas sample_sheet_generator --help` to see the available
options.

## Sample-sheet column requirements

### Before you start

Every dataset needs a file and ID, variant coordinates, both alleles, a P
value, and an effect estimate or signed Z score. It also needs documented
sample-size information, one allele-frequency source, and an imputation
quality source or an explicit INFO value supplied when you run harmonisation.

These tables follow the template order. Leave unused fields blank or enter
`NA`.

#### Study details and variant locations

| Column | When to fill it | What to enter |
| --- | --- | --- |
| `config_version` | Every row | Enter `2`. |
| `dataset_id` | Every row | A unique study label, ignoring case. Start with an ASCII letter. Use only letters `A`–`Z` or `a`–`z`, underscores (`_`), and hyphens (`-`). For example, use `height_EUR` or `type-two-diabetes`. |
| `input_file` | Every row | Path to the GWAS file, such as `raw/height.tsv.gz`. Use an absolute path or a path relative to the sample sheet. Each row must point to a different readable, non-empty file. |
| `trait_type` | When the study design is known | Enter `quantitative` for a trait such as height or `case_control` for a case-control study. Leave blank or use `auto` to use automatic handling. |
| `chromosome_column` | When coordinates are in separate columns | Header for the chromosome, such as `CHR`. Also complete `position_column`. |
| `position_column` | When coordinates are in separate columns | Header for the 1-based base-pair position, such as `BP` or `POS`. |
| `chromosome_position_column` | When one column contains both coordinates | Header such as `CHR_POS` for values like `22:35001234`. This field can supply both coordinates in place of the separate columns. |
| `variant_id_column` | If the study supplies variant IDs | Header such as `SNP` or `RSID`. PostGWAS can construct an identifier when one is unavailable. |

#### Alleles, effects, and P values

| Column | When to fill it | What to enter |
| --- | --- | --- |
| `effect_allele_column` | Every row | Header for the allele the GWAS effect estimate refers to, such as `EA` or `A1`. Use the study documentation to identify it. |
| `other_allele_column` | Every row | Header for the other allele, such as `OA` or `A2`. |
| `effect_allele_frequency_column` | When a suitable frequency is in the GWAS file | Header for the frequency of the study's reported effect allele, such as `EAF`. Leave blank if you use the external frequency fields. |
| `effect_column` | When the study supplies an effect estimate | Header such as `BETA`, `LOG_ODDS`, or `OR`. Supply an effect estimate, a signed Z score, or both. |
| `effect_type` | When the effect scale is known | Enter `beta` for a regression coefficient, including log odds, or `odds_ratio` for a raw odds ratio. |
| `standard_error_column` | If supplied | Header for the reported standard error, such as `SE`. If the effect is an odds ratio, check the study documentation for the SE scale. |
| `z_score_column` | Required when no effect estimate is mapped | Header for the signed Z score relative to the effect allele, such as `Z`. You can also map it alongside the effect estimate. |
| `p_value_column` | Every row | Header for the association P value or its transformed value, such as `P` or `NEG_LOG10_P`. |
| `p_value_type` | When the P-value scale is known | Enter `raw` for ordinary P values or `neglog10` for −log₁₀(P). |

#### Sample size

Use the counts from the GWAS analysis. For a quantitative study, supply total
analysed N and leave the case fields blank. For a case-control study, supply
the actual counts of both cases and controls. Total N alone cannot tell you
how many participants were cases and how many were controls.

| Column | When to fill it | What to enter |
| --- | --- | --- |
| `control_count_column` | When total N or control count varies by variant | Header for total analysed N in a quantitative study, such as `N`, or controls in a case-control study, such as `N_CONTROL`. |
| `case_count_column` | When case count varies by variant | Header for the number of cases, such as `N_CASE`. |
| `control_count` | When one total N or control count applies to the dataset | A positive whole number giving total analysed N for a quantitative study or the number of controls for a case-control study. |
| `case_count` | When one case count applies to the dataset | A positive whole number giving the number of cases. |

#### Imputation quality and external tables

| Column | When to fill it | What to enter |
| --- | --- | --- |
| `imputation_info_column` | When the GWAS file supplies a documented imputation-quality score | Header such as `INFO` or `RSQ`. |
| `external_info_file` | When you use a separate INFO table | Path to the table containing the variant-level quality scores. Fill in `external_info_column` on the same row. |
| `external_info_column` | When `external_info_file` is set | Header for the quality score in that table, such as `INFO` in `GRCh37_fingen_infoscore_chr1.tsv.gz`. |
| `external_eaf_file` | When you use a separate frequency table | Path to the table containing the variant-level frequencies. Fill in `external_eaf_column` and leave the study frequency field blank. |
| `external_eaf_column` | When `external_eaf_file` is set | Header for the frequency in that table, such as `EUR` in `GRCh37_fingen_freq_chr1.tsv.gz`. The default column mapping treats the values as frequencies for the table's `ALT` allele. |

#### GWAS file separator

| Column | When to fill it | What to enter |
| --- | --- | --- |
| `delimiter` | When the GWAS file's separator is known | Enter `tab`, `comma`, `semicolon`, `space`, or `whitespace`. Use `auto` for detection. This field describes the GWAS file. The sample sheet can be comma- or tab-separated. |

### Optional columns and declarations

PostGWAS treats omitted, blank, or `NA` values for `trait_type`,
`effect_type`, `p_value_type`, and `delimiter` as `auto`. Use a documented
value when you know it. Unrecognised declarations fail validation. You can
keep extra metadata columns, such as a study citation, alongside the fields
PostGWAS uses.

### EAF and INFO mappings

**Effect-allele frequency (EAF).** Use the frequency of the reported effect
allele from the analysed GWAS when available. Exactly one source is required.
If you use an external frequency table, enter its file and column together.
Check which allele a frequency column counts, especially when the header says
MAF, ALT frequency, or reference frequency. A fixed INFO value cannot supply
missing EAF.

**Imputation quality (INFO).** Use the study's per-variant quality score
when available. Internal INFO takes priority when both are listed. Use a
suitable external score if the study file lacks one. Treat an external score
as a proxy for study imputation quality. If you have neither source, see
[When INFO is unavailable](#when-info-is-unavailable).

### External frequency and INFO files

On the dataset's row, fill in both the file path and the exact header of the
value column. For these installed GRCh37 FinnGen tables, put the path to your
resource directory before the example path shown below.

| Source | File field | Example path under the resource directory | Value column |
| --- | --- | --- | --- |
| EAF | `external_eaf_file` | `GRCh37/default_af/tab_files/GRCh37_fingen_freq_chr{chromosome}.tsv.gz` | `external_eaf_column=EUR` |
| INFO | `external_info_file` | `GRCh37/default_infoscore/tab_files/GRCh37_fingen_infoscore_chr{chromosome}.tsv.gz` | `external_info_column=INFO` |

Use one file covering all the required chromosomes or a path template for
per-chromosome files. For chromosome 1, the templates select
`GRCh37_fingen_freq_chr1.tsv.gz` for EAF and
`GRCh37_fingen_infoscore_chr1.tsv.gz` for INFO. The external coordinates must
match the study build. Relative paths are resolved from the sheet's directory.

Check the source's build, population, and allele coding. By default,
PostGWAS uses `CHROM`, `POS`, `REF`, and `ALT` to match variants, and reads
the value from the column you named in the sheet. For other structural
headers, configure `external_eaf_mapping` or `external_info_mapping` in
the run YAML. [External-source configuration](../../modules/harmonisation/configuration.md#sample-sheet)
· [External EAF checks](../../modules/harmonisation/eaf_replacement.md)

You can also ask the generator to fill in external mappings where a study
column is absent. Set `reference_root` to your resource directory and supply
a file and column together for each source you want to add.

```bash
reference_root="/path/to/gwas2vcf"

postgwas sample_sheet_generator \
  --input-directory raw \
  --output studies.draft.csv \
  --external-eaf-file "${reference_root}/GRCh37/default_af/tab_files/GRCh37_fingen_freq_chr{chromosome}.tsv.gz" \
  --external-eaf-column EUR \
  --external-info-file "${reference_root}/GRCh37/default_infoscore/tab_files/GRCh37_fingen_infoscore_chr{chromosome}.tsv.gz" \
  --external-info-column INFO
```

Verify that each external source is suitable for every dataset where the
generator added it.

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

PostGWAS records the value as user-assigned. Treat it as a constant for
analysis, since upstream QC alone does not establish a per-variant score.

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
templates include all 27 fields.

### Quantitative trait with per-variant N

The GWAS header is `CHR BP A1 A2 BETA SE P EAF N INFO`. BETA and EAF both
refer to `A1`, and `N` is the number of participants analysed for each
variant.

```csv
config_version,dataset_id,input_file,trait_type,chromosome_column,position_column,effect_allele_column,other_allele_column,effect_allele_frequency_column,effect_column,effect_type,standard_error_column,p_value_column,p_value_type,control_count_column,imputation_info_column,delimiter
2,height,raw/height.tsv.gz,quantitative,CHR,BP,A1,A2,EAF,BETA,beta,SE,P,raw,N,INFO,tab
```

### Case-control trait with per-variant case and control counts

The GWAS header is `CHR BP EA OA LOG_ODDS SE P EAF N_CASE N_CONTROL INFO`.
`LOG_ODDS` is the effect of `EA`, and `SE` is on the log-odds scale.

```csv
config_version,dataset_id,input_file,trait_type,chromosome_column,position_column,effect_allele_column,other_allele_column,effect_allele_frequency_column,effect_column,effect_type,standard_error_column,p_value_column,p_value_type,control_count_column,case_count_column,imputation_info_column,delimiter
2,type-two-diabetes,raw/t2d.tsv.gz,case_control,CHR,BP,EA,OA,EAF,LOG_ODDS,beta,SE,P,raw,N_CONTROL,N_CASE,INFO,tab
```

If your source reports raw odds ratios, map that column and use
`effect_type=odds_ratio`. Check the scale of the SE in the study documentation.

## Review and save

### Authoritative input mappings

Before saving `studies.csv`, verify these details against the source files and
study documentation:

- **Files and headers:** Each dataset is listed once, all paths are correct,
  and each mapped name matches the header exactly. Rename reserved GWAS
  headers that start with `__` or are named `_pval_safe`, then update the
  mappings.
- **Alleles and scales:** The effect estimate, signed Z, and study EAF refer
  to the mapped effect allele. The declared effect, P-value, and SE scales
  match the values in the file.
- **Sample size and quality:** The sample counts have the intended meaning.
  Check which EAF and INFO sources each dataset uses, including any external
  files or fixed INFO value.

## Run harmonisation

Use the reviewed `studies.csv` to [run harmonisation](run-harmonisation.md#command-examples).
