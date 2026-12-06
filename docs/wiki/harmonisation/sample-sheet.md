# Prepare a sample sheet and run harmonisation

A sample sheet tells PostGWAS which GWAS summary-statistics file to read and what its columns mean. Save it as a CSV or TSV with a header and **one row per dataset**. If the position column in your GWAS file is called `BP`, enter `BP` in the sample sheet's `position_column` field.

Start with the [sample-sheet README](https://github.com/JIBINJOHNV/postgwas_v2/blob/main/examples/configs/harmonisation/README.md) for step-by-step instructions to create the sheet manually or with the generator, verify every row, and run harmonisation.

## 1. Create `studies.csv`

Start with the [quantitative CSV template](https://github.com/JIBINJOHNV/postgwas_v2/blob/main/examples/configs/harmonisation/sample_sheet_quantitative.csv) or the [case-control CSV template](https://github.com/JIBINJOHNV/postgwas_v2/blob/main/examples/configs/harmonisation/sample_sheet_case_control.csv). For multiple files, you can [generate a draft from their headers](#generate-a-draft-from-gwas-headers).

These two complete examples show the GWAS header and the corresponding sample sheet. The paths are illustrative. Put your summary statistics next to `studies.csv` in a folder named `raw`, or replace the paths with your own. Match the source column names, including their case and any leading `#`.

### Quantitative trait with per-variant N

Suppose `raw/height.tsv.gz` is tab-delimited with these columns:

```text
CHR  BP  A1  A2  BETA  SE  P  EAF  N  INFO
```

Here `BETA` and `EAF` are both reported for `A1`, and `N` is the total sample size for each variant. Save this as `studies.csv`:

```csv
config_version,dataset_id,input_file,trait_type,delimiter,chromosome_column,position_column,effect_allele_column,other_allele_column,effect_column,effect_type,standard_error_column,p_value_column,p_value_type,effect_allele_frequency_column,control_count_column,imputation_info_column
2,height,raw/height.tsv.gz,quantitative,tab,CHR,BP,A1,A2,BETA,beta,SE,P,raw,EAF,N,INFO
```

If the study documents one fixed total N for all variants, use `control_count` with that number in place of the `control_count_column` mapping.

### Case-control trait with per-variant case and control counts

Suppose `raw/t2d.tsv.gz` is tab-delimited with these columns:

```text
CHR  BP  EA  OA  LOG_ODDS  SE  P  EAF  N_CASE  N_CONTROL  INFO
```

Here `LOG_ODDS` is the log-odds coefficient for `EA`, and `SE` is on the same scale. Save this as `studies.csv`:

```csv
config_version,dataset_id,input_file,trait_type,delimiter,chromosome_column,position_column,effect_allele_column,other_allele_column,effect_column,effect_type,standard_error_column,p_value_column,p_value_type,effect_allele_frequency_column,control_count_column,imputation_info_column,case_count_column
2,t2d,raw/t2d.tsv.gz,case_control,tab,CHR,BP,EA,OA,LOG_ODDS,beta,SE,P,raw,EAF,N_CONTROL,INFO,N_CASE
```

If the source instead reports raw odds ratios in `OR`, use `effect_column=OR` and `effect_type=odds_ratio`. Check the study documentation for the SE scale. PostGWAS converts the effect to log odds and handles the SE according to the [harmonisation policies](policies.md). For one sheet containing both datasets, use the second CSV header and place the quantitative row under it with a final `NA` for `case_count_column`.

## 2. Check the required columns and choices

### Required on every row

| Sample-sheet column | What to enter |
| --- | --- |
| `config_version` | `2`. |
| `dataset_id` | A unique study name such as `height`. Start with an ASCII letter or digit. Use only ASCII letters, digits, `.`, `_`, `+` and `-`. IDs that differ only by case count as duplicates. |
| `input_file` | Path to a readable, non-empty GWAS file. Relative paths in the sheet start from the folder containing the sheet. Each resolved `input_file` must be unique. |
| `effect_allele_column` | GWAS column containing the allele the effect refers to, for example `EA`. |
| `other_allele_column` | GWAS column containing the other allele, for example `OA`. |
| `p_value_column` | GWAS column containing the P value or its declared transformation, for example `P`. |

### Required choices

| What PostGWAS needs | Sample-sheet columns or CLI option |
| --- | --- |
| Chromosome and base-pair position | Map both `chromosome_column` and `position_column`, or map one `chromosome_position_column` containing both. Positions are 1-based positive whole numbers. |
| Effect estimate or signed Z score | Map `effect_column` or `z_score_column`. You can map both if supplied. A Z-only effect is a standardized approximation under the [harmonisation policies](policies.md). |
| Sample size for a quantitative trait | Map the total analyzed N using `control_count_column`, or provide a fixed `control_count`. Leave both case-count fields empty or `NA`. |
| Sample sizes for a case-control trait | Supply controls through `control_count_column` or `control_count`, and cases through `case_count_column` or `case_count`. Use actual counts. Effective N is calculated as `4 / (1/Ncase + 1/Ncontrol)`. Total N alone cannot supply these two counts. |
| Study allele frequency | Choose exactly one source. Map `effect_allele_frequency_column`, or supply both `external_eaf_file` and `external_eaf_column`. See [EAF and INFO mappings](#eaf-and-info-mappings). |
| Imputation quality (INFO) | Map `imputation_info_column`, or supply both `external_info_file` and `external_info_column`. With neither source, use an explicit `--fixed-info VALUE` if a user-assigned constant is appropriate. |

Enter a fixed sample count as a positive whole number such as `500000`. A column field takes a GWAS header such as `N`, while a fixed-value field takes the number itself. If a binary study supplies only effective N, see the [Neff-only limitation](#a-case-control-file-containing-only-precomputed-neff) before mapping it.

### Optional columns and declarations

| Sample-sheet column | What to enter |
| --- | --- |
| `trait_type` | `quantitative`, `case_control`, or `auto`. Use the documented study design when known. |
| `effect_type` | `beta` for a regression coefficient, including log odds, `odds_ratio` for raw OR, or `auto`. |
| `p_value_type` | `raw` for ordinary P values, `neglog10` for non-negative −log₁₀(P), or `auto`. Convert signed or natural logarithms to a supported representation before mapping them. |
| `delimiter` | Separator used by the **GWAS file**. Choose `tab`, `comma`, `semicolon`, `space`, `whitespace`, or `auto`. |
| `standard_error_column` | Map the supplied SE when available. Recovery of missing SE depends on valid statistics and the configured policies. |
| `variant_id_column` | Map a variant identifier such as `SNP` or `RSID` when available. PostGWAS can construct an identifier after validation. |

Omitted, blank, or `NA` values in the four declaration fields default to `auto`. For optional column mappings, blank or `NA` means the source column was not supplied. Extra columns such as `phenotype` or `pubmed_id` are ignored during harmonisation and stay in your original sheet.

### Authoritative input mappings

Check the study's data dictionary before accepting a mapping. The effect estimate, signed Z and study EAF must refer to the effect allele you map. Confirm that `N` is total N for a quantitative trait, and verify the P-value and SE scales. An unmapped GWAS column is excluded from the selected statistics even if its name resembles `BETA`, `Z`, `SE`, or `Neff`. Rename any raw input header beginning with `__` or exactly equal to `_pval_safe` and update the mapping.

### EAF and INFO mappings

**Effect-allele frequency (EAF)** is the frequency of the reported effect allele. Use the study's EAF column when available. If you use an external table, confirm its build, population and counted allele. A minor-allele frequency (MAF) or ALT frequency can refer to a different allele. The configured comparison panel does not automatically fill missing study EAF.

**INFO** has a separate priority rule. PostGWAS uses the internal study INFO column first, then a complete external INFO pair, then `--fixed-info` if supplied. External INFO is a reference proxy. Fixed INFO is a user-assigned value. Only internal study INFO reports the study's own imputation quality.

## 3. Run harmonisation from the command line

Complete the [installation](../getting-started/installation.md) and [reference setup](../getting-started/resource-setup.md). From the folder containing `studies.csv`, run the following. Replace `reference/harmonisation` with the path to your prepared reference directory. The command processes all rows in the sheet.

```bash
postgwas harmonisation \
  --sample-sheet studies.csv \
  --resource-directory reference/harmonisation \
  --output-directory results/harmonisation
```

To run just the quantitative example and request the optional comparison of the source summary statistics with the same-build final VCF, use:

```bash
postgwas harmonisation \
  --sample-sheet studies.csv \
  --dataset-id height \
  --resource-directory reference/harmonisation \
  --output-directory results/harmonisation \
  --validate
```

Use `--dataset-id t2d` for the case-control example. When running in Docker, use the paths visible inside the container.

### Run when the study has no INFO column

Clear `imputation_info_column` and both external INFO fields if neither source is available. The example below uses `0.8` solely to show the syntax. Replace it with the value you intend to assign, if a constant is appropriate for your analysis. It does not establish the study's imputation quality.

```bash
postgwas harmonisation \
  --sample-sheet studies.csv \
  --resource-directory reference/harmonisation \
  --output-directory results/harmonisation \
  --fixed-info 0.8
```

### Help and configuration

```bash
postgwas harmonisation --help
postgwas sample_sheet_generator --help
postgwas config export --module harmonisation --style full --output harmonisation.yaml
```

Pass an edited YAML file with `--run-config harmonisation.yaml` when you need overrides. The CSV maps the studies, and the YAML controls how PostGWAS runs.

## 4. Check the result and fix problems

Open `results/harmonisation/run_metadata/harmonisation_run_report.html` or `harmonisation_run_summary.csv` in the same folder. Check that the dataset you want has status `OK` before choosing a build-specific VCF. See [Outputs and QC](outputs-and-qc.md) for how to interpret that VCF and the reports.

| What you see | What to check |
| --- | --- |
| An unknown declaration such as `ODDS_RATO` | Fix the value in the reported CSV row. Use `odds_ratio` for raw OR. An unknown value fails validation. |
| A mapped column is missing | Compare the mapping with the exact GWAS header. Check that `delimiter` describes the GWAS file. |
| Missing study file | Check paths relative to the sample sheet and confirm the file is readable and non-empty. |
| Missing expected references | Check the shared resource directory and the preflight CSV. The packaged inventory checks GRCh37 and GRCh38, chromosomes 1–22, even when the study is on a single build. This expected inventory is separate from study build detection and variant filtering. |
| Some datasets completed and some failed | Check each dataset's status and failure reason. The command exits nonzero for an incomplete batch and retains successful outputs. |

Shared setup failures, duplicate identities and sheet errors that prevent assigning a row to a dataset can stop the batch. When an error can be assigned safely to a single dataset, such as an invalid declaration in a uniquely identified row, other datasets can continue. Start with `run_metadata/harmonisation_preflight.csv` for initial checks and the per-dataset log for failures during processing. For the full sequence, see [Processing order](processing-order.md).

## Generate a draft from GWAS headers

Follow [Option B in the sample-sheet README](https://github.com/JIBINJOHNV/postgwas_v2/blob/main/examples/configs/harmonisation/README.md#option-b--generate-a-draft-from-your-gwas-files) for the generator command, its three output files, and the checklist to apply before saving `studies.csv`.

<details>
<summary>Generator options, file handling and review reports</summary>

These options are opt-in; the basic generator command needs neither pair.

| What you want to supply | Optional CLI pair |
|---|---|
| External EAF only | `--external-eaf-file PATH --external-eaf-column NAME` |
| External INFO only | `--external-info-file PATH --external-info-column NAME` |
| Both | Supply both pairs shown below. |

Each chosen pair requires both values after CLI/YAML resolution. Replace the
column names with the exact headers in your reference tables. Without a
configured external pair, missing source fields remain `NA` and are reported
for attention; the generator does not download or invent a replacement.

```bash
postgwas sample_sheet_generator \
  --input-directory /path/to/summary-statistics \
  --output studies.csv \
  --external-eaf-file '/references/{build}/eaf_chr{chromosome}.tsv.gz' \
  --external-eaf-column AF \
  --external-info-file '/references/{build}/info_chr{chromosome}.tsv.gz' \
  --external-info-column INFO
```

Each optional file/column pair applies to every retained study lacking that
internal mapping. Either pair can be supplied alone. Internal frequency
(including MAF/reference-frequency candidates) and INFO mappings are never
replaced. A mapped column with missing or invalid values is still an internal
mapping; value validation occurs during harmonisation.

The four corresponding settings are
`modules.harmonisation.sample_sheet_generator.external_eaf_file`,
`external_eaf_column`, `external_info_file`, and `external_info_column`, all
unset by default. CLI values override YAML before pair validation. Relative
CLI paths resolve from the working directory; relative YAML paths resolve
from the supplied run-config directory. Absolute paths, retaining template
placeholders, are written to the CSV.

Generation validates pairs, template syntax, and matching non-empty readable
files once, and excludes those reference files from study discovery. It does
not read the complete external tables or infer study builds. Harmonisation
preflight checks the selected build/chromosome files and configured external
column mappings. `{build}` and `{chromosome}` select files; they do not lift
over coordinates or search alternative builds after a failed match.

The review TSV adds `eaf_source` and `info_source` (`internal`, `external`, or
`missing`). Missing-source flags account for supplied external pairs. The
terminal separately counts external assignments and rows without internal
INFO. Assigned external sources receive review notes: their build, population,
and provenance need confirmation for each study, and reference INFO is not
study-measured imputation quality. The v2 sample-sheet columns are unchanged.

The generator reads only enough records to determine the delimiter and header.
Supported inputs include `.tbl`, `.tbl.gz`, `.tbl.zip`, and other supported
text tables ending in `.gz` or `.zip`. A ZIP archive must contain exactly one
data file (directories and `__MACOSX/` entries are ignored). The same header
screening applies regardless of extension.
Every valid supported input file becomes one row in the same output CSV,
ordered by filename. Selected column mappings preserve the source header
spelling exactly, including a leading `#` in names such as `#chr` or `#chrom`.
The terminal prints aggregate counts only: scanned/written/rejected files,
ready/attention rows, missing INFO/sample size/frequency/mappings, mapped
frequency/coordinates, and rows with both case/control columns. It lists report
paths instead of individual datasets or warnings. Counts describe retained
header mappings; they do not establish study design or frequency type.
The complete recognized file suffix is removed from
`dataset_id`; for example, `study.vcf.gz` becomes `study`, not `study.vcf`.
The filename-derived ID must satisfy the same rules as a manually entered ID.
IDs containing `+`, such as `EVER_SMOKER_GWAS_MA_UKB+TAG`, are preserved.
An invalid ID, such as a filename stem containing spaces, follows the
configured per-file rejection policy instead of aborting CSV publication with
a validation traceback. The generator does not rename source files or silently
rewrite IDs. To include a rejected study manually, use a valid `dataset_id`
while retaining its original path in `input_file`.
The generator follows the draft-first approach of the
[original mapping script](https://github.com/JIBINJOHNV/postgwas/blob/main/src/postgwas/scripts/create_sumstat_map_pl.py)
while retaining the version-2 columns. It chooses the first configured alias
for each field, preserves the exact input header, and records alternatives for
review. Missing mappings are written as `NA` instead of rejecting an otherwise
recognizable study. It does not create harmonisation result directories.

The canonical `sample_sheet_generator.screening_columns` lists six core roles:
chromosome, position, effect allele, other allele, effect, and p-value.
`minimum_mapped_columns: 3` retains files with at least three mapped roles,
matching the original script's inclusion threshold. Combined coordinates satisfy
both coordinate roles, and a Z-score can satisfy the effect role. This is a
file-screening heuristic, not scientific validation. The normal harmonisation
loader still requires complete mappings before analysis.

Delimiter candidates must produce consistent sampled field counts and usable
header names; a wider interpretation with empty or normalized-duplicate names
cannot displace a valid candidate. This header check applies to the generator;
general and headerless table readers retain their existing detection contract.

If normal delimiter detection fails, or a whitespace-delimited header has
surrounding padding that prevents exact selected-name matching in the reader,
the generator can rescue mixed tabs and spaces by writing a separate,
validated copy. For example,
`ILAE3_CAE_final.tbl` becomes `prepared_inputs/ILAE3_CAE_final.tbl.converted.txt`
beside the output CSV. The CSV records its **absolute path**, keeps the original
dataset ID, and uses `delimiter: space`. Originals are never modified.
This also handles consistent space-tab-space separators, such as the fetal and
maternal NG2019 tables: simply choosing tabs would leave padded source names
that differ from the selected names. Clean tab headers are read directly.

The fallback applies to all discovered supported extensions, including
compressed inputs, which are streamed through decompression first. It performs
the equivalent of `tr '\t' ' ' | tr -s ' '` and validates every data row.
Quoted text, positional empty tab fields, boundary whitespace, invalid text,
and inconsistent converted field counts are rejected. Files failing only
column-name mapping or other non-delimiter checks are not converted. Normal
files retain the existing sampled delimiter detection; this is not a full-file
structural audit of every input.
True empty or normalized-duplicate headers remain errors. When conversion is
disabled, padded whitespace headers are rejected with an actionable preparation
message instead of producing a draft that fails at the reader.

The terminal reports conversions attempted, accepted and rejected on one line.
The review TSV retains the original `input_file` and adds `prepared_input_file`,
`conversion_status` and `converted_rows`, with transformation details in
`review_notes`. Converted rows remain flagged for review. Identical existing
copies are reused; differing files or symlink destinations are refused.
Generated copies are excluded from subsequent study discovery.

Configure `modules.harmonisation.sample_sheet_generator` with
`convert_mixed_whitespace: true` (default), `prepared_input_directory: prepared_inputs`
and `converted_file_suffix: .converted.txt`. The directory is a single folder
name relative to the CSV output directory. Set `convert_mixed_whitespace: false`
to disable rescue. Conversion fixes separators only; it does not add missing
frequency, sample-size or INFO mappings.

Two separate TSV reports accompany the CSV:

- `<output>.mapping_review.tsv`: one row per candidate file, with `dataset_id`,
  `input_file`, `status` (`ready`, `needs_attention`, or `rejected`),
  `missing_mappings`, `missing_info`, `missing_sample_size`, `missing_frequency`,
  and `review_notes`. Missing-field flags are `True` or `False` for retained
  rows; rejected rows leave unassessed flags blank and include the rejection
  reason. Notes include MAF uncertainty, reference-frequency provenance,
  ALT alignment, and alternative matching columns.
- `<output>.rejected_files.tsv`: full paths and reasons for files that cannot
  be read or fail the configured screening/structural checks.

The report suffixes are configured by `review_report_suffix` and
`rejection_report_suffix`. Reports and the output sheet are excluded from
subsequent input discovery. `ready` means no header-mapping issue was detected;
it does not establish scientific validity. Generation fails if no candidate
passes screening, but still writes both diagnostic reports.
`failure_policy: fail_all` requires every candidate to pass before a sample
sheet is written; it still writes the diagnostic reports on failure;
the default `write_valid` writes the retained rows and reports rejected files.

`trait_type`, `effect_type`, and `p_value_type` remain `auto`. Header matching
does not establish study design or statistical scale. Edit these fields when
study documentation supplies an authoritative declaration.

Frequency candidates including EAF, MAF, ambiguous frequency, ALT frequency,
and `EAF_HRC` are retained in `effect_allele_frequency_column`. Explicit EAF
aliases take priority, followed by ALT, MAF, ambiguous, and reference-frequency
aliases; the configured order within each category breaks ties. Prefix matches
are the fallback. MAF and reference-frequency candidates receive review notes,
not generation errors. Retaining a header does not establish study provenance
or allele orientation; harmonisation's existing frequency/reference checks
remain unchanged and can still stop on inconclusive evidence.

Missing sample size is written as `NA` under `on_missing_sample_size: write_draft`.
Set this to `fail` to reject that file during generation. Explicit controls take
priority over total/effective N. If cases and total N are present without a
control-count column, that total/effective column is not used for controls.
If no control/sample-size mapping was selected, `Weight` (case-insensitive)
is mapped to `control_count_column` as a last-resort draft fallback, including
when a case-count column exists. Its original header spelling is retained.
The row remains flagged for attention: confirm whether the values represent
total N, effective N, or actual controls before harmonisation. This mapping
does not convert weights into counts or alter numerical sample-size validation.

The alias key is `sample_sheet_generator.column_aliases.fallback_sample_size_column`
(default `[WEIGHT]`), replacing `invalid_sample_size_column`; update old custom
YAML overrides to the new key. Explicit controls and eligible total/effective
N mappings take precedence. If none of these or the fallback is present,
controls remain unresolved. These choices and missing INFO are listed in the
review table. Complete the mappings or supply appropriate
external EAF/INFO sources or `--fixed-info` before harmonisation.

</details>

## Advanced sample-sheet cases

### External frequency and INFO files

External sources can use one table or a per-chromosome template such as `/references/{build}/panel_chr{chromosome}.tsv.gz`. Use `{chromosome}` for the chromosome label and, optionally, `{build}` for the resolved build. Provide the complete path or template and the exact column name. A template selects a file for the build. It does not convert coordinates.

<details>
<summary>How PostGWAS screens external allele frequencies</summary>

`external_eaf_column` declares frequency for the counted allele selected by the
external mapping (ALT in the packaged mapping), not MAF. After staging, the
existing join expresses selected A for the original listed GWAS effect allele.
The common screen counts finite [0,1] values across the merged GWAS rows, before
diagnostic exclusions. Full-panel or unrelated source rows do not contribute.
Only a fraction strictly above `eaf.maf_decision_cutoff` (default 0.95) at or
below 0.5 is MAF-like; equality passes and zero usable values stop.

A non-MAF-like A retains the declaration and skips the additional semantic
default-panel comparison. MAF-like A needs independent evidence from
`modules.harmonisation.default_eaf` for the same original GWAS effect allele.
The same physical source, including aliases or another population column,
cannot independently confirm itself; choose an independent default source.
Both complete whole-study rules and their retained count/coverage thresholds
apply. Rule 1 alone retains A; rule 2 alone requires the paired
[explicit replacement options](../../modules/harmonisation/eaf_replacement.md).
Both/neither passing stops. No native study AF column is fabricated.

Replacement B must pass the same merged-GWAS/original-EA screen before its
separate consistency gate. MAF-like or unusable B stops without a further default
comparison, retry or fallback. Workers reuse the saved decision; per-chromosome
attachment coverage (default 0.80), missing-value and allele QC still apply.
These user-selected heuristics support a source decision, not proof of semantics.

</details>

### A case-control file containing only precomputed Neff

The version-2 sample sheet has no separate effective-N field. If the source
contains a valid, already calculated Neff but does not contain case and control
counts, mapping that Neff column to `control_count_column` preserves the number
for downstream consumers that require effective N only. MiXeR is such a
consumer: its
[official input guidance](https://github.com/precimed/mixer)
defines case-control N as effective N.

Use this sample-sheet mapping only when the source column is explicitly defined
as precomputed effective N by the study documentation:

```csv
trait_type,control_count_column,case_count_column
auto,NEFF,NA
```

Do not declare the binary source quantitative. An explicit `case_control`
declaration requires case counts, so `auto` is the only current compatibility
route when those counts are unavailable and the configured `policies.sample_size.controls_only` policy permits treating a lone count as total N.

This mapping is a compatibility workaround, not a complete representation of
the study design. Without a case column, downstream formatting classifies the
study as quantitative. The resulting VCF records the supplied value as total
sample size and control count as well as effective sample size. Consequently,
do not use the workaround when an analysis needs any of the following:

- actual total sample size;
- separate case and control counts;
- sample prevalence or automatic case-control classification;
- liability-scale LDSC without separately supplied sample prevalence.

The input column must already be Neff. A binary study's total N alone, or its
actual control count alone, is not Neff and cannot determine Neff without the
case/control ratio. When those downstream meanings matter, obtain and map both
case and control counts instead.

### Behavior change — 2026-10-31

Unknown declarations for `trait_type`, `effect_type`, `p_value_type`, or `delimiter` now fail validation. Supported aliases such as `binary`, `OR`, `-log10p`, and `csv` are case-insensitive. Omitted values and explicit `auto` still allow automatic interpretation. This change added no configuration key or CLI option.
