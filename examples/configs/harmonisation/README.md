# Create and verify a PostGWAS sample sheet

A sample sheet tells PostGWAS which GWAS summary-statistics files to harmonise and what their columns mean. Each row describes one dataset. You can **fill in a template yourself** or **generate a draft from your GWAS headers**. Both routes end with the same check before you run harmonisation.

[Create the sheet](#1-choose-how-to-create-your-sheet) · [Look up a column](#2-what-each-sample-sheet-column-means) · [Verify your sheet](#3-verify-every-row-before-running-harmonisation) · [Run harmonisation](#4-run-harmonisation-and-confirm-the-result)

## 1. Choose how to create your sheet

Use a project folder that contains your GWAS files in `raw/`. Run the commands below from that project folder. Paths in the sample sheet are relative to the folder where you save the sheet, so `raw/height.tsv.gz` refers to a file under `raw/` beside `studies.csv`.

### Option A — Fill in a template manually

1. Open the [quantitative template](sample_sheet_quantitative.csv) for a trait such as height, or the [case-control template](sample_sheet_case_control.csv) for a binary trait with known case and control counts. Save a copy as `studies.csv` in your project folder.
2. Keep the template's header row. Replace the example `dataset_id`, `input_file`, source column names, and sample-size values. Add one row for each additional dataset. Use a different ID and input file on each row.
3. Copy column names from the GWAS file exactly, including case and any leading `#`. For example, `BP` goes in `position_column` if your GWAS file uses `BP`. A field such as `control_count_column` takes a header like `N`, while `control_count` takes a fixed number. Leave unused optional mappings blank or enter `NA`.

Here is a complete `studies.csv` for a tab-delimited quantitative GWAS with the header `CHR BP A1 A2 BETA SE P EAF N INFO`. Here `N` contains the total sample size per variant and the effect and frequency both refer to `A1`.

```csv
dataset_id,input_file,trait_type,delimiter,chromosome_column,position_column,effect_allele_column,other_allele_column,effect_column,effect_type,standard_error_column,p_value_column,p_value_type,effect_allele_frequency_column,control_count_column,imputation_info_column
height,raw/height.tsv.gz,quantitative,tab,CHR,BP,A1,A2,BETA,beta,SE,P,raw,EAF,N,INFO
```

For a case-control example with `N_CASE` and `N_CONTROL`, see the [complete case-control row and matching GWAS header](../../../docs/wiki/harmonisation/sample-sheet.md#case-control-trait-with-per-variant-case-and-control-counts).

### Option B — Generate a draft from your GWAS files

1. [Install PostGWAS](../../../docs/wiki/getting-started/installation.md) and put the input GWAS files you want to scan in `raw/`. If they are in a different folder, replace `raw` with that folder's path.
2. Run the generator and save its output as a draft.

   ```bash
   postgwas sample_sheet_generator \
     --input-directory raw \
     --output studies.draft.csv
   ```

3. Open the three outputs in the project folder.

   | File | What to do with it |
   | --- | --- |
   | `studies.draft.csv` | Open the editable draft. Compare the dataset list with your intended inputs and correct the column mappings. |
   | `studies.draft.csv.mapping_review.tsv` | Read `review_notes` and check the missing-mapping, frequency, INFO, and sample-size flags. Review rows marked `ready` too. That status means the header screen found no mapping issue. |
   | `studies.draft.csv.rejected_files.tsv` | Check why any file was excluded. Correct the input or add a verified row manually if you intend to include that study. |

4. If a filename produces an invalid dataset ID, add that study manually with a valid ID and keep its original `input_file` path. Set `trait_type`, `effect_type`, and `p_value_type` from the study documentation when you know them. When a concept is missing or a candidate is ambiguous, confirm the meaning before filling the field. In particular, check any proposed `Weight`, MAF, or ALT-frequency mapping. Save the reviewed draft as `studies.csv` in the same folder.

The generator matches headers and proposes a draft. The review checklist below is where you confirm whether those columns actually describe the required statistics. See the [generator reference](../../../docs/wiki/harmonisation/sample-sheet.md#option-2-generate-a-draft-sample-sheet-from-the-command-line) for supported files and external EAF or INFO options.

## 2. What each sample-sheet column means

In these tables, **Example entry** is what you type into the sample sheet. For example, when the GWAS contains `BP` with values like `35001234`, enter the header `BP` in `position_column`. For a fixed value such as `control_count`, enter the number itself. Leave unused optional mappings blank or enter `NA`. The four declarations `trait_type`, `delimiter`, `effect_type`, and `p_value_type` default to `auto` when omitted, blank, or `NA`.

### Dataset and input file

| Sample-sheet column | What to enter and when | Example entry |
| --- | --- | --- |
| `dataset_id` | **Required.** Enter a unique dataset label, ignoring case. Start with an ASCII letter and use only `A–Z`, `a–z`, underscores (`_`), and hyphens (`-`). This label appears in reports and is used by `--dataset-id`. | `height` |
| `input_file` | **Required.** Enter the path to a readable, non-empty GWAS file. Resolve relative paths from the sheet’s folder. Use a distinct file for each row. | `raw/height.tsv.gz` |
| `trait_type` | **Optional.** Enter the documented design. Use `quantitative` for a measured trait, `case_control` for a study with cases and controls, or `auto` to allow inference. | `quantitative` |
| `delimiter` | **Optional.** Enter the separator used inside the **GWAS file**. Choose `tab`, `comma`, `semicolon`, `space`, `whitespace`, or `auto`. | `tab` |

### Variant coordinates and alleles

| Sample-sheet column | What to enter and when | Example entry |
| --- | --- | --- |
| `chromosome_column` | **Conditionally required.** If you omit `chromosome_position_column`, enter the GWAS chromosome header here and also supply `position_column`. | `CHR` |
| `position_column` | **Conditionally required.** If you omit `chromosome_position_column`, enter the GWAS header for the 1-based base-pair position and also supply `chromosome_column`. | `BP` |
| `chromosome_position_column` | **Conditionally required.** If you omit either separate coordinate mapping, enter the GWAS header that contains both coordinates in one value, such as `22:35001234`. | `CHR_POS` |
| `variant_id_column` | **Optional.** Enter the GWAS header for a variant identifier such as an rsID. PostGWAS can construct an identifier after validation. | `SNP` |
| `effect_allele_column` | **Required.** Enter the GWAS header for the allele that the effect estimate and signed Z score refer to. Study effect-allele frequency should describe this same allele. | `EA` |
| `other_allele_column` | **Required.** Enter the GWAS header for the other allele at the same variant. | `OA` |

### Association statistics

| Sample-sheet column | What to enter and when | Example entry |
| --- | --- | --- |
| `effect_column` | **Conditionally required.** Enter the GWAS effect-estimate header if `z_score_column` is absent. You can map both statistics when available. | `BETA` |
| `effect_type` | **Optional.** Declare the effect scale when known. Use `beta` for a regression coefficient including log odds, `odds_ratio` for raw OR, or `auto` to allow inference. | `beta` |
| `standard_error_column` | **Optional.** Enter the GWAS standard-error (SE) header if available. For OR, check the scale of the SE. Recovery depends on the available statistics and configured policies. | `SE` |
| `z_score_column` | **Conditionally required.** Enter the GWAS signed Z-score header if `effect_column` is absent. A Z-only effect reconstruction is a standardized approximation. | `Z` |
| `p_value_column` | **Required.** Enter the GWAS header for the association P value or its declared transformation. | `P` |
| `p_value_type` | **Optional.** Declare the P-value scale when known. Use `raw` for ordinary P, `neglog10` for non-negative −log₁₀(P), or `auto` to allow inference. | `raw` |

### Sample sizes

| Sample-sheet column | What to enter and when | Example entry |
| --- | --- | --- |
| `control_count_column` | **Conditionally required.** If you omit `control_count`, enter the GWAS header for controls per variant in a case-control study or total analyzed N per variant in a quantitative study. | `N_CONTROL` or `N` |
| `control_count` | **Conditionally required.** If you omit `control_count_column`, enter a documented positive whole number that applies to the dataset. Use the fixed control count for a case-control study or fixed total analyzed N for a quantitative study. | `80000` |
| `case_count_column` | **Conditionally required.** For a case-control study without a fixed `case_count`, enter the GWAS header for cases per variant. Leave blank or `NA` for quantitative traits. | `N_CASE` |
| `case_count` | **Conditionally required.** For a case-control study without `case_count_column`, enter the documented fixed number of cases as a positive whole number. Leave blank or `NA` for quantitative traits. | `20000` |

### Effect-allele frequency and imputation quality

| Sample-sheet column | What to enter and when | Example entry |
| --- | --- | --- |
| `effect_allele_frequency_column` | **Conditionally required.** Enter the GWAS EAF header when it is available. This column takes priority if external EAF is also listed. | `EAF` |
| `external_eaf_file` | **Conditionally required.** If the sheet has no inline EAF mapping, enter the external file path or per-chromosome template and supply `external_eaf_column`. | `reference/eaf.tsv.gz` |
| `external_eaf_column` | **Conditionally required.** If you use an external EAF source, enter the external header for the counted-allele frequency and supply `external_eaf_file`. | `AF` |
| `imputation_info_column` | **Conditionally required.** Enter the GWAS imputation-quality header if you have neither a complete external INFO pair nor `--fixed-info`. When supplied, the study column takes priority. | `INFO` |
| `external_info_file` | **Conditionally required.** If using external INFO, enter its file path or per-chromosome template and supply `external_info_column`. Matched values enter the same imputation-quality checks as inline INFO. | `reference/info.tsv.gz` |
| `external_info_column` | **Conditionally required.** If using external INFO, enter the imputation-quality header in that table and supply `external_info_file`. | `INFO` |

For both EAF and INFO, PostGWAS uses the mapped study column first, then the external file and column. If the selected EAF input is confirmed as MAF, provide `--eaf-replacement-file` and `--eaf-replacement-column` to supply a validated replacement EAF. If neither INFO source is available and a constant is appropriate, supply the CLI option `--fixed-info VALUE`. The run records this as user-assigned INFO. See the [external-source reference](../../../docs/wiki/harmonisation/sample-sheet.md#external-frequency-and-info-files) for file templates.

## 3. Verify every row before running harmonisation

Use the actual GWAS header to check column names and the study's data dictionary or publication to check their meanings. Apply this checklist whether you created the sheet manually or with the generator.

| What can go wrong | What to check or fix |
| --- | --- |
| A study is missing from the draft, or a `ready` row has the wrong mapping | Compare the CSV with your intended study list and read the rejection and review reports. If the generator recorded a `prepared_input_file`, keep that file with the project and verify that `input_file` still points to it. Confirm suggested mappings against the source and data dictionary. |
| A row has the wrong number of cells, a mapped column cannot be found, or two rows identify the same dataset | Save as CSV or TSV and reopen it to check the header and row alignment. Match the exact GWAS header, including case and any leading `#`, and set the delimiter for the GWAS file. Check file paths relative to the sheet and check for duplicate IDs or resolved input paths. |
| Coordinates use the wrong convention or build | Check that positions are 1-based whole numbers and that the study build matches the coordinates. If build inference fails, verify the build in the study documentation and check the [reference setup](../../../docs/wiki/getting-started/resource-setup.md) before declaring a build in YAML. |
| Effect direction or scale is wrong | Verify the effect allele from the study documentation. The effect and signed Z must refer to it, and study EAF must describe the same allele. For OR, check whether the accompanying SE is on the log-odds scale or another scale. For P values, check whether the source provides ordinary P or −log₁₀(P). Correct declaration typos such as `ODDS_RATO` to a supported value such as `odds_ratio`. |
| A binary study has only total N, effective N, or a column called `Weight` | Confirm what the number represents. Use actual cases and controls when required. Total N alone cannot supply both counts, and effective N is not a participant count. See the [effective-N-only limitation](../../../docs/wiki/harmonisation/sample-sheet.md#a-case-control-file-containing-only-precomputed-neff). |
| Frequency is labelled MAF or ALT frequency, or an external source is missing | Verify which allele the frequency describes. MAF does not identify the effect allele by itself. For a selected external source, check that both the file and column are mapped and confirm its build, population, and counted allele. |
| INFO is missing or comes from a reference panel | Use the study INFO column when available. If using external or fixed INFO, check what it represents before interpreting an INFO filter. A proxy or a constant cannot establish the study's measured imputation quality. |

## 4. Run harmonisation and confirm the result

Complete the [reference setup](../../../docs/wiki/getting-started/resource-setup.md) and replace `reference/harmonisation` with your prepared reference directory. To process all rows in the reviewed sheet, run:

```bash
postgwas harmonisation \
  --sample-sheet studies.csv \
  --resource-directory reference/harmonisation \
  --output-directory results/harmonisation
```

To try one study first, add `--dataset-id height` and replace `height` with that row's `dataset_id`. Add `--validate` if you also want PostGWAS to compare the source study with its same-build harmonised VCF. This comparison runs as part of harmonisation.

Add `--remove-multiallelic` to exclude all GWAS-reported multiallelic sites, or use `--remove-multiallelic snp-only` or `--remove-multiallelic indel-only` for a narrower filter. The default is `off`. [Variant filtering guide](../../../docs/wiki/harmonisation/run-harmonisation.md#exclude-multiallelic-sites-from-a-run)

Open `results/harmonisation/run_metadata/harmonisation_run_report.html` to compare dataset outcomes and QC. Confirm `OK` in the run summary CSV for each dataset you plan to use. For an initial validation failure, open `harmonisation_preflight.csv` in the same folder and check the listed row, field, or resource. If an individual study fails during processing, use the failure reason and dataset log shown in the run summary.


See the [harmonisation output controls](../../../docs/wiki/harmonisation/run-harmonisation.md#liftover)
to publish a single build or skip functional consequence annotation.
