# Visualization QQ Plot Implementation Plan

**Goal** — Let the visualization pipeline generate Manhattan and QQ plots together by default, or either plot on its own.

**Architecture** — The visualization pipeline validates the harmonised VCF and queries the configured association LP field before applying plot-specific filters. A focused R function computes QQ ranks from the full eligible distribution. The existing visualization service stages, validates, and publishes both families of outputs and declares them to the pipeline checkpoint.

**Tech stack** — Python configuration and CLI, bcftools, and the existing R, data.table, and ggplot2 adapter.

**Scope** — Add QQ as a separate plot with independent output files. Support both plots and either plot alone. QQ uses standard association LP. Signed and stratified QQ plots are outside this plan.

## 1. Specify the pipeline interface

The single option `--plot-type {both,qq,manhattan}` accepts any capitalization. Normalize the value before validation and store it in lowercase:

| Choice | Outputs |
| --- | --- |
| `both` (default) | Separate Manhattan and QQ figures and point tables |
| `qq` | Only the QQ figure and point table |
| `manhattan` | Only the Manhattan figure and point tables |

```bash
postgwas pipeline --modules visualization --vcf "$vcf" --dataset-id "$dataset" --output-directory "$out"
postgwas pipeline --modules visualization --plot-type both --vcf "$vcf" --dataset-id "$dataset" --output-directory "$out"
postgwas pipeline --modules visualization --plot-type qq --vcf "$vcf" --dataset-id "$dataset" --output-directory "$out"
postgwas pipeline --modules visualization --plot-type manhattan --vcf "$vcf" --dataset-id "$dataset" --output-directory "$out"
```

- [ ] Add `--plot-type` to `get_assoc_plot_parser` in `src/postgwas/cli/common.py`, with `type=str.casefold`, choices `both`, `qq`, and `manhattan`, and an argparse-suppressed default. Resolve it to `modules.visualization.plot_type` in the visualization service. Normalize string values with `casefold()` before applying the same Pydantic choices. The canonical YAML default is `both` and explicitly supplied CLI values override YAML. Mixed-case inputs resolve to the same settings and checkpoint identity. Reject unknown values with the accepted choices in the error.
- [ ] Resolve mode-specific requirements before analysis. QQ requires association `FORMAT/LP`. Select `--plot-type manhattan` for `--allelic-shift`, since that mode uses a different statistic. Allow `--csq` for Manhattan in either applicable mode. For QQ-only runs, reject explicit Manhattan-only flags with actionable errors. Shared visualization flags such as dimensions and format remain available.
- [ ] Keep `--pdf` and `--png` mutually exclusive. In `both`, the explicit filename names the Manhattan figure and QQ uses its own configured stem. In `QQ` or `Manhattan`, it names the selected figure. Log the final filenames for all enabled formats.
- [ ] Add pipeline help examples for each choice in `src/postgwas/modules/visualization/cli.py` and document selection, filter rules, and output naming in `docs/wiki/modules/visualization.md`.

### Help presentation

Use the current shared pipeline help formatter and the existing visualization parser group. Set the option metavar to `TYPE` and use the shared choices and default presentation. The relevant help should read like this at a wide terminal:

```text
Plot selection:
  --plot-type TYPE         Choose which plots to create. Values are case-insensitive
                           (Default: both). Available options: both, qq, manhattan.
```

Keep the current `Steps that will run`, required option styling, and `Workflow examples` sections. In `Workflow examples`, show default combined output, QQ only, and Manhattan only with lowercase choices, and preserve the configuration-export example. Add `--plot-type manhattan` to the allelic-shift example. Test the shared alignment at narrow and wide terminal widths and parse each example after replacing its placeholders.

## 2. Calculate and render the QQ plot

- [ ] Add a focused R QQ calculation to the packaged visualization adapter. It consumes the configured association `FORMAT/LP` values from the current pipeline VCF, before Manhattan display filters. Reuse the VCF and field validation and avoid repeated VCF reads where the modes share a query. Keep Manhattan-only `--min-lp`, `--min-af`, `--nauto`, `--max-height` and display transforms out of the QQ branch. Any upstream filtering is already reflected in the input VCF.
- [ ] Exclude missing LP with a logged count. Reject malformed, negative or nonfinite observed LP and ambiguous multiallelic associations. Retain finite LP = 0, tied values and extreme values. Fail clearly when no valid p-values remain.
- [ ] Sort observed LP in descending order. For rank `i` among `n` valid variants, compute expected LP as `-log10(i / (n + 1))`. This is the negative log of the mean of the corresponding uniform order statistic. Plot expected LP on X, observed LP on Y, and add a diagonal null reference. Keep values on the LP scale throughout, including LP values of 320–400.
- [ ] Preserve the exact ranks and values in `<dataset>_qq_points.csv`. At GWAS scale, measure the render and use deterministic, explicitly logged point thinning or rasterisation of the point layer if needed. The CSV and null quantiles use all valid variants. Verify that every extreme point remains visible.

## 3. Publish and validate

- [ ] Have `run_visualization` stage and validate the selected outputs, with QQ and Manhattan published as separate files in combined mode. Use schema-validated QQ filename patterns distinct from Manhattan, with defaults `<dataset>_qq.{pdf,png,svg}` and `<dataset>_qq_points.csv`. Save directly in `--output-directory`, and report the numbers read, missing and ranked. Declare and fingerprint all requested QQ files in the existing checkpoint.
- [ ] Extend `tests/test_visualization.py` with a hand-worked QQ fixture. Retain LP values of 400, 2, 2 and 0, exclude one missing value, and expect ranks 1–4 and expected LP `−log₁₀(1/5), …, −log₁₀(4/5)`. Run it with Manhattan `--min-lp 2` and confirm the LP = 0 record remains in QQ. Test invalid and all-missing inputs. Verify that the default and explicit `both` produce the same output set, each single-plot choice produces its own files, uppercase and mixed-case spellings resolve to the corresponding lowercase option, unknown values fail before analysis, and a deleted checkpointed QQ image is regenerated.
- [ ] Run the focused visualization and checkpoint tests, then run both plots against the actual indexed ADHD GRCh37 VCF. Compare the QQ count against an independent scan of eligible LP values, compare the Manhattan point CSV with the current reference result, inspect both figures, and report resources used and every validation result.

## Method reference

- [Turner (2018), qqman: an R package for visualizing GWAS results using Q-Q and manhattan plots](https://doi.org/10.21105/joss.00731)
