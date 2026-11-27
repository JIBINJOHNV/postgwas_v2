# Local validation: harmonization and allele frequencies

Date: 2026-11-27. Scope: GWAS input preparation through initial GWAS-to-VCF export only.

Assumption: two reported SNP alleles define a two-allele study contrast, so its opposite native study frequency is 1-EAF. This does not prove biological biallelicity: filtered summary statistics may omit another allele. No user allele-model declaration is added. Indels retain their existing separate rules.

## Validation baseline and publication

Checkout: `/Users/JJOHN41/Documents/developing_software/postgwas_v2`.
Validation baseline: local branch `main`, HEAD `5ef855495e5f3287dd83060e0ab763bef976b384`.
A read-only GitHub compare of that SHA with `JIBINJOHNV/postgwas_v2:main` returned `identical`, ahead 0, behind 0, total commits 0, and no changed files. At that pre-publication check the committed versions matched, while this harmonization/AF patch was uncommitted.

Initial validation performed no pull, fetch, push, commit, or installed-package replacement. On 2026-11-27 the user subsequently authorized committing and pushing this scoped change, including this report and the 52-case regression file. The installed package remains unchanged. Verification uses the checkout via `PYTHONPATH=src`. Source statistics, existing VCFs, MR results, unrelated modules, protected adapters, and the pre-existing local `tmp/` directory were not changed.

## Implemented behavior and rationale

1. Capture SNP allele membership at canonical chromosome/position for every AF source, before mandatory-value and duplicate QC can hide a third allele. Repeated/reordered pairs count once. Preserve original source values and row order.
2. Reuse existing coordinate/allele normalization and reference AF helpers. Record complete possible opposite-strand pair sets, such as A/G plus C/T. Automatic mode permits their equivalence only with unique reference-supported orientation; frequencies cannot establish that equivalence. Ambiguous reference or reference-aligned mode cannot use this exemption.
3. When native EAF is accepted, allow a supported reported two-allele SNP contrast to use native 1-EAF on an effect swap even if the population panel lists extra alleles. Flip BETA/Z using the existing transformation. Keep panel AF separate from native study EAF.
4. Reject an unestablished effect swap at a genuine study-multiallelic SNP site for every AF source: native, initial external, approved replacement, or undeclared direct-library AF. Population frequencies do not identify the original regression model. Unswapped, uniquely oriented per-allele associations remain eligible for normal QC; no specific other-allele effect or frequency is invented.
5. Do not resolve true study-multiallelic palindromes using a fictitious 1-EAF competitor. Independent study-wide consensus may establish an unswapped orientation. Existing numerical palindrome/AF thresholds are unchanged.
6. Under unmatched retention, prevent known multiallelic rows without verified reference orientation from reaching an adapter fallback effect swap. Apply the existing ambiguous-action reject/fail policy; preserve original BETA/Z/AF in rejection provenance.
7. Carry allele counts and complete strand-equivalent-pair evidence through native, external, and replacement preparation. Bind facts to prepared input snapshots. Invalidate older orientation proofs using a protocol identity. Remove private evidence before adapter export. No additional reference reread is introduced.
8. Count both effect-model and native-frequency rejections once in strand row reconciliation. Expose them in terminal, chromosome, CSV, and HTML reports.

One schema-validated canonical setting is added: `modules.harmonisation.policies.strand.native_frequency_swap`, default `reported_snp_alleles`; alternative `reference_biallelic_only` retains the earlier native reference-site frequency restriction. That alternative cannot disable the source-independent effect-model safeguard. No required input column or public CLI argument is added. No resource path, population, build, column mapping, scientific threshold, or runtime parameter is hardcoded. DNA complement classes and prepared-proof identity are documented protocol/algorithm invariants.

Rejection counters:

- `multiallelic_effect_orientation_unsupported`: unsupported study-multiallelic effect swap or unverified unmatched-retention orientation.
- `native_multiallelic_eaf_swap_unsupported`: remaining native-frequency restrictions, including the explicitly selected conservative reference-site policy.

Reference REF AF still uses 1 minus the sum of all compatible ALT AFs only when the reference components are complete. That population calculation is separate from a two-allele native study complement. External AF supplies an approved allele frequency after orientation; it does not supply missing study strand or association-model evidence.

## Representative scientific checks

| Fixture | Expected and observed |
|---|---|
| Study A/G, native A=.70; panel A=.60, G=.25, C=.15 | Retain oriented G, native EAF=.30, BETA=-.20, Z=-2; panel G=.25 separate; actual VCF export also verified |
| Reverse-complement study T/C | Same aligned values, no second effect flip in VCF |
| Repeated/reordered A/G rows | Two reported alleles; row order and source values preserved |
| Three/four study bases, native/external/replacement/undeclared AF and both native policies | Reject unsupported effect swap; retain unchanged uniquely oriented G/C/T rows |
| Third allele has missing BETA/P, with or without study AF | Preserve its membership evidence after association-row removal |
| Study A/G plus C/T in automatic mode | Preserve the existing valid deferred alignment; ambiguous reference cannot authorize equivalence |
| True multiallelic palindrome without consensus | No false frequency-only orientation from 1-EAF |
| Same palindrome with forward consensus | Retain unswapped per-allele associations with original values |
| Prepared external AF, same and distinct panels, 1,201 rows over two chromosomes | Reuse orientation proof, reject only unsafe effect row, retain valid G BETA=.2 and external AF=.1 |
| Prepared replacement AF, same study-multiallelic fixture | Same effect safeguard; original input frequency unchanged |
| Explicit fail policy for three AF sources | Stop with actionable error and original BETA/Z/AF in rejection provenance |
| Mutated allele evidence or older proof contract | Require restart rather than replay stale preparation |
| Mixed SNP/indel and invalid/identical SNP pairs | No additional native SNP recovery; existing indel rules unchanged |
| Visible/hidden study logs | Original scientific columns/values unchanged; only expected private metadata added, with correct counts and flags |

## Observed validation

Python 3.10.22, Polars 0.20.31, pytest 8.4.2, using `/Users/JJOHN41/miniconda3/envs/postgwas/bin/python`.

- Regression-first run: 11 tests failed on the incomplete source-dependent implementation before correction.
- Expanded 25-file matrix: **722 passed, 4 failed, 35 warnings in 106.15 seconds**. All four display failures also reproduce on untouched HEAD; see the table below.
- Broad harmonization-only run: **3,025 passed, 217 failed, 9 skipped, 931 warnings, 1 collection error in 448.61 seconds**. Command: `PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=src /Users/JJOHN41/miniconda3/envs/postgwas/bin/python -m pytest -q --tb=short -p no:cacheprovider tests/test_harmonisation*.py --continue-on-collection-errors`.
- Replayed those 217 failure IDs with identical test files against `git archive HEAD src` in an untouched local source snapshot: **215 failed, 2 passed in 20.84 seconds**. Every baseline-failing ID was also a current-run failure. The coordinate collection error also reproduced against that snapshot.
- The two current-only failures were existing transcript assertions requiring the prepared schema to equal the original schema. Internal allele evidence now deliberately extends that preparation contract. Those tests retain every original log/value assertion and now verify exact source-column equality, only the two expected metadata columns, allele counts, and strand-equivalence flags. No production scientific behavior was weakened to pass them.
- Final focused run after that test-contract update: **184 passed, 1 dependency deprecation warning in 27.37 seconds**. Includes all 52 reported-allele cases, transcript tests, strand tests, prepared frequency diagnostics, CLI/HTML reports, chromosome report steps and complete-chromosome reporting. No scientific production code changed after the broad run. The full broad run was not repeated after a test-only assertion update; its observed totals above remain the original run's totals.
- Canonical harmonization policy documentation synchronization: passed. `git diff --check`: passed.

Reproduce the expanded 25-file matrix (the four baseline display failures remain):

```bash
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=src /Users/JJOHN41/miniconda3/envs/postgwas/bin/python -m pytest -q --tb=short -p no:cacheprovider \
  tests/test_harmonisation_reported_snp_alleles.py \
  tests/test_harmonisation_frequency_diagnostic_candidates.py \
  tests/test_harmonisation_strand.py \
  tests/test_harmonisation_allele_frequency.py \
  tests/test_harmonisation_allele_join.py \
  tests/test_harmonisation_external_af_preflight.py \
  tests/test_harmonisation_multiallelic_reference_frequency.py \
  tests/test_harmonisation_frequency_preparation_optimisation.py \
  tests/test_harmonisation_frequency_reference_reuse.py \
  tests/test_harmonisation_frequency_screen_pooling.py \
  tests/test_harmonisation_replacement_af_integration.py \
  tests/test_harmonisation_replacement_af_validation.py \
  tests/test_harmonisation_gwas2vcf.py \
  tests/test_harmonisation_reference_frequency_export.py \
  tests/test_harmonisation_duplicates.py \
  tests/test_harmonisation_coordinate_collisions.py \
  tests/test_harmonisation_shared_coordinate_identifier.py \
  tests/test_harmonisation_config_export.py \
  tests/test_harmonisation_policy_defaults.py \
  tests/test_harmonisation_metadata_preamble.py \
  tests/test_harmonisation_cli.py \
  tests/test_harmonisation_html_report.py \
  tests/test_harmonisation_report_steps.py \
  tests/test_harmonisation_screen.py \
  tests/test_harmonisation_complete_chromosome_reporting.py
```

Reproduce the final 184-case focused run:

```bash
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=src /Users/JJOHN41/miniconda3/envs/postgwas/bin/python -m pytest -q --tb=short -p no:cacheprovider \
  tests/test_harmonisation_reported_snp_alleles.py \
  tests/test_harmonisation_study_reporting_transcripts.py \
  tests/test_harmonisation_frequency_diagnostic_candidates.py \
  tests/test_harmonisation_strand.py \
  tests/test_harmonisation_cli.py \
  tests/test_harmonisation_html_report.py \
  tests/test_harmonisation_report_steps.py \
  tests/test_harmonisation_complete_chromosome_reporting.py
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=src /Users/JJOHN41/miniconda3/envs/postgwas/bin/python tools/docs/update_harmonisation_policies.py --check
git diff --check
```

The new 52-case reported-allele regression file is explicitly included in this commit despite the repository's test-directory ignore rule. Existing tracked tests were updated where the configured legacy policy or preparation metadata contract changed. The broader commands document the locally available test suite; a clean clone may omit other historical ignored tests. Warnings were not suppressed. Prior wider-repository checks are not represented as a current release pass.

## Outstanding broader harmonization verification

These **215 failures reproduce against unchanged HEAD**, using the same local test files:

| Test file | Failing cases |
|---|---:|
| `tests/test_harmonisation_af_acceptance 2.py` | 11 |
| `tests/test_harmonisation_af_acceptance.py` | 10 |
| `tests/test_harmonisation_annotation_collisions.py` | 20 |
| `tests/test_harmonisation_eaf_replacement_resources 2.py` | 1 |
| `tests/test_harmonisation_eaf_replacement_science 2.py` | 1 |
| `tests/test_harmonisation_frequency_summary_reuse.py` | 85 |
| `tests/test_harmonisation_replacement_af_integration 2.py` | 13 |
| `tests/test_harmonisation_replacement_af_reporting 2.py` | 13 |
| `tests/test_harmonisation_screen.py` | 4 |
| `tests/test_harmonisation_se_skip_planning.py` | 48 |
| `tests/test_harmonisation_sequential_execution.py` | 4 |
| `tests/test_harmonisation_study_eaf.py` | 5 |

The 85 frequency-summary tests require an unavailable immutable `POSTGWAS_AF_BASELINE` source fixture; the 48 SE tests require `POSTGWAS_SE_BASELINE`. Other failures concern older report/validation expectations, fixtures missing `neff_col`, and fresh-versus-prepared QC dictionary expectations. Baseline reproduction establishes that these failures precede this patch; it does not establish that every old implementation or old assertion is correct.

Collection is also blocked by `tests/test_harmonisation_coordinates.py` importing absent `_stage_indexed_csv_batches` from `harmonisation.concordance.service`; the same error occurs on untouched HEAD. Resolve the historical fixture contracts, reconcile stale tests with current scientific/reporting contracts, and repair that missing concordance-test dependency before claiming a clean broader suite. They were not changed merely to force a pass.

Whole-repository tests were not rerun because the user restricted this correction to harmonization/AF through GWAS-to-VCF. Full Mahajan/36-cluster MR analysis, full-scale runtime/peak memory, Linux behavior, and universal recovery were not tested or claimed. Sparse input cannot reveal unreported biological alleles. No unsupported multiallelic model reparameterization is enabled.

## Files and compliance

- `docs/wiki/harmonisation/outputs-and-qc.md`
- `docs/wiki/harmonisation/policies.md`
- `docs/wiki/harmonisation/processing-order.md`
- `src/postgwas/config/defaults/modules/harmonisation.yaml`
- `src/postgwas/modules/harmonisation/allele_frequency.py`
- `src/postgwas/modules/harmonisation/cli.py`
- `src/postgwas/modules/harmonisation/html_report.py`
- `src/postgwas/modules/harmonisation/qc_reporting.py`
- `src/postgwas/modules/harmonisation/rejects.py`
- `src/postgwas/modules/harmonisation/report_steps.py`
- `src/postgwas/modules/harmonisation/shared/allele_join.py`
- `src/postgwas/modules/harmonisation/strand.py`
- `src/postgwas/modules/harmonisation/summary_statistics_io.py`
- `tests/test_harmonisation_frequency_diagnostic_candidates.py`
- `tests/test_harmonisation_study_reporting_transcripts.py`
- `tests/test_harmonisation_reported_snp_alleles.py`
- `docs/development/reviews/2026-11-27-reported-snp-frequency-local-validation.md`

Checklist: **blocked for full-suite/release sign-off** by the baseline failures and unrun production-scale validation above. Cumulative diff reviewed: yes, including retained local tests. Hardcoding/duplication audit: passed; shared allele/coordinate helpers and canonical configuration reused. Scientific fixture validation: completed for the covered SNP and frequency-source cases, including VCF export; not a universal model-validity claim. Tests run and not run, reasons, observed results, and exact remaining work are stated above. Temporary task scratch files were removed; unrelated local files were preserved.

## Supporting sources

- [GWAS-SSF allele and EAF definitions](https://www.ebi.ac.uk/gwas/docs/summary-statistics-format/).
- [VCF AF per-ALT specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf).
- [PLINK multiallelic regression semantics](https://www.cog-genomics.org/plink/2.0/assoc).
- [Matching committed GitHub version](https://github.com/JIBINJOHNV/postgwas_v2/commit/5ef855495e5f3287dd83060e0ab763bef976b384).
