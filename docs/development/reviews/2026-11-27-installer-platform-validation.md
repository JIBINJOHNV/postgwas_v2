# Installer platform update compatibility

Date: 2026-11-27. Scope: shared shell helper for isolated-runtime creation/update; no scientific algorithms, versions, reference data or analysis outputs changed.

## Failure and correction

Installed Mamba 2.3.1 accepts `--platform` on `env create` but rejects it on `env update`. On Apple silicon, the complete installer passed `--platform osx-64` to existing LDSC/enrichment/Intel-tool/MiXeR runtime updates and stopped before completing full software verification. Core PostGWAS installation and bcftools reuse had already succeeded; those do not establish a complete all-tools installation.

The existing `postgwas_runtime_environment` helper now retains `--platform` on creation and passes the requested platform as process-local `CONDA_SUBDIR` on updates. A subshell prevents that setting from changing the caller or later runtimes. Missing/blank platform values fail before the manager is invoked. Other arguments, paths containing spaces, non-environment refusal, solver errors and the existing narrowly scoped `--yes` compatibility retry remain intact. No target architecture is hardcoded in the new helper.

The helper is included in native component receipt identities. Changing it invalidates prior build records, so a retry can rebuild those components once. Existing receipts were not rewritten or weakened to bypass validation.

## Tests and observed results

1. Regression-first test: 7 failed and 8 passed on the original helper, including the reported unsupported-option error.
2. Full installer-focused matrix: **114 passed in 64.81 seconds**:

```bash
PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=src python -m pytest -q --tb=short -p no:cacheprovider \
  tests/test_installer_platform.py tests/test_installation_script.py \
  tests/test_installation_state.py tests/test_setup_python_runtime.py
```

The new 15-case platform test covers creation/update, requested macOS/Linux targets, unspecified target, missing/empty/option-like values, path spaces, solver failure propagation, and caller-environment preservation. The existing orchestration test now expects platform arguments only during creation; target preservation on update is verified separately by the new behavioral tests.

3. Actual installed Mamba parser/architecture check, without any environment transaction: the corrected helper invoked `mamba env update ... --help` successfully (exit 0), `mamba info --json` in that same child reported `osx-64`, and the caller still reported `osx-arm64`.
4. Exact user checkout: **15 platform tests passed**; Bash syntax check and `git diff --check` passed.
5. Root repository pytest invocation exited 2 during collection. A follow-up `--collect-only --capture=sys --tb=no --debug=...` run identified **37 collection errors**, collecting 5,641 tests without executing the suite. These concern existing copied source trees/import-name conflicts and the missing coordinate-test helper, not a green full-suite result. Exact failed collection paths are listed below. Historical unrelated source trees were preserved.

## Local delivery and remaining verification

Changed locally in both the development checkout and the user-run `mr_analysis/postgwas_v2` checkout: `tools/setup/environment_manager.sh`, installation documentation and the new self-contained platform regression file. The larger existing installer test was updated only where available in the development checkout. The validation report is retained in both checkouts. Initial verification was local only. The user subsequently authorized committing and pushing the installer fix, its standalone 15-case regression tests, and the documentation. The broader test commands above describe the locally available historical test suite; other ignored test files may be absent from a clean clone. The full real `--all-tools --update` command has not been rerun; downloads, solving, native builds and final verifier completion remain unverified.

From the user-run checkout, retry:

```bash
bash tools/setup/install_postgwas.sh --all-tools --update --name postgwas --jobs 8
```

Only the installer's final success message establishes complete verification. The same-named 1.0.0 Python wheel in the supplied log is expected because the package version was not incremented; the fatal issue addressed here is the auxiliary runtime update argument.

Checklist: focused compatibility checks passed; full-suite/release sign-off blocked by the collection errors and unrun full installation. Cumulative diff reviewed: yes. Hardcoding/duplication audit: passed; existing helper extended, no new configuration defaults. Scientific-method changes: none; requested runtime architecture preserved. Unrelated files and the pre-existing `tmp/` directory were preserved. Task scratch logs were removed after recording results.

## Failed root-suite collection paths

- `output/installation_validation_20261030/source_candidate_02/tools/resource_preparation/dbsnp_alfa_latest/test_prepare_population_frequencies.py`
- `output/installation_validation_20261030/source_candidate_02/tools/resource_preparation/dbsnp_build157_grch37/test_prepare.py`
- `output/installation_validation_20261030/source_candidate_02/tools/resource_preparation/finngen_r13_annotations/test_prepare_info_scores.py`
- `output/installation_validation_20261030/source_candidate_02/tools/resource_preparation/thousand_genomes_phase3/test_prepare.py`
- `output/installation_validation_20261030/source_candidate_03/tools/resource_preparation/dbsnp_alfa_latest/test_prepare_population_frequencies.py`
- `output/installation_validation_20261030/source_candidate_03/tools/resource_preparation/dbsnp_build157_grch37/test_prepare.py`
- `output/installation_validation_20261030/source_candidate_03/tools/resource_preparation/finngen_r13_annotations/test_prepare_info_scores.py`
- `output/installation_validation_20261030/source_candidate_03/tools/resource_preparation/thousand_genomes_phase3/test_prepare.py`
- `output/installation_validation_20261030/source_candidate_04/tools/resource_preparation/dbsnp_alfa_latest/test_prepare_population_frequencies.py`
- `output/installation_validation_20261030/source_candidate_04/tools/resource_preparation/dbsnp_build157_grch37/test_prepare.py`
- `output/installation_validation_20261030/source_candidate_04/tools/resource_preparation/finngen_r13_annotations/test_prepare_info_scores.py`
- `output/installation_validation_20261030/source_candidate_04/tools/resource_preparation/thousand_genomes_phase3/test_prepare.py`
- `output/installation_validation_20261030/source_candidate_05/tools/resource_preparation/dbsnp_alfa_latest/test_prepare_population_frequencies.py`
- `output/installation_validation_20261030/source_candidate_05/tools/resource_preparation/dbsnp_build157_grch37/test_prepare.py`
- `output/installation_validation_20261030/source_candidate_05/tools/resource_preparation/finngen_r13_annotations/test_prepare_info_scores.py`
- `output/installation_validation_20261030/source_candidate_05/tools/resource_preparation/thousand_genomes_phase3/test_prepare.py`
- `output/installation_validation_20261030/source_candidate_06/tools/resource_preparation/dbsnp_alfa_latest/test_prepare_population_frequencies.py`
- `output/installation_validation_20261030/source_candidate_06/tools/resource_preparation/dbsnp_build157_grch37/test_prepare.py`
- `output/installation_validation_20261030/source_candidate_06/tools/resource_preparation/finngen_r13_annotations/test_prepare_info_scores.py`
- `output/installation_validation_20261030/source_candidate_06/tools/resource_preparation/thousand_genomes_phase3/test_prepare.py`
- `output/installation_validation_20261030/source_candidate_07/tools/resource_preparation/dbsnp_alfa_latest/test_prepare_population_frequencies.py`
- `output/installation_validation_20261030/source_candidate_07/tools/resource_preparation/dbsnp_build157_grch37/test_prepare.py`
- `output/installation_validation_20261030/source_candidate_07/tools/resource_preparation/finngen_r13_annotations/test_prepare_info_scores.py`
- `output/installation_validation_20261030/source_candidate_07/tools/resource_preparation/thousand_genomes_phase3/test_prepare.py`
- `output/installation_validation_20261030/source_initial/tools/resource_preparation/dbsnp_alfa_latest/test_prepare_population_frequencies.py`
- `output/installation_validation_20261030/source_initial/tools/resource_preparation/dbsnp_build157_grch37/test_prepare.py`
- `output/installation_validation_20261030/source_initial/tools/resource_preparation/finngen_r13_annotations/test_prepare_info_scores.py`
- `output/installation_validation_20261030/source_initial/tools/resource_preparation/thousand_genomes_phase3/test_prepare.py`
- `output/sample_sheet_metadata_validation_20261030/source/tools/resource_preparation/dbsnp_alfa_latest/test_prepare_population_frequencies.py`
- `output/sample_sheet_metadata_validation_20261030/source/tools/resource_preparation/dbsnp_build157_grch37/test_prepare.py`
- `output/sample_sheet_metadata_validation_20261030/source/tools/resource_preparation/finngen_r13_annotations/test_prepare_info_scores.py`
- `output/sample_sheet_metadata_validation_20261030/source/tools/resource_preparation/thousand_genomes_phase3/test_prepare.py`
- `tests/test_harmonisation_coordinates.py`
- `tools/resource_preparation/dbsnp_alfa_latest/test_prepare_population_frequencies.py`
- `tools/resource_preparation/dbsnp_build157_grch37/test_prepare.py`
- `tools/resource_preparation/finngen_r13_annotations/test_prepare_info_scores.py`
- `tools/resource_preparation/thousand_genomes_phase3/test_prepare.py`

## References

- Installed `mamba env create --help` and `mamba env update --help`, version 2.3.1.
- [Conda platform selection and existing environments](https://docs.conda.io/projects/conda/en/latest/user-guide/tasks/manage-environments.html).
- [Conda-forge process-local target platform example](https://conda-forge.org/docs/user/tipsandtricks/).
