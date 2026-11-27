# Incremental installer validation

Date: 2026-11-27. Implementation commit: `caeb0fc`. Scope: installation/update reuse, transport and provenance. Scientific algorithms, software pins, analysis settings and reference data are unchanged.

## Behavior and implementation

The reported delay came from unconditional environment solving/package installation and native receipts that included whole orchestration helpers. The preceding Mamba platform fix changed a shared helper, invalidating otherwise unchanged builds.

The existing installer now checks canonical requirements before invoking a solver. `environment_health.py` uses Conda's own MatchSpec and target Python package metadata; `python_runtime.py` checks pinned Git revisions, extras and package content, and shares a verified wheel when installation is needed. Same-version source changes are detected. Native functions moved into eight focused recipe files; 13 functions were compared with the original implementation. Only bcftools download transport changed, preserving the artifacts, checksums and build flags. Relevant Conda dependencies and their transitive dependencies define native input identity; extraction paths and unrelated package changes do not.

`component_recipes.json` contains per-tool recipe/dependency declarations and reviewed legacy compatibility fingerprints. Versions remain solely in the existing canonical manifests and `software_versions.env`. Unknown legacy builds are not adopted. Matching outputs and original dependency records are required before migration. Completed builds are saved separately as pending and must pass full final verification before installed native receipts are published. Cached downloads and wheels are checksum-verified; mutable native build trees are not reused.

Public additions: `--cache-directory PATH`, `--rebuild-tools`; corresponding installer environment settings are `POSTGWAS_DOWNLOAD_CACHE` and `POSTGWAS_REBUILD_TOOLS`. No module configuration/schema keys changed. The existing `--all-tools --update --name postgwas --jobs 8` command is retained.

## Validation and observed results

1. Regression-first checks on the old implementation failed for missing incremental behavior. A real temporary-venv test also exposed a PEP 508 whitespace error around pinned-VCS optional requirements during implementation; that was corrected and the case retained.
2. Final installer matrix: **142 passed in 92.89 seconds**:

   ```bash
   PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=src python -m pytest -q --tb=short -p no:cacheprovider \
     tests/test_incremental_installer.py tests/test_installer_platform.py \
     tests/test_installation_state.py tests/test_setup_python_runtime.py tests/test_installation_script.py
   ```

   The larger three historical installer test files remain local to maintainer copies. Their valid checks were preserved and their expectations updated for deliberate pending-resume/package-entrypoint contracts and moved build functions. The new incremental regressions and the existing platform regressions are published.
3. **43 passed in 13.69 seconds** from a clean `git archive` export of the committed implementation, using only the two published installer regression files. These cover no-change reuse, checkout relocation, same-version code changes, a shared wheel across two temporary Python environments, missing installed code, corrupt receipts, relevant/unrelated dependency changes, approved/refused legacy migration, corrupt/failed downloads, explicit rebuild bypass, environment architecture and variables, and parser/platform failures. Tests requiring Conda use its base interpreter and skip only when Conda is unavailable; none skipped in this run.
4. **28 wiki tests passed**; the documentation builder validated **50 pages**. All setup/recipe shell files passed `bash -n`; cumulative `git diff --check` passed. Docker copies the complete `tools` directory and therefore includes the new helpers, catalog and recipes.
5. Actual Apple-silicon installation test against the existing `postgwas` environment: the complete `--all-tools --update --name postgwas --jobs 8` command completed successfully, including `verify_mamba_installation.sh`. Temporary Conda/Mamba wrappers forwarded read/run operations and refused any environment or package transaction, ensuring unexpected solves would fail instead of silently modifying dependencies. The log's creation-to-final-write interval was approximately **292 seconds**; this is one observed run, not a general benchmark.

   Observed: **6 environment preflights reused**, **8 native components reused**, **2 installed PostGWAS copies reused**, **0 native installations**, **0 wheel builds**, **0 pip package reinstalls**, **0 blocked transactions**. All eight legacy native receipts became format 2 only after final verification. The final verifier checked public command imports, Python/R dependencies, versions, architectures, executable/library availability and packaged model files. Existing configuration-override warnings were nonfatal. Normal wrapper/activation files and provenance receipts may still be refreshed; this is not a byte-for-byte read-only update.
6. Required root pytest invocation exited 2 with **37 collection errors in 10.37 seconds**, before execution. These remain the existing copied-source import-name conflicts and the missing `_stage_indexed_csv_batches` import in `tests/test_harmonisation_coordinates.py`. The exact affected paths are already listed in the companion [platform validation report](2026-11-27-installer-platform-validation.md#failed-root-suite-collection-paths). No unrelated historical trees, tests or harmonisation code were deleted or changed.

## Limits and checklist

Checklist: focused installer/software checks passed; repository-wide suite sign-off remains blocked by the unrelated collection errors. Cumulative diff reviewed, including all moved functions, catalog fingerprints and caller paths. Hardcoding/duplication audit passed: canonical versions retained, recipe functions moved rather than copied, migration hashes describe explicit protocol compatibility. No scientific-method changes; the native build settings and artifact identities were preserved.

Not performed: a fresh complete installation/build on Linux, a new full source build on macOS, a Docker image build, or scientific analyses. Linux orchestration/platform branches are regression-tested but not established by a live Linux installation. Existing Conda requirements are checked through metadata, not by hashing every dependency-owned file; final software checks can detect damage but do not automatically repair every damaged library. Historic receipts cannot establish user compiler flags that were not recorded in their old format. Concurrent installers against one environment remain unsupported. No universal speed guarantee follows from one unchanged-installation test.

Task-owned scratch files/caches were removed after recording results. The pre-existing untracked `tmp/` directory and all study files were preserved.

## References

- [Conda MatchSpec implementation/API](https://docs.conda.io/projects/conda/en/stable/dev-guide/api/conda/models/match_spec/index.html), exercised with the installed Conda base Python.
- [Conda environment update](https://docs.conda.io/projects/conda/en/stable/commands/env/update.html).
- [pip local project builds](https://pip.pypa.io/en/stable/topics/local-project-installs/) and [pip install options](https://pip.pypa.io/en/stable/cli/pip_install/).
- [Updated installation guide](../../wiki/getting-started/installation.md#update-an-existing-installation).
