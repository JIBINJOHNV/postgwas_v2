# SNP Architecture implementation plan

Replace the LDSC-only `heritability` pipeline target with a common **SNP Architecture** module (`snp_architecture`). The name describes the proposed public interface. The numerical methods remain owned by their existing implementations.

| Proposed method selection | Workflow | Output |
| --- | --- | --- |
| `--method ldsc` | LDSC single-trait heritability | Observed-scale SNP heritability, optional liability-scale estimate, and LDSC QC |
| `--method mixer` | Univariate MiXeR | SNP heritability, polygenicity, discoverability, and model diagnostics |
| `--method ldsc mixer` | Both methods | Separate method reports with the estimate scale, effective inputs and reference provenance |

Use LDSC as the canonical YAML default to preserve the old target's default behavior. Support explicit selection in direct and pipeline help. Keep GSA-MiXeR as the separate `gsa_mixer` target under GWAS gene-set analysis. Do not average heritability estimates or compare them without checking scale, SNP universe and estimation assumptions. [Univariate MiXeR methods](https://doi.org/10.1371/journal.pgen.1008612).

## 1. Capture the existing behavior

- [ ] Use `tests/test_ldsc_runtime.py`, `tests/test_heritability_reporting.py`, and `tests/test_mixer.py` to establish existing input contracts, commands, output schemas and reported metrics. Capture reference runs from the pinned runtimes for parity. Record configs, references, seeds, software versions and the LDSC estimate scale.
- [ ] Audit references to `heritability` and `mixer` across public CLI, pipeline status and context, config exports, checkpoints and docs. The current LDSC-only help condition in `src/postgwas/pipeline/cli.py` depends on the old target name. Preserve its intended behavior under LDSC-only selection and show MiXeR compute options when applicable.

## 2. Add the shared interface

- [ ] Add a schema-validated method selection and canonical YAML default. Resolve the selected methods before building mode-specific help or preflighting resources. Reuse existing LDSC and MiXeR scientific settings and project only selected settings into each component's checkpoint identity.
- [ ] Update the pipeline registry, planner, runners and resource validation under `src/postgwas/pipeline/`. Dispatch to the existing LDSC and MiXeR services. In pipeline mode use one formatter stage with the requested exports. LDSC consumes its LDSC export and MiXeR consumes its MiXeR export. In direct mode require the appropriate preformatted input for each selected method.
- [ ] Preflight all selected resources before starting either method. Test LDSC-only, MiXeR-only and both via CLI and YAML. Check required options, copy-ready examples and canonical logs. Assert that failures stop before native execution and that pipeline-generated inputs are hidden in help.

## 3. Separate gene-set analysis and migrate callers

- [ ] Register `gsa_mixer` independently and move the existing GSA-only interface and settings into it. Retain its split-statistics, baseline and full model sequence and existing reports.
- [ ] Provide explicit migration guidance for `heritability`, `mixer --analysis univariate`, `mixer --analysis gsa` and `mixer --analysis all`. Preserve old LDSC pipeline invocations through a deprecation alias for one release, then remove it. Migrate written examples and config exports together. Leave old run directories readable and require a validated checkpoint identity before reuse across the rename.

## 4. Verify independent results and restart behavior

- [ ] Use separate method output roots and validated checkpoint records. Surface method-level progress and failure. Verify successful LDSC can resume after MiXeR fails, parameter changes invalidate only affected results, and shared input changes invalidate all affected work.
- [ ] Run the existing LDSC and MiXeR test suites plus CLI/pipeline, input validation and checkpoint regressions. Compare the new and old paths on the same pinned reference runs, including LDSC observed/liability-scale reports, MiXeR effect-size and mixture estimates, and GSA baseline/full artifacts. Preserve scientifically meaningful results and document expected path or command-name differences.

This document proposes work. No implementation or reference runs have been performed.
