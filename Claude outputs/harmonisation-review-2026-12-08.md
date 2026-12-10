# Harmonisation module review — 2026-12-08

Scope: `src/postgwas/modules/harmonisation/` as it stands at `d77a83d` (HEAD at review time),
covering everything committed since the last reviewed commit `1b33b16` (the "fourth-pass" session,
2026-12-05) — **41 commits**, 36 files, +2,528/−999 lines in the module, plus the working-tree
changes that have since been committed as `d77a83d`.

Method: full diff read against the `1b33b16..HEAD` range, cross-checked statement-by-statement
against the actual code (not just the diff), and — where a claim was non-obvious — verified by
**running the real test suite**, not by static reading alone. One static-reading hypothesis below
turned out to be wrong once executed; it is reported only as a non-issue, with the evidence, so it
isn't re-investigated later.

**Environment caveat:** this session's test runs used an ad-hoc `pip install` environment (no
conda available on the bridged shell), not the project's pinned `environment.yml`. This reproduced
the already-known polars/pip-vs-conda divergence (P2-1 from the Dec-5 report) and also hit a
`marshmallow` version incompatibility and a `gzip`/polars write-then-read incompatibility that I
confirmed, via a 6-line standalone repro with no postgwas code involved, has nothing to do with
this repository. Any test failure that traces to one of those three things is **not** reported as a
finding below. Only failures with an environment-independent, source-level cause are reported.

## 1. New, confirmed issue — broken test coverage on the concordance refactor

`tests/test_harmonisation_coordinates.py` fails to even **import**:

```
ImportError: cannot import name '_stage_indexed_csv_batches' from
'postgwas.modules.harmonisation.concordance.service'
```

The parallel-worker-pool rewrite of `concordance/service.py` (the commit that moved concordance
partitions off strictly-sequential processing) renamed this function to `_stage_csv_batches` and
re-implemented it on `pyarrow.csv` instead of polars' batched reader, but the test file was never
updated to match. This is a straightforward, environment-independent fact (confirmed by `grep`, not
just the failing import), reproducible with any interpreter. The function itself looks like a
faithful rename-plus-reimplementation (same keyword contract, same docstring intent), so this isn't
evidence the new staging logic is wrong — but it means **the coordinate-normalisation and
batch-staging tests for concordance have not run since the refactor landed**, which is exactly the
kind of regression a review like this is supposed to catch before it's used as reassurance. Fix:
update the import (and the one call site at line 296) to `_stage_csv_batches`.

## 2. Re-examined and found correct — the new palindromic-conflict policy

`strand.palindromic_conflict_action` (new this range, default `retain`) handles the case where
study-wide strand consensus and the per-row internal-EAF evidence disagree for a palindromic SNP.
Reading the code in isolation, I initially suspected a real bug: the `retain` branch resets the
exported allele columns back to the as-reported pair but does not visibly touch the `__strand_swapped`
flag that later drives the BETA/Z/EAF sign flip — which looked like it would export the as-reported
alleles paired with a sign-flipped effect.

That hypothesis was wrong, and I only trust it being wrong because I ran the test rather than
re-reading harder. `consensus_selected`'s own filter (`pl.lit(conflict_action == "retain-consensus")
| ~frequency_conflict`) actually **drops** a conflicting row from the resolved/selected path entirely
when the action is plain `retain`; the row never gets a non-null `__strand_swapped`, so it falls
through to the function's final `.fill_null(False)` and is correctly left unflipped. I confirmed this
against the project's own parametrised test
(`test_palindromic_conflict_actions`, `tests/test_harmonisation_strand_cli.py`), which passed for
all four of `retain` / `retain-consensus` / `reject` / `--strand-ambiguous-action fail` — including
the exact numeric BETA/EAF values. **Not a bug; do not re-flag.**

One real, smaller point survives from that investigation: the policy's own help text for `retain`
says "A FASTA match confirms REF compatibility." For a genuinely palindromic SNP this is not true in
the way it reads — complementing a palindromic allele pair (A/T or C/G) does not change the letters,
so a FASTA REF match at that position cannot, by construction, tell you which physical strand the
study's result came from. It can confirm the *position and allele pair* are real, nothing about
*orientation*, which is the only thing in question when this code path fires. This isn't dangerous —
the row is correctly tagged `palindromic_conflict_forwarded` for downstream audit, and the effect is
correctly left as reported — but the help text overpromises what the safety net actually checks.
Recommend rewording it so a user enabling the default doesn't believe FASTA has resolved something it
cannot resolve for this specific case.

## 3. Still open from the Dec-5 report — float32 SE overflow (old I2)

`adapters/gwas2vcf/vcf.py:181`:
```python
result.se = np.float64(np.finfo(np.float32).tiny).item()
```
An SE too large to fit in float32 is rewritten to the *smallest* representable float32
(~1.2e-38), not clamped to the largest. This is unchanged by the current commit range. It silently
turns a variant whose standard error overflowed (enormous uncertainty) into one that looks like it
has near-zero uncertainty — the opposite of the truth, and exactly the kind of thing a downstream
meta-analysis would weight heavily. Still worth fixing; nothing in this range touched it.

## 4. Fixed since Dec-5 — partially-null Z backfill (old I3)

`z_score.py` now has:
```python
recover_partial_z = has_existing_z and has_beta_se and df.get_column(existing_z_col).null_count() > 0
if not has_existing_z or recover_partial_z:
```
This is the fix for the old finding that a partially-null Z column, when present, was never
backfilled from BETA/SE. The conditional now explicitly recovers the null entries instead of
skipping the whole backfill step because *a* Z column exists. Confirmed by source; not re-tested
end-to-end this session, but the logic shape is exactly what the old finding asked for.

## 5. A commit title that doesn't fix what it sounds like it fixes

`85d82de "Skip chromosome Z–p QC for unspecified one-sided tests"` only touches
`effect_validation.py`'s general `validation.z_pval_concordance` check — it correctly makes *that*
check skip (not silently misbehave) under `pvalue.se_tail != 2`. It does **not** touch
`study_z_p_qc.py` or `zero_p_values.py`. The original, separately-numbered Dec-5 finding (P1-4) was
specifically that the *zero-P-value recovery feature* inherits a hardcoded two-sided assumption from
`study_z_p_qc.py` and silently degrades to "reject everything" under a one-sided test, indistinguishable
from a genuine evidence shortfall. That file is untouched in this 41-commit range — **P1-4 is still
open**, just a different, easily-conflated check next to it got fixed. Worth flagging so it doesn't
get marked "done" by title-matching alone.

## 6. New opt-in features — checked, all off by default, all correctly ordered

- **`allele.remove_palindromic` + `allele.palindromic_maf_min`** (default `false` / `0.40`): applied
  at the very end of `harmonise_allele_frequency`, after strand/EAF harmonisation is complete, against
  the *final* (post-orientation) working EAF — correct, since filtering on a pre-orientation frequency
  would use the wrong reference frame. The ambiguous-zone math
  (`minimum_maf` to `complementary_allele_frequency(minimum_maf) = 1 − minimum_maf`) is exactly the
  standard "exclude near-0.5" rule; `0 < minimum_maf` removes only the ambiguous band and keeps
  confidently-resolved palindromic SNPs, `0` removes all of them. Correct.
- **`allele.remove_indels`** (default `false`): applied at dataset step 03, before duplicate checks,
  simple length-mismatch filter with its own reject reason. No issue.
- **The "region exclusion" commit** is a generalisation of the pre-existing `--remove-mhc` mechanism
  (user-configurable chromosome/start/end rather than hardcoded MHC coordinates), applied to the
  as-reported input CHR/POS before any liftover — correctly described in its own log message as
  "input coordinates," which matters because exclusion coordinates are build-specific. Not a new
  mechanism and not a new risk.
- **`strand.multiallelic_action: assume-pairwise`** (default): gated behind both a unique orientation
  *and* an approved external ALT-frequency source (`external_frequency_approved`); native-frequency-only
  rows and unresolved orientations are excluded from the pairwise-swap allowance. Correctly scoped.

## 7. Housekeeping (not scientific bugs, but worth doing)

- `strand.py` now carries ~90 lines of commented-out former pysam/FASTA-matching code across three
  blocks ("Former Step 04 unique-REF checks," "Former ambiguous FASTA check," "Former unmatched FASTA
  check"), left in "for reference" rather than deleted. Git history already keeps this; per the
  project's own instruction to avoid unnecessary code, recommend deleting rather than commenting out.
- `tests/test_harmonisation_eaf_replacement_resources 2.py` — a stray duplicate test file (space +
  "2" in the filename, the classic save-as artifact) sits alongside the real
  `test_harmonisation_eaf_replacement_resources.py`. Worth removing or reconciling; as it stands it's
  dead weight that also breaks naive `pytest tests/` collection runs.

## 8. What this pass did not re-cover

Per the project's own prior notes, the ~18,000 lines of the five largest orchestration files
(`service.py`, `strand.py`, `concordance/service.py`, `concordance/analysis.py`,
`allele_frequency.py`) were already read in full at least twice across the three prior from-scratch
passes, with no new Critical/Important findings on a third independent pass. This session re-read
only the parts of those files that the diff against `1b33b16` actually touched, plus the swap-flag
trace in §2. Files untouched by this commit range (`cleanup.py`, `imputation_quality.py`,
`study_properties.py`, `input_validation.py`, `policies.py`'s unrelated sections, `html_report.py`,
`study_reporting.py`, `summary_statistics_io.py`'s unrelated sections, `cli.py`'s unrelated sections)
were not re-read here; treat the Dec-5 "cleared" status as still current for those.
