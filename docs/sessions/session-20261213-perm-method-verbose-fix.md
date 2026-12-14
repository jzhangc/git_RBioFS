# `rbioReg_plsr_perm()` verbose-branch `perm.method` fix: implemented

Date: 2026-12-13
Version: 0.8.4-20261213 (nightly; no minor bump per the 2026-12-10 convention doc)
Plan/assessment: `git_nmt_commandline/docs/sessions/session-20261213-rbioReg_plsr_perm_verbose_bug_assessment_and_fix_plan.md`

## The bug

`rbioReg_plsr_perm()` (R/rboReg_plsr.R) had no `perm.method` argument or local
binding, but its verbose progress message (~L478) referenced `perm.method` and
`verbose` defaults to `TRUE`. Any default call errored with
`object 'perm.method' not found` before running a single permutation. The
2026-12-09 follow-up wording "unreachable" was wrong for external callers; only
the two git_nmt_commandline callers were affected-free (they pass
`verbose = FALSE`).

## The fix

Single-concern change; the rejected alternative (adding a `perm.method`
argument for symmetry with `rbioClass_plsda_perm()`) was rejected because
`by_feature_per_y` is unimplemented and by design rejected for regression
(`rbioClass_svm_perm()` rejects it), so an argument would advertise a
nonexistent feature and change the public signature.

1. `R/rboReg_plsr.R`, in `rbioReg_plsr_perm()`: added a local binding
   `perm.method <- "by_y"` after the argument checks (after the `model.type`
   check), with a comment explaining that regression perm implements label
   permutation only. The L478 verbose message is unchanged and now resolves
   against the local binding.
2. `R/rboReg_plsr.R`, output list: `perm.method = "by_y"` literal replaced by
   `perm.method = perm.method` (single source of truth; value identical).
3. `DESCRIPTION`: Version bumped `0.8.4-20261210` -> `0.8.4-20261213`.
4. `README.md` (repo root): changelog entry added under the 0.8.4 roadmap
   section: verbose messaging of `rbioReg_plsr_perm()` no longer fails with
   "object 'perm.method' not found".
5. New test: `tests/testthat/test-rbioReg_plsr_perm_verbose.R`.

Untouched, per plan: the `rbioReg_plsr_perm()` signature, the `by_y_func`
closure, every other function in `rboReg_plsr.R`, the classification
counterparts, and the unrelated R CMD check NOTEs about `i` / `by_y_func`.

## Test-design note (deviation from the plan's test sketch)

The plan sketched asserting on the *returned* object. Testing showed
`rbioReg_plsr_perm()` returns `NULL` when `perm.plot = FALSE` (the trailing
`if (perm.plot) {...}` block has no `else`); the result object is assigned to
`.GlobalEnv` as `<modelname>_perm` (L529 in the source). The test therefore
retrieves `m_perm` from `.GlobalEnv` (and removes it on exit). This
pre-existing return behavior was not changed (out of scope).

## Verification results (2026-12-13)

- Package reinstalled from source (`R CMD INSTALL`, version 0.8.4.20261213).
- Reproduction script (default `verbose = TRUE`, `nperm = 1`,
  `parallelComputing = FALSE`, `perm.plot = FALSE`): completes without error
  and prints `Running permutation test using by_y method with 1
  permutations...`; result object's `perm.method` field is `by_y`. The
  `verbose = FALSE` path is unchanged (identical p-value summary; every
  touched line is inside an `if (verbose)` branch or a value-identical
  literal).
- New test file: 2 tests / 8 assertions, 0 failures.
  - V1: `verbose = TRUE` call runs without error and output matches
    `by_y method`.
  - V2: `verbose = FALSE` call produces an `rbiomvr_perm` object with
    `perm.method = "by_y"`, the expected `p.value.summary` columns
    (comparison, original.RMSEP, p.value), one row per comparison, and
    p-values bounded by construction.
- Existing suites unchanged and green:
  - `test-rbioClass_plsda_zscore_minmax.R`: 13 tests / 58 assertions, 0
    failures (incl. P2b regression perm refit fallback).
  - `test-rbioClass_plsda_leakfree_cv.R`: 6 tests / 12 assertions, 0
    failures (T1-T6).
- `R CMD check` (exit 0, `--no-manual --no-vignettes`): the NOTE
  `rbioReg_plsr_perm: no visible binding for global variable 'perm.method'`
  is gone. Remaining `rbioReg_plsr_perm` NOTEs are the pre-existing `i` /
  `by_y_func` ones (out of scope). The 5 WARNINGs (check directory inside the
  source tree, hidden files, unused Imports / missing export
  `rbioReg_plsr_vip_plot`, S3 consistency, Rd cross-references/usage) are
  pre-existing and unrelated to this change.
- `git diff` scope: `RBioFS/DESCRIPTION`, `RBioFS/R/rboReg_plsr.R`,
  `README.md`, plus the new test file and this session note. Nothing else.
- Downstream (git_nmt_commandline): no code change needed; its two callers
  pass `verbose = FALSE`. End-to-end canary RG1 (train_reg.sh, CV-only, nofs)
  recorded in
  `git_nmt_commandline/docs/sessions/session-20261213-perm_method_verbose_fix_implementation.md`.

## Working-tree state

- Changes left uncommitted in the working tree (no commit requested).