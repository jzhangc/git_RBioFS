# v3 `fs_transform` re-apply bug: fix implementation

Date: 2026-12-08
Branch: `nightly`
Version: `0.8.4-20261207` -> `0.8.4-20261208` (no minor bump: internal
correctness fix on an unreleased, non-CRAN dev build, per the 2026-12-08
release decision)
Commit: `ae5c351`
Status: IMPLEMENTED, all gates met, committed standalone.

Executes the plan in `docs/sessions/session-20261207_v3_fs_transform_fix_plan.md`
end-to-end. The plan was assessed feasible before implementation: the source
state matched its line references exactly (bug at `R/rbioClass_svm.R:2043-2047`,
correct base/v2 counterparts at `:758-765` / `:1408-1409`), `.subset_zcore_minmax()`
exists (`R/rbioUtil.R:1116`), and the T1e reference math is valid (v3 default
`univariate.fs = FALSE`, the random-normal fixture has no constant columns that
the per-fold constant-removal at `:1895` could drop, and the no-`sampleIds`
classification path keeps `dfm_randomized <- dfm` so `obj$cv.fold` is in
original row order).

## Changes (3 files)

1. `RBioFS/R/rbioClass_svm.R` (`rbioClass_svm_ncv_fs_v3`'s `nested_cvm_func`):
   the test-fold re-application now restricts the stored transform to the
   fold's selected features, mirroring base/v2:

   ```diff
   -    # processing test data: re-apply the train-fold transform to the test rows
   +    # processing test data: re-apply the train-fold transform (z-score then
   +    # min-max, as fitted in nested_cvfs_func, restricted to the selected
   +    # features) to the test rows
        fs_test <- nested_cvfs.list[[i]]$fs_test
   -    if (!is.null(fs_transform)){ # z-score then min-max, as fitted on the training rows
   -      fs_test[, -1] <- .apply_zcore_minmax(fs_test[, -1], params = fs_transform, verbose = FALSE)
   +    if (!is.null(fs_transform)){
   +      fs_test[, -1] <- .apply_zcore_minmax(fs_test[, -1],
   +                                           params = .subset_zcore_minmax(fs_transform, fs),
   +                                           verbose = FALSE)
        }
   ```

2. `RBioFS/tests/testthat/test-rbioClass_svm_cv_transform.R`: added T1e
   (z-score) and T1f (min-max, recommended variant) exactly as specified in
   the plan, plus a file-header note. Each test: numeric gate against the
   manual fit->subset->apply reference (tolerance 1e-10), non-vacuity
   assertion (`n_subset_folds >= 1`), and a discriminability assertion that
   the old full-params application actually differs on every subsetting fold.
   Seeds used: T1e seed 18, T1f seed 19 (both `n = 48`, `ntree = 50`,
   `cross.k = 2`, `tune.method = "cross"`, `tune.cross.k = 3`); both pass on
   the first run with the planned seeds, no nudge needed.

3. `RBioFS/DESCRIPTION`: `Version: 0.8.4-20261208`. The plan called for a
   minor bump to `0.8.5-20261207`; superseded on 2026-12-08 — the fix is an
   internal correctness change on the unreleased non-CRAN dev build, so the
   version stays in the 0.8.4 line with the new date.

No roxygen touched, so `man/`/`NAMESPACE` not regenerated. No new
dependencies. `rbioClass_svm_cv`, v1/v2, legacy, and the `on_fold_error`
machinery untouched, per the plan's out-of-scope list.

## One deviation from the plan: `suppressWarnings()` on the buggy reference

The plan's T1e code recomputes the buggy full-params application
(`.apply_zcore_minmax(..., params = <full params>)`) inside the discriminability
assertion. That call intentionally triggers the `sweep` "STATS is longer than
the extent of 'dim(x)[MARGIN]'" recycling warning: 2 sweeps per call x 2
subsetting folds = 4 warnings per test, 8 total. As written, the plan's own
test code would have violated its suite-level gate ("zero 'STATS is longer'
occurrences, WARN == 14"): the first post-fix suite run came out
FAIL 0 / PASS 236 / **WARN 22** with all 8 extra warnings traceable to the
two new tests (verified by per-test warning attribution via
`as.data.frame(test_dir(...))` and a `withCallingHandlers` repro that
reproduced the workflow warning-free).

Fix applied: the `buggy` recomputation in both T1e and T1f is wrapped in
`suppressWarnings()` (with an explanatory comment). No assertion was weakened;
only the intentional bug-reproduction warning is silenced. The gate is about
package code paths, not test harnesses.

## Verification (all gates met)

`R CMD INSTALL RBioFS/` clean; full suite from `RBioFS/tests/`:

| Gate | Plan requirement | Result |
| --- | --- | --- |
| (a) T1e/T1f pass | required | PASS (all 10 new expectations) |
| (b) full suite | FAIL 0 | **FAIL 0 / PASS 236** (226 baseline + 10 new) |
| (c) "STATS is longer" warnings | 0 | **0** |
| (d) total WARN | exactly 14 | **14** (5x `uni_pcutoff`, 7x `v3_reg_group`, 2x `uni_log2trans`; all pre-existing) |

Note on the residual-14 attribution: the plan/AGENTS.md baseline described the
14 survivors as "stratify/sampleIds warnings", but per-test attribution shows
they come from `test-rbioClass_svm_ncv_fs_uni_pcutoff.R` (5),
`test-rbioClass_svm_ncv_fs_v3_reg_group.R` (7), and
`test-rbioClass_svm_uni_log2trans.R` (2). The count (14) and the
"all pre-existing, none from v3 transform" property match the gate; the label
in AGENTS.md was updated to the verified attribution.

Also verified: zero broken expectations from the v3 numeric change (the plan
predicted this; T5/fold-error/pcutoff/reg-group tests all still pass), and
`AGENTS.md` updated (gotcha moved from PLANNED to FIXED with the commit,
gate results, and the `suppressWarnings()` note; Validation section suite
state updated to 2026-12-08).

## Commit

Standalone commit on `nightly`, house-style message per the plan, amended
before push to carry the final version (`0.8.4-20261208`; the original local
commit `ae5c351` had `0.8.5-20261207`) and the README update-log entry
(bug-fix bullet under "Update to rRF-FS and CV-rRF-FS-SVM function(s)",
regression-test bullet under "Other updates"). Pre-existing unrelated
working-tree changes (`.gitignore` edit, untracked `AGENTS.md`/`prompts.md`)
were deliberately left out; the ad-hoc `svm_nested_iter_*` artifacts my
warning-diagnosis run wrote into `tests/testthat/` were deleted.

## Follow-ups / not done

- The pre-existing 14 warnings are untouched (out of scope).
- `legacy.R` double-transform bug remains frozen (report only, per convention).
- Not pushed (no push requested).