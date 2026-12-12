# v3 `fs_transform` re-apply bug: decision + fix plan

Date: 2026-12-07
Branch: `nightly`
Version: `0.8.4-20261207` (unchanged; planning session, no source changes)

Status: DECISION RECORDED + FIX PLANNED, **NOT IMPLEMENTED**. This document is
the prompt for the next session, which implements the fix end-to-end. No code,
`man/`, `DESCRIPTION`, or test changes in this session.

Scope: `rbioClass_svm_ncv_fs_v3()` only, specifically the test-fold transform
re-application in its `nested_cvm_func` (`RBioFS/R/rbioClass_svm.R:2046`).
Companion to `docs/sessions/session-20261207_outer_fold_error_handling_reassessment.md`
(same date; the `on_fold_error` contract was implemented separately in
`docs/sessions/session-20261207_fold_error_contract_implementation.md`).

## The bug (one paragraph)

`rbioClass_svm_ncv_fs_v3` fits the input transform once per outer fold on the
full (constant-removed, univariate-filtered) training matrix
(`:1979-1985`, `fs_transform <- zcore_minmax(cv_training_x, ...)`), stores it
in `nested_cvfs.list[[i]]`, and the CV-M stage re-applies it to the test fold
(`:2043-2047`). The test fold, however, was already subselected to the
feature-selection output: `fs_test <- dfm_randomized[...][, c("y", fs)]`
(`:2012`). The re-application at `:2046` passes the **full** `fs_transform`
to `.apply_zcore_minmax()` instead of
`.subset_zcore_minmax(fs_transform, fs)` as base (`:762-763`) and v2
(`:1408-1409`) do. Whenever `length(fs) < p`, the `sweep()` calls inside
`.apply_zcore_minmax()` (`R/rbioUtil.R:1080/1087`) hit
`length(STATS) != dim(x)[2]`, warn "STATS is longer than the extent of
'dim(x)[MARGIN]'", and recycle **positionally**
(`rep(STATS, length.out = extent)`): test column *j* (in `fs` order) receives
the statistic of the *j*-th column of the **full** fit, not of feature
`fs[j]`. The test fold is therefore transformed with wrong per-column mean/SD
(and min/max when `minmax = TRUE`), while the model was trained on
correctly-transformed data.

## Evidence (all verified 2026-12-07)

1. **Source state.** Grep of `fs_transform` in `R/rbioClass_svm.R` shows the
   four test-fold re-application sites:
   - base `nested_cvm_func` `:762-763`: `params = .subset_zcore_minmax(fs_transform, fs)` (correct)
   - v2 `nestedcv_func` `:1408-1409`: `params = .subset_zcore_minmax(fs_transform, fs)` (correct)
   - **v3 `nested_cvm_func` `:2046`: `params = fs_transform` (bug)**
   - `rbioClass_svm_cv` `:2599`: `params = cv_transform` (correct - that function never feature-subsets, so the full transform matches the test matrix by construction)
2. **Origin.** `git show 4688aa7 -- RBioFS/R/rbioClass_svm.R` (the
   2026-11-22 single-transform fix, "0.8.3-20261122") changed all four sites
   from the old `cv_m$center.scaledX` re-application to the stored-transform
   re-application. The base and v2 hunks carry
   `params = .subset_zcore_minmax(fs_transform, fs)`; the v3 hunk carries
   `params = fs_transform` (diff line:
   `+ fs_test[, -1] <- .apply_zcore_minmax(fs_test[, -1], params = fs_transform, verbose = FALSE)`).
   The subsetting step was applied in two of the three subsetting sites - an
   oversight, not a design choice (v3 was added before the fix and shares the
   identical two-stage `nested_cvfs_func`/`nested_cvm_func` pipeline with base).
3. **Recycling semantics.** Empirically confirmed in this session:
   `sweep(x[3 cols], 2, stats[4], "-")` emits exactly
   "STATS is longer than the extent of 'dim(x)[MARGIN]'" and applies
   `rep(STATS, length.out = 3)` - i.e. the first three stats positionally.
   The mismatch is *positional*, so it is a column permutation of the
   statistics, not a benign scale shift.
4. **Intermittency.** When `length(fs) == p` (e.g. the rRF-FS error fallback
   `out <- colnames(fs_training_x)` at `:2007`, or a fold where FS keeps all
   features) there is neither warning nor mismatch. This is why the bug
   manifests as 16 warnings per suite run (only the v3 test calls whose folds
   actually subset) rather than a crash.
5. **Downstream contamination.** The assessment layer re-predicts on the
   stored test fold (`x$cv_test_data` at
   `R/rbioClass_svm_assessment.R:672/861/2517`), so per-fold AUC / PR-AUC /
   regression metrics computed from v3 objects are contaminated by the same
   mismatch. The fix corrects them as a side effect.
6. **Training side is already correct, before and after the fix:**
   `fs_training_x[, fs]` (`:2038`) is a name-indexed column subset of the
   correctly-transformed training matrix, so model fitting is unaffected.
   Only the test-fold evaluation changes.

## What changes / what does not (impact analysis)

Changes when `length(fs) < p` for a fold (and only then):

- `cv_test_data` feature columns for that fold (wrong-scale -> correct scale).
- Per-fold `nested.cv.accuracy` / `nested.cv.rmse` / `nested.cv.rsq`.
- All fold-level summaries derived from them: `best.nested.accuracy`/
  `best.nested.rmse`, the `.summary` vectors (mean/sd/sem), and the
  `best.nested.index` argmax when the fold ordering shifts.
- Any AUC / PR-AUC / regression assessment computed later from the object
  (re-prediction on `cv_test_data`).

Does NOT change:

- Training data, inner tuning, selected feature set `fs` per fold, fold
  assignment (group-aware), `uni.sig.fs`, the `rbiosvm_nestedcv` object
  structure, base/v2/`rbioClass_svm_cv` outputs, v2/legacy.
- Folds where `length(fs) == p` (subset is an exact no-op).
- `center.scale = FALSE` runs (`fs_transform` is NULL, guarded at `:2045`).

No existing test asserts v3 metric *values*: T5 asserts fold assignment only;
the fold-error tests assert structure/counts and error paths; the
`uni_pcutoff` test asserts `selected.features` membership; the v3 regression
group test asserts completion + group consistency. Expect **zero** broken
expectations; only recorded numbers move. (Verify during implementation, not
assumed.)

## The fix (exact diff, 1 line + comment)

`RBioFS/R/rbioClass_svm.R`, in `rbioClass_svm_ncv_fs_v3`'s
`nested_cvm_func` (`:2043-2047`), mirroring base `:758-765`:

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

`.subset_zcore_minmax()` (`R/rbioUtil.R:1116`) is NULL-safe, indexes every
param vector by name (`meanX[cols]`, `columnSD[cols]`, `colMin[cols]`,
`colMax[cols]`), and is exact because the transform is strictly column-wise.
No roxygen comments are touched -> no `man/` regeneration. No new
dependencies.

## Decision (recorded 2026-12-07)

The AGENTS.md gotcha required "an explicit decision + regression gate" before
touching v3 numerics. Decision:

1. **The old v3 numerics are wrong, not merely different.** Positional
   recycling of per-column statistics is a column permutation; there is no
   legitimate configuration in which the buggy output is correct
   (except the vacuous `fs == all columns` case). Therefore this is a
   correctness fix, and **no compatibility gate against old values is
   required or desirable**.
2. **The regression gate is a numeric gate against a manually computed
   reference** (fit `zcore_minmax` on the outer-fold training rows, subset
   params to `fs`, apply to the test rows), in the exact pattern of T1c/T1d
   in `test-rbioClass_svm_cv_transform.R`, plus a non-vacuity assertion that
   at least one fold subset (otherwise the gate cannot distinguish old from
   fixed code) and a suite-level warning-count gate.
3. **Ship standalone** on `nightly` as its own commit with a version bump
   `0.8.4-20261207` -> `0.8.5-20261207` (dot suffix - R rejects letter
   suffixes). Do not bundle with any other change (per the gotcha).

## Regression gate (test plan)

Add to `RBioFS/tests/testthat/test-rbioClass_svm_cv_transform.R` (shared
fixture `make_cv_fixture()` is already there):

**T1e (required): v3 test-fold transform equals the manual reference,
z-score path.**

```r
test_that("T1e: ncv_fs_v3 test fold uses the TRAIN-fold transform restricted to the selected features", {
  withr::local_dir(withr::local_tempdir())  # rRF-FS writes iteration artifacts to the CWD
  d <- make_cv_fixture(seed = 18, n = 48)   # 5 features w/ large offsets/scales: no-op transform impossible
  set.seed(2026)
  obj <- rbioClass_svm_ncv_fs_v3(x = d$x, y = d$y, cross.k = 2,
                                 rf.ifs.ntree = 50, rf.sfs.ntree = 50,
                                 tune.method = "cross", tune.cross.k = 3,
                                 parallelComputing = FALSE, verbose = FALSE)
  fold <- obj$cv.fold
  p_full <- ncol(d$x)
  n_subset_folds <- 0L
  for (i in 1:2) {
    tr <- which(fold != i); te <- which(fold == i)
    fs <- obj$nested.cv.models[[i]]$selected.features
    if (length(fs) < p_full) n_subset_folds <- n_subset_folds + 1L
    # the transform is column-wise, so fitting on the full training rows then
    # subsetting the params is identical to fitting on the selected columns
    params <- RBioFS:::.subset_zcore_minmax(
      zcore_minmax(d$x[tr, ], zscore = TRUE, minmax = FALSE, verbose = FALSE), fs)
    expected <- RBioFS:::.apply_zcore_minmax(d$x[te, fs, drop = FALSE], params = params, verbose = FALSE)
    observed <- as.matrix(obj$nested.cv.models[[i]]$cv_test_data[, fs, drop = FALSE])
    expect_equal(as.numeric(expected), as.numeric(observed), tolerance = 1e-10,
                 info = paste("fold", i, "test transform mismatch"))
    # the old code re-applied the FULL params (positional sweep recycling);
    # whenever subsetting happened the results must actually differ, else the
    # fixture cannot discriminate old vs fixed code
    if (length(fs) < p_full) {
      buggy <- RBioFS:::.apply_zcore_minmax(
        d$x[te, fs, drop = FALSE],
        params = zcore_minmax(d$x[tr, ], zscore = TRUE, minmax = FALSE, verbose = FALSE),
        verbose = FALSE)
      expect_false(isTRUE(all.equal(expected, buggy, tolerance = 1e-6)),
                   info = paste("fold", i, "fixture does not discriminate the old bug"))
    }
  }
  # non-vacuity: at least one fold must have selected fewer than all features
  expect_true(n_subset_folds >= 1L,
              info = "no fold subset - T1e cannot catch the fs_transform bug")
})
```

Notes for the implementer:

- No `sampleIds`: v3's default path takes row-level stratified folds with
  `dfm_randomized <- dfm` (`:1871`), so `obj$cv.fold` is in original row
  order - the same reference pattern as T1c/T1d. The bug lives in the shared
  CV-M stage, so the group path needs no separate gate.
- Fixture must contain no constant columns (v3 drops them per fold at
  `:1895` before fitting the transform; random-normal fixture avoids the
  discrepancy between `d$x` and the internal training matrix).
- The seed (18), `n = 48`, `ntree = 50`, and both conditional assertions are
  **deterministic** - verify once at authoring time that subsetting occurs
  (i.e. `n_subset_folds >= 1`) and that the discriminability assertion holds
  for every subsetting fold (it holds unless `fs` is a prefix of the column
  order in name order); if it fails, nudge the seed/ntree rather than
  weakening the assertions.
- The `withr::local_dir(withr::local_tempdir())` guard is mandatory (rRF-FS
  writes `svm_nested_iter_*` artifacts to the CWD).

**T1f (recommended): min-max variant of T1e** (`zscore = FALSE,
minmax = TRUE`, manual reference with the same flags) to cover the
`colMin`/`colMax` subset path, mirroring T1b.

**Suite-level gate (required).** Baseline (2026-12-07): full suite
`FAIL 0 / PASS 226 / WARN 30`, where 16 of the 30 warnings are the v3
"STATS is longer" sweep warnings. After the fix: **0** occurrences of
"STATS is longer" and `WARN` 30 -> 14 (the 14 surviving warnings are the
pre-existing stratify/sampleIds ones). If the post-fix warning count is not
exactly 14, investigate before shipping - do not relax the gate.

## Out of scope (do not touch)

- `rbioClass_svm_cv` `:2599` (full `cv_transform`): correct by construction
  (no feature subsetting in that function). Do NOT "harmonize" it to the
  subset form.
- `rbioClass_svm_ncv_fs_v2` and `legacy.R`: already correct / frozen.
- The `on_fold_error` machinery, fold assignment, univariate screen, and
  everything else in v3: the diff above and the tests only.

## Next session prompt (implementation checklist)

1. Apply the one-line fix + comment to `RBioFS/R/rbioClass_svm.R:2043-2047`
   (exact diff above). Nothing else in `R/`.
2. Add T1e (required) and T1f (recommended) to
   `RBioFS/tests/testthat/test-rbioClass_svm_cv_transform.R`; update the
   file header comment to list the new blocks. Verify the non-vacuity and
   discriminability assertions pass with the fixed seed; nudge the seed only
   if needed.
3. Bump `RBioFS/DESCRIPTION` `Version:` to `0.8.5-20261207`.
4. Reinstall and run the full suite:
   `R CMD INSTALL RBioFS/ && Rscript RBioFS/tests/testthat.R` (from
   `RBioFS/tests/`). Gates: (a) T1e/T1f pass; (b) full suite FAIL 0;
   (c) zero "STATS is longer" warnings; (d) total WARN == 14.
5. Update AGENTS.md: change the "Pre-existing v3 test-fold transform bug"
   gotcha from report-only to fixed (fix date, commit, one-line description,
   v3 numerics changed by design, gate in place). Add the one-line session
   summary under Validation where the other dated entries live.
6. Commit message pattern (house style, see `7527747`):
   `0.8.5-20261207: rbioClass_svm_ncv_fs_v3 test-fold transform now
   re-applies the fs_transform restricted to the selected features
   (.subset_zcore_minmax), matching base/v2 (bug since 4688aa7); per-fold
   test metrics and downstream AUC from v3 objects change by design; T1e/T1f
   regression gates; suite WARN 30 -> 14; version bump`.

Effort: ~1 source line + 2 test blocks (~45 lines) + version bump. No
roxygen regeneration, no new dependencies.
