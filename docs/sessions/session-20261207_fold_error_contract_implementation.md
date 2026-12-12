# Outer fold failure contract: implementation session (on_fold_error)

Date: 2026-12-07
Branch: `nightly`
Version: `0.8.3-20261207` -> `0.8.4-20261207` (DESCRIPTION bump; the
intermediate `0.8.3-20261207.1` was never released and the version was
finalized as 0.8.4 for the current and next development round)

Status: IMPLEMENTED and tested. Follows the plan in
`docs/sessions/session-20261207_outer_fold_error_handling_reassessment.md`
(that document stays as the assessment record; this one is the
implementation record).

Scope: `rbioClass_svm_ncv_fs()` (base) and `rbioClass_svm_ncv_fs_v3()`.
`legacy.R` and v2 untouched (frozen / out of scope, per the plan).

## What was implemented

### A. New argument (plan section A)

`on_fold_error = c("abort", "skip", "collect")` added to both signatures
immediately before `verbose`, resolved with `match.arg()` next to the other
argument checks. Default `"abort"` = the pre-change behavior, so the change
is backward compatible. All in-repo callers use named arguments, so the
signature insertion breaks nothing (verified by grep over `R/` and
`tests/`).

### B. FS loop (plan section B)

The sequential `for` loop is kept. In `"abort"` mode the loop body is
byte-identical to the previous code. In `"skip"`/`"collect"` mode each
`nested_cvfs_func(i)` call is wrapped in `tryCatch`; a failure appends
`list(fold = i, stage = "fs", condition = e)` to `fold_errors`, removes `i`
from `ok_idx`, and (when `verbose`) prints the fold number and the error
message. This covers exactly the failure sources that escape the internal
rRF-FS `tryCatch` fallback (univariate-screen stop, limma/`uni_PreProc`
errors, the `uni.log2trans` NaN guard, `zcore_minmax`, test-fold subsetting).

### C. CV-M stage (plan section C)

- `"abort"`: the original `foreach` + `.errorhandling = "stop"` code (both
  serial `%do%` and parallel `%dopar%`) is preserved verbatim in a dedicated
  branch.
- `"skip"`/`"collect"`: only folds in `ok_idx` are modelled.
  - Serial: explicit `for` + `tryCatch` per fold; failures are recorded as
    `stage = "cvm"` records.
  - Parallel: `foreach(i = ok_idx, .errorhandling = "pass") %dopar%` plus a
    post-hoc `vapply(..., inherits, "try-error")` filter that converts each
    try-error entry into a `fold_errors` record. The documented
    serial/parallel asymmetry (no true fail-fast under `%dopar%`) is stated
    in the code comment and in the roxygen `@param`.
- `names(nested_cvm.list)` is re-assigned after the stage in both functions
  so `nested.cv.models` keeps its `cv_fold_<i>` names in every mode (a
  first-pass implementation dropped the names in the skip branch; caught by
  the new test asserting the surviving model's name).

### D. Aggregation rework (plan section D)

- `nested.cv.list <- nested_cvm.list[ok_idx]` (surviving folds only;
  `ok_idx = 1:cross.k` in `"abort"` mode, so abort-mode numbers are
  unchanged).
- Metric extraction switched from `foreach(i = 1:cross.k, .combine = "c")`
  to `vapply(nested.cv.list, ...)`, so the metric vectors are automatically
  surviving-fold-length.
- The `sem` denominators that hardcoded `cross.k` now use
  `sqrt(length(nested.cv.list))`. `best.*.summary` sems were already
  `length(cv.model.idx)`-based and are unchanged.
- `cv.model.idx <- seq(cross.k)` (the `cross.best.model.method = "none"`
  branch) became `seq_along(nested.cv.list)`.
- `fs.count.cutoff` is clamped to `length(ok_idx)` with a warning when it
  exceeds it (only reachable in skip/collect mode; the up-front
  `1 <= cutoff <= cross.k` validation is unchanged).
- Zero surviving folds is a hard stop (see E), so `median()`/summaries can
  never see an empty vector.

### E. Hard-fail guards (plan section E)

- `"collect"` with any recorded failure: `stop()` with one aggregated
  message (`.fmt_fold_errors()`, mode `"collect"`), raised after the CV-M
  stage so a fold that failed in the FS stage is still not modelled.
- Zero completed folds (any non-abort mode): `stop()` with the
  `"all_failed"` aggregated message.
- `"skip"` with failures: a final `warning()` reporting every failed fold,
  its stage, and its error message.
- Deviation from the plan: the optional ">= 50% failure rate" extra warning
  was NOT implemented; the mandatory partial-result warning already reports
  the full failure inventory, and a second overlapping warning would add
  noise without information.

### F. Output object + print method (plan section F)

- The returned `rbiosvm_nestedcv` object gains `fold_errors` (list of
  `list(fold, stage, condition)`; `NULL` when empty) and `n_folds_completed`.
  Both fields are present in every mode (`NULL`/`cross.k` under `"abort"`).
- `print.rbiosvm_nestedcv` prints, when `fold_errors` is non-NULL:
  `NOTE: <n> of <K> outer folds completed; folds <ids> failed (<stage(s)> stage).`
  The guard is `!is.null(x$fold_errors)`, so older objects without the field
  print unchanged.
- Documented consequence (roxygen `@details`): with dropped folds,
  `best.nested.index` refers to positions within the surviving-fold list,
  not original fold numbers; `nested.cv.models` names still carry the
  original `cv_fold_<i>` provenance.

### G. Documentation (plan section G)

- `@param on_fold_error`, `@return` entries for `fold_errors` /
  `n_folds_completed`, and a `@details` paragraph on both functions.
- New internal helper `.fmt_fold_errors()` in `R/rbioUtil.R`
  (`@keywords internal`, not exported; `man/dot-fmt_fold_errors.Rd`
  generated). NAMESPACE unchanged.
- `roxygen2::roxygenise()` (roxygen2 8.1.1) regenerated `man/`.
- DESCRIPTION Version finalized as `0.8.4-20261207` (a same-day interim
  bump to `0.8.3-20261207.1` was used during the session; the letter-suffix
  form `0.8.3-20261207b` is rejected by R, "Malformed package version", so
  suffixes must be dot-separated if ever needed).

### H. Tests (plan section H)

`tests/testthat/test-rbioClass_svm_ncv_fs_fold_error.R` (13 test_that
blocks, 50 expectations), every rRF-FS-driving block guarded with
`withr::local_dir(withr::local_tempdir())`.

Deterministic failure injection (deviation from the plan's "single-fold"
suggestion): the `uni.log2trans = TRUE` NaN guard is the per-fold error
source.

- `bad = "one_row"`: one poisoned row (value -5). Every fold except the one
  holding the row out sees it in training and fails, so EXACTLY ONE fold
  survives regardless of the randomized (but seeded) fold assignment. This
  is deterministic and seed-independent, unlike a rank-engineered
  single-fold screen failure.
- `bad = "all"`: `f2` alternates -5/-6, which is below -2 everywhere and
  non-constant in every subset (so the constant-column filter cannot drop
  it), making every fold's training hit the guard.
- The surviving fold's screen passes via the D1-style rank-engineered `f1`
  (rank 1 in class A, mid-pack in class B; survives the in-fold quantile
  normalization).

Blocks per function (base and v3): abort + default-is-abort; skip partial
result (`fold_errors` length/stage, `n_folds_completed`, metric lengths,
`NA` sem over one fold, cutoff clamp warning, partial-result warning,
print-method NOTE line, surviving model name); collect aggregated stop
message; all-folds-fail stop. Base-only extras: skip-mode happy path
unchanged (`fold_errors` NULL, no NOTE line), parallel `%dopar%` skip path
(FORK, n_cores = 2), and regression-mode metric aggregation (RMSE/rsq
vapply path).

## Pre-existing bug found (NOT fixed, out of scope)

`rbioClass_svm_ncv_fs_v3`'s `nested_cvm_func` re-applies the FULL
`fs_transform` to the feature-subsetted test fold:

```r
fs_test[, -1] <- .apply_zcore_minmax(fs_test[, -1], params = fs_transform, verbose = FALSE)
```

while base (`rbioClass_svm.R:753` region) and v2 use
`.subset_zcore_minmax(fs_transform, fs)`. When the univariate screen or rRF-FS
selects fewer columns than the transform was fitted on, `sweep` receives
STATS longer than `ncol(x)` and warns "STATS is longer than the extent of
'dim(x)[MARGIN]'" (introduced by commit `4688aa7`, the 2026-11-22
single-transform fix; reproducible with the existing D1 test fixture). The
test-fold transform in v3 is therefore column-mismatched whenever any
subsetting happens. Reported here only; fixing it changes v3 numerics and
was not part of this task.

## Verification

- `R CMD INSTALL RBioFS` clean; package loads.
- Two standalone smoke scripts (temp CWD) exercised all four modes on both
  functions plus: skip-mode happy path, parallel FORK skip path, regression
  skip path. All assertions passed.
- New test file: `[ FAIL 0 | WARN 0 | SKIP 0 | PASS 50 ]`.
- Full suite (`test_dir("testthat")` against the installed package):
  `[ FAIL 0 | WARN 30 | SKIP 0 | PASS 226 ]` (176 pre-existing + 50 new
  expectations). All 30 warnings are pre-existing and unrelated to this
  change: 16x "STATS is longer than the extent of 'dim(x)[MARGIN]'" from
  the pre-existing v3 transform bug above (surfaced by the existing v3
  tests T5 / D1 / reg_group), and 14x "stratify is ignored for
  tune.method = \"fix\"" / "unique sample IDs below tune folds" from older
  test calls. The new test file itself runs `[ FAIL 0 | WARN 0 | PASS 50 ]`.