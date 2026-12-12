# Outer fold failure handling: re-assessment + continue-on-failure plan

Date: 2026-12-07
Branch: `nightly`
Version: `0.8.3-20261202` (unchanged; assessment-only session, no source changes)

Status: ASSESSMENT COMPLETE. The continue-on-fold-error design below is
PLANNED, not implemented. No code, `man/`, or `DESCRIPTION` changes in this
session; AGENTS.md updated with the re-assessment summary.

Scope: `rbioClass_svm_ncv_fs()` (base) and `rbioClass_svm_ncv_fs_v3()`.
Follow-up re-assessment of the deferred-error-propagation issue from
`docs/sessions/session-20261202_d1_pcutoff_fix.md` (change 3: FS loop
`foreach(..., .errorhandling = "stop") %do%` -> sequential `for`, commits
`8360192`).

## Code state re-verified (2026-12-07)

- FS loops sequential: `R/rbioClass_svm.R:785` (base), `:1992` (v3):
  `for (i in 1:cross.k) nested_cvfs.list[[i]] <- nested_cvfs_func(i)`.
- CV-M loops still `foreach ... .errorhandling = "stop"`, serial and
  parallel: `:796/:800` (base), `:2003/:2007` (v3).
- Per-fold rRF-FS `tryCatch` fallback (all-features) inside
  `nested_cvfs_func`: `:691` (base), `:1898` (v3). Failure sources that
  escape it: the univariate-screen `stop()` ("No statistically significant
  features found"), limma/`uni_PreProc` errors, `zcore_minmax`, and the
  `dfm_randomized` test-fold subsetting.
- v2 precedent: `nested_cvfs.list`/`nestedcv_func` loops use
  `.errorhandling = "pass"` (`:1366/:1370`); `rbioClass_svm_cv` likewise
  (`:2463/:2465`).
- Downstream tolerance precedent: the assessment layer filters error
  entries out of `nested.cv.models` and requires >= 1 valid model
  (`R/rbioClass_svm_assessment.R:658-664`, check is
  `"simpleError" %in% class(...)`).

## Why the abort-at-fold-k fix (2026-12-02) is beneficial

1. **Fail-fast wall-clock.** Each outer fold runs `nTimes = 50` x
   `ntree = 1001` rRF-FS plus an inner tuning CV. A fold-k failure under the
   old `foreach` construct kept dispatching/running folds k+1..10 before the
   error surfaced (in the `%dopar%` path the condition is only raised at
   result-collection time), wasting up to ~(10-k)/10 of the FS-stage runtime.
2. **Correct error provenance.** The error now comes from the exact call
   site `nested_cvfs_func(k)` with the right fold number and a readable
   backtrace, instead of a foreach-wrapped condition. For D1-style
   incidents the `svm_nested_iter_<i>` `.GlobalEnv` objects and csv/txt
   artifacts now stop at the failing fold, so later-fold artifacts cannot be
   misattributed.
3. **Zero behavioral change on success.** `%do%` is itself sequential, so
   successful runs are control-flow-identical. Pure diagnostics fix, no
   regression surface (shipped without test changes).
4. **Unambiguous state.** The function either completes all folds or dies at
   a known fold; there is no partial-result question.

## Is continue-on-failure with proper error propagation possible?

**Yes** — but NOT by naively switching to `.errorhandling = "pass"`.
Evidence against the naive approach:

- A `try-error` entry is an atomic character with a class; the downstream
  aggregation does `nested.cv.list[[i]]$nested.cv.accuracy` (`:1376-1377`),
  and `$` on an atomic vector errors ("$ operator is invalid for atomic
  vectors"). v2's pass mode therefore swaps the fold error for a cryptic
  secondary error at aggregation time.
- `sd`/`sem` denominators hardcode `cross.k` (`:863`, `:875-883`) and
  `fs.count.cutoff` defaults to `cross.k` (`:495`, `:1686`); dropped folds
  silently change every statistical denominator and the consensus threshold.

A correct implementation requires an explicit fold-failure contract
(below). Mitigating fact: assessment consumers already tolerate error
entries in `nested.cv.models` (`rbioClass_svm_assessment.R:658-664`).

## Implementation plan (PROPOSED — not implemented)

### A. New argument

`on_fold_error = c("abort", "skip", "collect")` added to both signatures,
immediately before `verbose` (same insertion convention as `zscore`/
`minmax`), resolved with `match.arg()`. Default `"abort"` = today's
behavior -> backward compatible.

- `"abort"`: current immediate-abort semantics.
- `"skip"`: run all folds, record failures, return a partial result with
  errors reported (per-fold message, final `warning()`, object fields).
- `"collect"`: run all folds, then `stop()` with one aggregated message
  listing every fold error (batch diagnostics; full inventory, no silently
  degraded result). Optional sugar; can be deferred to keep the diff minimal.

### B. FS loop (base `:785`, v3 `:1992`)

Keep the sequential `for`. When mode != `"abort"`, wrap
`nested_cvfs_func(i)` in `tryCatch`; on error append
`list(fold = i, stage = "fs", condition = e)` to `fold_errors` and set
`nested_cvfs.list[[i]] <- NULL`. Covers the failure sources the inner rRF-FS
`tryCatch` does not (univariate-screen stop, limma, transform, subsetting).

### C. CV-M loops (`:796/:800`, `:2003/:2007`)

Recommended: replace `foreach` with the same explicit `for` + `tryCatch` in
the serial branch; in the `%dopar%` branch use `.errorhandling = "pass"`
plus a post-hoc filter `vapply(nested_cvm.list, inherits, what = "try-error")`
converting entries to `fold_errors` records. Document that in `"skip"` mode
the parallel path cannot truly fail fast (backend already dispatched the
tasks) — for `"collect"` that costs nothing versus today.

### D. Aggregation rework

`ok_idx <- which(completed)`; subset metric vectors and `nested.cv.list` to
`ok_idx` before the median/best-model logic; replace hardcoded `cross.k` in
the `sem` formulas with `length(ok_idx)`; clamp `fs.count.cutoff` to
`length(ok_idx)` with a warning when it exceeds it; guard `median()` and the
summaries against zero surviving folds.

### E. Hard-fail guard

All folds failed in `"skip"` mode -> `stop()` with the aggregated message
(100% failure = specification/data error, not a partial result). Optional:
warn when the failure rate >= 50% (systematic-issue signal).

### F. Output object

Add `fold_errors` (list; `NULL` when empty) and `n_folds_completed` to the
returned `rbiosvm_nestedcv` object (`:911-941`). Extend
`print.rbiosvm_nestedcv` (`:2153`) to state "N of K folds completed; folds
X, Y failed" when `fold_errors` is non-NULL. This is the "properly
propagated and reported" contract: machine-readable in the object, visible
in the printout, plus a final `warning()`.

### G. Documentation

Roxygen `@param on_fold_error` + `@details` on both functions: metrics are
computed over surviving folds only; `sd`/`sem` reflect fewer folds; the
parallel `"skip"` path still runs all folds. `devtools::document()`
(roxygen2 >= 8.1.1), bump `DESCRIPTION` Version. `legacy.R` and v2 untouched
(frozen / out of scope, consistent with the 2026-12-02 session).

### H. Tests

`tests/testthat/test-rbioClass_svm_ncv_fs_fold_error.R`, guarded with
`withr::local_dir(withr::local_tempdir())` (rRF-FS writes CWD artifacts).
Deterministic single-fold failure via a rank-engineered setup where one
fold's screen returns nothing (the pre-D1 D1 mode) or a class-absent fold
fixture. Four blocks:

1. `"abort"` stops at the failing fold.
2. `"skip"` returns an object with `fold_errors` length 1,
   `n_folds_completed = cross.k - 1`, metrics length `cross.k - 1`.
3. `"collect"` stops with an aggregated message naming the fold.
4. All-folds-fail in `"skip"` stops.

Effort estimate: ~120-180 lines across the two functions (loop wrapping,
aggregation guards, output fields, print method), one test file, roxygen
regeneration, version bump.

## Performance and trade-offs

- **Single successful run: no change.** The FS loop was already serial;
  per-fold cost dominates (RF/SVM fitting). Both the abort fix and this
  proposal are performance-neutral on the happy path.
- **Batch/screening throughput is the win.** In grid or multi-dataset runs,
  one pathological fold currently invalidates the whole run; `"skip"`
  recovers the remaining folds (expected recovered work per failure
  ~(cross.k - k)/cross.k of the run). `"collect"` under `%dopar%` is
  strictly better than today's `%dopar%` + `"stop"`, which already pays for
  all dispatched tasks before erroring.
- **Trade-offs:**
  1. Statistical honesty: summaries over fewer folds have inflated variance;
     the `sem` fix + print/warning reporting are mandatory or results are
     silently over-confident.
  2. Masking: persistent per-fold failures can hide systematic data issues;
     mitigated by the all-fail guard and failure-rate warning.
  3. Serial/parallel asymmetry: true fail-fast is impossible in `%dopar%`;
     must be documented.
  4. Artifact side effects: failed folds leave partial `svm_nested_iter_<i>`
     `.GlobalEnv` objects and csv/txt artifacts; document or clean them.
  5. API surface: one new argument x 2 functions, plus eventual
     v2/legacy consistency expectations (scope-creep risk).
- **Recommendation:** default `"abort"` (zero behavior change); expose
  `"skip"` for batch use; treat `"collect"` as optional second-iteration
  sugar. Do NOT adopt bare `.errorhandling = "pass"` (v2-style) — the
  downstream `$`-access flaw makes it unsafe as-is.

## Verification done this session

- Source inspection only: loop sites, `tryCatch` fallbacks, aggregation
  denominators, `print` method, assessment tolerance filter, v2 pass-mode
  precedent. No install, no test run (no code changed).