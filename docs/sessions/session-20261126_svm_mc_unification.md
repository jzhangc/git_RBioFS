# Session Summary: Unify `rbioClass_svm()` on `svm_mc()`/`tune_mc()` (leakage-proof CV in serial mode)

**Date:** 2026-11-26
**Model:** `Qwen3.8-27B-mxfp8` (omlx)
**Repo (target):** git_RBioFS, branch `nightly` (`/Users/jingzhang/Documents/git_repo/git_RBioFS`)
**Dependency (read-only this session):** `e1071mc` fork, installed at `/Library/Frameworks/R.framework/Versions/4.6/Resources/library/e1071mc`

## Recap of Key Actions

**Task:** Replace every `svm()`/`tune()` model-fitting call in `rbioClass_svm()` (and, by delegation, its related functions) with `e1071mc::svm_mc()`/`e1071mc::tune_mc()`, so that the leakage-proof (stratified / group-aware) cross-validation and tuning is valid **even when `n_cores = 1` or `NULL`** (no parallelization).

- Deparsed the installed `e1071mc` objects (`tune`, `tune_mc`, `svm.default`, `svm_mc.default`, `.svm_mc_assign_folds`, `.svm_mc_cross_validate`, `.svm_mc_resolve_cores`) to establish ground truth on how the serial vs. multi-core paths build folds.
- Confirmed the **only** `svm()`/`tune()` model-fitting call sites in the whole package are in `RBioFS/R/rbioClass_svm.R` (the tuning call and the final-model call). Every related function (`ncv_fs` v1/v2/v3, `cv`, `perm`, `legacy`) delegates to `rbioClass_svm()`.
- Collapsed the two `if (n_cores > 1) {...} else {...}` branches into single `tune_mc()` / `svm_mc()` calls.
- Dropped the now-unused `tune` from `@importFrom e1071mc` and regenerated `NAMESPACE` + `man/` via `roxygen2::roxygenise()`.
- Added a targeted parity test (`2.4(e)`) and ran the full testthat suite.

**No `e1071mc` source was modified** (it is a read-only dependency this session). The change is entirely within RBioFS.

## Total Cost

Local model only; no paid API calls.

## Key Findings (verified, file:line / deparse)

1. **The inner *tuning* CV is already leakage-proof in serial mode.** Both `e1071mc::tune()` (serial) and `e1071mc::tune_mc()` build their `cross`-sampling folds with the **same** helper `.svm_mc_assign_folds(n, k, y, sampleIds, stratify, regression, seed)`. So `stratify`/`sampleIds` are honoured whether or not parallelization is used. Replacing `tune()` → `tune_mc()` is functionally a no-op for the folds; it only adds the `n_cores`/`set.seed` plumbing.
   - `tune_mc` deparse: `if (n_cores <= 1L) return(tune(METHOD, ...))` — the serial fast path.
   - `tune` deparse: `fold_id <- .svm_mc_assign_folds(n, tunecontrol$cross, y = train.y, sampleIds = tunecontrol$sampleIds, stratify = tunecontrol$stratify, regression = ...)`.

2. **The *final model's* internal CV (`svm.cross.k > 0`) is the one real gap.**
   - Serial `svm.default()` has **no** `stratify`/`sampleIds` formals; they fall into `...` and are dropped. Its internal CV runs entirely in the libsvm C code (`.C(R_svmtrain, ...)`), which uses **contiguous** folds.
   - `svm_mc.default()` deparse: `if (cross <= 0L || n_cores <= 1L) { ... do.call(svm.default, ...) }` — i.e. at `n_cores <= 1` it also routes through the C-code contiguous CV. **So switching `svm()` → `svm_mc()` does NOT make the serial final-model internal CV leakage-proof.**
   - Only `svm_mc()` with `n_cores > 1` uses the R-level `.svm_mc_cross_validate()`, which *does* honour `stratify`/`sampleIds`.
   - **Mitigation already in place:** every nested CV wrapper (`ncv_fs` v1/v2/v3, `cv`) calls `rbioClass_svm(..., svm.cross.k = 0)`, so the final-model internal CV is never used on the leakage-critical paths. The gap only affects a *standalone* `rbioClass_svm()` call with `svm.cross.k > 0` at `n_cores <= 1`.

3. **`n_cores = NULL` is a trap.** RBioFS coerces `NULL → 1` (serial) *before* the model call. But `svm_mc`/`tune_mc` call `.svm_mc_resolve_cores(NULL)`, which returns `detectCores() - 1` (i.e. **parallel**). The `NULL → 1` coercion in `rbioClass_svm()` was therefore **kept** so `n_cores = NULL` stays serial.

4. **Return-value compatibility is preserved.** `tune_mc` returns class `c("tune_mc","tune")`; `svm_mc` returns `c("svm_multicore","svm")`. The fields RBioFS reads (`$best.parameters`, `$coef.0`, `$cost`, `$gamma`) are identical, and `predict.svm_multicore` exists so `predict()` dispatches correctly. The model now also carries an `$n_cores` field (set by `svm_mc`), which the new test asserts.

## What Was Changed (diff summary)

- `RBioFS/R/rbioClass_svm.R`
  - Tuning block: removed the `if (n_cores > 1) { tune_mc(...) } else { tune(...) }` branch; now a single `tune_mc(svm, ..., n_cores = n_cores)` call.
  - Final-model block: removed the `if (n_cores > 1) { svm_mc(...) } else { svm(...) }` branch; now a single `svm_mc(x = X, ..., n_cores = n_cores, stratify = ..., sampleIds = ...)` call.
  - `@importFrom e1071mc svm svm_mc tune_mc tune.control` (dropped `tune`).
  - Roxygen `@details`: rewrote the `n_cores` paragraph and the "Note on the final model's internal cross-validation" paragraph to describe the unified `svm_mc`/`tune_mc` path and the serial final-model internal-CV limitation.
- `RBioFS/NAMESPACE` — regenerated; `importFrom(e1071mc, svm, svm_mc, tune.control, tune_mc)` (no `tune`).
- `RBioFS/man/rbioClass_svm.Rd` — regenerated.
- `RBioFS/tests/testthat/test-rbioClass_svm_nonleakage_cv.R` — added test `2.4(e)`: `n_cores = NULL` (→1) vs explicit `n_cores = 1` give identical tuned `cost`/`gamma`, and the model carries `$n_cores == 1` (proof it was fit via `svm_mc`).

## Verification

- `R CMD INSTALL RBioFS/` — clean.
- Targeted file `test-rbioClass_svm_nonleakage_cv.R`: **`[ FAIL 0 | WARN 0 | SKIP 0 | PASS 17 ]`** (5 tests, incl. new `2.4(e)`).
- Full suite `Rscript RBioFS/tests/testthat.R`: **`[ FAIL 0 | WARN 11 | SKIP 0 | PASS 156 ]`**. The 11 warnings are the expected by-design warnings (sampleIds inner-CV notice, `stratify` with `tune.method = "fix"`, unique-IDs-below-folds), not regressions.

---

# DEBUGGING PROMPT (if this change misbehaves, check in this order)

> This section is written to be handed to a debugger. Each item is a concrete check with the expected outcome.

**Symptom A — `n_cores = NULL` suddenly runs in parallel / results change vs. before.**
1. Confirm `rbioClass_svm()` still has the coercion `if (is.null(n_cores)) n_cores <- 1` *before* the `tune_mc`/`svm_mc` calls. If it was removed, `NULL` reaches `.svm_mc_resolve_cores(NULL)` → `detectCores() - 1` (parallel). Restore the coercion.
2. Run test `2.4(e)`; it must show `m_null$n_cores == 1` and `m_null$cost == m_one$cost`.

**Symptom B — serial (`n_cores = 1`) and parallel (`n_cores > 1`) give different tuned `cost`/`gamma` for a fixed seed.**
1. This should NOT happen for the *tuning* CV: both paths use `.svm_mc_assign_folds()`. Verify the seed is set identically before each call (test `2.4(d)`/`2.4(e)` set `set.seed()` immediately before each `do.call`).
2. If they differ, deparse the *installed* `e1071mc::tune` and `e1071mc::tune_mc` and confirm both call `.svm_mc_assign_folds` (not a `cut()`-based split). A regression in the fork (e.g. `tune()` reverted to `cut(1:n, breaks = k)`) would break serial/parallel parity.
3. Remember `mclapply(mc.set.seed = TRUE)` reseeds per worker; parity is guaranteed only because the *parent* draws `perm.ind <- sample(n)` once before the `mclapply`. If the fork moved the `sample(n)` inside the worker, parity breaks.

**Symptom C — `stratify`/`sampleIds` appear ignored (single-class folds, group rows split) in the *inner tuning* CV.**
1. Confirm the `tunecontrol = tune.control(..., stratify = isTRUE(stratify), sampleIds = sampleIds)` is actually passed to `tune_mc` (it is, in the unified call).
2. Confirm the installed `e1071mc::tune.control` has the `stratify`/`sampleIds` fields (deparse it). If the installed fork is an older version without these fields, the flags are silently dropped. Check `packageVersion("e1071mc")` and `Remotes: jzhangc/e1071mc` in `RBioFS/DESCRIPTION`.
3. Directly probe the fold builder: `e1071mc:::.svm_mc_assign_folds(n, k, y = y, sampleIds = sids, stratify = TRUE, regression = FALSE, seed = 1)` and assert no group is split (mirrors test `2.4(b)`).

**Symptom D — the *final model's* internal CV (`svm.cross.k > 0`) is not stratified at `n_cores = 1`.**
1. This is **expected** (documented limitation, Option C). At `n_cores <= 1`, `svm_mc.default` routes the internal CV through the libsvm C code (contiguous folds). It is only leakage-proof at `n_cores > 1`.
2. Confirm the nested wrappers are unaffected: they all pass `svm.cross.k = 0` (grep `svm.cross.k = 0` in `rbioClass_svm.R`). If a wrapper started passing `svm.cross.k > 0` at `n_cores = 1`, its internal-CV diagnostic would be non-leakage — but the fitted model and the outer/inner CV are still correct.
3. If a leakage-proof *final-model* internal CV at `n_cores = 1` is required, see **Follow-ups** (Option A or B).

**Symptom E — `predict()` / assessment functions error on the new model object.**
1. The model class is `c("rbiosvm", "svm")` (set by `rbioClass_svm`), overriding `svm_mc`'s `c("svm_multicore", "svm")`. `predict.svm` still dispatches. If an assessment path calls `e1071mc:::predict.svm` directly (see `rbioUtil.R:632`, `rbioClass_svm_assessment.R:1814/1962/1966`), confirm it still works on the `rbiosvm` object (it does — those are unchanged).
2. If a new error mentions a missing field, check that `svm_mc`'s return still exposes the fields RBioFS reads (`$best.parameters`, `$coef.0`). A fork change to the `tune_mc` return `structure(list(...))` would surface here.

**General regression gate (run after any related edit):**
```
cd RBioFS/tests && Rscript testthat.R
```
Expect `[ FAIL 0 | ... | PASS 156 ]` (or higher as tests are added). Do **not** claim "all tests pass" without stating which paths are covered — the suite is still narrow (PR-AUC, non-leakage CV, zcore_minmax, CV-transform, uni.log2trans).

## Follow-ups (not done this session)

- **Option A — patch the `e1071mc` fork** to make the *final model's* internal CV leakage-proof at `n_cores = 1`: change `svm_mc.default`'s guard from `if (cross <= 0L || n_cores <= 1L)` to `if (cross <= 0L)` so the R-level `.svm_mc_cross_validate()` runs in serial. Trade-off: serial internal CV becomes slower (R-level per-fold `svm.default` + `predict` instead of one C call). Requires editing + reinstalling the fork and bumping its version.
- **Option B — handle it inside RBioFS:** when `n_cores <= 1` and `svm.cross.k > 0`, fit the final model with `cross = 0`, then call `e1071mc:::.svm_mc_cross_validate(...)` directly to compute the stratified/group-aware diagnostics and attach them. Self-contained but reaches into an internal (`:::`) helper.
- **Wire `set.seed` through `tune_mc`:** `tune_mc` has a `set.seed` argument that `rbioClass_svm` does not currently use; the tuning CV relies on the caller's global seed. Optional reproducibility enhancement.

## Conversation Turns

**2** user turns: (1) the assessment + plan request (Plan mode); (2) "implement the plan and export a session summary to /docs, which should also serve as a prompt for debugging."


## additional notes
Option B vs Option C:

The short version: Option C leaves a silent correctness gap in one place; Option B closes it without touching the dependency.
With C (what's implemented), the final model's internal CV (svm.cross.k > 0, which is the default: 10) at n_cores <= 1 runs in the libsvm C code with contiguous folds. Concretely, B buys you three things C doesn't:
1. Unbiased diagnostics on imbalanced or clustered data. A standalone rbioClass_svm() call (default svm.cross.k = 10, n_cores = 1) currently reports accuracies/tot.accuracy (or MSE) from contiguous, unstratified folds. On imbalanced data those folds can be single-class or poorly balanced, and with sampleIds data groups can be split across folds — so the reported number is optimistically biased, i.e. leaky. B computes it with the same .svm_mc_assign_folds() stratified/group-aware folds, so the number is a valid leakage-free estimate.
2. n_cores-independent reproducibility. Under C, the same model on the same data reports different internal-CV numbers depending on hardware: contiguous folds at n_cores = 1, stratified/group-aware at n_cores > 1. A user debugging on a single-core machine gets different tot.accuracy than the same user on a 16-core one. B makes the reported diagnostic identical across core counts.
3. No silently ignored flags. Under C, sampleIds + svm.cross.k > 0 + n_cores = 1 quietly drops the group-awareness for that CV. B makes the flags honoured in every mode — consistent with the guarantee we just established for the tuning CV.
The costs of B (why I recommended C): it's slower in serial (R-level per-fold svm.default + predict instead of one C call), it reaches into a non-exported helper (e1071mc:::.svm_mc_cross_validate), and it duplicates a bit of the field-assembly logic (accuracies, tot.MSE, scorrcoeff).
When C is enough — which is why it was the right minimal call: the nested wrappers (the actual research workflow) all pass svm.cross.k = 0, so the leaky surface never executes there, and the tuning CV — the thing that drives parameter selection and feature selection — was already leakage-proof in serial. B only matters if standalone calls with svm.cross.k > 0 on imbalanced/grouped data at n_cores = 1 are a real use case for you.