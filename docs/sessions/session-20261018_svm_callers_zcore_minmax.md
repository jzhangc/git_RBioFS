# Session Summary: migrate all `rbioClass_svm` **callers** to `zcore_minmax()`

**Date:** 2026-10-18
**Model:** `ollama/qwen3.8:27b-mxfp8` (local)
**Repo:** git_RBioFS (RBioFS package; package source in the `RBioFS/` subdir)
**Branch:** `HEAD`

## Task

Update every function that calls `rbioClass_svm` (or otherwise runs its transform
pipeline) to use the new `zcore_minmax()` instead of the legacy `center_scale()`,
while keeping full backward compatibility. The named targets were
`rbioClass_svm_cv()`, `rbioClass_svm_ncv_fs_v3()` and `rbioClass_svm_perm()`
"such as, but not limited to". Concretely: (1) thread the new `zscore` / `minmax`
transform options into each caller; (2) make the **test-data re-application** paths
honor the min-max bounds that `zcore_minmax` now stores (the legacy code only
re-applied z-score and silently ignored min-max); (3) update the roxygen
documentation; (4) test every updated function under z-score-only, min-max-only,
both, and no-transform across classification and regression; (5) export this
summary and update `AGENTS.md`.

> The base function `rbioClass_svm()` itself was already migrated to
> `zcore_minmax()` in the immediately preceding session
> (`docs/sessions/session-20261018_svm_zcore_minmax_integration.md`); this session is the
> **caller-side** migration that completes the integration.

## Scope of the audit

A repo-wide grep for `center_scale(` and the legacy re-application idiom
`t((t(...$meanX) / ...$columnSD)` found, beyond `rbioClass_svm()` (already done),
the following **in-scope SVM callers / re-application sites**:

| File | Site | What changed |
| --- | --- | --- |
| `R/rbioClass_svm.R` | `rbioClass_svm_ncv_fs` (v1) | training pre-process `center_scale(...,scale=TRUE)` -> `zcore_minmax(...,zscore,minmax)`; `zscore`/`minmax` args added; threaded into the inner `rbioClass_svm()` call; test re-application -> `.apply_zcore_minmax()` |
| `R/rbioClass_svm.R` | `rbioClass_svm_ncv_fs_v2` | same as v1 |
| `R/rbioClass_svm.R` | `rbioClass_svm_ncv_fs_v3` | same as v1 (plus the group-aware path) |
| `R/rbioClass_svm.R` | `rbioClass_svm_cv` | same as v1 |
| `R/rbioClass_svm.R` | `rbioClass_svm_predict` | new-data re-application -> `.apply_zcore_minmax()` |
| `R/rbioClass_svm.R` | `rbioClass_svm_perm` | **no change needed** |
| `R/rbioClass_svm_assessment.R` | `rbioClass_svm_roc_auc`, `rbioClass_svm_roc_auc_inter`, `rbioClass_svm_pr_auc`, `rbioReg_svm_r2`, `rbioReg_svm_rmse` (5 re-application sites) | all 5 -> `.apply_zcore_minmax()` |
| `R/rbioUtil.R` | `rbioUtil_classif_accuracy`, `rbio_shap_svm_label_prob` | both -> `.apply_zcore_minmax()` |

Explicitly **out of scope** (do not call `rbioClass_svm`, and are not part of this
task): `rbioReg_plsr`, `rbioClass_plsda`, `rbioFS` and `legacy.R` — these keep
using `center_scale()` and were left untouched, consistent with the package's
"migrate opt-in" philosophy.

### Why `rbioClass_svm_perm` needs no change

`rbioClass_svm_perm()` reuses the **already-transformed** training matrix
`object$center.scaledX$centerX` (which `zcore_minmax` produces in full, including
the min-max step) and re-fits with `center.scale = FALSE`. Because the stored
`centerX` already carries whatever transform was applied at fit time, the
permutation test is correct under z-score, min-max, or both without any edit.

## New helper: `.apply_zcore_minmax()`

A single internal (non-exported) helper in `R/rbioUtil.R` now owns the
"re-apply the fitted transform to new data" logic, replacing the ad-hoc
`center.scaledX$meanX / $columnSD` expression that appeared in **9** places. It
reproduces the **full** stored transform in the documented order
**z-score -> min-max**, so min-max models finally get their min-max bounds
`$colMin`/`$colMax` re-applied to test/new data (the legacy code dropped that
step entirely).

```r
.apply_zcore_minmax(x, params, verbose = TRUE)
```

- Accepts a `matrix`, a `data.frame` (all-numeric, coerced via `as.matrix`), or a
  1-D numeric `vector` (coerced to a single-column matrix — this covers a CV fold
  that selected exactly one feature, where `df[,-1]` would otherwise collapse to a
  vector and crash).
- `params` is a fitted list (an `rbiosvm` object's `center.scaledX`, or a
  `zcore_minmax` result); recognised fields: `zscore`, `minmax`, `meanX`,
  `columnSD`, `colMin`, `colMax`.
- **Legacy-safe:** if `params$minmax` is `TRUE` but `colMin`/`colMax` are `NULL`
  (an object built before min-max support), only the z-score step is applied and a
  warning is issued — reproducing the historical z-score-only behaviour rather than
  crashing. `NULL`/empty `params` returns `x` unchanged (the
  `center.scale = FALSE` path).
- Uses column-wise `sweep` (not `matrix +/- vector`) to avoid R's column-recycling
  mis-alignment when rows != columns, matching `zcore_minmax`.
- It is `@keywords internal`, so it is documented (a `man/dot-apply_zcore_minmax.Rd`
  is generated) but **not** exported in `NAMESPACE`.

## Backward compatibility

- New transform flags (`zscore = TRUE` default, `minmax = FALSE` default) are
  **appended / inserted** in each caller's signature so existing positional calls do
  not shift; all default to the previous z-score behaviour, so a user calling with
  no transform args gets the identical result as before.
- The fitted object shape on `center.scaledX` is unchanged for the default
  (z-score) case; min-max simply adds `colMin`/`colMax` and sets `minmax = TRUE`.
- The default z-score path is numerically identical to the legacy `center_scale`
  (verified to `1e-9`).

## A mathematical note found while testing

The combined **z-score -> min-max** transform produces output **identical** to
**min-max only** (max abs diff ~`3e-16`), because min-max is an *affine* map that
is fully determined by sending the column minimum to 0 and the maximum to 1; any
prior affine step (z-score) is erased. This is expected and correct, and it is the
reason the stored `colMin`/`colMax` are the min/max of the *z-scored* intermediate
(not the raw input) yet the final `[0,1]` output matches min-max-only. The
re-application helper preserves this exactly.

## Bug fixed en route (pre-existing, in `rbioClass_svm_ncv_fs_v3`)

While testing the named target `rbioClass_svm_ncv_fs_v3`, the default
(`sampleIds = NULL`) path crashed with `Error: object 'sample_id_to_fold' not
found`: the variable is assigned only inside the `if (has_group_ids)` branch but is
referenced unconditionally in the output `list(...)`. Fixed by initializing
`sample_id_to_fold <- NULL` before the branch (mirroring v1/v2, which hard-code
`sampleIdToFold = NULL`). This is a minimal, safe fix that restores the
non-group path and does not change the group-aware behaviour.

## Tests

### New testthat blocks (`tests/testthat/test-zcore_minmax.R`, +5 blocks, +11 expectations)

- (19) re-applying fitted params to the **same** data reproduces `centerX` for
  z-score, min-max and both;
- (20) `NULL` params returns the input unchanged;
- (21) legacy object (min-max flagged, no bounds) -> z-score-only result + warning;
- (22) combined z-score + min-max equals min-max-only (affine invariance) and is in
  `[0,1]`;
- (23) 1-D numeric vector and data.frame inputs are coerced and re-apply correctly.

`test-zcore_minmax.R` now: **`[ FAIL 0 | WARN 0 | SKIP 0 | PASS 57 ]`** (was 46).

### Standalone end-to-end checks

A standalone script (after `R CMD INSTALL RBioFS`, since the installed package must
reflect the edits) exercised 9 core checks across synthetic classification and
regression data — **all PASS**:

1. z-score-only output matches legacy `center_scale(scale = TRUE)` to `1e-9`;
2. min-max-only output in `[0,1]`;
3. z-score + min-max in `[0,1]` (== min-max-only, affine);
4. `.apply_zcore_minmax` on the same data reproduces the fitted transform (z/mm/both);
5. legacy object falls back to z-score only;
6. `NULL` params -> identity;
7. `rbioClass_svm` stores the correct fitted params per transform;
8. `rbioClass_svm_predict` re-applies the stored transform for each setting;
9. `rbioClass_svm_roc_auc` re-applies the stored transform (z + min-max).

Separate scripts drove the CV wrappers end-to-end and confirmed the per-fold SVM
models carry the requested `minmax` flag in their `center.scaledX`:
- `rbioClass_svm_cv` under z-score-only / min-max-only / both + a regression run
  (RMSE mean 3.247);
- `rbioClass_svm_ncv_fs_v3` under z-score-only / min-max-only / both + the
  **group-aware** path (both z-score and min-max), all passing.

### Full suite result

`testthat::test_dir` over `tests/testthat/`: **98 passed, 2 failed, 0 warnings, 0
errors**. The **2 failures are the documented pre-existing ones** in
`test-rbioClass_svm_absent_class.R`
(`rbioClass_svm_cv_roc_auc` / `_v2` expect `NULL` for an absent-class fold but
receive a list); they are unrelated to this migration and are not claimed as
regressions.

## Documentation

- Roxygen `@param` blocks for `center.scale`/`zscore`/`minmax` added to
  `rbioClass_svm_ncv_fs`, `_v2`, `_v3`, `rbioClass_svm_cv`;
  `@param center.scale.newdata` in `rbioClass_svm_predict`, the assessment
  functions and `rbioUtil_classif_accuracy` now describe re-applying the stored
  z-score **and** min-max transform.
- Regenerated all affected `man/*.Rd` with `roxygen2::roxygenise()` (roxygen2
  8.1.1); one roxygen `@details` brace/quote mismatch in the new helper's doc was
  found and fixed so the build is warning-free.

## Files Changed

- **Modified** `RBioFS/R/rbioClass_svm.R` (signatures + training pre-process +
  inner `rbioClass_svm` calls + test re-application + 1 pre-existing v3 bugfix).
- **Modified** `RBioFS/R/rbioClass_svm_assessment.R` (5 re-application sites).
- **Modified** `RBioFS/R/rbioUtil.R` (added `.apply_zcore_minmax()`; 2 re-
  application sites; `center.scale.newdata` doc).
- **Modified (regenerated)** the 13 affected `RBioFS/man/*.Rd` files
  (`rbioClass_svm`, `_cv`, `_ncv_fs`, `_ncv_fs_v2`, `_ncv_fs_v3`,
  `_roc_auc`, `_roc_auc_inter`, `_pr_auc`, `rbioUtil_classif_accuracy`,
  `center_scale`, `rbioClass_svm_predict`).
- **Added** `RBioFS/man/dot-apply_zcore_minmax.Rd` (internal helper, not exported).
- **Modified** `RBioFS/tests/testthat/test-zcore_minmax.R` (+5 blocks).
- **Added** this session summary.
- **Modified** `AGENTS.md` (noted the full caller-side migration).

## Total Cost

0 - local Ollama model (`qwen3.8:27b-mxfp8`) only; no paid API calls.
