# Session Summary: `zcore_minmax()` — faster drop-in replacement for `center_scale()`

**Date:** 2026-10-18
**Model:** `ollama/qwen3.8:27b-mxfp8` (local)
**Repo:** git_RBioFS (RBioFS package; package source in the `RBioFS/` subdir)
**Branch:** `HEAD`

## Task

Create a drop-in, faster replacement for `center_scale()` (in `R/fileprocessing.R`,
lines 107-148), named `zcore_minmax()`, saved to `R/rbioUtil.R`, with:
(1) more efficient / faster; (2) handle both matrix and data.frame input and return the
same list form for compatibility; (3) expose the scaling parameters (mean, SD) so they can
be re-applied to new data; (4) support both Min-Max and Z-score scaling, with the `scale`
argument replaced by `zscore = TRUE/FALSE` and `minmax = TRUE/FALSE`; (5) transform order
z-score first, then min-max second; (6) error handling for invalid inputs (non-numeric data,
missing values); (7) thorough roxygen2 documentation with examples; (8) document the
z-score -> min-max order and its rationale; (9) thorough tests for various input types and
edge cases; (10) export a session summary under `/docs` and update `AGENTS.md`.

## Implementation

### `R/rbioUtil.R` — `zcore_minmax()` and `print.zcore_minmax()`

```r
zcore_minmax(x, zscore = TRUE, minmax = FALSE, na.rm = TRUE, verbose = TRUE)
```

- **Faster / more efficient.** Built entirely on compiled `\pkg{matrixStats}` primitives
  (`colMeans2`, `colSds`, `colMins`, `colMaxs`) plus `base::sweep`, replacing the legacy
  `base::scale()` + double `t()` transpose idiom. Column-wise `sweep` is used (not
  `matrix +/- vector`) to avoid R's column-wise recycling, which would silently mis-align a
  length-`p` vector against an `n x p` matrix when `n != p`.
- **Input types.** Accepts `matrix`, `data.frame` (all columns required to be numeric, then
  `as.matrix`), and a 1-D numeric `vector` (treated as a single feature column). Rejects
  non-numeric data, empty inputs, and non-matrix/data.frame/vector objects (e.g. a closure).
- **Return list** (S3 class `"zcore_minmax"`): `centerX`, `zscore`, `meanX`, `columnSD`,
  `minmax`, `colMin`, `colMax`, `n.na`. The core shape (`centerX`, `meanX`, `columnSD`)
  matches the legacy `center_scale` output so callers that read `res$centerX` /
  `res$meanX` / `res$columnSD` stay compatible.
- **Re-applying the transform.** The returned object carries the fitted parameters; the
  documented pattern reproduces the exact transform on new data:
  ```r
  z <- sweep(sweep(new, 2, res$meanX, "-"), 2, res$columnSD, "/")
  if (res$minmax)
    z <- sweep(sweep(z, 2, res$colMin, "-"), 2, (res$colMax - res$colMin), "/")
  ```
- **Transform order (z-score first, then min-max).** Both transforms, when requested, are
  always applied z-score -> min-max. Rationale (documented in the roxygen `@details`):
  min-max yields `[0, 1]` only when it is the **last** step (applying z-score afterward
  reintroduces negative/unbounded values and destroys the `[0, 1]` guarantee); z-scoring
  first puts every feature on a common statistical footing (mean 0, variance 1) before the
  bounds are computed, so features of different raw scales contribute comparably to the
  `[0, 1]` stretch. The two orders are not commutative; this order is the only one that
  preserves min-max's defining property while still standardizing first. It matches the
  assumption of the distance/regularization models in this package (SVM, PLS-DA).
- **Error handling / warnings.** Errors on: non-logical or multi-element `zscore` /
  `minmax` / `na.rm` / `verbose`; both `zscore = FALSE` and `minmax = FALSE`; non-numeric
  data (matrix / data.frame / vector); empty input; non-matrix/data.frame/vector object.
  Warnings on: (near) zero column SD (z-score path), (near) zero column range (min-max
  path), and the presence of missing values (with `na.rm = TRUE`). With `na.rm = FALSE` a
  missing value raises an error.
- **`print.zcore_minmax()`** reports the matrix dimension, the `zscore`/`minmax` flags,
  the applied order, the missing-value count, and the fitted parameters; returns its
  argument invisibly.

### `R/fileprocessing.R` — `center_scale()` left unchanged

The legacy function is untouched (it remains the package's public API and is used by
`rbioClass_svm`, `rbioReg_plsr`, `rbioClass_plsda`, `rbioFS`, and `legacy.R`).
`zcore_minmax()` is a drop-in *addition*, not a replacement: callers can migrate to it
opt-in without a breaking change.

### `man/` and `NAMESPACE`

Regenerated with `roxygen2::roxygenise()` (roxygen2 8.1.1):
- Added `man/zcore_minmax.Rd` (covers both `zcore_minmax` and `print.zcore_minmax` via
  `@rdname`).
- `NAMESPACE` now has `export(zcore_minmax)` and `S3method(print,zcore_minmax)`, plus
  `colMins` / `colMaxs` added to the `importFrom(matrixStats, ...)` block.
- `Config/roxygen2/version` auto-bumped `8.1.0` -> `8.1.1` (matches the installed
  roxygen2 8.1.1).
- A `man/zcore_minmax.Rd` warning about `unknown macro '\pm'` (from the phrase
  `matrix \pm vector`) was fixed by rewording to `matrix - vector` / `matrix / vector` in
  the roxygen source; the final build is warning-free.

## Tests

### `tests/testthat/test-zcore_minmax.R` (18 test_that blocks, 46 expectations)

Covers: z-score only (drop-in parity with `center_scale(scale = TRUE)`); data.frame input;
numeric vector (single feature); min-max only; the combined z-score-then-min-max order
(including a check that the stored `colMin`/`colMax` are min/max of the **z-scored**
intermediate, not the raw input, proving z-score ran first); re-applying fitted params
reproduces `centerX`; legacy-equivalence of z-score-only; non-numeric column error;
`NA` with `na.rm = FALSE` error and `na.rm = TRUE` warning + `n.na` count; both-flags-FALSE
error; (near) zero-SD warning; (near) zero-range warning; non-vector (closure) input error;
empty input error; column-name preservation; default feature names for unnamed matrices; and
the `print` method.

A few early expectations failed because `colMeans`/`apply` return **named** vectors while
the `rep(0, n)` targets were unnamed — a test-authoring artifact, not a function defect.
They were fixed by wrapping the computed side in `unname(...)`. A `list(1,2,3)` expectation
was corrected: R treats a list as a (non-numeric) vector, so it correctly hits the vector
branch ("input vector must be numeric"); a closure was added to exercise the final `else`
branch ("must be a matrix, data.frame or numeric vector").

## Results

- `R CMD INSTALL --no-multiarch --no-docs RBioFS` -> **DONE**, no warnings/errors.
- `zcore_minmax` test file: **`[ FAIL 0 | WARN 0 | SKIP 0 | PASS 46 ]`**.
- Standalone equivalence check: `zcore_minmax(x, zscore = TRUE, minmax = FALSE)$centerX`
  matches the legacy `center_scale(x, scale = TRUE)$centerX` to `tolerance = 1e-10`.
- `roxygen2::roxygenise()` runs clean (no `@inheritParams` / unknown-macro warnings).

### Known pre-existing failures (NOT caused by this change)

Two failures remain in `tests/testthat/test-rbioClass_svm_absent_class.R`
(`rbioClass_svm_cv_roc_auc_v2` and `rbioClass_svm_cv_roc_auc` expect `NULL` for an
absent-class fold but receive a list). These test a different code path in
`R/rbioClass_svm_assessment.R` that was **not touched in this session** and is unrelated to
`zcore_minmax`. They are reported here for honesty; per the repo's "state gaps explicitly"
rule, no claim of "all tests pass" is made.

## Files Changed

- **Added** `RBioFS/R/rbioUtil.R` (appended `zcore_minmax()` + `print.zcore_minmax()`).
- **Added** `RBioFS/tests/testthat/test-zcore_minmax.R`.
- **Added** `RBioFS/man/zcore_minmax.Rd` (roxygen2-generated).
- **Modified** `RBioFS/NAMESPACE` (roxygen2: `export`, `S3method`, `colMins`/`colMaxs`).
- **Modified** `RBioFS/DESCRIPTION` (roxygen2 auto-bumped `Config/roxygen2/version`
  `8.1.0` -> `8.1.1`).
- **Modified (pre-existing, untouched by this session)** `RBioFS/R/fileprocessing.R` and
  `RBioFS/man/center_scale.Rd` (working-tree typo/wording edits predating this work;
  `center_scale()` logic is unchanged).
- **Added** this session summary; **Modified** `AGENTS.md`.

## Total Cost

0 - local Ollama model (`qwen3.8:27b-mxfp8`) only; no paid API calls.
