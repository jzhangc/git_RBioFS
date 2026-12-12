# Session Summary: Indentation & typo assessment round 2 — rest of `rbioClass_svm.R` + full `rbioUtil.R`

**Date:** 2026-11-25
**Model:** `llamacpp/Qwen3.8-27B-opencode-Q8_0` (local)
**Repo (target):** git_RBioFS, branch `nightly` (`/Users/jingzhang/Documents/git_repo/git_RBioFS`), package source in `RBioFS/`
**Predecessor session:** `session-20261124_indent_typo_assessment.md`, which audited only the lines *added* by commits `4688aa7` and `38c88f5`. This session covers the **rest** of `RBioFS/R/rbioClass_svm.R` (the whole file, 2781 lines) and the **entire** `RBioFS/R/rbioUtil.R` (1153 lines), plus roxygen regeneration and re-verification.

## Total Cost

**0** — only a local llamacpp model was used; no paid API calls.

## Task

> "Continue to assess the rest of rbioClass_svm.R and fix any indentation errors and typos. Next, assess rbioUtil.R and fix any indentation errors and typos. Thoroughly test the fixed functions and ensure that they work correctly. Finally, export a session summary under /docs and update README.md and AGENTS.md accordingly."

Method: read both files end-to-end, measured leading whitespace of every suspicious line with a script (never by eye), classified each against the file's established convention (2-space indent; continuation lines aligned under the call's first argument; signature continuation blocks internally consistent), then applied an assertion-checked re-indent script plus targeted text edits. No logic was changed except one bug found during verification (below).

## What was done — `rbioClass_svm.R`

### Indentation (112 lines re-indented; whitespace only)

| # | Location | Issue | Fix |
|---|---|---|---|
| 1 | `rbioClass_svm()` final model block (L272–283) | The `svm_mc(` and `svm(` continuation lines were **swapped** relative to first-argument alignment: the mc block used the serial call's column and vice versa (mc block 13, serial block 16; strict alignment is 16 and 13). Supersedes the prior session's "left untouched" note for L273–276, which had classified 13 as the file's style without comparing the sibling block. | mc 13→16, serial 16→13 |
| 2 | `print.rbiosvm` (L309–313) | The two `c(...)` continuation lines sat 3 spaces right of the `c(` opening (25 vs 22); the `[x$type +` operand continuation (L311) hung 5 spaces right of `x$type`. | 25→22 (×2), 84→79 |
| 3 | `rbioClass_svm()` up-front ids warning (L201–202) | `warning(paste0(...)` continuations at 21 instead of 19 (4 + 15). | 21→19 (×2) |
| 4 | `rbioClass_svm_ncv_fs_v2()` signature (L1107–1109) | Last 3 lines (parallelComputing/stratify+sampleIds/verbose) one space deeper (38) than the block (37). | 38→37 (×3) |
| 5 | `rbioClass_svm_ncv_fs_v3()` signature (L1683–1689) | Same pattern: 38 vs block 37. | 38→37 (×7) |
| 6 | `rbioClass_svm_ncv_fs_v3()` **body** (L1690–2112) | Widespread drift: ~60 lines off by 1–13 spaces (odd indents of 3/5/7/9/11/13; even lines at 4/6/8 where 2/4/6/… belong; `tryCatch` closers at 7 where 4 belongs). Includes the `# processing test data` comment at 6 (L1918) that the prior session noted as pre-existing and left. Normalised to the file's 2-space standard using the v1/v2 bodies as reference. | per-line, assertion-checked |
| 7 | `rbioClass_svm_cv()` inner model call (L2417–2419) | `rbioClass_svm(` continuations at 20; the identical call pattern in v1/v2/v3 uses 26. | 20→26 (×3) |
| 8 | Roxygen `\examples` blocks | `rbioClass_svm_cv` example continuations 37→27 (aligned under `x`); v3 example 1 41→40; v3 example 2 50→48; v2 example 37→40. (v1 example was already correct and served as the reference.) | per block |
| 9 | `# export to environment` comments | v1 L911 at 4, v2 L1478 at 5, v3 L2112 at 4 — all siblings (`# display`, `# run time`, `## output`) sit at 2. | all →2 |
| 10 | `fs.count.cutoff <-  1` / `<-   1` (v1/v2/v3) | 2/3 internal spaces. | single space (×3) |
| 11 | Trailing comments at 3 spaces (`cv.median)   #`, `){   #`) | v3 L2017/2030/2055. | 2 spaces |

### Typos (code + roxygen; 18 edit operations, 46 replacements)

| # | Fix | Occurrences |
|---|---|---|
| 1 | `"Parallal computing enabled."` → `"Parallel …"` (visible `cat` message, `rbioClass_svm()`) | 1 |
| 2 | kernel options doc `"ploynomial"` → `"polynomial"` | 5 (all 5 function docs) |
| 3 | `(e.g.,dependent variables` → `(e.g., dependent variables` | 4 |
| 4 | `A integer` → `An integer` (`fs.count.cutoff` doc) | 3 |
| 5 | `iternation number` → `iteration number` (`tune.boot.n` doc) | 3 |
| 6 | comment `rbioClass_sVM` → `rbioClass_svm` | 4 |
| 7 | stop message `Try runing … univarate.fs = FALSE` → `Try running … univariate.fs = FALSE` | 3 (v1/v2/v3) |
| 8 | `median valaue` → `median value` | 3 (v2/v3/cv details) |
| 9 | `threholding` → `thresholding` | 3 |
| 10 | `perforamce` → `performance` | 2 |
| 11 | comment `becuase` → `because` | 2 |
| 12 | `the function only use models` → `only uses models` | 4 |
| 13 | `behaves same as` → `behaves the same as` | 4 |
| 14 | `\code{predited.value}` → `\code{predicted.value}` (predict object field) | 1 |
| 15 | comment `repel lable position` → `repel label position` | 1 |
| 16 | `rf.ifs.ntree`/`rf.sfs.ntree` docs `Default is \code{501}` → `\code{1001}` (signature default is 1001 in all three variants) | 6 |
| 17 | cv doc `cross.best.model.method = NULL` → `= "none"` (actual value that makes `final.cv.models` ≡ `cv.models`) | 1 |
| 18 | double space in `c("logistic",  "Bayes", "softmax")` | 3 |

**Not changed (deliberate):** the orphan sentence fragment in v1 `@details` ("…insufficient CPU thread utilization. / or a different SVM dependency that has parallel computing is used.") — wording repair, not a typo; flagged for a future doc pass.

## What was done — `rbioUtil.R`

No indentation errors: every continuation block was verified against its call opening (all correct) or internally consistent (signature blocks left as-is, same rule as the prior session). 19 text/doc fixes plus one logic bug found in verification:

| # | Fix | Note |
|---|---|---|
| 1 | `#' Title <name>` → `#' @title <name>` | **8 places.** The missing `@` made the generated Rd titles literally `\title{Title rbioUtil_fscount_plot}` etc. (`R CMD check` had never flagged it because it is a valid title string). Roxygen regenerated; titles are now correct. |
| 2 | broken link `\link{rbioClass_svm_shap_aggreated}` → `…aggregated` | actual function name is `rbioClass_svm_shap_aggregated`; the old 00check.log already listed the dangling `aggreated` target |
| 3 | `probablity` → `probability` (classplot doc) | |
| 4 | `inoput` → `input` (onehotEncoding doc) | |
| 5 | `NA ration summary` → `NA ratio summary` | |
| 6 | `unecessary` → `unnecessary` (comment) | |
| 7 | `trainined` → `trained` + missing space after period (`.This`) | |
| 8 | `A alternative` → `An alternative` | |
| 9 | `one hot encoded` → `one-hot encoded` | |
| 10 | `@param n` of `substr_right()` was a copy-paste of the export-name param ("Optional user defined export name prefix. Default is NULL.") | rewritten: "Number of characters to extract from the right end of the string." |
| 11 | classplot doc: `multi_plot.ncol` default `nrow(pred.obj)` → `nrow(pred.obj$raw.newdata)` (matches signature) | |
| 12 | classplot doc: `plot.probLabel.outside` default `"TRUE"` → `FALSE` (matches signature) | |
| 13 | classplot doc: `plot.probLabel.outside.nudge` default `"1.5"` → `1.5` (numeric) | |
| 14 | double space in stop message `be a  "prediction" class` | |
| 15 | `dummy <- function (x, …)` → `function(x, …)` | |
| 16 | `length(by) >1` → `> 1` (na_summary) | |
| 17 | `0.12 *!is_bar` → `0.12 * !is_bar` (sv_importance_shapviz) | |
| 18 | 3 spaces before trailing comment (sv_importance_shapviz) | |
| 19 | **Bug:** `na_summary()` data.frame/matrix branch, `by = "row"` case | the case body was `for (i in 1:length(out)) { out <- rowSums(…)/ncol(…) }` with `out <- vector()` (length 0), so the loop never ran and the function returned `logical(0)`. The `col` case (direct assignment) and the list branch (loop over a pre-sized list) were fine. Fixed by mirroring the `col` case: direct assignment. Found only because "test the fixed functions" was in scope — not a typo. |

## Files changed

- `RBioFS/R/rbioClass_svm.R` — 112 whitespace-only re-indents + 46 typo replacements (169/169 changed lines; zero logic changes).
- `RBioFS/R/rbioUtil.R` — 19 doc/typo fixes + 1 two-line logic fix (`na_summary` row case).
- `RBioFS/man/*.Rd` (16 files) — regenerated with `roxygen2::roxygenise("RBioFS", roclets = "rd")`; diff is exactly the roxygen edits above (titles, typos, default-value corrections). `NAMESPACE` unchanged.
- `README.md`, `AGENTS.md` — see below.

No test expectations changed. `RBioFS/tests/testthat/test-rbioClass_svm_uni_log2trans.R` and the pre-existing README edits in the working tree are from the **prior** session and were not touched.

## Verification

- `Rscript -e 'parse(…)'` on both modified R files: **OK**.
- Rebuilt and reinstalled from source (`R CMD INSTALL RBioFS/`) — also confirms the regenerated Rd files parse without the known `parse_Rd` hang: **DONE (RBioFS)**.
- Full suite (`cd RBioFS/tests && Rscript testthat.R`): **`[ FAIL 0 | WARN 11 | SKIP 0 | PASS 151 ]`** — identical to the prior session's baseline. The 11 warnings are by-design messages (stratify+`"fix"` combos in tests, the engineered NaN fixture); the "Errors occurred during rRF-FS" line in the output is the error-handling path the tests exercise.
- Targeted smoke tests (installed build), all passing:
  1. `rbioClass_svm()` n_cores=1 fit + `print.rbiosvm` (exercises the re-indented serial `svm()` block and `c()` alignment) — model fitted, print layout intact.
  2. `rbioClass_svm()` n_cores=2 — asserts the visible message is now `Parallel computing enabled.` and `Parallal` is gone (exercises the re-indented `svm_mc()` block).
  3. `dummy()` 3-level factor → 3 columns.
  4. `na_summary()` — `by = "row"` now returns `c(0.5, 1, 0)` for a 3×2 fixture (returned `logical(0)` before the fix); `by = "col"` and the list branch unchanged.
  5. `substr_right("abcdef", 2)` → `"ef"`.
  6. `convertToFactor()` + `rbioUtil_onehotEncoding()` round trip.
  7. No-significant-features path of `rbioClass_svm_ncv_fs(univariate.fs = TRUE)` — asserts the corrected stop text `Try running with larger uni.alpha value, or univariate.fs = FALSE`.
  8. `zcore_minmax()` print + `.apply_zcore_minmax()` same-data reproduction (`max|Δ| < 1e-12`) and NULL-params identity.
- Not exercised: `sv_importance_shapviz()` (the `*!` spacing fix) needs a shapviz object; verified by parse only. The 3 roxygen example blocks are `\dontrun{}` and were not executed.

## Pre-existing issues noted but deliberately NOT changed (report only)

- `RBioFS/R/legacy.R:335` — same `Try runing … univarate.fs` stop message; `legacy.R` is frozen by convention (see AGENTS.md).
- `README.md`: `depencency` (line 171) and the `zscore_minmax()` name drift in two "New/Update Util" bullets (function is `zcore_minmax()`); widespread trailing whitespace in the changelog.
- `rbioClass_svm.R` v1 `@details` orphan sentence fragment (see above).
- `na_summary()` requires an explicit `by` even for a single data.frame (default `c("row","col")` always fails the length check) — pre-existing API quirk, left as-is.

## Follow-ups (optional)

1. Single cleanup commit for the remaining README typos (`depencency`, `zscore_minmax()` drift) and the v1 orphan sentence.
2. Add a lintr whitespace/continuation rule (or a small CI step) so wrapper re-indents can't silently desync continuation lines again.
3. Consider extending the testthat suite to `na_summary()` (row/col/list) — it was untested, which is how the row-case bug survived.
