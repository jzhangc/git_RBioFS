# Session Summary: Leakage-proof CV/tuning assessment of `rbioClass_svm()` + CV wrappers — fixes, install-hang root cause, tests

**Date:** 2026-11-22
**Model:** `llamacpp/Qwen3.8-27B-opencode-Q8_0` (local)
**Repo (target):** git_RBioFS, branch `nightly` (`/Users/jingzhang/Documents/git_repo/git_RBioFS`), package source in `RBioFS/`
**Dependency:** e1071mc 1.7.18, installed at `/Library/Frameworks/R.framework/Versions/4.6/Resources/library/e1071mc`
**Predecessor sessions:** `session-20261020_svm_mc_nonleakage_cv.md` (the Tier-3 fork plan, implemented), `session-20261018_svm_callers_zcore_minmax.md` (zcore_minmax migration)

## Recap of Key Actions

**Task:** Complete the assessment of the leakage-proof CV/tuning implementation in `rbioClass_svm()` and its CV wrappers (`rbioClass_svm_cv`, `rbioClass_svm_ncv_fs` v1/v2/v3) against e1071mc 1.7.18, fix what the assessment found, resolve an `R CMD INSTALL` hang, run the test suite, and document everything. The assessment + most code fixes were done earlier in this session; this summary covers the full arc.

- Assessed inner (tuning) CV and outer (nested/`cv`) CV fold construction per function version; verified numerically against e1071mc 1.7.18 sources (`tune.control`, `tune`/`tune_mc` fold assignment via `.svm_mc_assign_folds`, `svm_mc.default`).
- Fixed 7 bugs in `RBioFS/R/rbioClass_svm.R` (1 critical), added `.subset_zcore_minmax()` to `RBioFS/R/rbioUtil.R`, regenerated 4 Rd files + 1 new Rd via roxygen2.
- Root-caused the `R CMD INSTALL` hang (25+ min, killed): an Rd escape `\. ` inside a `\link` target made `tools::parse_Rd` take **121 s** on one 28-line file (pathological parser recovery); fixed at the roxygen source.
- Resolved the hang's aftereffects (stale `00LOCK-RBioFS`), reinstalled, ran the suite (FAIL 2 / PASS 140 — the 2 are the known pre-existing absent-class failures), ran a fresh `R CMD check` (status identical to the Oct 31 check; `checking Rd contents ... OK`).

## Total Cost

**0** — only a local llamacpp model was used; no paid API calls.

## Validity assessment (what the non-leakage CV guarantees)

| Surface | v1 `rbioClass_svm_ncv_fs` / v2 / `rbioClass_svm_cv` | v3 `rbioClass_svm_ncv_fs_v3` |
|---|---|---|
| **Inner tuning CV** (`tune`/`tune_mc` folds) | Leak-free: folds built from training-only rows via e1071mc `.svm_mc_assign_folds()`; `stratify = TRUE` default (class-balanced; variance-minimising for regression); `sampleIds` group-aware (ids never split; same-id label conflicts rejected) | same |
| **Outer CV folds** | **Row-level** (classification: class-stratified per row; regression: shuffled + contiguous). Groups can be split across outer folds → **leakage for repeated measures** unless you use v3 | **Group-aware** (`.assign_group_folds_stratified` / `.assign_group_folds_simple` in `rbioUtil.R`): rows sharing a `sampleIds` ID stay in one outer fold |
| **Transform** | Fitted once on outer-fold training rows (post-fix); test fold re-applied with the stored params | same |
| **FS (univariate limma / rRF-FS)** | Runs on outer-fold training rows only; class weights derived from outer training set (acceptable hyperparameter, not a leak) | same |
| **Serial vs parallel inner CV** | `tune` (n_cores ≤ 1) and `tune_mc` (n_cores > 1) build **identical** folds (construction is pre-parallel); verified by the existing serial/parity test | same |
| **Caveats** | `tune.method = "boot"`: bootstrap resamples are **not** stratified/group-aware (e1071mc dispatch); serial `svm()` internal CV (`svm.cross.k > 0`, n_cores ≤ 1) is libsvm C-level and ignores `stratify`/`sampleIds` (no leak: final model fits on all training rows; all nested wrappers use `svm.cross.k = 0`) | same |

**v3 is the only fully group-leak-safe function.** v1/v2/cv now validate `sampleIds` (length + same-id label conflicts), warn that the outer folds are row-level, and point to v3.

## Findings table (evidence)

| # | Severity | Finding | Evidence |
|---|---|---|---|
| 1 | **Critical** | **Double transform in test folds** of `rbioClass_svm_cv`, `ncv_fs` v1/v2/v3: data was transformed in the FS-prep step, then `rbioClass_svm()` was called with `center.scale = TRUE` and transformed **again** (near-identity), storing near-identity params (`meanX ≈ 0`, `columnSD ≈ 1`). Test fold re-applied with those params → raw test rows fed to a model trained on transformed data; `cv_test_data`, CV accuracy/RMSE systematically wrong; can produce spurious constant predictions | Evidence script `/private/var/folders/h0/y9lck4c90jzgw8k3xs0h6zlc0000gn/T/opencode/rbiofs_bug_check.R`: stored `meanX` exactly 0 / `columnSD` exactly 1; post-"re-apply" test column mean = **49.5342** = raw fixture mean (z-score of a mean-50 column would be ≈ 0) |
| 2 | Bug | `best.nested.rmse.summary` was assigned `best.nested.acc.summary` (v1/v2/v3) and `best.rmse.summary` ← `best.acc.summary` (`rbioClass_svm_cv`): **NULL for regression** | Code read; regression run returned NULL |
| 3 | Bug | `uni_sig_fs <- nested_cvfs.list$uni_sig_fs` (always NULL) in v1 & v3 `nested_cvm_func` instead of `nested_cvfs.list[[i]]$uni_sig_fs` → per-fold univariate FS list never stored | Code read |
| 4 | Bug (leak surface) | `sampleIds` in v1/v2/cv protected only the **inner** CV; outer folds row-level | Fold construction code (row-level `sample()` per class) |
| 5 | Bug (latent) | `tune.method = "boot"` passed `sampling = "boot"` to `tune.control()` which expects `"bootstrap"`; only worked via the else-branch dispatch | e1071mc 1.7.18 `tune.control` source |
| 6 | Not a bug | `class.weight` (singular) in final `svm()`/`svm_mc()` calls works only via R partial argument matching — verified identical decision values for singular/plural; renamed to `class.weights` for robustness | Numeric comparison script |
| 7 | Docs | `n_cores = NULL` documented as "cores − 1" (actually serial); missing notes: serial `svm()` internal CV ignores `stratify`/`sampleIds`; `"boot"` resamples not group-aware/stratified; v1/v2/cv `sampleIds` outer-fold limitation | Rd read |
| 8 | **Critical (build)** | **`R CMD INSTALL` hang**: one 28-line Rd file made `tools::parse_Rd` take **121 s** (whole install 25+ min, killed inside `parseRd` in `tools.so`). Root cause: `\link[=\.apply_zcore_minmax]{.apply_zcore_minmax}` — an Rd escape `\. ` inside the `\link` **target** — triggers pathological parser recovery over the remainder of the file. Minimal reproduction of the construct alone *errors fast* (0.02 s, `unexpected TEXT '', expecting ']'`), so it was not obvious from the construct in isolation | Per-file bisect with `perl -e 'alarm 25; exec @ARGV'` (no `timeout` on macOS): only `dot-subset_zcore_minmax.Rd` failed; re-time with `alarm 120`: 121 s wall. After fix: **all 70 Rd files parse in 0.1 s** |
| 9 | Bug (latent, pre-existing) | `contrasts.fit` called unqualified in v1/v2/v3 univariate-FS path but **missing from `importFrom(limma, ...)`** → `could not find function "contrasts.fit"` at runtime in the installed package (the whole `univariate.fs = TRUE` + `uni.contrast` path was dead). R CMD check had flagged 4 `no visible global function definition for 'contrasts.fit'` NOTEs since before this session | Old `00check.log` (Oct 31) lines 192–229; T4 test crash; NAMESPACE read (limma import list lacks `contrasts.fit`) |
| 10 | Bug (latent, pre-existing) | NA P.Values (e.g. NaN expression values after the default `log2(x + 2)` transform on data with values < −2) survive `cv_fit_dfm[P.Value < pcutoff, "feature"]` as NA rows (an NA logical subscript returns NA rows, not a drop) → `uni_sig_fs` contains the string `"NA"` → `cv_training[, c("y", "NA", ...)]` → cryptic **`undefined columns selected`** | Repro `/private/var/folders/h0/y9lck4c90jzgw8k3xs0h6zlc0000gn/T/opencode/t4_log2.R`: limma `Partial NA coefficients for 1 probe(s)`; `uni_sig_fs = c("noise", "sig1", NA)`; subset fails with exactly the T4 error |

**Report-only (no code change):** (a) `rbioClass_svm_cv` `randomState` argument is unused/dead; (b) duplicate "unique ids < k" warnings (RBioFS + e1071mc both warn); (c) `legacy.R` `rbioClass_svm_ncv_fs_legacy` (~lines 383–391, 400–406) has the **same double-transform bug as #1** but the file is frozen by repo convention — left unfixed, report only; (d) `legacy.R:311` still has the unqualified `contrasts.fit` (frozen).

## Fixes (diff summary)

`RBioFS/R/rbioClass_svm.R` (all of v1/v2/v3/cv unless noted):
1. **Double transform (fix for #1):** capture the fitted transform object in the FS stage (`fs_transform` from `zcore_minmax(cv_training_x, zscore, minmax)` / `cv_transform` in `rbioClass_svm_cv`); inner `rbioClass_svm(..., center.scale = FALSE)` (the `zscore`/`minmax` args removed there); test fold re-applied with `.apply_zcore_minmax(fs_test[, -1], params = .subset_zcore_minmax(fs_transform, fs))` (v1/v2/v3; `rbioClass_svm_cv` uses the full-width object directly). Edge case handled: transform fitted on all constant-column-removed columns, test fold holds only selected FS columns → raw `sweep` would mis-align length-p params → hence `.subset_zcore_minmax()`.
2. **`best.nested.rmse.summary` / `best.rmse.summary`** → assigned the RMSE summary variable (#2).
3. **`uni_sig_fs`** → `nested_cvfs.list[[i]]$uni_sig_fs` (#3).
4. **`sampleIds` validation + warning** in v1/v2/cv: length check, same-id label-conflict check (classification), warning pointing to v3; v1/v2 output now stores `sampleIds` (was hardcoded NULL) (#4).
5. **`tunecontrol.sampling`** normalisation: `"boot"` → `"bootstrap"` (#5).
6. **`class.weight` → `class.weights`** in the two final model calls (#6).
7. **Docs** (#7): `n_cores` NULL = serial; serial `svm()` internal CV ignores `stratify`/`sampleIds` (libsvm C-level) while `svm_mc` honours them; `"boot"` resamples not group-aware/stratified; v1/v2/cv `sampleIds` docs state the outer-fold limitation.
8. **`limma::contrasts.fit`** qualification at the 3 v1/v2/v3 call sites (#9).
9. **`which()` around the uni p-value logical** so NA P.Values are dropped instead of becoming `"NA"` feature names (#10).

`RBioFS/R/rbioUtil.R`:
- New internal helper **`.subset_zcore_minmax(params, cols)`**: restricts a fitted `zcore_minmax` object to named columns (NULL-safe; transforms are strictly column-wise, so subsetting is exact). `@keywords internal`, not exported.

`RBioFS/R/rbioUtil.R` (roxygen source of the install hang, #8):
- `\code{\link[=\.apply_zcore_minmax]{.apply_zcore_minmax}}` → `\code{\link{.apply_zcore_minmax}}` (no Rd escape inside a `\link` target; the alias exists in `dot-apply_zcore_minmax.Rd`). Regenerated via `roxygen2::roxygenise(".", clean = TRUE)`; restored 755 modes on unchanged Rd files to keep the diff clean.

## Test results

Suite: `cd RBioFS/tests && Rscript testthat.R` (CWD must be `RBioFS/tests`; `test_check` resolves `testthat/` relative to CWD).

**Final: `[ FAIL 2 | WARN 8 | SKIP 0 | PASS 140 ]`**
- **`test-rbioClass_svm_cv_transform.R` (new this session): ALL PASS** — T1a–T1d (test-fold transform uses the TRAIN-fold params: z-score + min-max for `rbioClass_svm_cv`; z-score for v1/v2, numerically vs manual `zcore_minmax` + `.apply_zcore_minmax`), T2 (regression `best.rmse.summary` = RMSE summary), T3a–c (sampleIds outer-fold warning / length error / same-id label-conflict error), T4 (per-fold `uni.sig.fs` non-NULL, both engineered features retained), T5 (v3 outer folds keep groups intact; stored `sampleIdToFold` consistent with `cv.fold`), T6 (perf gate, see below).
- **2 pre-existing failures** in `test-rbioClass_svm_absent_class.R` (`rbioClass_svm_cv_roc_auc` / `_v2` expect `NULL` for an absent-class fold but receive a list) — unrelated to this work, **not fixed** (out of scope).
- Test-side fixes made this session (test bugs, not package bugs): `cv_test_data` is a data.frame (`y` + features) so `[, -1]` needed `as.matrix()` (T1a–d); `unname()` on named summary/mapping vectors (T2, T5); T3a expected length 20 (training-fold `sampleIds` subset), not 30; T4 fixture gets `uni.log2trans = FALSE` because its `sig2` column takes negative values, which are mathematically invalid for the default `log2(x + 2)` transform.
- `test-rbioClass_svm_cv_transform.R` is **untracked** (not committed) — commit it before relying on it in `R CMD check`. `test-rbioClass_svm_nonleakage_cv.R` is tracked since `c8f8471` (the earlier AGENTS.md note calling it untracked was stale).

## R CMD check (fresh tarball `RBioFS_0.8.3-20261031.tar.gz`, `--no-manual`)

**`Status: 1 ERROR, 5 WARNINGs, 3 NOTEs` — identical status line to the Oct 31 check** (`RBioFS/RBioFS.Rcheck/00check.log`); every WARNING/NOTE is pre-existing and in files untouched this session (unused Imports ROCR/edgeR/gplots, `:::` shapviz calls, `rbioUtil_fscount_plot` S3 signature, stale Rd cross-refs in PLS/shap/`uni_PreProc` docs, Rd usage docs for `dot-assign_group_folds_*`/`dummy.Rd`/`randomiz.test.Rd`, `testthat` missing from Suggests).
- `* checking Rd contents ... OK` — **confirms the install hang is gone**.
- The single ERROR is the 2 pre-existing test failures above (`FAIL 2 | PASS 140` in the check's test run).
- The `contrasts.fit` NOTE count dropped **4 → 1** (only `rbioClass_svm_ncv_fs_legacy`, frozen).

## Performance notes

- The double-transform fix **removes one redundant full-matrix transform per outer fold** (the second, near-identity pass inside `rbioClass_svm`), so CV wrappers are now strictly cheaper than before.
- T6 (500 × 2000 matrix): `base::scale` **0.031 s** vs `zcore_minmax` **0.024 s** → the matrixStats (`colMeans2`/`colSds`) + `sweep` path is **0.77×** base::scale (faster), gate `t_zm < max(3 * t_scale, 5 s)` passes with wide margin.

## legacy.R note

`rbioClass_svm_ncv_fs_legacy` (`RBioFS/R/legacy.R` ~L373–406) carries the same double-transform bug (#1) and the unqualified `contrasts.fit` (#9). The file is frozen by repo convention (legacy, single-thread only) — **reported, not fixed**. The same one-line fixes apply if/when it is ever unfrozen.

## Follow-ups

1. Fix or update the 2 pre-existing `test-rbioClass_svm_absent_class.R` expectations (absent-class fold now returns a list, not NULL — decide which behaviour is intended).
2. Add `testthat` to `Suggests:` (check WARNING).
3. Remove the dead `randomState` argument from `rbioClass_svm_cv` or wire it up.
4. Deduplicate the "unique ids < k" warning (RBioFS + e1071mc).
5. Commit the two untracked test files (and this session's changes) before relying on the suite in `R CMD check` — no commits made this session per instructions.
6. Optional: extend the `uni.log2trans = TRUE` path with an explicit NaN check + clear message (currently NA P.Values are dropped by the `which()` fix and, if all are NA, the user gets the intended "No statistically significant features found" stop).

## Efficiency Insights / Process

- **Per-file `parse_Rd` bisect with a `perl alarm` wrapper** was decisive on macOS (no `timeout` binary): 70 files × ~2 s each identified the single pathological file in under a minute.
- The pathological construct **errors fast in minimal isolation but takes 121 s in the real file** — R's Rd parser recovery context-sensitivity makes "it works in a snippet" no proof of validity.
- `withCallingHandlers` calling handlers do **not** fire for errors caught by an *inner* `tryCatch` (verified on R 4.6.1) — for deep error localisation, instrument copies via `deparse` + text splicing + `environment(f) <- asNamespace(pkg)` instead.
- `deparse()` re-indents, so text-splice anchors must be whitespace-independent.
- An all-NA logical data.frame subscript **returns NA rows** (does not drop them) — the quiet source of `"NA"` feature names in finding #10.
