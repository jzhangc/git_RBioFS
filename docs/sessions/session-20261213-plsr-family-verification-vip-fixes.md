# `rbioReg_plsr()` family thorough verification + `rbioReg_plsr_vip()` fixes

Date: 2026-12-13
Version: 0.8.4-20261213 (nightly)
Follows: `docs/sessions/session-20261213-perm-method-verbose-fix.md` (the
`rbioReg_plsr_perm()` `perm.method` fix, verified there claim-by-claim against
`git_nmt_commandline/docs/sessions/session-20261213-perm_method_verbose_fix_implementation.md`)

## Scope

1. Verify the uncommitted `rbioReg_plsr_perm()` verbose-branch fix.
2. Thoroughly test the `rbioReg_plsr()` function family (fit variants,
   transform paths, deprecated `scale` alias, error paths, perm,
   ncomp_select, vip, print).
3. Fix whatever the testing uncovers; update docs, README, version, tests.

## Verification of the perm fix: correct as implemented

- Reinstalled from the working tree (`R CMD INSTALL`, 0.8.4.20261213) so
  installed == source before testing.
- The diff is minimal: local binding `perm.method <- "by_y"` after the
  argument checks, verbose message unchanged (now resolves), output list uses
  `perm.method = perm.method`. All touched lines are inside `if (verbose)` or
  value-identical, so `verbose = FALSE` behavior is byte-identical.
- Live repro: default-`verbose` call (nperm = 2, serial) completes and prints
  `Running permutation test using by_y method ...`; the parallel FORORK path,
  the output object shape (`rbiomvr_perm`, p-value summary columns, bounded
  p-values, `nperm = 0` baseline row), and the classification-model rejection
  all pass.
- `test-rbioReg_plsr_perm_verbose.R`: 2 tests / 8 assertions, green.

## Thorough `rbioReg_plsr()` family test (ad-hoc script, 60x6 fixture)

All green except the two VIP bugs below:

- **Fit variants**: matrix and data.frame input (identical coefficients),
  all four methods (simpls, kernelpls, widekernelpls, oscorespls),
  validation none/CV/LOO; object structure (`rbiomvr` + `mvr`, model.type,
  inputX/inputY raw, validation_method/segments_type stored).
- **Transform paths**: default z-score; center-only (`zscore = FALSE`, stored
  `centerX` equals manual `sweep(x, 2, colMeans2, "-")`, `columnSD` NULL);
  z-score + min-max with `validation = "none"` (matches `zscore_minmax()`
  reference, colMin/colMax present); legacy `scale` field mirrors `zscore`.
- **Deprecated `scale` alias**: `scale = FALSE` alone resolves to center-only;
  conflicting `scale`/`zscore` warns and `zscore` wins; agreeing values do not
  warn.
- **Error paths**: `minmax = TRUE` with CV stops with the documented message;
  non-logical `zscore` and `NA minmax` stop.
- **ncomp_select**: "min" and "1err" (no plot) produce the
  `rbiomvr_ncomp_select` object with the 1x2 `ncomp_selected` matrix.
- **print**: `print()` on the `rbiomvr` object works.

## Bugs found in `rbioReg_plsr_vip()` (pre-existing, fixed)

1. **Default `plot = TRUE` path was dead on arrival**: the trailing plot call
   invoked `RBioFS::rbioReg_plsr_vip_plot()`, a function that has never
   existed in the package (not defined, not exported, not in any man page).
   Every default VIP call errored with
   `'rbioReg_plsr_vip_plot' is not an exported object from 'namespace:RBioFS'`.
   **Fix**: call `rbioFS_plsda_vip_plot()` instead — the shared classification
   plot function whose `@details` has always stated it "also applies to the
   regression model (model.type = 'regression')", and which the 0.7.0 README
   entry already documented as the intended VIP plot ("NOTE: the plot function
   is the same as the classification model"). Verified it renders both
   non-bootstrap and bootstrap regression VIP objects (errorbar path needs the
   `sd`/`sem` columns, which the bootstrap summary provides).
2. **Bootstrap path lost the response-group name for regression**: the group
   lists were named with `levels(object$inputY)`, which is `NULL` for a
   numeric y, so plot artifacts came out unnamed (`model..comp 1.vip.pdf`) and
   `vip_summary`/`bootstrap.iteration.results` had no names. **Fix**: name the
   group `"Y"` when `inputY` is not a factor, mirroring the non-bootstrap
   path (`names(vip_list) <- "Y"`).
3. **Minor**: the oscorespls-requirement error message told users to re-fit
   with `rbioClass_plsda` (copy-paste from the classification twin); now names
   `rbioReg_plsr`. Roxygen for `rbioReg_plsr_vip` also had `boostrap` typos
   and an example using nonexistent argument names (`boostrap`, `boot.m`);
   fixed, `man/rbioReg_plsr_vip.Rd` regenerated (only Rd touched).

## Regression tests

New `tests/testthat/test-rbioReg_plsr_vip.R` (3 tests / 7 assertions):

- W1: default `plot = TRUE` path runs end-to-end and writes VIP pdf files.
- W2: bootstrap VIP object names the response group "Y" (both lists) and the
  summary carries Features/VIP/sd/sem.
- W3: the non-oscorespls error names `rbioReg_plsr`.

## Verification results

- Full suite (`Rscript testthat.R` from `RBioFS/tests/`):
  **FAIL 0 / WARN 14 / PASS 321** — zero failures; the 14 warnings are the
  pre-existing set (5x uni_pcutoff, 7x v3_reg_group, 2x uni_log2trans). PASS
  count includes the two new plsr test files (8 perm + 7 vip assertions).
- `R CMD check --no-manual --no-vignettes`: see commit message; no new
  WARNING/NOTE attributable to these changes.
- README: the perm bug-fix entry moved from the (ICEBOX) block to a new
  `Update to PLS function(s)` subsection under (ADDED) (implemented entries
  belong in ADDED per the 2026-12-10 convention), with the VIP fixes as
  sibling/sub-entries; bug-fix wording at the bottom of the subsection.
- Prior session note renamed to the hyphen convention:
  `session-20261213-perm-method-verbose-fix.md`.

## Notes / not changed (out of scope)

- `rbioReg_plsr_perm()` still returns `NULL` when `perm.plot = FALSE`
  (results go to `.GlobalEnv`); pre-existing contract, documented in the
  prior session note.
- The ICEBOX entry "A bug fixed for rbioReg_plsr_perm() where the intercept
  term wasn't excluded" (README) predates this session and was left in place;
  whether it is implemented is unverified here.
- `rbioReg_plsr_predict()` remains an unimplemented roadmap (ICEBOX) item.