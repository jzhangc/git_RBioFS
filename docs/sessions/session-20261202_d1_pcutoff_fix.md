# D1 fix: pcutoff boundary + p<3 RF guard + immediate FS-loop error propagation

Date: 2026-12-02
Branch: `nightly`
Version: `0.8.3-20261126` -> `0.8.3-20261202`
Plan: Phase 1 of `~/Documents/git_repo/git_nmt_commandline/docs/session_20261202_d1_root_cause_and_fix_plan.md`
(forensics and the authoritative D1 record: the "D1 follow-up" section of
`git_nmt_commandline/docs/session_20261130_k_option_deprecation.md`).

Status: RESOLVED (Phase 1). Phases 2 (repo-side univariate screens, canary U2)
and 3 (verification matrix on the nmt canaries) live in the nmt repo and were
not part of this session.

## Root cause (summary)

The D1 "hard termination" was a misdiagnosis. The failing run completed all 10
outer folds and exited through the designed `fs_failure` path. The trigger was
a boundary bug in the in-fold univariate screen of `rbioClass_svm_ncv_fs*`:
when exactly one feature passes FDR, `pcutoff = max(FDR raw-Ps)` equals that
feature's own raw P, and the strict `P.Value < pcutoff` selection excludes it,
so the fold stops with "No statistically significant features found" even
though a significant feature exists. Secondary defects: a randomForest
C-level `cptable` error at p = 2 (mtry = 1), and deferred error propagation in
the outer FS `foreach(..., .errorhandling = "stop") %do%` loop (a fold-k
failure only surfaced after fold 10).

## Changes

1. **pcutoff boundary fix** (`R/rbioClass_svm.R`, 3 lines, one per active
   variant: `rbioClass_svm_ncv_fs` base ~663, `_v2` ~1270, `_v3` ~1868):
   `P.Value < pcutoff` -> `P.Value <= pcutoff`. Identical behavior in all
   other cases (pcutoff is the max of the FDR raw-Ps, so the FDR set is a
   subset of `P <= pcutoff`); a genuinely empty screen (0 FDR passes and 0
   raw-P passes) still aborts with the existing message.
   `R/legacy.R:328` (`rbioClass_svm_ncv_fs_legacy`) untouched (frozen).
2. **Minimum-feature guard** (`R/rbioRF_initialFS.R::rbioFS_rf_initialFS`,
   `R/rbioFS_rf_sfs.R::rbioFS_rf_SFS`): when `ncol(x) < 3` the function
   prints a note and returns early with ALL features selected, as the normal
   `rf_ifs` / `rf_sfs` structure (same fields, class, and `.GlobalEnv`
   `<objTitle>_initial_FS` / `<objTitle>_SFS` objects; statistics are NA
   because no RF is run; the usual csv/txt artifacts are still written).
   This makes explicit the fallback the per-fold tryCatch in the ncv callers
   already produced when it caught the C error, so the `cptable` error path
   disappears. The `_v2` twins (standalone `rbioFS()` path) are unchanged.
   p = 1 still stops with "only one feature detected. No need to select."
3. **Immediate error propagation** (`R/rbioClass_svm.R`, base ~785 and v3
   ~1987): `nested_cvfs.list[] <- foreach(i = 1:cross.k, ...) %do%
   nested_cvfs_func(i)` -> `for (i in 1:cross.k) nested_cvfs.list[[i]] <-
   nested_cvfs_func(i)`. Behavior-identical except a failing fold k now
   aborts at fold k. The `nested_cvm` evaluation loop, v2's
   `.errorhandling = "pass"` loop, and `legacy.R` are unchanged.
4. **Regression test** (`tests/testthat/test-rbioClass_svm_ncv_fs_uni_pcutoff.R`,
   3 tests):
   - D1 edge end-to-end on `rbioClass_svm_ncv_fs_v3`: 40 samples, 120
     features, exactly one rank-informative feature (f1 rank 1 in class A,
     mid-pack in class B; rank-engineered because the screen quantile-
     normalizes each fold). Every fold lands on exactly one FDR survivor
     (the pre-fix failing mode). Asserts: the run completes, all fold screens
     keep >= 1 feature, at least one fold sat exactly on the edge, and `f1`
     is in `selected.features`. Pre-fix this test fails with "No
     statistically significant features found".
   - p = 2 direct guard tests for `rbioFS_rf_initialFS` / `rbioFS_rf_SFS`:
     complete without the cptable error, return all features, assign the
     expected `.GlobalEnv` objects.
   - p = 1 control: `rbioFS_rf_initialFS` still stops with "only one feature
     detected".
5. **Version bump**: `DESCRIPTION` -> `0.8.3-20261202`. No roxygen comments
   touched, so `man/` and `NAMESPACE` were not regenerated.

## Verification (2026-12-02, installed 0.8.3-20261202)

- **Install:** `R CMD INSTALL RBioFS` into
  `/Library/Frameworks/R.framework/Versions/4.6/Resources/library/RBioFS`
  (no sudo needed); installed DESCRIPTION literally `Version: 0.8.3-20261202`.
  Note: `packageVersion()` prints `0.8.3.20261202` (R normalizes the hyphen
  to a dot); the literal-form assertion fails by construction, so use the
  DESCRIPTION-literal or dot-form check in future canaries.
- **Deparse checks (fresh session):** `P.Value <= pcutoff` present in
  deparsed base/v2/v3; `for (i in 1:cross.k) nested_cvfs.list[[i]]` present in
  base and v3; `ncol(training) < 3` guard present in both RF functions.
  Source cross-check: `rbioClass_svm.R:663/1270/1868` `<=`; frozen
  `legacy.R:328` keeps `<`. (Use `deparse(..., width.cutoff = 500)` — the
  default 60-char wrap splits the pcutoff line across deparse entries.)
- **Full package suite (installed):** `[ FAIL 0 | WARN 15 | SKIP 0 | PASS 170 ]`.
  All 15 warnings are the by-design `stratify is ignored for tune.method =
  "fix"` notices from tests that intentionally use `tune.method = "fix"`.
- **Multi-dataset regression (24/24 PASS),** all greps clean for `cptable`
  and "No statistically significant features found":
  1. v3, 10-fold D1 edge (incident mirror, seed 1, rank-engineered single
     informative feature): completes, all 10 folds present, every fold screen
     >= 1 feature, at least one fold exactly on the edge (1 FDR survivor),
     `f1` in `selected.features`.
  2. v3, two FDR survivors per fold -> FS receives p = 2 -> guard path:
     completes, `f1`+`f2` selected, guard note printed, no cptable, no
     tryCatch fallback ("Errors occurred during rRF-FS") triggered.
  3. base variant, regression (numeric y), non-FDR raw-P screen branch:
     completes, `selected.features` non-empty, nested RMSE finite.
  4. v2 variant, one-survivor classification design: completes, `f1`
     selected.
  5. full RF-FS run without univariate screen (p = 10, 3 informative, 4
     folds): completes, selected features non-empty, guard did not fire —
     the regular RF path is unaffected by the guards and the for-loop change.
- **Pre-fix proof (worktree at 134b20a + new test copied in):**
  `[ FAIL 2 | PASS 1 ]` — the pcutoff-edge test fails with `task 1 failed -
  "No statistically significant features found..."` (backtrace at the
  pre-fix foreach site `rbioClass_svm.R:1987`), and the p < 3 guard test
  fails with the exact C error `Error in
  newx$cptable[length(keep), 1L] <- cp: number of items to replace is not a
  multiple of replacement length` (surfacing via `rpart::prune` at
  `rbioRF_initialFS.R:309` in the pre-fix CART step). The p = 1 control
  passes pre-fix as well. Scratch worktree removed.

## Commits

`300ee2b` pcutoff fix; `74e16bb` p<3 guards; `8360192` for-loop; `1dd957c`
test; `1913028` version bump (branch `nightly`, unpushed).

## Follow-ups (nmt repo, not done here)

- Phase 2: the same pcutoff edge in `R_files/univariate*.R` (plots/
  `_w_prior.csv`-only), AGENTS.md bullet, canary U2.
- Phase 3: D1 repro + full conn canary suite + 2D canary + regression
  pipeline.
- Separate pre-existing issue (out of scope): `CVUNI=FALSE` baseline slowness
  (`nTimes = 50` x `ntree` SFS over the full feature set).
