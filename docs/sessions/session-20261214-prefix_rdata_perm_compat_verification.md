# Pre-fix RData perm compatibility fix: independent verification, version bump, and commit

Date: 2026-12-14
Version: 0.8.4-20261214 (nightly)
Implements/verifies: `docs/sessions/session-20261213-perm_legacy_guard_and_method_passthrough.md`
(the implementation session); plan/assessment live in
`git_nmt_commandline/docs/sessions/session-20261213-prefix_rdata_perm_compat_assessment.md`
and `..._fix_implementation.md`.

## Scope

The 2026-12-13 fix (legacy-object guard + `method` pass-through in
`rbioClass_plsda_perm()` / `rbioReg_plsr_perm()`) was implemented but
uncommitted. This session: independently verified the fix, bumped the
version, and committed/pushed to `nightly`.

## Code review (fix judged correct)

- Guard placement confirmed: after the `model.type` check in
  `rbioClass_plsda_perm()` and after the `model.type` check +
  `perm.method <- "by_y"` binding in `rbioReg_plsr_perm()`; one
  `warning()` per function (covers both `perm.method`s); no `stop()`.
- Discriminator `is.null(object$centerX$zscore)` matches the pre-fix
  `centerX` schema (centerX/meanX/scale/columnSD only); current fits
  always store `zscore` (including the center-only hand-built branch).
- `method = object$method` added to all three refit closures (two plsda,
  one plsr); the legacy `zscore = ... object$centerX$scale` fallback in the
  refits is untouched. `object$method` is present on all `pls`-fitted
  `rbiomvr` objects, so no NULL guard is needed.
- `man/*.Rd` regenerated from roxygen; README `(ADDED)` entries follow the
  log conventions (guards among non-bug entries, "A bug fixed ..." at the
  bottom of each subsection).

## Independent testing (all gates passed)

1. Fresh `R CMD INSTALL` of the fixed source: clean.
2. Full suite (`cd RBioFS/tests && Rscript testthat.R`):
   FAIL 0 / WARN 16 / PASS 340 (the documented post-fix state; +19 vs the
   2026-12-13 baseline of 321, exactly the new file's expectations).
3. Warning-delta check (independent per-file run of
   `test-perm_legacy_object_guard.R`, `test-rbioReg_plsr_perm_verbose.R`,
   `test-rbioClass_plsda_leakfree_cv.R`): 0 warnings in all three perm
   files, so the 14 -> 16 WARN delta is not from this change (the 16 sit in
   pre-existing SVM/zscore files; RF-dependent nondeterminism per the
   2026-12-13 session note).
4. Real-artifact gate re-run against all four pre-fix RData files
   (`git_nmt_commandline/data/...`, trace-captured refit `method`):
   every file -> legacy warning fired, `rbiomvr_perm` result produced
   (via the `perm.plot = FALSE` `.GlobalEnv` export contract), refit
   method = stored `oscorespls` (not `simpls`), 4 refits for nperm = 4.
   First file's p-values (0.6 / 0.4) match the assessment baseline.
   Note: an early gate-script failure ("inherits(res, 'rbiomvr_perm') is
   not TRUE") was a script bug, not a package bug — `perm.plot = FALSE`
   returns `NULL` by the pre-existing contract and exports
   `<deparse(substitute(object))>_perm` to `.GlobalEnv`.
5. `R CMD check --no-manual --no-tests` on
   `RBioFS_0.8.4-20261214.tar.gz`: no ERRORs/WARNINGs attributable to the
   change (result recorded in the commit; tarball is gitignored).

## Changes committed

- `RBioFS/R/rbioClass_plsda.R`, `RBioFS/R/rboReg_plsr.R`: guard + method
  pass-through + roxygen `@details`.
- `RBioFS/man/rbioClass_plsda_perm.Rd`, `RBioFS/man/rbioReg_plsr_perm.Rd`:
  regenerated.
- `RBioFS/tests/testthat/test-perm_legacy_object_guard.R`: new (P1-P5).
- `RBioFS/DESCRIPTION`: `0.8.4-20261213` -> `0.8.4-20261214`.
- `README.md`: update-log entries under the nightly `(ADDED)` block.
- `AGENTS.md`: Validation section (new test file, 2026-12-14 suite state)
  and a new Conventions bullet for the compat fix.
- `docs/prompts.md`: task entry.
- `docs/sessions/session-20261213-perm_legacy_guard_and_method_passthrough.md`
  and this note.

## Follow-ups

- The git_nmt_commandline repo still carries uncommitted changes (the two
  20261213 notes + the 20261209-note pointer line); out of scope here.
- Out of scope per plan (unchanged): recomputing the original statistic for
  legacy objects under the new protocol; perm signature changes; SVM paths.