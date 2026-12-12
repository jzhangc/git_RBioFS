# README back-port from beta + nightly 0.8.4 version convention

Date: 2026-12-10
Branch: `nightly`
Version: `0.8.4-20261208` -> `0.8.4-20261210` (no minor bump: nightly stays on
the `0.8.4-<YYYYMMDD>` line; 0.8.x minor bumps are reserved for `master`/`beta`
releases)
Commits: `49935c6` (README back-port + all working-tree changes), `88ab88b`
(test-header version relabels, comments-only)
Status: DONE, suite green, pushed to `origin/nightly`.

## What was asked

1. Back-port the beta branch README update-log information to nightly: add the
   beta `0.8.3 (December.3.2026)` block to nightly with the same title, and
   place all further nightly updates under the existing
   `0.8.4 and beyond (Feature roadmap)` block, following the existing format.
2. Commit and push the current version (all working-tree changes) to nightly.
3. Follow-up: run the test suite; relabel stray `0.8.5`/`0.8.6` version
   annotations in test headers to `0.8.4-<date>` with a historical-annotation
   note; export this session summary under `docs/`.

## README restructure (`README.md`)

Nightly previously had an untitled `(ADDED)` block carrying everything since
0.8.2. Diffing it against beta's `0.8.3 (December.3.2026)` block (beta
`c866d71`/`02797b6` state) showed exactly four nightly-only items plus one
spelling difference:

| Difference | Disposition |
| --- | --- |
| `.subset_zscore_minmax()` spelling (beta has the `zcore_minmax` typo) | kept the nightly spelling; the helper is named `zscore_minmax` |
| v3 `sampleIds` regression label-conflict fix (commit `5777073`) | moved to the roadmap block |
| `on_fold_error` contract (commit `7527747`) | moved to the roadmap block |
| v3 test-fold transform fix (commit `fdc3791`) | moved to the roadmap block |
| 3 extra regression-test entries (reg_group / fold_error / T1e-T1f) | moved to the roadmap block |

Edits:

- `(ADDED)` retitled `0.8.3 (December.3.2026)`; after removing the four
  nightly-only items, the block is byte-identical to beta's except the
  deliberate `.subset_zscore_minmax()` spelling fix.
- The `0.8.4 and beyond (Feature roadmap)` block keeps its `(ICEBOX)` sub-label
  (user decision) and gained two subsections matching the beta heading style:
  `Update to rRF-FS and CV-rRF-FS-SVM function(s)` (the three moved fix items)
  and `Other updates` (the three moved regression-test entries).
- Block order is now: `0.8.4 and beyond (Feature roadmap) (ICEBOX)` ->
  `0.8.3 (December.3.2026)` -> `0.8.2 (August.30.2025)` -> ...

## Version convention

- Working tree carried `Version: 0.8.6-20261210` in `RBioFS/DESCRIPTION`;
  reverted to `0.8.4-20261210` per the rule that nightly stays on
  `0.8.4-<YYYYMMDD>` and minor 0.8.x bumps only happen on `master`/`beta`.
- Same label fixed in `AGENTS.md` (the plsda/plsr migration bullet).
- Test-header annotations relabeled in `88ab88b`, each with a `NOTE:` stating
  that version labels are historical annotations:
  - `test-rbioClass_plsda_leakfree_cv.R`: `0.8.5-20261209` -> `0.8.4-20261209`
  - `test-rbioClass_plsda_zscore_minmax.R`: `0.8.6, Phase A` -> `0.8.4-20261210, Phase A`
  - `test-rbioClass_svm_cv_transform.R`: `0.8.5-20261207 correctness fix` ->
    `0.8.4-20261208 correctness fix; found 2026-12-07` (matches the actual
    fix commit `fdc3791`)

## Commit `49935c6` contents (all working-tree changes)

- README update-log restructure (above).
- `rbioClass_plsda()` / `rbioReg_plsr()` migrated to `zscore_minmax()`:
  new `zscore` (default TRUE) / `minmax` (default FALSE) formals, deprecated
  `scale` alias kept; `minmax = TRUE` with validation CV/LOO is a designed
  `stop()`; `rbioClass_plsda_predict()` undefined-variable bug fixed.
  (Details in `AGENTS.md` and the design doc referenced from
  `test-rbioClass_plsda_zscore_minmax.R`.)
- `zcore_minmax` -> `zscore_minmax` rename completed across R sources, man/
  (Rd files renamed via git rename detection) and tests.
- New tests: `test-rbioClass_plsda_leakfree_cv.R`,
  `test-rbioClass_plsda_zscore_minmax.R`; renamed `test-zscore_minmax.R`.
- AGENTS.md / prompts.md updates.

## Validation

- `R CMD INSTALL RBioFS` from the committed source: exit 0, `* DONE (RBioFS)`.
  (The previously installed build was a stale `0.8.6.20261210`; reinstalled so
  the suite ran against the committed `0.8.4-20261210` state.)
- `cd RBioFS/tests && Rscript testthat.R`: **FAIL 0 | WARN 14 | SKIP 0 |
  PASS 306**, exit 0.
  - PASS rose from the 2026-12-08 baseline of 236 via the two new plsda test
    files (leak-free validation CV T1-T6 and the zscore/minmax migration gates).
  - WARN 14 matches the documented pre-existing baseline exactly (5x
    `uni_pcutoff`, 7x `v3_reg_group`, 2x `uni_log2trans`); zero
    "STATS is longer" transform-bug warnings (v3-fix gate holds). The default
    reporter does not dump warning text, so categories were matched by count
    against the AGENTS.md baseline, not individually re-verified.
- The relabel commit (`88ab88b`) is comments-only and was made after the suite
  run; no re-run needed.

## Follow-up: (ICEBOX) / (ADDED) split (commit `a645c8b`)

After the back-port, the user asked for a `(ADDED)` block below the `(ICEBOX)`
block inside `0.8.4 and beyond (Feature roadmap)`, to separate already-made
updates from roadmap items. Status was verified against the codebase before
splitting:

- Moved to `(ADDED)` (implemented in the 0.8.4 cycle, committed + tested):
  the plsda/plsr `zscore_minmax` migration, the three rRF-FS fixes
  (sampleIds regression-label check, `on_fold_error`, v3 test-fold transform)
  and the three regression-test entries under `Other updates`. Content moved
  verbatim; the migration item sits under a new `Update to PLS-DA function(s)`
  subsection in `(ADDED)`.
- Left in `(ICEBOX)` (roadmap): the New PLSR function(s) block (`rbioReg_plsr_predict()`
  does not exist anywhere in the source), the SVM perm plot-name fix, the
  remaining PLS-DA items, and the PCA S3 print / 3D score plot items (no
  `rbiofs_pca` print method in NAMESPACE).
- Stale-entry observation (not changed, pre-date the 0.8.x line per
  `git log -S`): some `(ICEBOX)` entries look already implemented —
  `rbioClass_plsda_roc_auc()` already has `plot.lineSize` (since the 0.6/0.7
  era), `print.rbiomvr_ncomp_select` / `print.rbiomvr_perm` are registered,
  and `rbioReg_plsr()` itself has existed since `f5dc376` (0.7.0b1). Flagged
  for the user; the entries were left untouched.

## Follow-up: bug-fix items to the bottom (commit `4311a7b`)

Audited every update-log subsection for bug-fix items ("A bug fixed ...",
"Fixed a bug ...") not already at the bottom. Moved (pure line moves, verified
as an exact permutation via sorted diff, 15 lines, no wording changes):

- 0.8.4 `(ADDED)` rRF-FS: `on_fold_error` (feature) above the two bug fixes.
- 0.8.3 SVM/SVM-assessment: shap-crash, class-weights, tune.method="boot"
  bugs moved below the e1071mc-unification item.
- 0.8.3 rRF-FS: double-transform, RMSE-summary, pcutoff, outer-loop bugs
  grouped at the bottom (guards worded as "guard"/"return early" kept among
  the non-bug items).
- 0.8.3 Util: fscount_plot and na_summary bugs below Roxygen/Typos items.
- 0.6.3 SVM: two `rbioClass_svm_perm()` bugs below the regression-support
  items; 0.6.3 RF-FS: `rbioFS_rf_SFS_plot()` y-axis bug below "Small syntax
  fixes"; 0.6.2 PLS-DA: verbose bug below the 1sd->1err change; 0.6.1 SVM:
  group-weight bug to the bottom; 0.5.1 PLS-DA: jackknife bug to the bottom.
- Already compliant (untouched): 0.8.4 ICEBOX subsections, 0.8.0 FS, 0.7.2,
  0.7.0 PLS-DA, 0.6.3 PLS-DA, and all versions whose trailing "Bug fixes"
  line is an empty catch-all heading.

Note: the 0.8.3 block now intentionally diverges from beta's README (beta
keeps the pre-reorder order). The stale ICEBOX entries noted above are
unchanged.

## Notes / follow-ups

- `docs/session_*` files are gitignored (root `.gitignore`), so this summary
  is exported but not committed, consistent with prior session docs.
- The beta README still carries the `.subset_zcore_minmax()` /
  `zcore_minmax` spelling typo in its 0.8.3 block; nightly now has the correct
  spelling. If beta is ever re-synced from nightly, that line will differ by
  design.