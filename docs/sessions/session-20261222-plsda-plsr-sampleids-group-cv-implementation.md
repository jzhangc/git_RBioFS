# Session summary: PLS-DA / PLSR group-aware validation CV `sampleIds` — implementation

Date: 2026-12-22
Branch: `nightly` (from `5b8ed6b`)
Version: `0.8.4-20261218` → `0.8.4-20261222`
Plan: `docs/sessions/session-20261222-plsda-plsr-sampleids-group-cv-plan.md` (origin: NMT Phase 5 D5-A / bug M-F6)
Status: **implemented in the working tree, NOT committed** (per instruction).

## 1. What was implemented

`rbioClass_plsda()` and `rbioReg_plsr()` gained a `sampleIds` formal (after `...`,
before `verbose`; name-only, zero positional-argument breakage; decision D-sig).
With repeated IDs and `validation = "CV"`, a guard block (v3 wording mirror) runs,
then the new internal helper `.assign_group_segments()` (in `R/rbioUtil.R`, sharing
`.assign_group_folds_stratified`/`.assign_group_folds_simple` with
`rbioClass_svm_ncv_fs_v3`) computes a row-index segment list handed to the existing
`plsr()` call as `segments = <list>`. `pls:::mvrCv` takes list segments as-is
(attr type "user supplied"; `segment.type` is not passed on the group branch), so
the per-segment leak-free center + z-score protocol is unchanged — same `mvrCvSeg`
code path. New object items: `sampleIds` (coerced character vector or NULL) and
`validation_grouped` (logical; always assigned post-fix = the generation marker).

- **D-loo:** `validation = "LOO"` + supplied `sampleIds` → `stop()`; the message
  explains pls hardcodes row-level jackknife segments and points to
  `validation = "CV"`.
- **Guards:** length stop, type stop + `as.character()` coercion, same-ID-different-label
  stop (PLS-DA only; within-subject y variation is legitimate for regression),
  unique-IDs < segments warning. Minmax precedence unchanged (the minmax stop fires
  first, per G6e/R6d).
- **No-op gating:** all-unique IDs → group path not engaged (`validation_grouped = FALSE`);
  the `sampleIds = NULL` path is byte-identical (row-level `plsr()` call untouched).
- **Perm wiring (`rbioClass_plsda_perm` / `rbioReg_plsr_perm`):** `sampleIds` formal
  after `perm.plot`, before `...` (byte-mirror of `rbioClass_svm_perm`). Resolution:
  explicit override → `object$sampleIds` (with a length-vs-training-rows stop for
  explicit vectors). **Strict D-P3:** repeated IDs forward the IDs into the refits;
  all-unique/absent IDs forward `NULL` (byte-identical to the pre-change refits).
  Classification `by_y` = SUBJECT-level label permutation (permute the subject→label
  map; all rows of a subject share one permuted label — mirrors
  `rbioClass_svm_perm` T2). Regression `by_y` = row-level label permutation with
  forwarded IDs. PLS-DA `by_feature_per_y` rebuilt order-preserving (the 2026-12-18
  SVM fix pattern: permute columns within each class block, keep source row order;
  the old `foreach %do% rbind` version reordered rows into class blocks).
- **D-legacy:** perm on an object lacking `validation_grouped` with no resolvable
  IDs warns once ("predates the group-aware validation CV feature ... p-value is
  optimistic"); results are still produced; refits stay row-level.
- **vip-bootstrap limitation:** `rbioReg_plsr_vip()` bootstrap refits stay row-level
  (only `scores`/`loading.weights` are consumed); documented in roxygen, cluster
  bootstrap noted as an ICEBOX candidate. Out of code scope.

## 2. Red/green record (TDD, plan §5)

Test-run pattern (CWD `RBioFS/tests/`):
`Rscript -e 'library(testthat); library(RBioFS); set_max_fails(Inf); test_file("testthat/<file>", reporter="silent")'`

### Batch 1 — `test-rbioClass_plsda_sampleids.R` (classification model fn)
- RED (vs installed 0.8.4-20261218): 13 tests / **23 failed** / 0 errors / 20 passed.
  Deviation from plan §5 prediction recorded: `sampleIds` does NOT produce
  "unused argument" — `plsr` has `...`, so the argument flows into pls dots and
  crashes inside fitFunc (`eigen(...): infinite or missing values in 'x'` for
  simpls; `W[, a] <- w.a: replacement has length zero` for oscorespls) or is
  silently ignored. G1/G4/G7 were green pre-edit by design (no-op/reference
  gates).
- Implementation: `.assign_group_segments` helper; guard block in
  `rbioClass_plsda` (after the minmax stop, before `## data processing`); group
  branch in the `plsr()` call; object fields; roxygen.
- GREEN: 13 tests / **0 failed** / 0 errors / 42 passed.
- No-op proof (untouched, re-run): `test-rbioClass_plsda_leakfree_cv.R` 12 passed,
  `test-rbioClass_plsda_zscore_minmax.R` 58 passed,
  `test-perm_legacy_object_guard.R` 19 passed.

### Batch 2 — `test-rbioReg_plsr_sampleids.R` (regression twin)
- RED: 12 tests / **25 failed** / 0 errors / 19 passed.
- Implementation mirrors Batch 1 in `R/rboReg_plsr.R` (no label-conflict check;
  `.assign_group_folds_simple` greedy assignment; empty segments tolerated).
- GREEN: 12 tests / **0 failed** / 0 errors / **44 passed**.

### Batch 3 — perm gates (P1–P5 in the plsda file, RP1/RP2/RP4/RP5 in the plsr file)
- RED (source edits in working tree but not yet installed; installed perm formals
  confirmed without `sampleIds`): plsda file 19 tests / 8 failed / **1 error**
  (P3's subject-constancy expectation failed as designed: "Expected `labs` to
  have length 1") / 61 passed; plsr file 16 tests / 5 failed / 0 errors / 56 passed.
- Implementation: perm signatures, ID-resolution blocks, D-legacy warning,
  subject-level `by_y` (plsda), row-order-preserving `by_feature_per_y` rebuild,
  `sampleIds = refit_sampleIds` forwarding in all refit closures.
- GREEN: plsda file **95 passed**, plsr file **61 passed**, 0 failed / 0 errors;
  all pre-existing perm-touching files re-run green untouched
  (`test-rbioReg_plsr_perm_verbose.R` 8, leakfree 12, zscore_minmax 58, legacy
  guard 19).

### Bookkeeping (Batch 4)
- Roxygen regenerated (`roxygen2::roxygenise("RBioFS")`, roxygen2 8.1.2): wrote
  `rbioClass_plsda.Rd`, `rbioClass_plsda_perm.Rd`, `rbioReg_plsr.Rd`,
  `rbioReg_plsr_perm.Rd`, `rbioReg_plsr_vip.Rd`, new
  `dot-assign_group_segments.Rd`. NAMESPACE unchanged.
- README: feature entry + sub-entries (10-space hierarchy) at the top of
  `(ADDED)` → `Update to PLS function(s)`; the plsda `by_feature_per_y` row-order
  bug-fix entry at the BOTTOM of the subsection (codified bug-fix convention).
- DESCRIPTION Version → `0.8.4-20261222`. AGENTS.md contract paragraph +
  Validation-section update.

## 3. Final verification

- Full suite (CWD `RBioFS/tests/`, `test_dir`): **FAIL 0 / PASS 567 / WARN 16 /
  SKIP 0** (baseline 2026-12-22 was FAIL 0 / PASS 411 / WARN 16; delta +156
  expectations, all from the two new files). Superseded by the post-review
  state in §7: **FAIL 0 / PASS 585 / WARN 16 / SKIP 0** (+174).
- Warning audit: the 16 warnings are exactly the pre-existing documented set —
  `v3_reg_group` 7, `uni_pcutoff` 5, `zscore_minmax` P2/P2b 2, `uni_log2trans` 2 —
  **zero from the new files** (all deliberate warnings captured in-test).
- `R CMD build RBioFS` → `RBioFS_0.8.4-20261222.tar.gz` (no parse_Rd hang);
  `R CMD INSTALL` of the tarball DONE; full suite re-run against the installed
  tarball: identical 0/567/16/0.

## 4. Plan-gap evidence (documented, not improvised around)

1. **Empty validation segments + classification.** The plan's warning case
   ("unique IDs < segments → warning, some segments empty") assumes continuation,
   but `pls:::mvrCvSeg` builds a segment's training set as `X[-seg, ]`, which is
   ZERO rows for an empty `seg` (`-integer(0)` is `integer(0)`). For
   `rbioClass_plsda` (multi-column dummy Y) the fit then errors inside pls after
   the warning fires ("infinite or missing values in 'x'" from eigen). Regression
   (single response column) tolerates empty segments (zero PRESS contribution).
   Plan §1.1's live probe never tested empty segments. Resolution per the plan's
   mandate: keep the planned warning verbatim (no `stop()`), document the
   constraint in roxygen (`@details` note (ii)), and assert the contract in tests:
   G6c asserts warning-then-error for classification; R6b asserts
   warning-then-completes for regression.
2. **D-legacy discriminator.** The plan's literal discriminator for pre-feature
   perm objects ("no `sampleIds` field") is not implementable: R lists cannot
   hold a NULL field, so every model fitted without IDs would match and the
   warning would fire suite-wide (WARN-count drift). Used instead the always-
   assigned post-fix marker `validation_grouped` (NULL only on pre-feature saved
   objects). Verified: the existing `m_legacy` shape in
   `test-rbioClass_plsda_zscore_minmax.R` retains `validation_grouped`, so no
   pre-existing test drifts.
3. **Batch 1 RED deviation** ("unused argument" vs pls-dots crash) — recorded
   above; behavior of the fix is unaffected.

## 5. Files changed (working tree, uncommitted)

- `RBioFS/R/rbioUtil.R` — new internal `.assign_group_segments()`.
- `RBioFS/R/rbioClass_plsda.R` — model fn formal + guard + group branch + fields
  + roxygen; perm fn formal + resolution + D-legacy warning + subject-level
  `by_y` + order-preserving `by_feature_per_y` + refit forwarding + roxygen.
- `RBioFS/R/rboReg_plsr.R` — regression twin (model fn + perm fn + vip-bootstrap
  limitation note + roxygen).
- `RBioFS/man/*.Rd` — 5 regenerated files + new `dot-assign_group_segments.Rd`
  (NAMESPACE unchanged; no hand-edits).
- `RBioFS/tests/testthat/test-rbioClass_plsda_sampleids.R` — new, 19 tests
  (G1–G7b, P1–P5).
- `RBioFS/tests/testthat/test-rbioReg_plsr_sampleids.R` — new, 16 tests
  (R1–R7b, RP1/RP2/RP4/RP5).
- `RBioFS/DESCRIPTION` — Version `0.8.4-20261222`.
- `README.md` — `(ADDED)` PLS-subsection entries (feature + bug-fix).
- `AGENTS.md` — contract paragraph + Validation-section update.
- Pre-existing, unrelated to this work: modified `docs/prompts.md`; untracked plan doc.

## 6. Downstream NMT follow-up checklist (plan §8, copied)

1. Wire IDs into the PLS call sites: `R_files/plsda_val_svm.R`,
   `R_files/cv_plsda_val_svm.R` (and the reg twins
   `cv_reg_plsr_val_svm.R` + reg classification scripts): pass
   `sampleIds = svm_m$sampleIds` to every `rbioClass_plsda`/`rbioReg_plsr` call.
   Perm calls need no change if they rely on `object$sampleIds` resolution, but an
   explicit forward is preferred for clarity.
2. Version gate on `packageVersion("RBioFS") >= "0.8.4.20261222"` (the D4
   pattern), with a clear message when the installed package predates the feature.
3. Retire the M-F6 carve-out: AGENTS.md leakage paragraph, README ICEBOX "Known
   limitations" bullet, and the assessment addendum note — after a repeated-ID PLS
   canary shows the numbers **move** (group-aware null ⇒ changed p-values/RMSEP;
   that is the point) and the row-level baselines are re-recorded.
4. Re-run `run_canaries.sh` + `run_predict_smoke.sh` + conn-reg suite; expect PLS-DA
   numbers on repeated-ID canaries to change (document new baselines; RG
   bit-identity gates for non-PLS paths must hold).

## 7. Post-review fixes and final state (2026-12-22, independent verification + code review)

The implementation was independently re-verified (anchors, suite, build) and sent
to a code review, which returned **approve-with-fixes**. Two source-level fixes
and five review follow-ups were applied; everything below is in the same
uncommitted working tree.

### 7.1 Fix 1 (review W1 + independent-verification finding): `group_mean_y` mispairing in `.assign_group_segments`

The plan's regression branch built `group_mean_y` with
`vapply(split(seq_along(sampleIds), sampleIds), ...)` while `groups` is
`unique(sampleIds)` (first-appearance order). `.assign_group_folds_simple`
pairs `groups[j]` with `group_mean_y[j]` **positionally**, and `split()`
returns elements in SORTED level order — so whenever the IDs' first-appearance
order differs from sorted order (the standard `paste0("s", 1:12)` fixture:
sorted `s1,s10,s11,s12,s2,...` vs appearance `s1,s2,...,s12`), every group is
balanced with the WRONG mean. Evidence (probe, pre-fix): with IDs
`c("s3","s1","s2",...)` and group means 9/1/5, the pre-fix code paired
`s3 <-> 1`, `s2 <-> 9` and put the `s2` rows in segment 1 instead of the `s3`
rows. The partition stays group-intact (no leakage), but the documented
greedy-mean-balancing protocol was silently wrong — and the new test fixtures
all hit the mispaired path (their gates only asserted self-consistency, so
they passed anyway). **Fix:** name-based lookup —
`rows_by_id <- split(seq_along(sampleIds), sampleIds)` then
`group_mean_y <- vapply(groups, function(g) mean(y[rows_by_id[[g]]]), numeric(1))`
(rbioUtil.R). **Gate R8** (test-rbioReg_plsr_sampleids.R) pins the exact
correct assignment plus a non-vacuity assertion against the pre-fix outcome;
red baseline recorded (pre-fix probe output above). **Adjacent issue (report
only, NOT changed):** `rbioClass_svm_ncv_fs_v3` (`rbioClass_svm.R:1852`)
carries the identical latent pattern (`unique_groups` + `sapply(split(...))`);
fixing it would change v3's outer-fold assignment numbers, out of scope for
this batch.

### 7.2 Fix 2 (review W1): NA-in-`sampleIds` guard

Neither guard block checked `anyNA()`. Classification: `fold[sampleIds]`
yields `NA` for NA-ID rows, `which(seg == s)` silently drops them from EVERY
validation segment (a protocol deviation in a leakage-control feature), and
the `tapply()` label-conflict check treats `NA` as a pseudo-group.
Regression: the group-mean lookup fails with a cryptic subscript error.
**Fix (documented deviation from the plan's "verbatim v3 mirror" — v3 lacks
the guard, report-only there):** both guard blocks now
`stop("sampleIds must not contain NA values.")` after the type check /
`as.character()` coercion; `@param sampleIds` documents the constraint.
Gates: G6a/R6a NA-stop expectations.

### 7.3 Review follow-ups applied

- **S1 (gate):** `validation = "none"` + IDs stores the IDs with
  `validation_grouped = FALSE`, no validation object, no group message —
  pinned by new gates **G6g** (plsda) and **R6f** (plsr).
  Also recorded: the implementation conditions the unique-IDs < segments
  warning AND the "Group-aware fold assignment: ON" message on
  `validation == "CV"` (plan §3.2 item 6 words the message condition as
  "IDs supplied AND not all unique", not CV-restricted); defensible — no
  assignment happens with `"none"` — and now test-pinned.
- **S2 (gate):** plan §7's many-rows-subject ncomp-reduction risk now has a
  gate, **G6h**: a 27-row subject (30 rows total, segments = 3) forces
  `mvrCv`'s `ncomp` reduction (30 - 27 - 1 = 2 < 3, seed-independent); the
  test asserts pls's `ncomp' reduced` warning passes through, the reduced
  `validation$ncomp`, and the group contract (all 27 rows in ONE segment).
- **S3 (scope note on record):** the plan's "zero positional breakage"
  claim holds strictly for the two MODEL functions (`sampleIds` after `...`).
  For the two PERM functions the formal sits after `perm.plot`, BEFORE `...`,
  so a caller passing 5+ positional args would previously have had arg 5 land
  in `...` and now binds to `sampleIds`. Accepted via the byte-mirror of the
  pre-existing `rbioClass_svm_perm` signature; the review verified zero
  internal positional callers (all in-package calls are by name).
- **S4 (test hygiene):** P4/P5/RP4/RP5 now `rm()` their `m_legacy_perm`
  `.GlobalEnv` export so it does not leak between tests.
- **S5 (ordering note):** the D-loo stop runs BEFORE the same-ID-different-
  label check (plan §3.2 enumerates label-conflict as item 3, LOO as item
  5); for LOO + conflicting IDs the user sees the LOO stop. Harmless, and v3
  does not follow the plan's enumeration order either.

### 7.4 Documentation refresh (review W2)

Roxygen regenerated (the `@param sampleIds` NA note + the earlier
`(iii)`->`(ii)` numbering typo fix in the plsda `@details`); README unchanged
by the review fixes; AGENTS.md contract paragraph and Validation-section
counts updated to the post-review state.

### 7.5 Final verified state (post-review)

- New test files: `test-rbioClass_plsda_sampleids.R` 21 tests,
  `test-rbioReg_plsr_sampleids.R` 18 tests; combined 174 expectations,
  0 failed, 0 warnings leaked.
- Full suite (independent re-run, CWD `RBioFS/tests/`):
  **FAIL 0 / PASS 585 / WARN 16 / SKIP 0** (baseline 411/16; the 16 warnings
  are exactly the pre-existing documented set, zero from the new files).
- `R CMD build RBioFS` -> `RBioFS_0.8.4-20261222.tar.gz` (post-review build,
  no parse_Rd hang); `R CMD INSTALL` of the source tree DONE; suite re-run
  against that install: identical counts.
- Review verdict: **approve-with-fixes**; both required fixes (W1 NA guard,
  W2 doc refresh) and all five suggestions (S1-S5) are applied as recorded
  above. Remaining known limitations (deliberate, documented): v3's latent
  `group_mean_y` mispairing (report-only); vip bootstrap stays row-level
  (ICEBOX); `rbioReg_plsr_predict` still unimplemented (pre-existing).