# Plan: `sampleIds`/group support for `rbioClass_plsda` / `rbioReg_plsr` validation CV

## Metadata

- **Date:** 2026-12-22
- **Status:** plan (not implemented); awaiting maintainer sign-off on the three open decisions (§4)
- **Base:** `nightly` @ `5b8ed6b` (package version `0.8.4-20261218`)
- **Origin:** RBioFS feature request recorded in NMT Phase 5 batch 5d
  (`git_nmt_commandline/docs/sessions/session-20261222-phase5_execution_summary.md`,
  decision D5-A; bug M-F6 in
  `git_nmt_commandline/docs/sessions/session-20261215-classification_bug_assessment.md`).
  NMT context: with repeated sampleids, `pls::mvrCv` cuts random row segments, so
  PLS-DA/PLSR validation numbers (ncomp selection, permutation p-values, AUC) are
  optimistic; the SVM paths are already group-aware (`rbioClass_svm_ncv_fs_v3`,
  the 2026-12-18 perm fix).
- **Naming/behavior mandate (maintainer, 2026-12-22):** the group-aware feature must
  follow the utility and naming conventions of the `rbioClass_svm` family: formal name
  `sampleIds`, the v3 validation/guard block and message wording, the
  `.assign_group_folds_stratified` / `.assign_group_folds_simple` helpers from
  `R/rbioUtil.R`, storage of `object$sampleIds`, and the
  `rbioClass_svm_perm` ID-resolution/pass-through pattern.

## 1. Evidence gathered (verified 2026-12-22)

### 1.1 The implementation lever: pls accepts user-supplied segments (empirically verified)

`pls:::mvrCv` (the engine behind `plsr(..., validation = "CV")`) branches on
`is.list(segments)`: a list of validation-row index vectors is taken as-is (attr
`type` = `"user supplied"`); only non-list input triggers `cvsegments()`
random/consecutive/interleaved cutting. `pls::mvr` has **no** `segments` formal, so a
`segments` argument supplied to `plsr()` flows through `...` into `mvrCv`. The pls LOO
branch itself uses this contract internally (`segments <- as.list(1:nobj)`).

Live probe (R 4.6, installed pls): `plsr(Y ~ x, ncomp = 3, validation = "CV",
segments = <5-element list of 12-row index vectors>, jackknife = TRUE)` runs, and
`fit$validation` has **identical** names (`method pred coefficients gammas PRESS0 PRESS
adj segments ncomp`) and identical `pred`/`PRESS` dims vs the numeric-segments path;
`pls::RMSEP()` consumes it without change.

**Consequence:** the whole feature reduces to (i) computing a group-aware segment list
and (ii) handing it to the existing `plsr()` call. Every downstream consumer
(`MSEP`/`RMSEP`, `rbioClass_plsda_ncomp_select` / `rbioReg_plsr_ncomp_select`,
`rbioClass_plsda_roc_auc`, `rbioReg_plsr_perm` / `rbioClass_plsda_perm`,
`rbioReg_svm_r2`-style metric wrappers, the sem/df lines that read
`length(object$validation$segments)`) works unchanged, and the per-segment leak-free
center+z-score protocol of the 2026-12-09 fix is preserved bit-for-bit because it is
the same `mvrCvSeg` code path. No `:::` into pls is needed.

Residual risk: the list-segments contract is documented pls behavior only implicitly
(the `is.list` branch). Mitigation: gate G2/G4 in §6 pin the object structure and the
PRESS numerics against a manual reference, so any future pls change that alters this
contract fails the suite, not silently in production.

### 1.2 Downstream consumers of `object$validation` (enumerated)

- `pls::MSEP.mvr` → `mvrValstats`: CV estimate reads `validation$PRESS0` +
  `validation$PRESS[, ncomp]`; adjCV additionally reads `validation$adj[, ncomp]` +
  train SSE. All produced by `mvrCv` regardless of segment source.
- `rbioClass_plsda_ncomp_select` (`rbioClass_plsda.R:571-621`): `RMSEP(object)` plus
  `object$validation$pred` and `object$dummy_y` for the `1err`/`randomization` methods.
- `rbioClass_plsda_roc_auc` (~`rbioClass_plsda.R:595` pattern): CV predictions from
  `object$validation$pred`.
- `rbioClass_plsda_perm` (`rbioClass_plsda.R:769-890`): `RMSEP(object)`; refits pass
  `segments = length(object$validation$segments)` and
  `segments.type = object$validation_segments_type`. **Refits currently drop group
  information** — this is the perm-wiring work (§3.4).
- `rbioReg_plsr_perm` (`rboReg_plsr.R:469-475`): same refit pattern.
- sem/df (`rbioClass_plsda.R:1307-1309`): `length(object$validation$segments)`.
- `rbioReg_plsr_vip` bootstrap (`rboReg_plsr.R:642-675`): refits
  `rbioReg_plsr(boot.X, boot.Y, validation = "CV")` on row-level bootstrap resamples;
  only `scores`/`loading.weights` are consumed (the bootstrap CV block is not a
  reported number). Out of scope, documented (§4 D-vip).

### 1.3 Existing conventions to mirror (rbioClass_svm family mandate)

- Formal name/placement: `sampleIds = NULL`; validation block pattern at
  `rbioClass_svm.R:189-221` (length stop, type stop, `as.character()` coercion) and
  v3's block at `rbioClass_svm.R:1811-1843` (unique-group count warning,
  same-ID-different-label stop for classification).
- Fold utilities: `.assign_group_folds_stratified(sampleIds, y, cross.k, class_table)`
  (classification; per-class group shuffling) and `.assign_group_folds_simple(groups,
  group_mean_y, cross.k)` (regression; greedy mean-balancing), both in `R/rbioUtil.R`
  (lines 766-811), exactly as v3 calls them at `rbioClass_svm.R:1849-1861`.
- Object storage: `m$sampleIds <- sampleIds` (`rbioClass_svm.R:294`); verbose message
  "Group-aware fold assignment: ON" with total/unique counts (v3 convention,
  `docs/prompts.md` line 39).
- Perm resolution: `rbioClass_svm_perm` (`rbioClass_svm_assessment.R:1491-1535`):
  formal `sampleIds = NULL` placed after `perm.plot` before `...`; explicit vector
  overrides `object$sampleIds`; length check against training rows; repeated-ID gate
  (`grp_repeated`) drives strict no-op pass-through (all-unique IDs forward `NULL`,
  D-P3); subject-level `by_y` label permutation for classification; row-level `by_y`
  with forwarded IDs for regression; boot/edge-case warnings via
  `withCallingHandlers`-friendly `warning()` calls.

### 1.4 Constraints from the current PLS code

- `rbioClass_plsda` / `rbioReg_plsr` both call
  `plsr(Y ~ X, data = model_dfm, ..., validation = validation, segments = segments,
  segment.type = segments.type, jackknife = TRUE, ...)` (plsda lines 140-149; plsr
  lines 133-141). The group path replaces the `segments`/`segment.type` pair with the
  computed list; `jackknife = TRUE` and everything else stay.
- LOO branch (`validation == "LOO"`) hardcodes row-level jackknife inside `pls::mvr`
  (no user-segment injection point) → open decision D-loo (§4).
- `minmax = TRUE` already requires `validation = "none"` (stop at
  `rbioClass_plsda.R:102-107`); orthogonal to this feature, no interaction.
- mvrCv reduces `ncomp` to `min(ncomp, nobj - max(segment lengths) - 1)`; large
  subjects enlarge the max validation segment and can trigger pls's existing
  "`ncomp' reduced" warning. Document, do not suppress.
- The classification group assignment consumes RNG (`sample()` inside
  `.assign_group_folds_stratified`); the regression greedy assignment is deterministic
  up to tie order. Reproducibility via `set.seed()` must be documented (the row-level
  path also consumes RNG through `cvsegments()`, so seeding semantics are unchanged).

## 2. Scope

**In scope (this package):**

1. `sampleIds = NULL` formal + validation guards + group-aware validation-segment
   computation for `rbioClass_plsda` and `rbioReg_plsr` (`validation = "CV"`).
2. New object fields: `object$sampleIds`, `object$validation_grouped` (logical).
3. Perm wiring in `rbioClass_plsda_perm` and `rbioReg_plsr_perm`: ID resolution
   (explicit override → `object$sampleIds`), subject-level `by_y` permutation for
   classification, strict D-P3 no-op gating, refit pass-through, legacy-object warning.
4. Roxygen (`@param sampleIds`, `@details` group protocol + LOO/minmax/ncomp-reduction
   notes), `man/` regeneration, README update-log entry, AGENTS.md update.
5. New test files + full-suite gate (§6).

**Out of scope (record, do not build):**

- `legacy.R` (`rbioClass_svm_ncv_fs_legacy` and any legacy PLS path): frozen by
  convention.
- Group-aware bootstrap in `rbioReg_plsr_vip` (row-level bootstrap is a different
  resampling unit; a cluster bootstrap would be a new feature — ICEBOX candidate).
- `rbioClass_plsda_predict` / `rbioReg_plsr_predict` / scoreplots / TU-plots: consume
  the full-model fit or `validation$pred`; no change needed.
- NMT-side wiring (separate repo; §8 records the follow-up).
- e1071mc changes: none (this feature never touches the SVM path).

## 3. Design

### 3.1 API (both model functions)

New formal, inserted **after `...`, immediately before `verbose`**:

```r
rbioClass_plsda <- function(x, y, ncomp = ..., method = "simpls",
                            scale = TRUE, zscore = TRUE, minmax = FALSE,
                            validation = c("none", "CV", "LOO"),
                            segments = 10, segments.type = "random",
                            jackknife = TRUE, ...,
                            sampleIds = NULL,        # NEW
                            verbose = TRUE)
```

Rationale for placement (decision D-sig, §4): arguments following `...` are matched by
exact name only, so **zero positional-argument breakage** for existing callers (NMT
calls everything by name; third parties may pass `verbose` positionally within the old
contract). This still satisfies "before the final `verbose` arg", the family convention.
Document in roxygen that `sampleIds` must be supplied by name. Same insertion for
`rbioReg_plsr` and for both perm functions (perm: after `perm.plot`, before `...`,
byte-mirroring `rbioClass_svm_perm`'s signature — safe there because every formal
after that `...` is name-only anyway).

### 3.2 Validation guard block (verbatim mirror of v3, `rbioClass_svm.R:1811-1843`)

Executed up front in `rbioClass_plsda` / `rbioReg_plsr` when `!is.null(sampleIds)`:

1. `length(sampleIds) != nrow(x)` → `stop("sampleIds must have the same length as the
   number of rows in x.")` (v3 wording; plsda's `nrow(x)` is available before the
   data.frame coercion — place the guard after the x-class check, before `y` coercion).
2. Type check → `stop("sampleIds must be a character, factor, or numeric vector.")`;
   coerce `sampleIds <- as.character(sampleIds)`.
3. Classification only: same-ID-different-label → `stop("Samples with the same sample
   ID have different class labels (IDs: ...). Samples sharing the same sample ID must
   have the same class label for proper cross-validation.")` (v3 wording verbatim;
   uses the factor `y` after coercion, before dummification).
4. `length(unique(sampleIds)) < segments` (only when `validation == "CV"`) →
   `warning("Number of unique sample IDs (n) is less than segments (k). Some
   validation segments will be empty.")` (v3 wording adapted `cross.k`→`segments`).
5. `validation == "LOO"` + supplied `sampleIds` → per decision D-loo (§4).
6. Verbose message (v3 convention): when IDs are supplied AND not all unique,
   `cat("Group-aware fold assignment: ON (", n_total, " samples, ", n_unique,
   " unique IDs)\n")`. When all IDs are unique: no group path engaged; behavior must
   be **byte-identical to the row-level path** (forward `segments`/`segment.type` to
   plsr exactly as today; store `object$sampleIds` as supplied, `validation_grouped =
   FALSE` — see the D-P3 analogy in §3.4 for why the no-op gating is strict).

### 3.3 Group-aware segment computation (the only new computation)

Internal helper in `R/rbioUtil.R` (single responsibility, shared by both model
functions; naming follows the `.assign_group_folds_*` family):

```r
#' @title .assign_group_segments
#' @description Internal helper: row-index segment list (validation rows per
#'    segment) for group-aware pls validation CV. Classification uses
#'    .assign_group_folds_stratified(); regression uses
#'    .assign_group_folds_simple() with group-mean y, exactly as
#'    rbioClass_svm_ncv_fs_v3 assigns its outer folds.
.assign_group_segments <- function(sampleIds, y, k, model_type) {
  groups <- unique(sampleIds)
  if (model_type == "regression") {
    fold <- .assign_group_folds_simple(
      groups = groups,
      group_mean_y = vapply(split(seq_along(sampleIds), sampleIds),
                            function(idx) mean(as.numeric(y[idx])), numeric(1)),
      cross.k = k)
  } else {
    fold <- .assign_group_folds_stratified(
      sampleIds = sampleIds, y = factor(y), cross.k = k, class_table = table(y))
  }
  seg <- fold[sampleIds]                      # row -> segment (named vector dropped)
  lapply(seq_len(k), function(s) which(seg == s))
}
```

Notes:

- The returned list is passed to `plsr()` as `segments = <list>` and
  `segment.type` is **not** passed on the group path (mvrCv ignores it for lists and
  sets attr `type` = "user supplied"). `object$validation_segments_type` is still
  stored as the user supplied value for backward compat, and the new
  `object$validation_grouped <- TRUE` flag marks the group path.
- Classification stratification is at group level via the existing helper: each class's
  groups are shuffled into `1:k` — same protocol as v3, so PLS-DA outer validation and
  v3 outer CV agree on what "group-aware" means in this package.
- Regression group means computed with base R (`split`/`mean`), no tidyverse (repo
  rule).
- No new warnings inside `mvrCv`; pls's own "`ncomp' reduced" warning passes through
  untouched (documented in roxygen).

### 3.4 Perm wiring (both `*_perm` functions; mirror `rbioClass_svm_perm`)

1. New formal `sampleIds = NULL` after `perm.plot`, before `...` (signature byte-mirror
   of `rbioClass_svm_perm`).
2. Resolution block (verbatim pattern from `rbioClass_svm_assessment.R:1516-1535`):

   ```r
   grp_ids <- if (!is.null(sampleIds)) {
     if (length(sampleIds) != nrow(object$inputX))
       stop("sampleIds must have the same length as the number of rows in the model's training data (", nrow(object$inputX), ").")
     sampleIds
   } else object$sampleIds          # NULL on legacy objects
   ```

3. Legacy-object warning (new, plsda+plsr): when `is.null(grp_ids)` **and** the object
   has no `sampleIds` field (pre-fix objects), emit a `warning()` that the stored
   validation CV was row-level; if the data contains repeated subjects the p-value is
   optimistic, and `sampleIds` can be supplied explicitly to regenerate a group-aware
   null. Wording parallels the existing pre-20261209 leaky-CV guard at
   `rbioClass_plsda.R:787-792` (decision D-legacy, §4: warn vs stay silent).
4. Repeated-ID gate: `grp_repeated <- !is.null(grp_ids) && length(unique(grp_ids)) <
   length(grp_ids)`.
   - **Classification `by_y`:** permute at the SUBJECT level — build the
     subject→label map, permute the map, project back to rows (`perm_y[rows of
     subject] <- permuted label`), so refits never violate the same-ID-same-label
     contract. Mirrors `rbioClass_svm_perm` T2 semantics.
   - **Regression `by_y`:** row-level label permutation (unchanged), IDs forwarded.
   - **`by_feature_per_y`:** keep the current class-block semantics but rebuild the
     permuted X **preserving source row order** (the 2026-12-18 fix pattern: permute
     column values within each class block, rbind blocks in original order), so rows
     stay paired with their IDs and group segments remain valid.
   - Refit calls gain `sampleIds = if (grp_repeated) grp_ids else NULL`
     (**strict D-P3 no-op gating**: all-unique IDs forward `NULL` → byte-identical
     refits to the pre-change behavior; do NOT forward unconditionally).
5. No `tune.method`/`n_cores` forwarding needed (no analogue in the PLS family);
   `parallelComputing`/`n_cores`/`clusterType` plumbing is untouched. The `.packages`
   vector in the `%dopar%` path already carries `"RBioFS"`.

### 3.5 Object fields and backward compatibility

- New fields on `rbiomvr` objects from both model functions:
  `sampleIds` (coerced character vector or `NULL`) and `validation_grouped` (logical;
  `FALSE` when `sampleIds` is NULL or all-unique, or `validation != "CV"`).
- All readers of old objects keep working: consumers key off `object$validation$*`
  (unchanged shape) and use `is.null()` fallbacks for the new fields
  (`isTRUE(object$validation_grouped)`).
- Legacy perm objects (no `sampleIds` field): `object$sampleIds` → `NULL` →
  row-level refits, exactly as today, plus the D-legacy warning.
- No changes to `print`/`summary` methods required in this batch; if a
  `print.rbiomvr` exists that enumerates fields, add the two new fields there
  (verify during implementation).

## 4. Open decisions for maintainer sign-off (recommendations first)

- **D-loo — `validation = "LOO"` + supplied `sampleIds`.** `pls::mvr` hardcodes
  row-level jackknife segments for LOO (no injection point), so group-aware LOO would
  require a manual replica of the jackknife PRESS/adj machinery — disproportionate.
  **Recommendation: `stop()`** with a message pointing to `validation = "CV"` (the
  fixed path). Safe because `sampleIds` is a brand-new formal: no existing caller can
  hit the stop. Alternative: warn + run row-level (consistent with the v1/v2
  "inner-CV-only" warning style, but it would recreate the M-F6 silent-optimism
  failure mode for LOO users; not recommended).
- **D-sig — formal placement.** **Recommendation: after `...`, before `verbose`**
  (§3.1) for the two model functions; after `perm.plot` before `...` for the two perm
  functions (byte-mirroring `rbioClass_svm_perm`). Zero positional breakage either
  way. Alternative (insert before the `...`, like `rbioClass_svm` did for
  `n_cores`/`zscore`/...): marginally more consistent with the SVM precedent's
  letter, but shifts the positional contract for callers passing >10 positional args.
- **D-legacy — perm warning on objects without stored IDs.** **Recommendation: warn
  once** (wording per §3.4.3), because the whole point of D5-A was that silent
  optimism is unacceptable; the warning costs nothing on current objects (field is
  always stored post-fix) and fires only on pre-fix saved models. Alternative: stay
  silent (the existing pre-20261209 leaky-CV guard already fires for the older
  generation, but not for 20261209-20261221 objects that simply never had IDs).

## 5. Implementation batches (TDD; red baselines recorded before each source edit)

**Batch 1 — model functions + helpers (classification first).**

1. Write `RBioFS/tests/testthat/test-rbioClass_plsda_sampleids.R` (gates G1-G6, §6).
   Record the red baseline: every test that drives the new formal fails with
   "unused argument" / missing-arg errors before any source edit.
2. Implement `.assign_group_segments` in `R/rbioUtil.R` (§3.3), the guard block
   (§3.2), the segment computation + `plsr()` call-site change in
   `rbioClass_plsda` (§3.3), object fields (§3.5), roxygen.
3. Green: `test-rbioClass_plsda_sampleids.R` fully green; the pre-existing
   `test-rbioClass_plsda_leakfree_cv.R`, `test-rbioClass_plsda_zscore_minmax.R`,
   `test-perm_legacy_object_guard.R` unchanged and green (row-level no-op proof).

**Batch 2 — regression twin.**

4. `test-rbioReg_plsr_sampleids.R` (mirrors Batch 1 gates with the regression
   assignment: `.assign_group_folds_simple`, determinism, no label-conflict stop).
   Red baseline recorded, then implement in `rboReg_plsr.R`. Note the file name typo
   (`rboReg_plsr.R`, missing the `i`) is pre-existing; do not rename in this batch.

**Batch 3 — perm wiring.**

5. Extend `test-rbioClass_plsda_sampleids.R` + `test-rbioReg_plsr_sampleids.R` with
   perm gates P1-P5 (§6). Red baseline, then implement §3.4 in
   `rbioClass_plsda_perm` / `rbioReg_plsr_perm`. Capture-refit pattern: `trace()` with
   the capture env in `.GlobalEnv` (the documented test-authoring gotcha from
   `test-perm_legacy_object_guard.R`).

**Batch 4 — docs/bookkeeping.**

6. `devtools::document()` (roxygen changed → `man/` regeneration required; `NAMESPACE`
   expected unchanged — no new exports). Watch the documented `\link`-escape install
   hang gotcha (no escapes in `\link` targets).
7. `README.md`: move nothing yet; add the entries under the dev block
   `0.8.4 and beyond (Feature roadmap)` → `(ADDED)` sub-block, PLS subsection
   ("Update to PLS function(s)"), 4/6/8/10-space indentation per the codified
   convention; bug-fix-style wording only if a bug is fixed (this is an addition).
   Version bump `RBioFS/DESCRIPTION` → `0.8.4-<implementation date>` (nightly rule:
   minor stays 0.8.4).
8. `AGENTS.md`: document the new contract (formal placement, guard wording,
   `validation_grouped`, LOO stop, perm resolution, D-P3 gating, vip-bootstrap
   limitation), the test files, and the new suite state (FAIL/PASS/WARN counts).
9. Full-suite gate (§6.8). Session summary
   `docs/sessions/session-YYYYMMDD-plsda-plsr-sampleids-group-cv-implementation.md`
   with the red/green record (execution-addendum pattern of
   `session-20261217-package_followups_perm_group_aware_shap_seed.md`).

## 6. Test plan (gates)

Fixtures: a repeated-IDs classification set (e.g. 12 subjects x 4 rows, 2 classes,
strong within-subject correlation, ~30 features) and a repeated-IDs regression set;
built in-test with `set.seed()` for determinism. All workflow-style tests run under
`withr::local_dir(withr::local_tempdir())` per suite hygiene.

- **G0 (red):** recorded baselines before each batch's source edit (§5).
- **G1 (row-level no-op / regression gate):** default `sampleIds = NULL` produces the
  identical `plsr()` call — gated by (a) the three pre-existing plsda/plsr test files
  staying green untouched, and (b) `set.seed(k)` + `identical()` on
  `validation$PRESS`/`validation$pred` between two NULL-supplying calls with the new
  code (self-consistency; the cross-version identity argument is the untouched call
  site + G4's external reference).
- **G2 (structure):** group-path object's `validation` list has `identical()` names,
  `pred`/`PRESS`/`adj` dims, and `segments` length `k` vs the row-level object;
  `attr(segments, "type") == "user supplied"`; `object$sampleIds` stored;
  `object$validation_grouped == TRUE`.
- **G3 (no leakage):** for every segment `s`: `intersect(sampleIds[segments[[s]]],
  sampleIds[-unlist(segments)])` is empty for shared IDs — i.e. no subject appears in
  both a segment's validation rows and its training rows; non-vacuity: assert the
  fixture actually contains repeated IDs and that `length(unique(...)) < nrow(x)`.
- **G4 (numeric reference):** using the object's own `validation$segments`, recompute
  PRESS per segment in-test with a manual reference that mirrors `mvrCvSeg` (per
  segment: SD-scale training rows, `plsr(..., validation = "none")` on train, predict
  held-out rows, accumulate squared errors), and gate
  `max|PRESS_ref - object$validation$PRESS| < 1e-10`; same for a spot-checked `pred`
  slice. (Manual-fit reference pattern, T1a-T1d style.)
- **G5 (discriminability / non-vacuity):** on the correlated-repeated-subject fixture,
  assert the group-aware `RMSEP` (or ncomp curve) **differs** from the row-level one
  by more than a small tolerance, and (direction-agnostic if the sign is not
  guaranteed) that at least the difference is real; mirrors the T1e/T1f pattern where
  the buggy reference is recomputed under `suppressWarnings()` so suite warning counts
  do not drift.
- **G6 (contract):** length-mismatch stop; bad-type stop; same-ID-different-label stop
  (classification wording verbatim); groups < segments warning (exact pattern match);
  LOO + sampleIds per D-loo; `minmax = TRUE` + group IDs + `validation != "none"`
  still stops with the existing minmax message (precedence check); all-unique IDs →
  `validation_grouped == FALSE` and row-level segments (G1 identity).
- **P1-P5 (perm):** P1 refits receive the stored IDs when repeated (`.GlobalEnv`
  trace capture of `rbioClass_plsda`/`rbioReg_plsr`); P2 all-unique stored IDs →
  refits carry `sampleIds = NULL` (D-P3, byte-identical to pre-change); P3
  classification subject-level `by_y`: captured permuted y is constant within every
  subject and the multiset of labels is preserved; P4 object without `sampleIds` field
  (stripped) + no explicit supply → legacy warning fires, perm result still produced;
  P5 explicit override + wrong-length stop. Regression perm mirrors P1/P2/P4/P5
  (row-level `by_y`, IDs forwarded).
- **G7 (reproducibility):** same `set.seed()` → identical group segments and identical
  PRESS across two calls (classification and regression).
- **G8 (suite gate):** full `testthat` run: FAIL 0; PASS = current baseline (340+
  expectations from the 2026-12-18 state, re-measured) + new; WARN = current 16
  pre-existing + only warnings the new tests deliberately raise, each collected via
  `withCallingHandlers`/`expect_warning` (T8 pattern) so the suite count does not
  drift. Report exact counts in the session summary.

## 7. Risks and mitigations

| Risk | Mitigation |
|---|---|
| pls list-segments contract changes upstream | G2/G4 pins structure + numerics; suite fails loudly |
| Big subject inflates max segment → pls reduces `ncomp` | Documented in roxygen; pls's own warning passes through; G6 covers a many-rows-subject fixture |
| Positional-arg breakage | D-sig placement makes `sampleIds` name-only; G1 no-op gate |
| Perm null protocol mismatch (group original vs row null) | §3.4 forwarding + D-P3 gating; P1/P2 gates; downstream canary re-gate (§8) |
| Warning-count drift polluting the suite gate | All deliberate warnings captured in-test (T8 pattern) |
| `dummy()`d y vs group stratification | Guard runs on the factor `y` **before** dummification; helper takes `factor(y)` |

## 8. Downstream follow-up (git_nmt_commandline, separate repo — record only)

1. Wire IDs into the PLS call sites: `R_files/plsda_val_svm.R`,
   `R_files/cv_plsda_val_svm.R` (and the reg twins
   `cv_reg_plsr_val_svm.R` + reg classification scripts): pass
   `sampleIds = svm_m$sampleIds` (the field `rbioClass_svm` has stored since the
   non-leakage-CV work) to every `rbioClass_plsda`/`rbioReg_plsr` call. Perm calls
   need no change if they rely on `object$sampleIds` resolution, but an explicit
   forward is preferred for clarity.
2. Version gate on `packageVersion("RBioFS") >= "0.8.4.<impl date>"` (the D4
   pattern), with a clear message when the installed package predates the feature.
3. Retire the M-F6 carve-out: AGENTS.md leakage paragraph, README ICEBOX "Known
   limitations" bullet, and the assessment addendum note — after a repeated-ID PLS
   canary shows the numbers **move** (group-aware null ⇒ changed p-values/RMSEP; that
   is the point) and the row-level baselines are re-recorded.
4. Re-run `run_canaries.sh` + `run_predict_smoke.sh` + conn-reg suite; expect PLS-DA
   numbers on repeated-ID canaries to change (document new baselines; RG
   bit-identity gates for non-PLS paths must hold).

## 9. Implementation prompt (copy-paste instruction for the implementer)

> **Task:** Implement `sampleIds`/group support for the validation CV of
> `rbioClass_plsda` and `rbioReg_plsr` in the RBioFS package (repo root
> `/Users/jingzhang/Documents/git_repo/git_RBioFS`, package dir `RBioFS/`, branch
> `nightly`), following the plan in
> `docs/sessions/session-20261222-plsda-plsr-sampleids-group-cv-plan.md` **exactly**
> (batches §5, gates §6, design §3). Maintainer decisions to apply: D-loo = stop(),
> D-sig = after `...` before `verbose` (model fns) / after `perm.plot` before `...`
> (perm fns), D-legacy = warn once. If any of these three decisions was signed off
> differently, apply the signed-off variant and note the deviation.
>
> **Hard constraints:**
>
> 1. Follow the `rbioClass_svm` family conventions verbatim where cited: guard block
>    wording from `rbioClass_svm.R:1811-1843`; helpers
>    `.assign_group_folds_stratified`/`.assign_group_folds_simple` from
>    `R/rbioUtil.R` via the new `.assign_group_segments` helper (plan §3.3); object
>    field `sampleIds` like `rbioClass_svm.R:294`; perm resolution/pass-through like
>    `rbioClass_svm_assessment.R:1516-1535` including strict D-P3 no-op gating
>    (all-unique IDs forward `NULL`; never forward unconditionally).
> 2. The group path passes a **list of validation-row index vectors** as `segments`
>    to the existing `plsr()` call (verified contract, plan §1.1). Do NOT hand-roll a
>    CV loop, do NOT use `pls:::` internals, do NOT touch the row-level
>    (`sampleIds = NULL`) code path — it must remain byte-identical.
> 3. No tidyverse. Base R + existing imports only; no new dependencies. Do not rename
>    `rboReg_plsr.R`. Do not edit `legacy.R`. Do not hand-edit `man/` or `NAMESPACE`
>    (run `devtools::document()`; remember the `\link`-escape install-hang gotcha).
> 4. TDD: write each test file first, record the red baseline (command + output
>    summary) **before** the corresponding source edit, then go green. Follow the
>    suite-hygiene rules: `withr::local_dir(withr::local_tempdir())` for any test
>    that writes artifacts to the CWD; capture all deliberate warnings in-test so the
>    suite WARN count does not drift; `.GlobalEnv` capture env for `trace()`-based
>    refit-capture tests.
> 5. Verification before completion: full testthat suite FAIL 0 with the PASS/WARN
>    counts reported against the pre-change baseline (re-measure the baseline first);
>    `R CMD build` + install of the bumped version (`0.8.4-<date>`) succeeds without
>    the parse_Rd hang; the three pre-existing plsda/plsr test files pass untouched.
> 6. Bookkeeping per plan §5 Batch 4: roxygen `@param sampleIds` + `@details`
>    (group protocol, LOO stop, ncomp-reduction note, vip-bootstrap limitation note
>    in `rbioReg_plsr_vip`), README `(ADDED)` entry under the PLS subsection with the
>    codified indentation, DESCRIPTION version bump, AGENTS.md contract paragraph,
>    and the implementation session summary
>    `docs/sessions/session-YYYYMMDD-plsda-plsr-sampleids-group-cv-implementation.md`
>    carrying the red/green record and final suite counts. Do not commit unless the
>    maintainer asks.
> 7. Finish with the standard report: summary, root-cause/motivation recap (M-F6 /
>    D5-A), evidence (gate outputs), diffs, verification plan results, and the
>    downstream NMT follow-up checklist (plan §8) copied into the session summary.

<!-- END-OF-PLAN -->