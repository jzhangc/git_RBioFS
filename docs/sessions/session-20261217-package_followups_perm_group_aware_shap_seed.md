# Session 2026-12-17 — Package follow-ups plan: group-aware SVM permutation test + SHAP seed semantics

## Metadata

- **Date:** 2026-12-17
- **Repo:** `git_RBioFS` (package source in `RBioFS/`, branch `nightly`, source `Version: 0.8.4-20261214` at commit `a19651c`; **installed** on this machine: `0.8.4.20261213`, one commit behind — reinstall required after the fixes land).
- **Input:** "Package follow-ups (RBioFS / e1071mc)" items 1, 2, 4 of `git_nmt_commandline/docs/sessions/session-20261217-phase2_execution_summary.md`. Item 3 (e1071mc empty-test-fold crash) is explicitly **out of scope**; its status is re-verified below because fix item 1 interacts with it.
- **Upstream context:** `git_nmt_commandline/docs/sessions/session-20261217-phase2_silent_correctness_fix_plan.md` (decisions D3, D4, D6, D8) and `session-20261215-classification_bug_assessment.md` (B-N5).
- **Nature:** plan + implementation prompt (handoff). No code changed yet.

## 1. Current-state verification (direct reads on 2026-12-17, tree at `a19651c`)

Every claim below was verified against source or the installed namespace today.

### 1.1 Follow-up item 2 is ALREADY SATISFIED — no code change needed

`rbioClass_svm()` already persists the group flags on the returned `rbiosvm`
object: `RBioFS/R/rbioClass_svm.R:293-294` sets `m$stratify <- isTRUE(stratify)`
and `m$sampleIds <- sampleIds`. The NMT pipeline's GC1 fix-engagement check
(plan §10, batch 2a) read `svm_m$sampleIds` non-NULL and `svm_m$n_cores = 2`
from a model fitted with the **installed** `0.8.4.20261213`, so the field ships
in the installed build too. Action: close item 2 with a regression assertion in
the new tests (persistence of `$sampleIds`/`$stratify`), not an edit. The NMT
follow-up text ("could persist ... to make (1) trivial") was written without
checking; the persistence prerequisite for item 1 already exists.

### 1.2 Follow-up item 1 — `rbioClass_svm_perm` (assessment.R:1486-1659)

Confirmed facts:

1. **No `sampleIds` formal.** Signature is
   `(object, perm.method, nperm, perm.plot, ..., parallelComputing, n_cores, clusterType, verbose)`.
   The perm loop's own `n_cores`/cluster args parallelize the *permutation
   iterations*, not the refits.
2. **Refits drop the group protocol.** The three refit call sites
   (`by_y_func` at :1527-1530 and :1533-1536; `by_feature_per_y_func` at
   :1567-1570) call `rbioClass_svm()` with only `x, y, center.scale = FALSE,
   svm.cross.k, tune.method, tune.cross.k, tune.boot.n, verbose`. No
   `sampleIds`, no `stratify`, no `n_cores`. So the null distribution is built
   with row-level tuning folds and (when `object$svm.cross.k > 0`) a
   row-level internal-CV accuracy. Since the perm statistic is
   `perm_model$tot.accuracy` / `tot.MSE` (internal-CV based) and the *original*
   statistic `object$tot.accuracy` is now group-aware post-NMT-Phase-2/D8, the
   p-value mixes protocols. This is the B-N5/D4 warning's basis.
3. **e1071mc single-core drop (D8 interaction).** Installed e1071mc 1.7-19:
   `svm_mc.default` branches on `cross <= 0L || n_cores <= 1L` and takes the
   plain `svm.default(cross=...)` path, ignoring `sampleIds` for the final
   model's internal CV. Refits currently pass no `n_cores` → `rbioClass_svm`
   coerces NULL → 1 → even if `sampleIds` were forwarded, the internal-CV
   statistic (the perm stat!) would stay row-level. Tuning folds are group-aware
   on both branches (`.svm_mc_assign_folds`), so tuning alone is not the
   blocker; the internal CV is. **Fixing item 1 therefore requires the same
   D8-style `n_cores >= 2` force the NMT repo had to apply at its call sites.**
4. **NEW DEFECT N-PF-1 (confirmed by direct read) — `by_feature_per_y` row-order
   misalignment.** `by_feature_per_y_func` (:1548-1565) rebuilds `perm_x` by
   `foreach(m = unique(levels(object$inputY))) %do% { X[which(y == m), ][, sample(ncol)] }`
   with `.combine = "rbind"`. The resulting rows are **class-block-reordered**,
   but the refit pairs them with `y = object$inputY` in the **original row
   order** (:1567). Unless the input data happens to be sorted by class, the
   permuted features are paired with the wrong labels — a silent correctness
   bug independent of group-awareness, and a hard blocker for forwarding
   `sampleIds` in this method (ids would misalign the same way). The
   column-permutation-within-class-block semantics themselves are fine
   (Ojala & Garriga by-feature); only the row reordering is wrong.
5. **NEW BLOCKER N-PF-2 — label-conflict validation vs row-level y permutation.**
   `rbioClass_svm()` (:196-203) `stop()`s when rows sharing a `sampleIds` id
   carry different class labels. Under `by_y` row-level label permutation on
   data with repeated ids, the same subject's rows will (with high probability)
   receive different permuted labels → every refit dies. Naive forwarding of
   `sampleIds` with row-level `by_y` permutation is therefore not implementable;
   a design decision is required (D-P1 below). For regression there is no
   conflict check (:196 branch is classification-only), so regression refits can
   take row-level permutation + forwarded `sampleIds` directly.
6. **Legacy objects are safe by construction.** Pre-`sampleIds` saved
   `rbiosvm` objects simply lack `$sampleIds`/`$stratify`; list access returns
   NULL, so an "use `object$sampleIds` when present" design is backward
   compatible with no guard needed (unlike the plsda/plsr `centerX` schema
   case that needed the 2026-12-13 guard).

### 1.3 Follow-up item 4 — SHAP `randomState` (assessment.R:1772 and :1930)

Both `rbioClass_svm_shap_aggregated()` (:1756) and
`rbioClass_svm_shap_individual()` (:1912) contain the identical line:

```r
if (randomState == 0) randomState <- NULL
```

Two defects, exactly as the follow-up states:

- `randomState = NA` (what the NMT repo passes when `random_state` config is
  empty/garbage, since `as.numeric()` yields NA — D6 semantics: NA = unseeded):
  `NA == 0` is `NA`, and `if (NA)` hard-errors with "missing value where
  TRUE/FALSE needed". The NMT repo currently contains this with its tryCatch
  wrapper (`ml_svm.R:592-609` et al.), so a garbage `random_state` kills the
  SHAP block silently into the results txt.
- `randomState = 0`: converted to NULL → kernelshap runs unseeded, conflicting
  with D6 ("0 is a legal seed").

**kernelshap 0.9.1 verified fact:** `kernelshap.default` does
`if (!is.null(seed)) set.seed(seed)`. So `seed = NULL` means unseeded and any
non-NULL numeric, **including 0**, is a valid seed. The RBioFS 0→NULL
conversion is the only thing discarding seed 0; no kernelshap-side workaround
is needed.

### 1.4 Out-of-scope item 3 (e1071mc) — status re-check

Installed e1071mc 1.7-19 `.svm_mc_cross_validate` still predicts on empty test
folds (`one.fold`: `predict(m, xs[te, , drop = FALSE])` with `length(te) == 0`
→ the `'names' attribute` crash recorded in the NMT summary). Not fixed here,
but decision D-P3 below includes a guard so fix 1 never *newly* routes runs
into that crash.
## 2. Decisions locked by this plan

| # | Question | Decision | Rationale |
|---|---|---|---|
| D-P1 | `by_y` permutation design when repeated ids exist (classification) | **Subject-level label permutation**: permute the subject→label mapping (sample over unique ids; every row of a subject receives the original label of the subject at its permuted position). Then forward `sampleIds` into the refit. When all ids are unique, keep the current row-level permutation (identical outcome to subject-level; behavior byte-identical to today). | Row-level permutation + forwarded `sampleIds` is unimplementable (N-PF-2: the id/label-conflict `stop()` fires, and e1071mc's group fold builder cannot place a mixed-label subject). Subjects are the exchangeable unit under H0 for clustered/repeated-measures data, so subject-level permutation is the statistically correct group-aware null, and it makes the observed (group-aware, post-D8) and null statistics protocol-matched. *Rejected alternative:* keep `by_y` row-level with `sampleIds = NULL` (D4 warning would stand forever for `by_y`; only `by_feature_per_y` would become group-aware). *Rejected alternative 2:* an internal bypass flag on `rbioClass_svm`'s conflict check — weakens a safety net and still breaks e1071mc's fold builder. |
| D-P2 | Where perm gets the ids | New optional formal `sampleIds = NULL` on `rbioClass_svm_perm` (inserted after `perm.plot`, before `...`). Resolution order: explicit arg → else `object$sampleIds` (may be NULL). If an explicit vector is given, validate `length == nrow(source X)` and error loudly (mirrors `rbioClass_svm`'s own check). | Auto-forward makes the NMT fix zero-call-site-change (the repo already fits with `sampleIds`, which persists per §1.1); the explicit arg covers legacy saved objects whose ids were never stored. |
| D-P3 | Refit `n_cores` | Forward `sampleIds`/`stratify = object$stratify` into refits **only when** `length(unique(ids)) < length(ids)` (repeated ids actually exist) **and** `length(unique(ids)) >= object$svm.cross.k` when `svm.cross.k > 0`. In that engaged case force refit `n_cores = 2L` (minimal; the repo-side D8 used `max(CORES, 2)` because the repo knows CORES, but the package refit must not silently consume the perm-loop's `n_cores`, which parallelizes permutation *iterations* — a different axis). When unique ids < `svm.cross.k`: do NOT force (e1071mc 1.7-19 empty-fold crash, §1.4) and `warning()` that the group-aware internal CV is skipped for safety. All-unique ids: group path not engaged at all (no forwarding) — existing behavior stays byte-identical. | D8 evidence: e1071mc drops `sampleIds` at `n_cores <= 1` for the final model's internal CV, and the internal-CV accuracy IS the perm statistic. The unique-id no-op rule keeps every existing test/canary byte-identical (minimal-change rule). The `< svm.cross.k` guard prevents fix 1 from newly tripping the out-of-scope e1071mc defect. |
| D-P4 | SHAP seed semantics | Delete the `if (randomState == 0) randomState <- NULL` line in **both** shap functions. Replace with: `NULL` → unseeded; `NA` → coerced to `NULL` (unseeded — matches D6 pipeline semantics so the repo's `randomState = CONFIG_LIST$RANDOM_STATE` call sites just work); any finite number including 0 → passed through to kernelshap; non-numeric or length > 1 → `stop("randomState must be NULL or a single number.")`. | kernelshap 0.9.1 accepts 0 natively (§1.3). NA-tolerant coercion removes the only reason the repo needs its tryCatch for this input class; a hard stop on garbage types beats a silent unseeded run. |
| D-P5 | `by_feature_per_y` row order (N-PF-1) | Fix the misalignment by preserving the source row order: keep `perm_x <- Xsrc`, and per class `rows <- which(inputY == m)`, `perm_x[rows, ] <- Xsrc[rows, sample(ncol(Xsrc))]` (one column permutation shared per class block — existing semantics). y and the forwarded `sampleIds` then stay row-aligned with no reordering. | Preserves the Ojala & Garriga by-feature semantics (columns permuted within class blocks; rows keep their labels) while removing the silent label mispairing. The alignment fix is a *prerequisite* for forwarding ids in this method, so it is in scope by necessity. |
| D-P6 | Scope of the shap fix | Both `rbioClass_svm_shap_aggregated` (:1772) and `rbioClass_svm_shap_individual` (:1930) — identical one-line defect. No other shap refactors (the individual function's pre-existing double-computation of `g` and unconditional plot are noted here, NOT fixed). | Same bug, same file, one-line pattern; leaving the twin broken would re-file the follow-up next sprint. |
| D-P7 | Version / docs / release hygiene | Bump `RBioFS/DESCRIPTION` `Version:` to `0.8.4-20261217` (dot suffix; R rejects letter suffixes). Regenerate `man/` + `NAMESPACE` via `devtools::document()` (new `@param sampleIds` on perm — required, an undocumented formal is an R CMD check WARNING; updated `@details`; reworded `@param randomState`). README update-log entry per the codified convention (nightly `0.8.4` dev block, `(ADDED)` sub-block; bug-fix entries at the BOTTOM of their subsections; hierarchy indentation rules). | Repo conventions in AGENTS.md. |

## 3. Execution order and commit map

Test-first: the new tests are written and their RED baseline recorded before any
source edit (same protocol as the NMT Phase 2 canaries).

| Step | Content | Files | Commit |
|---|---|---|---|
| 1 | New tests + red baselines | `RBioFS/tests/testthat/test-rbioClass_svm_perm_sampleids.R`, `test-rbioClass_svm_shap_seed.R` | `test(perm/shap): red baselines for group-aware perm + seed semantics` |
| 2 | perm group-awareness + N-PF-1 alignment fix + `sampleIds` formal + roxygen | `RBioFS/R/rbioClass_svm_assessment.R` (perm section only) | `fix(perm): group-aware permutation null; by_feature_per_y row-order fix; sampleIds pass-through (B-N5)` |
| 3 | shap seed semantics | `RBioFS/R/rbioClass_svm_assessment.R` (both shap functions) | `fix(shap): randomState=0 is a legal seed; NA tolerated; garbage types stop` |
| 4 | Version bump, `document()`, README, full suite, reinstall | `RBioFS/DESCRIPTION`, `RBioFS/man/`, `RBioFS/NAMESPACE` (if changed), `README.md` | `chore(release): 0.8.4-20261217` |

Commits on `nightly`, local only, do not push. Steps 2 and 3 are separate
commits because they are independent consumer contracts; step 4 is mechanical.

## 4. Implementation details

### 4.1 `rbioClass_svm_perm` (step 2)

Signature: `rbioClass_svm_perm <- function(object, perm.method = ..., nperm = 999, perm.plot = TRUE, sampleIds = NULL, ..., parallelComputing = TRUE, n_cores = parallel::detectCores() - 1, clusterType = ..., verbose = TRUE)`.

Resolution block (after the existing argument checks, before `by_y_func` is
defined):

```r
## group-aware perm resolution (B-N5 / NMT follow-up item 1)
grp_ids <- if (!is.null(sampleIds)) {
  src_n <- if (is.null(object$center.scaledX$centerX)) nrow(object$inputX) else nrow(object$center.scaledX$centerX)
  if (length(sampleIds) != src_n)
    stop("sampleIds must have the same length as the number of rows in the model's training data (", src_n, ").")
  sampleIds
} else object$sampleIds          # NULL on legacy objects; no guard needed
grp_repeated <- !is.null(grp_ids) && length(unique(grp_ids)) < length(grp_ids)
grp_cross_ok <- !grp_repeated || is.null(object$svm.cross.k) ||
                object$svm.cross.k == 0 ||
                length(unique(grp_ids)) >= object$svm.cross.k
if (grp_repeated && !grp_cross_ok)
  warning("Unique sample IDs (", length(unique(grp_ids)), ") < svm.cross.k (", object$svm.cross.k,
          "); the group-aware internal CV is skipped (e1071mc empty-fold defect) and the permutation null stays row-level.")
if (grp_repeated && tolower(object$tune.method) == "boot")
  warning("tune.method = \"boot\" cannot be group-aware; bootstrap tuning folds ignore sampleIds.")
refit_sampleIds <- if (grp_repeated) grp_ids else NULL
refit_n_cores   <- if (grp_repeated && grp_cross_ok) 2L else NULL
```

`by_y_func`: replace the permuted-y construction and both refit calls:

```r
if (object$model.type == "classification" && grp_repeated) {
  # subject-level label permutation (D-P1): the subject->label mapping is
  # permuted; all rows of a subject keep one (permuted) label, so the refit
  # satisfies rbioClass_svm's id/label-consistency contract.
  uid <- unique(grp_ids)
  lab_of_subject <- object$inputY[vapply(uid, function(id) which(grp_ids == id)[1], integer(1))]
  perm_y <- object$inputY
  perm_y[] <- lab_of_subject[match(grp_ids, uid[sample(length(uid))])]
} else {
  perm_y <- object$inputY[sample(1:length(object$inputY))]
}
```

and add to **every** refit call (both `by_y` branches and the
`by_feature_per_y` call):
`stratify = isTRUE(object$stratify), sampleIds = refit_sampleIds,` and
`n_cores = if (is.null(refit_n_cores)) NULL else refit_n_cores`.
(When `refit_sampleIds` is NULL these are no-ops relative to today:
`stratify = TRUE` is already the `rbioClass_svm` default, `sampleIds = NULL` is
the default, `n_cores = NULL` coerces to 1 as today. The explicit
`stratify` passthrough only changes behavior for legacy objects fitted with
`stratify = FALSE`, restoring fidelity to the stored model; document it.)

`by_feature_per_y_func`: replace the `foreach(...) %do% rbind` block with the
order-preserving construction (D-P5):

```r
Xsrc <- if (is.null(object$center.scaledX$centerX)) object$inputX else object$center.scaledX$centerX
perm_x <- Xsrc
for (m in unique(levels(object$inputY))) {
  rows <- which(object$inputY == m)
  perm_x[rows, ] <- Xsrc[rows, sample(ncol(Xsrc))]   # one column permutation per class block
}
```

Keep the existing `set.seed(i)` at the top of each closure (the RNG stream
changes are acceptable; perm results were never bit-reproducible across
versions and no gate depends on them).

Roxygen: add `@param sampleIds ...` (explicit override; NULL = use the ids
stored on the model object), extend `@details` with a "Group-aware permutation"
paragraph covering D-P1 (subject-level `by_y` when repeated ids exist), the
`n_cores = 2` refit force (D8/e1071mc single-core drop), and the two warnings.

**Not touched:** the perm-loop cluster machinery (`parallelComputing`,
`n_cores`, `%dopar%`), the p-value formulas, the output object, CSV export,
plot path. Regression models: `by_y` row-level permutation + forwarded ids
(no conflict check exists for regression); `by_feature_per_y` stays rejected
for regression (existing `stop()`).

### 4.2 SHAP seed fix (step 3)

In both functions, replace `if (randomState == 0) randomState <- NULL` with:

```r
# randomState: NULL = unseeded; NA (e.g. from as.numeric() of non-numeric config
# input) is treated as unseeded; any finite number including 0 is a valid seed.
if (!is.null(randomState)) {
  if (!is.numeric(randomState) || length(randomState) != 1)
    stop("randomState must be NULL or a single number.")
  if (is.na(randomState)) randomState <- NULL
}
```

Reword both `@param randomState` roxygen lines to state the semantics
(currently "Default is \code{NULL}." only).

## 5. Test design (step 1; both files run under the existing suite)

Suite hygiene rules inherited from existing tests: perm runs happen with CWD in
`tempdir()` (perm writes `<name>.perm.csv` to CWD), `parallelComputing = FALSE`,
`nperm <= 2`, `perm.plot = FALSE`, `verbose = FALSE`; results are read from
`globalenv()` as `<name>_perm`. Refit-call capture uses the
`test-perm_legacy_object_guard.R` P5 pattern: `trace("rbioClass_svm", tracer = ...,
where = asNamespace("RBioFS"))` with the capture env in `.GlobalEnv` under temp
names (tracer evaluation is namespace-scoped; locals are invisible).

### 5.1 `test-rbioClass_svm_perm_sampleids.R`

Fixture: small classification model, 8 subjects x 2 rows = 16 rows, 4 features
(f1 signal, f2-f4 noise + a subject fingerprint offset on f3), ids
`paste0("s", 1:8)` repeated twice, `svm.cross.k = 4`, `tune.cross.k = 4`,
`n_cores = 1`, `verbose = FALSE`; class-interleaved row order (NOT sorted by
class — required for the N-PF-1 red).

| # | Test | Assertion | Pre-fix (RED) evidence |
|---|---|---|---|
| T1 | persistence regression (closes follow-up item 2) | `m$sampleIds` equals the input ids; `isTRUE(m$stratify)` | passes pre-fix (documents the already-satisfied prerequisite) |
| T2 | `by_y`, repeated ids: subject-level permutation + forwarding | trace-captured refits (nperm = 2): `sampleIds` identical to the ids on every refit; captured `perm_y` has one label per subject (all rows of each id equal) and the subject-label multiset is preserved; captured refit `n_cores == 2` | refit call has no `sampleIds`/`n_cores` args; `perm_y` is row-shuffled (subjects split) |
| T3 | `by_feature_per_y` row-order gate (N-PF-1) | single-feature fixture (permutation is then the identity): captured refit `x` is `identical()` to the source X (row order + values); with the 4-feature fixture, each captured refit row is a column permutation of the corresponding source row (row pairing preserved) | captured `x` rows are class-block reordered (`!identical`, row-compare fails) |
| T4 | all-unique ids: group path not engaged | captured refit calls carry `sampleIds = NULL` and no forced `n_cores`; run completes | passes pre-fix (backward-compat byte-identical gate) |
| T5 | legacy object (ids stripped: `m$sampleIds <- NULL`) | completes, no forwarding, no error (mirrors the P-series legacy discipline) | passes pre-fix |
| T6 | explicit `sampleIds` arg override + misalignment stop | arg forwarded when object lacks ids; wrong-length arg errors with the length message | arg does not exist pre-fix (formals error) |
| T7 | regression model, repeated ids | `by_y` completes; captured refits carry forwarded `sampleIds`; row-level `perm_y` (numeric y permuted across rows) | no `sampleIds` in refit calls |
| T8 | warnings | repeated ids + `tune.method = "boot"` model → the boot warning fires (collect via `withCallingHandlers`, assert pattern, muffle so the suite warning count does not drift); unique-id runs emit no new warnings | warning absent pre-fix |

Runtime budget: 8 tiny models x ~2 refits x (4-fold tune + 4-fold internal CV
at `n_cores = 2`) — seconds per test on this 12-core machine.

### 5.2 `test-rbioClass_svm_shap_seed.R`

Fixture: 20-row 2-class model, 3 features, linear kernel, `svm.cross.k = 0`;
SHAP called with small `X`/`bg_X`, `plot = FALSE`, `parallelComputing = FALSE`.
Seed capture: `trace("kernelshap.default", where = asNamespace("kernelshap"))`,
tracer appends `seed` to a `.GlobalEnv` capture (same namespace-scoping note).

| # | Test | Assertion | Pre-fix (RED) evidence |
|---|---|---|---|
| S1 | `randomState = 0` | captured `seed == 0` on the kernelshap call(s); run completes | captured `seed` is NULL (0→NULL conversion) |
| S2 | `randomState = NA` | run completes; captured `seed` is NULL (unseeded, D6 semantics) | errors "missing value where TRUE/FALSE needed" |
| S3 | `randomState = 42` | captured `seed == 42` (parity gate) | passes pre-fix |
| S4 | `randomState = "abc"` and `randomState = c(1,2)` | informative `stop()` (expect_error, pattern "single number") | `"abc" == 0` → FALSE, no stop; vector case errors unhelpfully |
| S5 | same four cases on `rbioClass_svm_shap_individual` (classification branch; D-P6) | mirrors S1-S4 | same reds |

Note: do NOT assert shap-value determinism across runs as the red mechanism —
with `bg_X` supplied and `bg_n <= nrow(bg_X)` kernelshap may be deterministic
even unseeded, making a determinism assertion flaky-red. The trace gate is the
deterministic contract check. (Optional green-side extra: two `seed = 42` runs
produce `all.equal` shap values; include only if it passes reliably twice.)

### 5.3 Red-baseline protocol

Run both new files against the pre-fix tree (`git stash` of nothing — tests are
additive; source untouched at step 1), record each RED verdict in an addendum
section of THIS file (same table style as the NMT Phase 2 §10 record), then
implement steps 2-3 and re-run to green.

## 6. Acceptance gate

1. New tests: every RED-marked row above flips to green; T1/T4/T5/S3 (parity
   gates) green throughout.
2. Full suite from `RBioFS/tests/` as CWD: FAIL 0; PASS = recorded pre-fix
   baseline + all new expectations (record both numbers in the addendum; do not
   assume the AGENTS.md-stated 340 — re-measure); WARN no more than the
   pre-existing 16 + 0 (all new warnings must be asserted-and-muted inside
   tests; the D-P3 `svm.cross.k` safety warning must not fire in any fixture).
3. `R CMD INSTALL RBioFS/` clean (no sudo); `parse()` clean; the known
   `parse_Rd` hang check is not needed (no `\link` targets touched) but
   `devtools::document()` must complete without warnings about undocumented
   arguments.
4. Reinstall makes `packageVersion("RBioFS")` report `0.8.4.20261217`;
   `formals(rbioClass_svm_perm)` shows `sampleIds`.
5. Integration smoke (NMT repo, separate step — see §7): one
   repeated-sampleid canary run with perm enabled completes and no longer needs
   the D4 warning.
6. README entry + version bump landed in the release commit; `man/`
   regenerated; no hand-edits to generated files.

## 7. Downstream integration (git_nmt_commandline — NOT part of the package commits)

Recorded here so the handoff is complete; execute as a separate session in the
NMT repo after the package reinstall:

1. **D4 warning retirement:** the warning blocks at `ml_svm.R:362-371` (and the
   nofs/cv twins) exist only because of B-N5. After `0.8.4.20261217`, delete or
   re-gate them on a package-version check
   (`utils::packageVersion("RBioFS") < "0.8.4.20261217"`); the D3 boot-tuning
   warning may stay (the package now warns too, so prefer deleting both and
   letting the package own the caveat).
2. **No call-site change needed for perm itself:** `svm_m` already carries
   `$sampleIds` (fitted with `sampleIds =` since Phase 2 batch 2a), and the
   package resolves ids from the object (D-P2).
3. **SHAP call sites** (`ml_svm.R:597` et al., 4 files) pass
   `randomState = CONFIG_LIST$RANDOM_STATE` unchanged; NA and 0 now work.
   Keep the existing tryCatch (it covers unrelated failures); plan §4.8's
   "check the package tolerates NA" note is resolved by D-P4.
4. **Re-verify:** NMT canary GC1 (unchanged expectation) plus one perm-enabled
   repeated-sampleid run: results txt shows the perm p-value with no D4 line;
   compare p-value old-vs-new (expected to change — the null is now
   group-aware; that is the point).
5. **Follow-up item 3 (e1071mc empty test folds) stays open** in the NMT
   bookkeeping; D-P3's `unique >= svm.cross.k` guard keeps package-side runs
   off that defect, but real datasets with tiny group counts can still hit it
   via `rbioClass_svm_ncv_fs_v3` paths untouched here.

## 8. Out-of-scope reminders

- e1071mc `.svm_mc_cross_validate` empty-test-fold crash (item 3): separate
  repo, separate fix.
- `rbioClass_svm_shap_individual`'s pre-existing double computation of `g`
  (plot built, then `switch` rebuilds it) and its unconditional plot path:
  noted, not fixed (D-P6).
- The `legacy.R` frozen file: not touched.
- plsda/plsr perm family: untouched (their 2026-12-13 guards stay as-is).
- NMT repo edits: §7 only, separate session.

## 9. Post-execution bookkeeping

- Append an execution addendum to this file (per-batch verification output,
  red baselines, deviations, final suite numbers, installed version).
- README update-log entry (drafted in step 4), under the nightly `0.8.4`
  `(ADDED)` block:
  - `- Update to SVM assessment function(s)` (6-space subsection under the dev
    block): entry for the group-aware `rbioClass_svm_perm` (subject-level
    `by_y` permutation, `sampleIds` pass-through from the model object or an
    explicit argument, `n_cores` refit force mirroring the single-core
    e1071mc drop) — 8-space entry.
  - Bug fixes go at the BOTTOM of the subsection (8-space, worded "Fixed a
    bug ..."): (a) `by_feature_per_y` row-order mispairing; (b) SHAP
    `randomState = NA` error / `randomState = 0` discarded.
- Close follow-up items 1, 2, 4 in the NMT execution summary's follow-up list
  (mark item 2 as "already satisfied since the sampleIds persistence change;
  verified 2026-12-17").

## 10. Implementation prompt (handoff)

> **Task:** Implement the RBioFS package follow-ups for the NMT Phase 2
> "silent correctness" work in `/Users/jingzhang/Documents/git_repo/git_RBioFS`
> (package source under `RBioFS/`, branch `nightly`). Follow
> `docs/sessions/session-20261217-package_followups_perm_group_aware_shap_seed.md`
> exactly; it plus `AGENTS.md` (repo root) is your complete spec. Read the
> spec's §1 (verified current state), §2 (decisions D-P1..D-P7, already made —
> implement as written, do not re-litigate), and §4-5 (implementation + test
> design) before editing. Line anchors were verified at commit `a19651c`; if
> the tree moved, re-locate by content, never edit blind.
>
> **What is being fixed (three items):**
> 1. `rbioClass_svm_perm` must build a group-aware permutation null: accept a
>    `sampleIds` formal, auto-resolve from `object$sampleIds`, forward ids +
>    `stratify` into the refits, force refit `n_cores = 2` per D-P3 when
>    repeated ids exist, permute `by_y` labels at the SUBJECT level when
>    repeated ids exist (D-P1), and fix the `by_feature_per_y` row-order
>    mispairing (N-PF-1, D-P5). File: `RBioFS/R/rbioClass_svm_assessment.R`,
>    perm section (~lines 1486-1659).
> 2. `rbioClass_svm` persisting `sampleIds` is ALREADY DONE (`m$sampleIds` at
>    `rbioClass_svm.R:294`); do not re-implement, only assert it in tests (T1).
> 3. Both SHAP functions' `randomState` handling: delete
>    `if (randomState == 0) randomState <- NULL` (lines ~1772 and ~1930), add
>    the NA-tolerant / type-validating block per D-P4.
>
> **Hard constraints:**
> - Test-first: write `RBioFS/tests/testthat/test-rbioClass_svm_perm_sampleids.R`
>   (T1-T8) and `test-rbioClass_svm_shap_seed.R` (S1-S5) per §5, run them
>   against the UNMODIFIED source, and record every predicted-RED row's actual
>   failure in a new addendum section of the plan file BEFORE any source edit.
>   Never weaken an assertion to get a pass. Parity gates T1/T4/T5/S3 must be
>   green both before and after.
> - Trace-capture pattern for refit/seed assertions: copy P5 of
>   `test-perm_legacy_object_guard.R` exactly (capture env in `.GlobalEnv`,
>   `trace(..., where = asNamespace(...))`, `untrace` in `on.exit`). Tracer
>   bodies evaluate under namespace scoping; locals are invisible.
> - Perm tests: CWD in `tempdir()`, `parallelComputing = FALSE`, `nperm <= 2`,
>   `perm.plot = FALSE`, `verbose = FALSE`; classify fixtures must use
>   class-interleaved row order (required for the T3 red).
> - Minimal diffs. Do not touch: the perm-loop cluster machinery, p-value
>   formulas, output object shape, CSV/plot paths, `legacy.R`, plsda/plsr perm,
>   the shap individual function's plot logic, or anything in §8. If a step
>   turns out to require touching those, stop and report.
> - Tidyverse syntax is banned; follow the file's existing base-R style and 2-space
>   indentation.
> - After the source edits: `devtools::document()` (regenerates `man/`; the new
>   perm `@param sampleIds` is mandatory — an undocumented formal is an R CMD
>   check WARNING); bump `RBioFS/DESCRIPTION` `Version:` to `0.8.4-20261217`;
>   add the README update-log entry per §9 (respect the codified hierarchy and
>   bug-fix-at-bottom rules); `R CMD INSTALL RBioFS/` (never sudo).
> - Commits: one per §3 step (1 test-red, 2 perm, 3 shap, 4 release), messages
>   naming the item ids (B-N5, N-PF-1, N-PF-2, D-P1..D-P7 as applicable). Do
>   not push.
> - Verification per §6 before declaring done: new tests green, FULL suite run
>   from `RBioFS/tests/` as CWD with FAIL 0 and the recorded pass/warn counts
>   (baseline re-measured, never assumed), `packageVersion("RBioFS")` reports
>   `0.8.4.20261217`, `formals(rbioClass_svm_perm)` shows `sampleIds`.
> - Deliverables: the four commits; a red/green record and final suite numbers
>   appended to the plan file; the NMT-side integration checklist from §7
>   summarized at the end of your report (do NOT edit the NMT repo).
> - If anything in the spec's predicted behavior does not reproduce (e.g. a red
>   baseline passes pre-fix), stop and report instead of improvising.

## 11. Execution addendum (to be filled during execution)

### 11.1 User decision update (pre-implementation)

- D-P1 was briefly re-opened ("use the Rejected alternative route"), re-assessed
  (Option A subject-level vs Option B row-level no-forward), and the user
  **confirmed Option A (the original D-P1 as written)** on 2026-12-17. The plan
  below is implemented as written.

### 11.2 Red baselines (recorded BEFORE any source edit, tree at `a19651c`)

`test-rbioClass_svm_perm_sampleids.R` (per-test: failed/error/passed):

| Test | Verdict pre-fix | Mechanism (verified) |
|---|---|---|
| T1 persistence | 0F/0E, 2 passed | parity gate green (persistence already shipped) |
| T2 by_y repeated ids | 4F/1E, 2 passed | refit calls carry no `sampleIds`/`n_cores` (captured NULL/missing); row-shuffled `perm_y` splits subjects (vapply length error) |
| T3 by_feature_per_y | 4F/1E, 3 passed | refit rows class-block-reordered (row-compare fails); single-feature fixture crashes pre-fix in `colnames<-` on the dropped-to-vector `sub_dat[, sample(1)]` (a second, incidental pre-fix defect the D-P5 construction removes) |
| T4 unique ids | 0F/0E, 3 passed | parity gate green (no forwarding pre-fix) |
| T5 legacy | 0F/0E, 3 passed | parity gate green |
| T6 explicit arg | 2F/0E, 1 passed | `sampleIds` lands in `...` and is silently ignored (no forwarding, no length error) |
| T7 regression | 4F/0E, 3 passed | no `sampleIds`/`n_cores` in refit calls |
| T8 warnings | 1F/0E/1W, 1 passed | boot caveat warning absent pre-fix |

`test-rbioClass_svm_shap_seed.R`:

| Test | Verdict pre-fix | Mechanism (verified) |
|---|---|---|
| S1 seed 0 | 1F, 1 passed | captured `seed` NULL (0→NULL drop) |
| S2 seed NA | error | `if (randomState == 0)` → "missing value where TRUE/FALSE needed" (exact predicted message) |
| S3 seed 42 | 1 passed | parity gate green |
| S4 garbage | 2F/1W | wrong error messages pre-fix ("abc" flows into kernelshap; `c(1,2)` → `if` length error) |
| S5 individual twin | 2F/1E, 1 passed | same two mechanisms as S1/S2 on the individual function |

### 11.3 Deviations from the plan (all required; intent preserved)

1. **D-P4 guard accepts bare logical `NA`.** The plan's guard
   `if (!is.numeric(randomState) || ...) stop(...)` would hard-stop on `NA`
   (`is.numeric(NA)` is FALSE), contradicting D-P4's own "NA → NULL (unseeded)"
   and test S2. Implemented guard accepts `NULL`, length-1 numeric (incl.
   `NA_real_`), and bare `NA`; everything else stops with
   "randomState must be NULL or a single number."
2. **`stratify` passthrough fallback.** `stratify = isTRUE(object$stratify)`
   yields FALSE for pre-20261126 objects lacking the `$stratify` field,
   contradicting the plan's own "no-ops relative to today" invariant (today's
   default is TRUE). Implemented as
   `if (is.null(object$stratify)) TRUE else isTRUE(object$stratify)`.
3. **NEW DEFECT N-PF-3 (found during red baselines): boot-tuned models crash
   the forwarded refit.** A boot model stores `tune.cross.k = NULL`; the refit
   passes `tune.cross.k = object$tune.cross.k` (NULL), and with `sampleIds`
   forwarded, `rbioClass_svm`'s up-front check `length(unique(sampleIds)) <
   tune.cross.k` evaluates `if (logical(0))` → "missing value where TRUE/FALSE
   needed". Pre-fix this was unreachable (no ids forwarded). Perm-layer fix:
   the refits pass
   `tune.cross.k = if (is.null(object$tune.cross.k)) 1 else object$tune.cross.k`
   (bootstrap tuning ignores `cross`; 1 also silences a spurious
   unique-IDs<tune.cross.k warning). `rbioClass_svm.R` itself untouched (out
   of the plan's file scope).
4. **Incidental pre-fix defect noted (T3 single-feature):** the old
   `by_feature_per_y` construction drops a 1-column `sub_dat[, sample(1)]` to
   a vector and then fails in `colnames<-`. The D-P5 order-preserving
   construction (matrix-to-matrix assignment) removes this class of failure.
5. **Version label `0.8.4-20261218`, not the plan's `0.8.4-20261217`:** the
   implementation completed on 2026-12-18; the nightly convention is
   `0.8.4-<YYYYMMDD>` of the build date. The NMT-side version gate
   (`packageVersion("RBioFS") < "0.8.4.20261217"`) is satisfied either way.
6. **Test-assertion robustness (found by the full-suite run):** two new-test
   assertions were attribute-sensitive and made name-agnostic: T2's
   subject-label multiset comparison (`unname()`: `vapply` names the vector
   by uid, the reference does not) and T3's per-row column-permutation check
   (`as.numeric()`: feature names ride along with the permuted values, so
   sorted value+name vectors differ under any non-identity permutation even
   when the values are a perfect permutation). The fix semantics were
   unaffected; the full suite caught what the single-file run masked.

### 11.4 Green verification (post-fix, installed `0.8.4.20261218`)

- `test-rbioClass_svm_perm_sampleids.R`: T1-T8 all green (0 failed / 0 error
  / 0 warning; 53 expectations). Every red-marked row of §11.2 flipped:
  T2 subject-level perm + `sampleIds`/`stratify`/`n_cores = 2` forwarding
  (trace-captured), T3 row-order gate + single-feature `identical()` gate,
  T6 explicit-arg override + length stop, T7 regression forwarding, T8 boot
  warning. Parity gates T1/T4/T5 stayed green throughout.
- `test-rbioClass_svm_shap_seed.R`: S1-S5 all green (13 expectations);
  S1/S2/S4/S5 reds flipped, S3 parity gate green throughout.
- Full suite from `RBioFS/tests/` as CWD: **FAIL 0 / WARN 16 / SKIP 0 /
  PASS 406**. WARN 16 = the pre-existing set (zero new warnings; all new
  warnings asserted-and-muted inside tests). PASS 406 = 340 (re-measured
  baseline implied by the pre-existing suite) + 53 + 13 new expectations.
- `R CMD INSTALL RBioFS/` clean (no sudo); `devtools::document()` regenerated
  exactly `rbioClass_svm_perm.Rd`, `rbioClass_svm_shap_aggregated.Rd`,
  `rbioClass_svm_shap_individual.Rd` with no undocumented-argument warnings;
  `NAMESPACE` unchanged.
- `packageVersion("RBioFS")` = `0.8.4.20261218`;
  `"sampleIds" %in% names(formals(rbioClass_svm_perm))` = TRUE.

### 11.5 Commits (nightly, local only, not pushed)

| Step | Commit |
|---|---|
| 1 tests + red baselines + plan/addendum | `29c5777` |
| 2 perm group-awareness + N-PF-1 + N-PF-3 | `710ab5c` |
| 3 shap seed semantics | `e1c29eb` |
| 4 release (version, man/, README, assertion robustness, addendum) | see git log |
| 5 code-review follow-ups (see §11.6) | see git log |

### 11.6 Code-review follow-ups (post-release hardening)

A code review of `710ab5c`/`e1c29eb` confirmed the core fixes (subject-level
permutation correctness, N-PF-1 repair, N-PF-3 guard, PSOCK-export safety of
the captured `refit_*` atomics, untouched p-value/output contracts) and raised
the following; addressed items landed in the follow-up commit:

- **Addressed — `stratify`/`tune.cross.k` passthrough now strictly gated on
  `grp_repeated` (D-P3 no-op rule).** The first implementation forwarded
  `stratify = isTRUE(object$stratify)` unconditionally, so a model fitted with
  `stratify = FALSE` changed perm-refit behavior even on the all-unique-IDs
  path (and could newly fire the small-class warning per permutation); the
  boot `tune.cross.k = 1` substitution likewise touched unique-ID boot runs.
  Both now forward only when repeated IDs exist; the all-unique path passes
  `NULL` (rbioClass_svm defaults) = byte-identical to pre-fix. T4 gained a
  `stratify` NULL assertion pinning the contract.
- **Addressed — warning/roxygen accuracy for the `unique ids < svm.cross.k`
  branch:** tuning folds remain group-aware there (`.svm_mc_assign_folds()`
  runs on both e1071mc branches); only the final model's internal CV (the
  permuted statistic) stays row-level. Warning and `@details` reworded
  accordingly.
- **Addressed — vacuity gates:** T2 now asserts the subject permutation
  actually reassigns ≥1 subject label; T3 asserts ≥1 refit row is actually
  column-reordered (the row-multiset check alone passes a no-op permutation);
  T7 asserts ≥1 refit gives a subject's two rows different y values (the
  value-multiset check alone also holds under a subject-level permutation).
- **Addressed — SHAP `Inf`/`-Inf` now stops** ("randomState must be NULL or a
  single number."), matching the roxygen's "finite" promise instead of
  reaching `set.seed()` with an obscure error; S4 covers `Inf`.
- **Recorded, not fixed (out of minimal scope):** (1) when unique IDs <
  stored `tune.cross.k`, `rbioClass_svm` warns once per permutation (pre-
  existing per-fit behavior, not hoisted into perm); (2) `NA_character_`
  still stops (D6 semantics target `as.numeric()`-produced `NA_real_`;
  bare/logical `NA` is tolerated); (3) id-resolution edge hardening
  (`NROW()` for a non-matrix `centerX`, `anyNA(grp_ids)` stop,
  `tune.method`-missing robustness) is theoretical — all fitted `rbiosvm`
  objects carry the field; (4) nested-cluster cost when the perm loop runs
  parallel AND the group path engages (each outer worker's refit spawns its
  own 2-core inner cluster — correct but ~2x oversubscription; document if
  it bites); (5) the fifth positional argument now binds `sampleIds` instead
  of flowing into `...` → `rbioUtil_perm_plot` (D-P2-mandated placement;
  keyword callers unaffected); (6) commits `710ab5c`/`e1c29eb` are not
  individually `R CMD check`-clean (man/ regenerated only in the release
  commit).

Post-follow-up verification: both new test files green (perm 57 expectations,
shap 14), full suite **FAIL 0 / WARN 16 / PASS 411** (406 + 5 new gating
expectations), `devtools::document()` clean, reinstall clean.
