# Session 2026-12-18 — Implementation: group-aware SVM permutation + SHAP seed semantics

## Metadata

- **Date:** 2026-12-18 (plan dated 2026-12-17; implementation spanned both days)
- **Repo:** `git_RBioFS`, branch `nightly`, local commits only (not pushed)
- **Spec:** `docs/sessions/session-20261217-package_followups_perm_group_aware_shap_seed.md` (verified against the tree before execution; its execution addendum §11 carries the red/green record)
- **Result:** all three follow-up items implemented (NMT Phase-2 follow-ups 1, 2, 4); version `0.8.4-20261218` installed; full suite FAIL 0 / WARN 16 / PASS 411.

## What was verified about the plan first

Every line anchor in the plan was re-confirmed on the tree at `a19651c` before
editing (perm at `rbioClass_svm_assessment.R:1486` without a `sampleIds`
formal; the `foreach %do% rbind` class-block reordering at :1550-1565; the
`if (randomState == 0) randomState <- NULL` lines at :1772/:1930; the
`m$sampleIds`/`m$stratify` persistence at `rbioClass_svm.R:293-294`). Two
internal inconsistencies in the plan were found and resolved (both recorded in
the plan's addendum §11.3): the D-P4 guard as written would hard-stop on bare
`NA` (contradicting its own S2 test), and the unconditional `stratify`
passthrough contradicted the plan's own "no-op relative to today" invariant.

## D-P1 decision history

The user initially directed the *Rejected alternative* route for D-P1 (row-level
`by_y`, no forwarding). On re-assessment, the original subject-level design
was recommended and **confirmed by the user**: row-level permutation +
forwarded ids is unimplementable (the id/label-conflict `stop()` fires; N-PF-2),
subjects are the exchangeable unit under H0 for repeated-measures data, and
subject-level permutation degenerates to today's row-level permutation when all
ids are unique, so existing behavior is untouched.

## Changes (commits on `nightly`, local)

| Commit | Content |
|---|---|
| `29c5777` | new tests `test-rbioClass_svm_perm_sampleids.R` (T1-T8) + `test-rbioClass_svm_shap_seed.R` (S1-S5), red baselines recorded pre-fix |
| `710ab5c` | `rbioClass_svm_perm`: `sampleIds` formal; subject-level `by_y` classification permutation; ids/`stratify`/`n_cores = 2` refit forwarding gated on repeated ids (D-P3); `by_feature_per_y` row-order fix (N-PF-1/D-P5); boot + unique-ids<svm.cross.k warnings; boot `tune.cross.k = 1` guard (N-PF-3, found during red baselines) |
| `e1c29eb` | SHAP `randomState`: 0 legal, NA tolerated, garbage/length>1 stops, roxygen updated (both shap functions) |
| `c8bd551` | release: `Version: 0.8.4-20261218`, `man/` regenerated, README `(ADDED)`-block entry, two name-agnostic test assertions found by the full-suite run |
| `d1b7148` | code-review follow-ups: strict D-P3 no-op gating of `stratify`/`tune.cross.k`, warning accuracy (tuning stays group-aware in the skip branch), vacuity gates in T2/T3/T7, `Inf` rejection in the SHAP guard |

## Verification

- Red baselines recorded for every predicted-red test before any source edit
  (plan addendum §11.2); parity gates T1/T4/T5/S3 green before and after.
- Full suite from `RBioFS/tests/`: **FAIL 0 / WARN 16 / SKIP 0 / PASS 411**
  (= 340 pre-existing + 71 new expectations; the 16 warnings are the
  pre-existing set, zero new).
- `R CMD INSTALL` clean (no sudo); `devtools::document()` clean (only the 3
  touched Rd files; NAMESPACE unchanged); `packageVersion("RBioFS")` =
  `0.8.4.20261218`; `formals(rbioClass_svm_perm)` shows `sampleIds`.
- An independent code review (code-reviewer subagent) confirmed the core
  semantics; its actionable findings are fixed in `d1b7148` and the recorded
  non-actions are listed in the plan addendum §11.6.

## Deviations from the plan (all in plan addendum §11.3/§11.6)

1. D-P4 guard accepts bare logical `NA` (plan text would have stopped on it).
2. `stratify`/`tune.cross.k` forwarding strictly gated on repeated ids
   (D-P3 no-op rule); missing `$stratify` field falls back to `TRUE`.
3. N-PF-3: boot models store `tune.cross.k = NULL`; refits pass `1` when
   ids are forwarded (NULL would crash `rbioClass_svm`'s up-front check).
4. Version label `0.8.4-20261218` (build date) instead of the plan's pinned
   `20261217`; the NMT-side `< "0.8.4.20261217"` version gate is unaffected.

## Downstream (git_nmt_commandline — separate session, NOT done here)

Per plan §7: retire/re-gate the D4 warning blocks (`ml_svm.R:362-371` et al.)
on `packageVersion("RBioFS") >= "0.8.4.20261218"`; no perm call-site change
needed (`svm_m$sampleIds` auto-resolves); SHAP call sites keep their
tryCatch but NA/0 `randomState` now work; run one perm-enabled
repeated-sampleid canary and expect the p-value to CHANGE (that is the
point — the null is now group-aware); follow-up item 3 (e1071mc empty test
folds) stays open in the other repo.

## Housekeeping notes

- `docs/prompts.md` had pre-existing uncommitted user edits; left untouched
  and uncommitted.
- AGENTS.md "Full-suite state" line still says PASS 340 (as of 2026-12-14);
  updating it to 411 was out of the plan's scope — do it in the next docs
  pass.