# Session Summary: Non-leakage CV via `svm_mc`/`tune_mc` — Tier 3 (fork `e1071mc`)

**Date:** 2026-10-20
**Model:** `ollama/qwen3.8:27b-mtp-q8_0` (local)
**Repo (target):** git_RBioFS, branch `nightly` (`/Users/jingzhang/Documents/git_repo/git_RBioFS`)
**Dependency (to be changed):** e1071mc fork, `/Users/jingzhang/Documents/git_repo/e1071mc`, branch `master`, installed v `1.7-17-2-20260823`

## Recap of Key Actions

**Task:** Assess whether `e1071mc`'s `svm_mc()`/`tune_mc()` can implement **non-leakage** cross-validation for SVM modelling + tuning, and produce a detailed integration plan for `rbioClass_svm()` and its callers. The user chose **Tier 3 (fork `e1071mc`)** with **`stratify = TRUE` default** and **"fix the `minmax` inner-tune scale bug now."** This session writes that plan as a dependency-level implementation instruction.

- Read `RBioFS/R/rbioClass_svm.R` end-to-end (all 2437 lines): `rbioClass_svm` (L103), `rbioClass_svm_ncv_fs` (L377/_v2 L903/_v3 L1420), `rbioClass_svm_cv` (L2001), `rbioClass_svm_predict` (L2293).
- Deparsed the installed `e1071mc` objects (`tune_mc`, `tune.control`, `.svm_mc_cross_validate`, `.svm_mc_resolve_cores`, `.svm_mc_preprocess`, `svm.default`, `svm_mc.default`) and read the source repo (`R/tune.R`, `R/tune_mc.R`, `R/svm_multicore.R`).
- Confirmed the two leak-prone fold-assignment sites and the `minmax` scale inconsistency (below).
- No code was modified and nothing was built/installed; this is a planning + documentation session.

## Total Cost

**0** — only a local Ollama model was used; no paid API calls.

## Key Findings (verified, file:line)

1. **Inner tuning CV is random, non-stratified, non-group-aware.**
   - `e1071mc/R/tune_mc.R:84` → `perm.ind <- sample(n)`; `:91-92` → `train.ind <- tapply(1:n, cut(1:n, breaks = tunecontrol$cross), function(x) perm.ind[-x])`. Same at `R/tune.R:71,78-79`.
   - Folds are parallelized **over parameter combinations** (`tune_mc.R:194` `mclapply(seq_len(p), one.combination, mc.cores = n_cores, mc.set.seed = TRUE)`), not over folds.
   - **Fast path:** `tune_mc.R:45-50` — when `n_cores <= 1` it **delegates to the unmodified `tune()`**. Consequence: `stratify`/`sampleIds` must be honored by **`tune()` too**, or the serial path silently ignores them.
2. **Final-model CV is fixed round-robin.** `e1071mc/R/svm_multicore.R:207` (inside `.svm_mc_cross_validate`, `L186`) → `fold.id <- 1L + ((0L:(n-1L)) %% cross)`. Folds parallelized **per fold** (`mclapply(seq_len(cross), one.fold, ...)`). Triggered only from `svm_mc.default` when `n_cores > 1 && cross > 0`.
3. **A prior session (`docs/sessions/session-20260826_svm_mc_speedup_assessment.md`) already showed** `svm()`'s C-level CV uses **contiguous blocks** while `svm_mc` uses **round-robin** — a naive swap changes every output. This is a *correctness* reason to own fold assignment explicitly, independent of the leak fix.
4. **Outer (per-fold / nested) leak is already controlled in RBioFS**: the ncv/cv callers split per outer fold and transform per fold (`zcore_minmax` on train only, re-applied to test). **v3** adds group-aware `sampleIds` to the *outer* split.
5. **`minmax = TRUE` inner-tune scale bug (fix now):** `RBioFS/R/rbioClass_svm.R:170-177` the inner `tune(svm, ...)` / `tune_mc(svm, ...)` call omits `scale`, so it defaults to e1071's `scale = TRUE` (z-score only). The final fit (`:184`) uses the external `zcore_minmax` pre-transform (`minmax`) with `scale = FALSE`. When `minmax = TRUE`, tuning and fitting see **different scales**. Fix: pass `scale = FALSE` to the inner `tune`/`tune_mc` (the data `X` is already transformed).
6. **Imbalanced-fold crash risk:** non-stratified inner CV can produce a single-class fold → `1 - classAgreement(...)` returns `NA` → `tune` fails. Stratification removes this.
7. **RBioFS dependency wiring:** `RBioFS/DESCRIPTION` has `Imports: e1071mc (>= 1.7-17-1)` and `Remotes: jzhangc/e1071mc`. No `NEWS` file in either repo. `e1071mc` uses **hand-written `.Rd`** (no roxygen) with `Imports: parallel`.
8. **NA handling gotcha:** `tune_mc`/`svm` apply `na.action` internally; any `sampleIds` vector must be aligned to the post-`na.action` rows (or validated to have no NAs). RBioFS feeds clean matrices, but the fork helper must still validate.

## Decisions (user-confirmed)

- **Tier 3:** change the `e1071mc` fork to add `stratify`/`sampleIds` to `tune.control`, `tune`, `tune_mc`, `svm_mc.default`/`svm_mc.formula`, and `.svm_mc_cross_validate`. RBioFS threads the two flags through.
- **`stratify = TRUE`** default on all SVM functions and the fork.
- **Fix the `minmax` inner-tune `scale` bug** in the same work.

## Efficiency Insights / Process

- Deparsing the **installed** objects was the fastest reliable route to ground truth (the installed copy is compiled to `.rdb`; reading the repo `R/` files and cross-checking with `deparse` avoided drift between source and binary).
- The **fast-path delegation** (`tune_mc` → `tune` when `n_cores<=1`) is the single most load-bearing detail for the fork: forgetting to add the flags to `tune()` produces a silently serial-inconsistent package.

---

# DEPENDENCY-LEVEL IMPLEMENTATION INSTRUCTION (prompt for the implementer)

> Copy everything in this section verbatim as the task prompt. It is self-contained.

## Goal

Make `e1071mc`'s inner tuning CV and final-model CV **non-leakage-capable** (stratified for class balance; group-aware / repeated-measures safe via `sampleIds`), then wire the two new flags through `RBioFS`'s SVM functions. `stratify` defaults to `TRUE`. Do **not** hand-edit generated files (RBioFS `man/`, `NAMESPACE`, and `e1071mc` `man/*.Rd` are hand-written, not roxygen — edit the `.R`/`.Rd` by hand).

## Part 1 — `e1071mc` fork (`/Users/jingzhang/Documents/git_repo/e1071mc`, branch `master`)

### 1.1 New shared helper
Add `R/e1071mc_cv_fold.R` exporting (or namespacing) one function:

```
.svm_mc_assign_folds(n, k, y = NULL, sampleIds = NULL,
                     stratify = FALSE, regression = FALSE, seed = NULL)
```

Return an **integer fold id vector of length `n`**, values `1..k`. Behavior:
- If `seed` is not `NULL`, call `set.seed(seed)` first.
- **`sampleIds` provided (must have `length(sampleIds) == n`):** assign every row to the fold of its group (rows sharing an ID are never split).
  - Classification (`regression = FALSE`): **group-level stratified** assignment — distribute whole groups across folds so each fold's class proportions ≈ the overall proportions (port the same strategy RBioFS uses in `.assign_group_folds_stratified`, `RBioFS/R/rbioUtil.R`).
  - Regression (`regression = TRUE`): **variance-minimising** greedy assignment of groups (port RBioFS `.assign_group_folds_simple`); fall back to random group assignment if fewer groups than folds.
  - **Validate:** `length(sampleIds) == n`; if a group's members carry >1 class label, `stop(...)` (mirror `RBioFS/R/rbioClass_svm.R:1485-1492`).
  - If fewer unique `sampleIds` than `k`, `warning(...)` (mirror the v3 warning).
- **Else if `stratify` is `TRUE` and `y` is a factor:** within each level, distribute its members across folds round-robin/deterministically so every level's per-fold count matches within ±1 of `floor(count/k)`. This is what prevents a single-class fold.
- **Else:** `rep(1L, length = k)`-style randomization: `fold_id <- ((perm - 1L) %% k) + 1L` where `perm <- sample.int(n)` (i.e., the *current* random behavior; keeps default reproducibility contract with a set seed).
- Keep it **deterministic given `seed`** so the parent's single `sample(n)` seed (set before `mclapply`) yields reproducible folds. Do **not** re-seed inside `mclapply` tasks.
- Guard: `k > n` → `stop("cross must not exceed sampling size!")`; `k == 1` → `stop(...)`.

### 1.2 `tune.control` (`R/tune.R:1-30`)
- Add two formals: `stratify = FALSE`, `sampleIds = NULL`.
- Add them to the returned `structure(list(...), class = "tune.control")` (after `error.fun`).
- Update `man/tune.control.Rd` `\usage{}` and add `\item{stratify}{...}` / `\item{sampleIds}{...}`.

### 1.3 `tune()` (`R/tune.R:32`)
Replace the fold-assignment block (`R/tune.R:71,78-79`) **only for the `cross` sampling** with the helper:
```
perm.ind <- sample(n)                      # keep for fix/bootstrap paths
fold_id  <- .svm_mc_assign_folds(n, tunecontrol$cross, y = train.y,
                sampleIds = tunecontrol$sampleIds,
                stratify = tunecontrol$stratify,
                regression = !is.null(train.y) && !is.factor(train.y))
train.ind <- tapply(seq_len(n), factor(fold_id, levels = 1:tunecontrol$cross),
                    function(x) x[-x])
```
For `fix`/`bootstrap` sampling, leave `train.ind` construction unchanged (`perm.ind` still used). Keep the existing `cross > n` / `cross == 1` guards (they can now live in the helper; keep the outer ones too for a clear message). **This is required** because `tune_mc` delegates to `tune()` when `n_cores <= 1`.

### 1.4 `tune_mc()` (`R/tune_mc.R:29`)
Change the same block (`R/tune_mc.R:84,91-97`) to call the helper identically to `tune()`. Everything else (`one.combination`, grid `mclapply`, returned `structure(list(...), class = c("tune_mc","tune"))`) stays. **Do not change the parallelism unit** — it stays "one parameter combination per task". Update `man/tune_mc.Rd`.

### 1.5 `.svm_mc_cross_validate` (`R/svm_multicore.R:186`)
- Add formals `sampleIds = NULL, stratify = FALSE` (append, after `subset`/`na.action` to avoid positional shifts for named calls).
- Replace `fold.id <- 1L + ((0L:(n-1L)) %% cross)` (`R/svm_multicore.R:207`) with:
```
fold.id <- .svm_mc_assign_folds(n, cross, y = ys, sampleIds = sampleIds,
              stratify = stratify, regression = (type.i > 2))
```
  where `n` is the post-`na.action` row count from `.svm_mc_preprocess` and `ys` is `pp$y`. If `sampleIds` was supplied for a raw call, it must be **length `nrow(x)`** and filtered to match `na.action` (`attr(x, "na.action")`) — document and validate this.
- Update `one.fold` so `tr <- which(fold.id != f)` / `te <- which(fold.id == f)` still work (they already read `fold.id`; no other change needed).

### 1.6 `svm_mc.default` / `svm_mc.formula` (`R/svm_multicore.R`)
- Add `stratify = FALSE, sampleIds = NULL` to **`svm_mc.default`** formals.
- In `svm_mc.default`, pass `sampleIds = sampleIds, stratify = stratify` into the `.svm_mc_cross_validate(...)` call (currently `R/svm_multicore.R:144`).
- `svm_mc.formula` already forwards `...` to `svm_mc.default`, so it inherits the flags — **no change required**, but confirm the `...` pass-through still carries them.
- Update `man/svm_mc.Rd` (usage + argument docs). Also update `man/svm.Rd`/`man/tune.Rd` if they restate `tune.control` fields.

### 1.7 NAMESPACE + version
- The new helper is internal; **do not** export it. Ensure `parallel` is still imported (already is). If the helper uses only base/stats, no new import.
- Bump `e1071mc/DESCRIPTION` `Version:` from `1.7-17-2` to `1.7-18-20261020` (matches the installed-`-YYYYMMDD` suffix convention seen in git tags, e.g. `1.7-17-2-20260824`).
- Add a short note to `e1071mc/README.md` version log (the repo maintains a version log there).

### 1.8 e1071mc verification
- `R CMD check` (at least `R CMD INSTALL` + load) from source.
- A small R script asserting:
  (a) `stratify = FALSE, sampleIds = NULL` **reproduces the previous random folds exactly** for a fixed `set.seed` (backward-compat regression gate).
  (b) `stratify = TRUE` on imbalanced data yields every fold with all classes present.
  (c) `sampleIds` grouped data yields no group split across folds.
  (d) `n_cores = 1` (fast path via `tune`) and `n_cores > 1` give **identical** `best.parameters` for a fixed seed.
  (e) `tune_mc(return$performances)` shape is unchanged.

## Part 2 — RBioFS (`/Users/jingzhang/Documents/git_repo/git_RBioFS`, branch `nightly`)

> RBioFS `man/` and `NAMESPACE` are **roxygen2-generated** — edit only roxygen comments in `R/*.R`, then `devtools::document()`. Do **not** hand-edit `man/*.Rd` or `NAMESPACE`.

### 2.1 `rbioClass_svm()` (`RBioFS/R/rbioClass_svm.R:103`)
- Add args **after `minmax`, before `verbose`**: `stratify = TRUE, sampleIds = NULL`.
- **Inner `tune`/`tune_mc` call (`:169-178`):** add to `tunecontrol = ...`:
  `tune.control(sampling = tune.method, cross = tune.cross.k, nboot = tune.boot.n, stratify = stratify, sampleIds = sampleIds)`.
  **Also pass `scale = FALSE`** to the `tune`/`tune_mc` `svm` call (fixes the `minmax` bug — `X` is already transformed). For `kernel = "linear"` this is harmless.
- **Final `svm`/`svm_mc` call (`:182-193`):** add `stratify = stratify, sampleIds = sampleIds` (only meaningful when `svm.cross.k > 0`, but safe to always pass).
- **Store on object:** `m$stratify <- stratify`; `m$sampleIds <- sampleIds`.
- **Validation (when `sampleIds` is non-NULL):** `length(sampleIds) == nrow(x)`; and for classification, rows sharing an ID share one label (mirror v3 check). Guard: `stratify = TRUE` with `tune.method = "fix"` → `warning("stratify ignored for tune.method = \"fix\".")`.
- **Defensive imbalanced guard:** if `stratify = FALSE` and `tune.method = "cross"` and any class count `< tune.cross.k`, `warning(...)` suggesting `stratify = TRUE` (mirrors existing absent-class handling).
- **roxygen `@param`:** add `stratify`, `sampleIds`; add a `@details` paragraph explaining the **inner tuning CV** is now stratified/group-aware via the `e1071mc` fork and that `stratify = TRUE` is a behavior change.

### 2.2 Thread the flags to every caller (all pass `svm.cross.k = 0`, so the inner `tune` is the leak surface)
Add `stratify = TRUE, sampleIds = NULL` to each signature (after `minmax`, before `verbose`) and pass them into the inner `rbioClass_svm(...)`:
| Function | inner call site |
|---|---|
| `rbioClass_svm_ncv_fs` (`:377`) | `:572` |
| `rbioClass_svm_ncv_fs_v2` (`:903`) | `:1073` |
| `rbioClass_svm_ncv_fs_v3` (`:1420`) | `:1659` — **reuse the existing `sampleIds`** (`:1428`) already validated at `:1467-1493`; pass it to the inner `rbioClass_svm` so the **inner** CV is also group-aware |
| `rbioClass_svm_cv` (`:2001`) | `:2072` |

- **`rbioClass_svm_perm`** (`RBioFS/R/rbioClass_svm_assessment.R`, ~`:1527`): **no change** — it reuses the pre-fitted/already-transformed data with `center.scale = FALSE` and does its own permutation block (not `tune`).
- **`RBioFS/R/legacy.R:373`** inner call: add the two args for consistency (it passes `svm.cross.k = 0`).

### 2.3 Dependency
- `RBioFS/DESCRIPTION`: bump `e1071mc (>= 1.7-17-1)` → `e1071mc (>= 1.7-18)`. `Remotes: jzhangc/e1071mc` already present.
- Bump `RBioFS/DESCRIPTION` `Version:` to the intended release (per AGENTS.md: reconcile `HEAD`=stable / `beta` / `nightly` before building).

### 2.4 RBioFS verification
- `devtools::document()` then `R CMD build RBioFS/` + `R CMD check`.
- Run the existing testthat suite (`Rscript RBioFS/tests/testthat.R`). Note the **2 pre-existing failures** in `test-rbioClass_svm_absent_class.R` are unrelated (absent-class `NULL`-vs-list); do not attribute them to this work.
- New targeted test(s):
  (a) `stratify = TRUE` on an imbalanced 2-class matrix runs without a single-class-fold crash and returns an `rbiosvm` with `$stratify == TRUE`.
  (b) Group-aware (pass a repeated `sampleIds`) produces a model where group rows are not split.
  (c) `minmax = TRUE` run returns a model whose tuned params match a manual `scale = FALSE` inner-tune (regression gate for the scale fix).
  (d) `n_cores = 1` vs `n_cores = 2` give identical `cost`/`gamma` for a fixed seed.
- Do **not** claim "all tests pass"; state which paths are covered (the suite historically only exercises the PR-AUC path).

## Cross-cutting constraints

- **Serial/parallel parity is the #1 acceptance test:** `tune` (n_cores≤1 fast path) and `tune_mc` (n_cores>1) must return identical `best.parameters` under a fixed seed, now that both honor `stratify`/`sampleIds`.
- **Reproducibility:** fold randomness is seeded once in the parent (before `mclapply`); never reseed inside tasks. `mclapply(mc.set.seed = TRUE)` stays.
- **`mclapply` is UNIX-only** — existing limitation, unchanged; note it in docs (the `n_cores<=1`/serial path is the Windows/PSOCK fallback).
- **Backward compatibility gate:** with `stratify = FALSE, sampleIds = NULL`, the new helper must reproduce the *previous random* folds exactly so unstratified results are unchanged.
- **Ordering:** implement and verify `e1071mc` (Part 1) fully **before** running the full RBioFS check (Part 2), since RBioFS depends on the new `tune.control` fields.

## Possible regressions / watch-outs
- `stratify = TRUE` default **changes** inner-CV folds → existing users' tuned `cost`/`gamma`, reported CV accuracy/RMSE, and in the nested-FS functions the selected feature set may shift. Document in both `README`/`NEWS`.
- Group-aware CV can **inflate** RMSE / lower accuracy relative to sample-level CV — that is the correct non-leakage estimate, not a bug.
- `sampleIds` length/NA alignment in `.svm_mc_cross_validate` (post-`na.action`) is the trickiest fork edit; validate explicitly.
- The `minmax` `scale = FALSE` fix changes `minmax = TRUE` outputs (previously tuned on a re-z-scored scale).

## Conversation Turns
**4** user turns: (1) the assessment + plan request; (2) tier selection (chose Tier 3); (3) the two follow-up decisions (stratify default TRUE; fix minmax now); (4) this session-summary + dependency-instruction request.
