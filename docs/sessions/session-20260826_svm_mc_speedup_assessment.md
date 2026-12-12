# Session Summary: Can `svm_mc`/`tune_mc` from e1071mc safely speed up the three RBioFS SVM functions?

**Date:** 2026-08-26
**Model:** `ollama/qwen3.8:27b-mxfp8` (local)
**Repo:** git_RBioFS (RBioFS package, package source in the `RBioFS/` subdir)
**Dependency inspected:** e1071mc `1.7.17.2.20260823` (`/Users/jingzhang/Documents/git_repo/e1071mc`)

## Recap of Key Actions

**Task: Assess/test whether e1071mc's `svm_mc()` and `tune_mc()` can *safely* further speed up `rbioClass_svm_ncv_fs_v3()`, `rbioClass_svm_perm()`, and `rbioClass_svm_cv()` — without changing those three functions.**

- Read all three target functions end-to-end (`RBioFS/R/rbioClass_svm.R` for `v3` and `_cv`; `RBioFS/R/rbioClass_svm_assessment.R` for `_perm`) and the underlying `rbioClass_svm()` they all call.
- Read the e1071mc sources `R/svm_multicore.R` and `R/tune_mc.R`, plus the C cross-validation in `src/Rsvm.c`, to understand exactly how `svm_mc`/`tune_mc` parallelize.
- Ran three empirical benchmarks (in `/var/folders/.../T/opencode/`):
  - `bench1_isolated.R`, `bench3_clean.R`: single-call speedup ceiling of `tune_mc`/`svm_mc`.
  - `bench2c_lean.R`: the outer ` %dopar% ` + inner `mclapply` oversubscription case.
- Produced a written report with findings and recommendations.

## Total Cost

**0** — only a local Ollama model (`qwen3.8:27b-mxfp8`) was used; no paid API calls.

## Key Findings

1. **All three functions are already parallel at the outer level** via `foreach %dopar%` (one `doParallel` worker per CV fold, or per permutation). The inner `rbioClass_svm()` calls run with the serial `svm()`/`tune()` (the CV callers pass `svm.cross.k = 0`, so there is no inner multi-core SVM at all today).
2. **A naive `svm()`→`svm_mc()` / `tune()`→`tune_mc()` swap is unsafe:** `svm()`'s C CV uses **contiguous blocks** (`Rsvm.c:129-132`), whereas `svm_mc` uses **round-robin** folds (`(0:(n-1)) %% cross`); `tune()` vs `tune_mc()` also differ. Benchmark confirmed different per-fold accuracies and a different best parameter — every accuracy/RMSE/p-value/selected-feature would change.
3. **Nesting `svm_mc`/`tune_mc` inside the existing `%dopar%` slow things down:** each worker would spawn `n_cores` fork-children via `mclapply`, giving `K × M` live processes on a 12-core machine — two-level oversubscription. The single-call speedup cannot be stacked on top of the outer parallelism.
4. **The single-call speedup is real** (only when the *outer* loop is serial): `tune_mc` ~8× (30.8s → 3.8s on a 63-combo grid × 3-fold); `svm_mc` ~1.75× (0.72s → 0.41s, 5-fold).
5. **Other caveats even after restructuring:** `mclapply` is UNIX-only (breaks the `PSOCK`/Windows path the current code supports); `mc.set.seed` changes reproducibility vs the current per-worker `set.seed(i)`; `probability = TRUE` (needed later for prediction) must be re-verified per call site.

## Recommendation (summary)

- **Do not** inject `svm_mc`/`tune_mc` into the existing outer `%dopar%` loops of `v3`, `perm`, or `cv` — it changes outputs and slows execution.
- The **only real win** is collapsing the two parallel levels into one (serial outer + `tune_mc`/`svm_mc(n_cores = cores-1)`). Because the three named functions must not change, that means **adding a new variant function** or editing `rbioClass_svm` (which is *not* protected).
- `rbioClass_svm_perm` (999 independent permutations) already has a near-ideal outer parallel structure — no change recommended.
- In `_cv`/`_ncv_fs_v3` the RF-FS step, not the SVM, is usually the dominant cost.

## Efficiency Insights

- **Reading the dependency's source first was the highest-leverage move.** The decisive insight (contiguous-block C CV vs round-robin R CV) came from `Rsvm.c` + `svm_multicore.R`, not from the top-level R signatures.
- **Reproducing the real call graph mattered:** the target functions call `rbioClass_svm` with `svm.cross.k = 0`, so the "inner SVM CV" that a reader might assume is not actually present in the hot path — the real inner work is `tune()` + a no-CV `svm()`.
- **Timing caveat (as in the prior e1071mc session):** the first lean benchmark gave a garbled `sprintf` summary and misleading ratios because a tiny CPU workload made fixed `mclapply`/fork overhead dominate. A larger, CPU-bound workload (`bench3_clean.R`, N=1200, P=80) was needed to get meaningful ~8× / ~1.75× figures.

## Possible Process Improvements

- **A reusable "single-call vs nested" benchmark harness** would prevent repeating the oversubscription reasoning from scratch; encode the two-level structure (`K workers × M inner cores`) as a parameter.
- **Add a regression test** that pins the output of `rbioClass_svm_cv`/`_ncv_fs_v3`/`_perm` so any future parallelism refactor is checked for numerical drift (round-robin vs contiguous-block CV would be caught).
- **Document the `PSOCK`-only portability** constraint alongside any move to `mclapply`-based inner parallelism.
- The existing `bench*.R` scripts live in the OS temp dir and are not version-controlled; a `tests/vignettes/` or `inst/bench/` location would preserve them.

## Conversation Turns

**2** user turns in this session:
1. The assessment request (can `svm_mc`/`tune_mc` safely speed up the three functions without changing them).
2. This session-summary request.

## Other Highlights / Observations

- **The constraint "do not change these three functions" shaped the answer:** the useful speedup *requires* a code change, so the honest conclusion is "no, not as a drop-in; only via a new variant or by touching `rbioClass_svm`."
- **`n_cores` is already plumbed into `rbioClass_svm`** (lines 129-152) but is consumed by the RF-FS step, not the SVM — a subtle point that explains why the SVM path is already serial in the CV callers.
- **Cross-repo evidence:** the analysis spanned two repos (`git_RBioFS` target + `e1071mc` dependency source), which was necessary to reach the C-level fold-assignment conclusion.
- **No code was modified** and no package was installed/built; this was a pure analysis + benchmarking session.
