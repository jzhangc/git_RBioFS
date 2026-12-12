# Session 2026-12-10: pak dependency-resolution fix for RBioFS@nightly

## Problem

`pak::pkg_install("github::jzhangc/git_RBioFS/RBioFS@nightly")` failed at the
solver stage:

```
! Could not solve package dependencies:
* github::jzhangc/git_RBioFS/RBioFS@nightly: Can't install dependency jzhangc/e1071mc (>= 1.7-18)
```

Investigation surfaced **three independent breakages** in the dependency layer,
plus one local-environment blocker at the actual install stage.

## Root causes and fixes

### 1. e1071mc version mismatch (the reported error)

- `RBioFS/DESCRIPTION` requires `e1071mc (>= 1.7-18)` (bumped in RBioFS commit
  `c8f8471`, 0.8.3-20261031) and declared `Remotes: jzhangc/e1071mc` **without
  a ref**, so pak resolved the GitHub **default branch (`master`)**.
- e1071mc `master` was stuck at `Version: 1.7-17-2` (`1.7-17-2 < 1.7-18` in R
  version comparison). The `1.7-18` bump — which carries the
  `.svm_mc_assign_folds()` stratify/sampleIds helpers RBioFS's non-leakage CV
  depends on — existed only on e1071mc `nightly` (`cb7ec81`, pushed).
- **Fix (user-approved):** merged e1071mc `nightly` into `master` and pushed.
  Not a linear fast-forward (master carried old merge commits `ccca53f`,
  `c5608df`, `e9ec721`), so a merge commit was created; `DESCRIPTION` and
  `README.md` conflicted and were resolved by taking the nightly side. Result:
  e1071mc `master` = `d2fe15e`, tree identical to `nightly`,
  `Version: 1.7-18`. Verified via GitHub contents API (`?ref=master`).
  The local e1071mc repo was left checked out on `nightly` as found.

### 2. RBioplot Remotes mapping (case mismatch)

- After fix 1, the solver also failed with
  `Can't find package called ... RBioplot`. Reproduced minimally: pak matches
  a github `Remotes:` entry to the dependency **by repo name**; the repo is
  `rbioplot` but the dependency is `RBioplot` (case differs), so the mapping
  silently failed and pak searched CRAN (where RBioplot does not exist).
- **Fix:** explicit package-name prefix in `Remotes:` (pak/pkgdepends
  convention): `RBioplot=jzhangc/git_R_STATS_KBS/package/rbioplot`. Verified:
  resolves to RBioplot 0.5.5 (github, OK).

### 3. mltools removed from CRAN

- The solver also failed with `Can't find package called mltools`. Verified
  that mltools is **gone from the current CRAN index**: absent from
  `src/contrib/PACKAGES` (25,965 pkgs, `available.packages()` agrees),
  `src/contrib/mltools_0.3.5.tar.gz` returns 404; it survives only in
  `src/contrib/Archive/` (and stale crandb/www pages).
- RBioFS genuinely needs it: `one_hot` is imported
  (`@importFrom mltools one_hot`, `R/rbioUtil.R:522`, used at line 535 in
  `rbioUtil_onehotEncoding()`), so removal was not an option.
- **Fix:** upstream repo `github::ben519/mltools` is alive (master,
  `Version: 0.3.6` >= 0.3.5), so redirected via
  `Remotes: mltools=github::ben519/mltools`. Verified: resolves to mltools
  0.3.6 (github, OK).

### 4. Stale root-owned lock files (install stage, local machine)

- With resolution fixed, the install itself failed with
  `filelock::lock ... Cannot open lock file: Permission denied`.
- Root cause: `/Library/Frameworks/R.framework/Versions/4.6/Resources/library/_cache/`
  held two 0-byte lock files (`RBioFS.lock`, `remotes.lock`) owned by `root`,
  mode `-rw--w----`, left over from a previous **sudo** install. `filelock`
  opens them read-write; the user has no read bit, hence permission denied.
  (pkgdepends computes `lib_cache = <lib>/_cache` via `library_cache()`.)
- **Fix (user-approved):** removed both stale lock files (no sudo needed; the
  `_cache` dir is `admin`-group writable).

## Changes made

| Repo | Change |
| --- | --- |
| `jzhangc/e1071mc` | merge `nightly` -> `master` (`d2fe15e`), pushed; master now `Version: 1.7-18` |
| `jzhangc/git_RBioFS` (nightly) | `RBioFS/DESCRIPTION` `Remotes:` fixed (commit `4d90c04`, pushed): `RBioplot=jzhangc/git_R_STATS_KBS/package/rbioplot`, `jzhangc/e1071mc`, `mltools=github::ben519/mltools` |
| local R library | removed stale root-owned `_cache/RBioFS.lock`, `_cache/remotes.lock` |

`Imports:` constraints unchanged (`mltools (>= 0.3.5)`, `RBioplot (>= 0.5.2)`,
`e1071mc (>= 1.7-18)` all still satisfied by the resolved sources).

## Verification

1. `pak::pkg_deps("local::.../RBioFS")` (pre-push): 181 packages resolved;
   RBioplot 0.5.5 / mltools 0.3.6 / e1071mc 1.7-18 all `OK` (github).
2. `pak::pkg_deps("github::jzhangc/git_RBioFS/RBioFS@nightly")` (post-push):
   same, 181 packages, all OK.
3. `pak::pkg_install("github::jzhangc/git_RBioFS/RBioFS@nightly")`:
   `Installed RBioFS 0.8.4-20261210 (github::jzhangc/git_RBioFS@4d90c04)`;
   1 pkg + 186 deps: kept 175, upd 1.
4. `library(RBioFS)` loads; e1071mc 1.7.18, RBioplot 0.5.5, mltools 0.3.6
   present; `mltools::one_hot` intact.

## Notes / follow-ups

- **beta branch not touched** (user chose nightly-only). Beta carries the same
  `e1071mc (>= 1.7-18)` requirement and the old `Remotes:` field; it will fail
  the same way until the same two `Remotes:` lines are back-ported (e1071mc
  master is already fixed globally, so beta only needs the RBioplot/mltools
  lines).
- Avoid `sudo R CMD INSTALL`/`sudo pak` on this machine: it created the
  root-owned `_cache` locks that broke the next non-sudo install. If a sudo
  install is ever needed, `sudo chown -R $(whoami) .../library/_cache`
  afterwards.
- `raw.githubusercontent.com` served a cached stale `master/DESCRIPTION` right
  after the push; the GitHub contents API (`?ref=master`) reflected the new
  commit immediately. Prefer the API (or a cache-busting ref) when verifying
  pushes.
- The `Remotes` `pkgname=` prefix is required whenever the GitHub repo name and
  the R package name differ in case (or at all); plain `user/repo` only works
  for exact name matches.