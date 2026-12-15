# prompt for RBioFS dev

## dev environment setup

**docs:**

- under doc/, create a sessions/ folder to store session notes and summaries
- move all the session summaries and notes from the root directory to doc/sessions/ folder
- rename the sessoin summary files with the following format: `session-YYYYMMDD-topics.md` where `YYYYMMDD` is the date of the session, and topics is a underscore-separated list of the main topics discussed.
- Update AGENTS.md to reflect these changes
- Commit and push the changes to the nightly branch

## rbioClass_svm updates

**e1071mc dependency:**
Add e1071mc (>= 1.7-17-1) to RBioFS dependency. Make sure the e1071mc will be installed when installing RBioFS packge, for example, when using devtools or pak pacakges.  

Remove e1071 as a dependent, and replace all the e1071 @import and @importfrom with e1071mc in a safe way. Update AGENTS.md accordingly afterward.

## metadata updates

**meta data updates:**
Update README.md to include installing package using pak package, and make sure the pak solution works.  

Update the formatting of Installation section of the README.md to match the formatting of the Installation section of this page: /Users/jingzhang/Documents/git_repo/e1071mc/README.md

## rbioClass_svm_ncv_fs_v3

**rbioClass_svm_ncv_fs_v3 initial dev:**
write a v3 version of the "rbioClass_svm_ncv_fs" function: rbioClass_svm_ncv_fs_v3, which would make sure samples (i.e. rows of x, or y) with same sample IDs will be kept together in the same fold during cross-validation. This is important for scenarios where samples are not independent, such as when multiple measurements are taken from the same subject. The v3 function should be based on "rbioClass_svm_ncv_fs", not v2. Reference: RBioFS/R/rbioClass_svm.R, lines 177-696.

I moved the helper functions into their own blocks in the RBioFS/R/rbioUtil.R file, test if rbioClass_svm_ncv_fs_v3 still works. remove all the temporary files after testing if needed. 

the potential "could not find function tune" bug context: the rbioClass_svm_ncv_fs v1, v2, and v3 call rbioClass_svm function for SVM modelling, and rbioClass_svm calls tune function from the e1071 package as its dependency. given this context, test if this bug still exists

For the rbioClass_svm_ncv_fs_v3 function in RBioFS/R/rbioClass_svm.R, add a error handling logic that, if there are samples with the same sample IDs, these sample cannot have different class labels. If such a case is detected, the function should throw an informative error message indicating that samples with the same sample IDs must have the same class label for proper cross-validation. Reference: RBioFS/R/rbioClass_svm.R, lines 1187-1796. Reference for where the helper functions are stored: RBioFS/R/rbioUtil.R.  

**rbioClass_svm_ncv_fs_v3 dev: optimization**
Update rbioClass_svm_ncv_fs_v3() with the following: update verbose (messaging) to only show group-aware spliting is turned on "Group-aware fold assignment: ON" when (i) sampleIds is not NULL AND (ii) sampleIDs are not unique. When "Group-aware fold assignment: ON", the message should show total number of sampleIds and number of unique sampleIds.  

## further e1071mc related optimzation

**rbioSVM function update with e1071mc package:**
Without changing the original rbioClass_svm_ncv_fs_v3(), rbioClass_svm_perm() and rbioClass_svm_cv() functions, assess and/or test if the new svm_mc and tune_mc funtions from the dependency e1071mc could SAFELY further speed them up. Produce a report and recommendations.  

## imbalance data model assessment metrics

**rbioClass_svm_pr_auc:**
Write a function rbioClass_svm_pr_auc that plots precision-recall (P-R) curve and calculates P-R AUC, as well as class-specific F1, F1-macro and F1-micro. Requirements: (1) Use the function rbioClass_svm_roc_auc() (in RBioFS/R/rbioClass_svm_assessment.R) as a template. (2) The new function should also take "rbiosvm" object as input and output a "svm_pr_auc" class object. (3) The "svm_pr_auc" class should be similar to the "svm_roc_auc" class from rbioClass_svm_roc_auc() function. (4) The figure style should be the same as the plotting in rbioClass_svm_roc_auc() function. (5) the new function should be written to the RBioFS/R/rbioClass_svm_assessment.R file.  

add an argument ("pr_avg_curve") to the rbioClass_svm_pr_auc() function to chose if to plot macro or micro averaged P-R curve to the existing per-class P-R curve, i.e. one additional curve to the P-R curve plot. Values should be "micro", "macro" or "NULL", with default to "NULL". Requirements: (1) users can choose to NOT plot the average curve by a "NULL" value to the argument. (2) Once set to "macro" or "micro", and the respective AUC value should also be exported, as part of the "svm_pr_auc" class, otherwise, export "NULL".  

Add the argument "pr_avg_curve" behaviour to the @details block of the function rbioClass_svm_pr_auc() (RBioFS/R/rbioClass_svm_assessment.R), and assess and fix all the indentation errors

**rbioClass_svm_cv_pr_auc:**
Write a function rbioClass_svm_cv_pr_auc to calcuate precision-recall (P-R) curve and calculates P-R AUC, as well as class-specific F1, F1-macro and F1-micro for cross-validation SVM modelling. Requirements: (1) Use rbioClass_svm_cv_roc_auc() function (in RBioFS/R/rbioClass_svm_assessment.R) as a template, and also refer to rbioClass_svm_pr_auc() function (in RBioFS/R/rbioClass_svm_assessment.R). (2) The new function should also take "rbiosvm_nestedcv" or "rbiosvm_cv" objects as input and output a list in similar format as the "auc_res_list" from the rbioClass_svm_cv_roc_auc() function. (4) The figure style should be the same as the plotting in rbioClass_svm_cv_roc_auc() function. (5) the new function should be written to the RBioFS/R/rbioClass_svm_assessment.R file.  

Make a test suit under a new tests/ folder and thoroughly test rbioClass_svm_cv_pr_auc(). Fix any bugs and write a session summary once all is done.  

Fix the "## Open Follow-ups (not in scope)" bug as described in the session summary: docs/session_20260907_cv_pr_auc_testing.md, and test thoroughly to verify the fix. Finally export a session summary of this fix.  

Assess and fix all the indentation errors due to the latest updates.

**extra fixes:**
As per rbioClass_svm_pr_auc, assess the need of adding an explicit return() statement to similar functions in BioFS/R/rbioClass_svm_assessment.R. If so, add the explicit return() statement. Then assess and fix all the indentation errors due to the updates. Finally export a session summary of the fix.  

Assess the whole package and update AGENTS.md if needed.  

## center_scale update  

**zcore_minmax() function:**
Make a "drop-in" replacement for the center_scale() function (R/fileprocessing.R, lines 107-148) named "zcore_minmax()" saved to R/rbioUtil.R, with the following requirements: (1) the new function should be more efficient and faster. (2) The new function should be able to handle both matrix and data.frame inputs, and should return the same list formant for compatibility. (3) The new function should also have an option to return the scaling parameters (mean and standard deviation) used for centering and scaling, so that they can be applied to new data later. (4) The new function should be able to provide "Min-Max" scaling as well as the standard "Z-score" scaling: the function arguments should replace "scale" with "zscore=TRUE/FALSE", and "minmax=TRUE/FALSE". (5) The function places transformation order as zcore first, then minmax second. (6) The new function should have proper error handling for invalid inputs, such as non-numeric data or missing values. (7) The new function should be thoroughly documented with examples in the Roxygen2 format. (8) For the documentation, explain zscore -> minmax transformation order, and the rationale behind it. (9) The new function should be thoroughly tested with various input types and edge cases. (10) Finaly, export a session summary under /docsand update AGENTS.md accordingly.  

**update rbioClass_svm with new transformation behavior:**
Integrate the new zcore_minmax() function into rbioClass_svm() function (RBioFS/R/rbioClass_svm.R, lines 1-170), replacing the old center_scale() function. Requirements: (1) maintain compatibility with existing code and function calling, (2) add zscore and minmax augments and explain the zscore first and minmax second when both set to TRUE. (3) Update the documentation of rbioClass_svm() to reflect the new transformation options and their usage, inlcuding the zscore and minmax transformation order. (4) Ensure that the new transformation behavior is consistent with the existing functionality and does not introduce any regressions. (5) Test the updated rbioClass_svm() function with various datasets to verify that it works correctly with both z-score and min-max scaling options. (6) Finally, export a session summary under /docs and update AGENTS.md accordingly. 

Update all functions calling rbioClass_svm, such as, but not limited to, rbioClass_svm_cv(), rbioClass_svm_ncv_fs_v3() and rbioClass_svm_perm() to use the new zcore_minmax() function for data transformation, replacing the old center_scale() function, while ensure compatibility. Ensure that the new transformation options (zscore and minmax) are properly integrated into these functions, and update their documentation accordingly. Test the updated functions with various datasets to verify that they work correctly with both z-score and min-max scaling options. Finally, export a session summary under /docs and update AGENTS.md accordingly.

Fix all the indentation errors in the updated functions due to the latest updates. 

Can you assess if svm_mc and tune_mc functions from the e1071mc package could be configured to implement non-leakage cross-validation for SVM modelling and tuning, and if so, provide a detailed plan on how to integrate these functions into the existing rbioClass_svm() function and the functions calling rbioClass_svm(). The plan should include any necessary changes to the function's arguments, error handling, and documentation. Additionally, assess the potential performance improvements and any trade-offs that may arise from using these functions.

## debugging  

**part1:**
With the latest updates to the e1071mc pacakge, rbioClass_svm() function and its related functions, assess if the current implementation of leakage proof cross-validation and tuning is valid and effective. Assess bugs and potential issues, and provide a detailed report on the findings. If any issues are found, propose solutions and implement them in the codebase. Update the documentation accordingly and ensure that all functions are thoroughly tested to verify their correctness and performance. Finally, export a session summary under /docs and update AGENTS.md accordingly.

due to the growing context, stop the current tasks and generate a prompt so that I can continue the assessment in a new session. 

**part2:**  
Handoff prompt: RBioFS non-leakage CV assessment — continuation
Goal
Complete the assessment of the leakage-proof CV/tuning implementation in rbioClass_svm() + related functions (repo: /Users/jingzhang/Documents/git_repo/git_RBioFS, branch nightly, package source in RBioFS/ subdir) against e1071mc 1.7.18 (installed at /Library/Frameworks/R.framework/Versions/4.6/Resources/library/e1071mc). Assessment + most fixes are done; what remains: resolve an R CMD INSTALL hang, run the test suite, write the /docs session summary, update AGENTS.md.
Working tree state (uncommitted — do not commit)
Changed:
- RBioFS/R/rbioClass_svm.R — all bug fixes (details below)
- RBioFS/R/rbioUtil.R — new internal helper .subset_zcore_minmax(params, cols) (restricts a fitted zcore_minmax object to named columns; NULL-safe; transforms are strictly column-wise so subsetting is exact)
- RBioFS/man/rbioClass_svm.Rd, rbioClass_svm_cv.Rd, rbioClass_svm_ncv_fs.Rd, rbioClass_svm_ncv_fs_v2.Rd (roxygen2-regenerated), new RBioFS/man/dot-subset_zcore_minmax.Rd
New (untracked):
- RBioFS/tests/testthat/test-rbioClass_svm_cv_transform.R — regression tests T1a–T1d (test-fold transform correctness for rbioClass_svm_cv z-score + min-max paths, rbioClass_svm_ncv_fs_v2, rbioClass_svm_ncv_fs v1), T2 (regression best.rmse.summary), T3a–c (sampleIds outer-fold warning / length error / label-conflict error), T4 (per-fold uni.sig.fs), T5 (v3 group-aware outer folds), T6 (loose perf gate: zcore_minmax elapsed < max(3 * base::scale elapsed, 5s) on 500×2000)
Note: test-rbioClass_svm_nonleakage_cv.R was already untracked before this session (per AGENTS.md).
Assessment findings (evidence-gathered, not guessed)
Valid / effective (no change needed):
- Inner tuning CV is leak-free: e1071mc::tune()/tune_mc() build folds via .svm_mc_assign_folds(n, cross, y, sampleIds, stratify, regression) from training-only data. Stratified per class; group-aware (id rows never split; same-id label conflicts rejected). Serial vs parallel (tune vs tune_mc) build identical folds (fold construction is pre-parallel; verified by existing test 2.4(d)).
- Outer CV: v1/v2/rbioClass_svm_cv are row-level (classification class-stratified, regression shuffled+contiguous) — fine for independent samples. v3 is the only fully group-leak-safe function (group-aware outer folds via .assign_group_folds_stratified / .assign_group_folds_simple in rbioUtil.R).
- Univariate limma FS and rRF-FS run on outer-fold training rows only; class weights derived from outer training set (acceptable hyperparameter).
Bugs found & fixed in this session:
1. (Critical) Double transform in test folds of rbioClass_svm_cv, rbioClass_svm_ncv_fs, _v2, _v3: training data was transformed in the FS-prep step, then rbioClass_svm was called with center.scale = TRUE and transformed it again (near-identity), storing near-identity params (meanX ≈ 0, columnSD ≈ 1). The test fold was re-applied with those params → raw test data fed to a model trained on transformed data (train/test scale mismatch; CV accuracy/RMSE and stored cv_test_data systematically wrong; can produce spurious constant predictions). Verified numerically (script: /private/var/folders/h0/y9lck4c90jzgw8k3xs0h6zlc0000gn/T/opencode/rbiofs_bug_check.R: stored meanX exactly 0/1; test col mean after "re-apply" = 49.5342 = raw mean). Fix: capture the fitted transform object in the FS stage (fs_transform / cv_transform), call inner rbioClass_svm(..., center.scale = FALSE) (removed zscore/minmax args there), and re-apply the stored transform to the test fold. Edge case handled: transform is fitted on all constant-column-removed columns but the test fold holds only selected fs columns → sweep would mis-align length-p params → hence .subset_zcore_minmax() used in v1/v2/v3 (not needed in rbioClass_svm_cv, which transforms full-width test rows). legacy.R (rbioClass_svm_ncv_fs_legacy, ~line 383–391) has the same bug but is frozen by repo convention — report only, do not fix.
2. best.nested.rmse.summary = best.nested.acc.summary (v1/v2/v3) and best.rmse.summary = best.acc.summary (rbioClass_svm_cv): in regression the field was NULL. Fixed to the RMSE summary variable.
3. uni_sig_fs <- nested_cvfs.list$uni_sig_fs (always NULL) in v1 & v3 nested_cvm_func: fixed to nested_cvfs.list[[i]]$uni_sig_fs.
4. sampleIds in v1/v2/cv only protects the INNER CV; outer folds are row-level so groups can be split across outer folds (leakage for repeated measures). Added early validation (length check; same-id label-conflict check for classification) + a warning pointing to rbioClass_svm_ncv_fs_v3; v1/v2 output now stores sampleIds (was hardcoded NULL).
5. tune.method = "boot" was passed as sampling = "boot" to tune.control() (expects "bootstrap"; only worked via the else-branch dispatch): now normalized via tunecontrol.sampling.
6. class.weight (singular) in the final svm()/svm_mc() calls: works only via R partial argument matching (verified: identical decision values for singular/plural — not a bug); renamed to class.weights for robustness.
7. Docs fixed: rbioClass_svm n_cores (NULL = serial, was documented as cores-1); note that serial svm() internal CV (svm.cross.k > 0, n_cores <= 1) ignores stratify/sampleIds (args absorbed by ...; libsvm C-level CV) while svm_mc honours them — not a leak (final model fits on all training rows; nested wrappers use svm.cross.k = 0); note that bootstrap ("boot") resamples are not group-aware/stratified; sampleIds docs in v1/v2/cv state the outer-fold limitation.
Report-only (no code change): rbioClass_svm_cv randomState arg is unused/dead; duplicate "unique ids < k" warnings (RBioFS + e1071mc); legacy.R double-transform bug (frozen).
Remaining steps (in order)
1. Resolve the R CMD INSTALL hang (blocker). R CMD INSTALL RBioFS/ ran 25+ min of CPU and was killed. sample <pid> showed it stuck in parseRd (tools.so) during help-DB build. All Rd files are ≤11KB, so one specific file pathologically triggers the C parser. Suspect: the roxygen2-regenerated Rd files (all rewritten Nov 22 13:30) vs the older set that passed R CMD check on Oct 31 (log: RBioFS/RBioFS.Rcheck/00check.log). Bisect per file with a per-file alarm (no timeout binary on macOS):
cd RBioFS/man && for f in *.Rd; do
  out=$(perl -e 'alarm 25; exec @ARGV' Rscript -e "invisible(tools::parse_Rd('$f'))" 2>&1); rc=$?
  [ $rc -ne 0 ] && echo "FAIL($rc) $f: $(echo "$out" | tail -1)"
done; echo done
Fix the malformed Rd at its roxygen source in R/*.R and regenerate (Rscript -e 'roxygen2::roxygenise("RBioFS", clean = TRUE)'); if no file fails, install with help skipped (check R CMD INSTALL --help for the flag) since tests only need a working code install.
2. R CMD INSTALL RBioFS/ (currently installed version is the old 0.8.3.20261031).
3. Run Rscript RBioFS/tests/testthat.R. Expect: new file passes; 2 pre-existing failures in test-rbioClass_svm_absent_class.R (rbioClass_svm_roc_auc / _v2 expect NULL, receive list) — unrelated to this work, don't "fix" them. If T4 (limma univariate on tiny data) or T6 (perf gate) fails, tune the test, not the package, unless the failure reveals a real regression.
4. Optionally R CMD check on a fresh tarball (R CMD build RBioFS/); if too slow on this loaded machine, state what was not verified.
5. Write session summary to /Users/jingzhang/Documents/git_repo/git_RBioFS/docs/ following existing naming convention (e.g. session_20261020_svm_mc_nonleakage_cv.md): task, validity assessment (what the non-leakage CV guarantees at inner vs outer level per function version), findings table with evidence, fixes (diff summary), test results incl. pre-existing failures, performance notes (fix removes one redundant transform per fold; zcore_minmax matrixStats path competitive with base::scale), legacy.R note, follow-ups.
6. Update root AGENTS.md: Validation section (new test file + coverage; note both nonleakage-era test files untracked), Conventions (inner SVM now center.scale = FALSE in all CV wrappers; cv_test_data is correctly transformed; .subset_zcore_minmax helper), Gotchas (v1/v2/cv sampleIds inner-only + warning → use v3 for full group CV; legacy.R double-transform bug frozen; the parseRd install hang if identified).
Gotchas / environment
- AGENTS.md and prompts.md are gitignored; never hand-edit RBioFS/man/* or NAMESPACE (roxygen2 >= 8.1.1).
- After roxygenise(..., clean = TRUE), unchanged Rd files get mode 755→644 — restore with chmod 755 to keep the diff clean (already done this session; will recur on regeneration).
- e1071mc API: tune.control(sampling = c("cross","fix","bootstrap"), cross, nboot, stratify, sampleIds); tune()/tune_mc() dispatch else-branch = bootstrap; svm_mc.default(..., stratify, sampleIds) honours them for final-model internal CV; svm.default does not.
- This machine is heavily loaded (llama-server: ~40GB RAM, high CPU) — use generous shell timeouts and avoid parallel heavy R jobs.
- Evidence script (re-runnable): /private/var/folders/h0/y9lck4c90jzgw8k3xs0h6zlc0000gn/T/opencode/rbiofs_bug_check.R.
- No commits requested; leave the working tree dirty.



**part 3:**
Address the follwoing:
1. Fix or update the 2 pre-existing `test-rbioClass_svm_absent_class.R` expectations (absent-class fold now returns a list, not NULL — decide which behaviour is intended).
2. Add `testthat` to `Suggests:` (check WARNING).
3. Remove the dead `randomState` argument from `rbioClass_svm_cv` or wire it up.
4. Deduplicate the "unique ids < k" warning (RBioFS + e1071mc).
5. Commit the two untracked test files (and this session's changes) before relying on the suite in `R CMD check` — no commits made this session per instructions.
6. Optional: extend the `uni.log2trans = TRUE` path with an explicit NaN check + clear message (currently NA P.Values are dropped by the `which()` fix and, if all are NA, the user gets the intended "No statistically significant features found" stop).
Reference: docs/session_20261122_cv_leakage_assessment.md
Requirements: (1) the new path should be tested with a small dataset that has all NA P.Values, and (2) the error message should clearly indicate that the user should check their input data for issues. (3) USE SUBAGENTS to reduce context piling and improve the efficiency of the assessment. (4) update AGENTS.md if needed. (5) clean up all temporary files, if any. (5) Finally, export a session summary under /docs and update AGENTS.md accordingly.

Assess and fix any indentation errors and typos due to the latest updates. Update README.md and AGENTS.md accordingly, if needed.

Continue to assess the rest of rbioClass_svm.R and fix any indentation errors and typos. Next, assess rbioUtil.R and fix any indentation errors and typos. Athoroughly test the fixed functions and ensure that they work correctly. Finally, export a session summary under /docs and update README.md and AGENTS.md accordingly.

Bump version to 0.8.3-20261125. Commit and push the current version to the nightly branch.

**replace non _mc versions of e1071:**
Is it possible to replace all use of svm() and tune() functions in the rbioClass_svm() function and its related functions with the new svm_mc() and tune_mc() functions from the e1071mc package, while ensuring that the new implementation maintains the same functionality and performance as the original implementation, even when n_cores = 1 or NULL? This is to make sure the leakage proof cross-validation and tuning is valid and effective even when parallelization is not used. If so, provide a detailed plan on how to implement this change, including any necessary modifications to the function's arguments, error handling, and documentation. Additionally, assess the potential performance improvements and any trade-offs that may arise from using these functions. Finally, export a session summary under /docs and update AGENTS.md accordingly. DELGATE TO SUBANGENTS when possibleto reduce context piling and improve the efficiency of the assessment.

## RBioFS fs_failure fix

**rbioClass_svm_ncv_fs_v3 fs_failure fix:**

Apply "Phase 1 prompt: RBioFS package fixes" fix prompt implementation from this file: /Users/jingzhang/Documents/git_repo/git_nmt_commandline/docs/session_20261202_d1_root_cause_and_fix_plan.md. Use subagents to delegate and mitigate context piling. The fix should address the fs_failure issue that occurs when the function is called with certain input data. The fix should be thoroughly tested with various datasets to ensure that it works correctly and does not introduce any regressions. Finally, export a session summary under /docs and update AGENTS.md accordingly.

Additional reference: /Users/jingzhang/Documents/git_repo/git_nmt_commandline/docs/session_20261130_k_option_deprecation.md, lines 160-167, 204-279

**re-assess the outter fold failure issue:**
For rbioClass_svm_ncv_fs() and rbioClass_svm_ncv_fs_v3(), re-assess the outer fold failure issue that was reported in the previous session. The issue is that a failing fold k only surfaced after the remaining folds had already run, which caused deferred error propagation. Please explain what is the benefit of the fix to ensure that the loop is now sequential and aborts at the failing fold. Is it possible to implement a fix that allows the loop to continue running even if a fold fails, while still ensuring that the error is properly propagated and reported, without breaking the overall process? If so, provide a detailed plan on how to implement this fix, including any necessary modifications to the function's arguments, error handling, and documentation. Additionally, assess the potential performance improvements and any trade-offs that may arise from using this approach. If not possible, explain the reason. Finally, export a session summary under /docs and update AGENTS.md accordingly.

**implement the updated the outter fold failure issue fix:**
Please implement the proposed fix for the outer fold failure issue in rbioClass_svm_ncv_fs() and rbioClass_svm_ncv_fs_v3(), according to: docs/session_20261207_outer_fold_error_handling_reassessment.md. Thoroughly test the implementation and ensure that it works correctly. Finally, export a session summary under /docs and update AGENTS.md accordingly.

## rbioClass_svm_ncv_fs_v3() fs_transform re-apply fix

Plan a comprehensive fix for the rbioClass_svm_ncv_fs_v3() fs_transform re-apply issue, as described in: docs/session_20261207_outer_fold_error_handling_reassessment.md: rbioClass_svm_ncv_fs_v3()'s nested_cvm_func re-applies the full fs_transform to the subsetted test fold instead of .subset_zcore_minmax(fs_transform, fs) as base/v2 do (since 4688aa7), causing the 16 "STATS is longer" sweep warnings and a column-mismatched test-fold transform whenever subsetting occurs. Fixing it changes v3 numerics and needs its own decision + regression gate. Export a session summary under /docs that includes the fix plan, as a prompt for the next session, and update AGENTS.md accordingly.

Assess if the fix (i.e. detailed instruction, or prompt) is feasible to implement, here: docs/session_20261207_v3_fs_transform_fix_plan.md. If so, implement the fix. Use sub-agents to delegate and offset context piling, if needed. When done, export a session summary to /docs.

## misc
**session summary rename:**
Rename all the session summary files under docs/ to follow the naming convention: docs/session_<YYYYMMDD>_<topic>.md. For example, docs/session_20260825_e1071mc-migration.md. 

**pak installation not working:**
Assess and fix the following error, when trying to install RBioFS package using pak package. 
~~~~~~~~~
Error: 
! error in pak subprocess
Caused by error: 
! Could not solve package dependencies:
* github::jzhangc/git_RBioFS/RBioFS@nightly: Can't install dependency jzhangc/e1071mc (>= 1.7-18)
~~~~~~~~~
Once done, export a session summary under /docs and, if needed, update AGENTS.md accordingly.

**misc fix for rbioReg_plsr() and version bump:**

The package fixed according to this: /Users/jingzhang/Documents/git_repo/git_nmt_commandline/docs/sessions/session-20261213-perm_method_verbose_fix_implementation.md. Please check if the fix is correct and thoroughly test the rbioReg_plsr() function. If any issues are found, please fix them and update the documentation accordingly. If all good, update README.md, bump version to 0.8.4-20261213, commit and push to the nightly branch. Finally, export a session summary under /docs and update AGENTS.md accordingly.

**misc fix for "prefix Rdata" and version bump:**

The package fixed according to this: /Users/jingzhang/Documents/git_repo/git_nmt_commandline/docs/sessions/session-20261213-prefix_rdata_perm_compat_fix_implementation.md. Please check if the fix is correct and thoroughly test the rbioReg_plsr() function. If any issues are found, please fix them and update the documentation accordingly. If all good, update README.md, bump version to 0.8.4-20261214, commit and push to the nightly branch. Finally, export a session summary under /docs and update AGENTS.md accordingly.



## version bumps

**bump version to 0.8.3-20261126:**
bump version to 0.8.3-20261126, update README.md, commit and push to the nightly branch

**leakage proof updates**
Updarte version number: 0.8.3-20261122. Update the README.md file, following the existing format and naming convention. Commit and push the current version to the nightly branch.
Note: the version number is not incremented because the changes are not user-facing, and the package is not yet on CRAN.

**rbioClass_svm_ncv_fs_v3 fs_failure fix**
Update version number: 0.8.3-20261202. Update the README.md file, following the existing format and naming convention. Commit and push the current version to the nightly branch.
Note: the version number is not incremented because the changes are not user-facing, and the package is not yet on CRAN.

**merge to beta branch:**
Merge the nightly branch to the beta branch. The beta version number should be: 0.8.3. Update the README.md file, following the existing format and naming convention. For the README.md file, under "0.8.3 and beyond" block, ONLY the "(ADDED)" block is to be merged to beta under the version 0.8.3, i.e. NO "(ICEBOX)" block. 

**continue with the new version number: 0.8.4-<YYYYMMDD>**
Update the version number to 0.8.4-<YYYYMMDD> for the current and next round of development. Update the README.md file, following the existing format and naming convention. Commit and push the current version to the nightly branch.

**version bump to 0.8.4-20261208**
Updarte version number: 0.8.4-20261208. Update the README.md file, following the existing format and naming convention. Commit and push the current version to the nightly branch.
Note: the version number is not incremented because the changes are not user-facing, and the package is not yet on CRAN.

**back port beta branch README.md to the nightly branch:**
Back port the beta branch README.md information to the nightly branch. Specifically, update the nightly branch README.md to include the 0.8.3 updates as presented in the beta branch README.md (i.e. the "0.8.3 (December.3.2026)" block), with the title "0.8.3 (December.3.2026)", just like the beta branch. Then, all further updates to the nightly branch should be under "0.8.4 and beyond (Feature roadmap)" block. Additionally, follow the existing format. Commit and push the current version to the nightly branch.