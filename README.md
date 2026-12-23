# git_RBioFS
A comprehensive yet straightforward machine learning package for biological and biochemical research

To cite in publication
  
    Genuer R, Poggi JM, Tuleau-Malot C. 2010. Variable selection using random forests. Pattern Recognition Letters. 31(14): 2225-2236.
    Zhang J, Hadj-Moussa H, Storey KB. 2016. Current progress of high-throughput microRNA differential expression analysis and random forest gene selection for model and non-model systems: an R implementation. J Integr Bioinform. 13: 306. doi: 10.1515/jib-2016-306.
    Zhang J, Hadj-Moussa H, Storey KB. 2020. Marine periwinkle stress-responsive microRNAs: a potential factor to reflect anoxia and freezing survival adaptations. GENOMICS. 020 Jul 27: S0888-7543(20)30169-5. doi: 10.1016/j.ygeno.2020.07.036.
    Zhang J, Richardson DJ, Dunkley BT. 2020. Classifying post-traumatic stress disorder using the magnetoencephalographic connectome and machine learning. Scientific Reports. 10(1): 5937. doi: 10.1038/s41598-020-62713-5.


## Installation

Install from the `nightly` branch (the active development source) unless a stable
or pre-stable build is intended. `RBioFS` depends on Bioconductor packages, so
point R at the Bioconductor repositories before installing (both `devtools` and
`pak` read R's global `repos` option / pass `repos = BiocManager::repositories()`)
and make sure `BiocManager` is installed and `BiocManager::install()` has been run.

`pak` (recommended) has no `ref` argument; the build is encoded in the URL as
`github::jzhangc/git_RBioFS/RBioFS@<build>`. `install_github` takes the build via
its `ref` argument.

### From GitHub with `pak`

```r
if (!requireNamespace("pak", quietly = TRUE))
    install.packages("pak")

# set Bioconductor repositories (pak reads R's global repos option)
options(repos = BiocManager::repositories())

# stable release
pak::pkg_install("github::jzhangc/git_RBioFS/RBioFS")

# pre-stable build (beta)
pak::pkg_install("github::jzhangc/git_RBioFS/RBioFS@beta")

# nightly build
pak::pkg_install("github::jzhangc/git_RBioFS/RBioFS@nightly")
```

### From GitHub with `devtools`

```r
if (!requireNamespace("devtools", quietly = TRUE))
    install.packages("devtools")

# install Bioconductor support (if not already done)
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install()

# stable release
devtools::install_github("jzhangc/git_RBioFS/RBioFS", repos = BiocManager::repositories())

# pre-stable build (beta)
devtools::install_github("jzhangc/git_RBioFS/RBioFS", repos = BiocManager::repositories(), ref = "beta")

# nightly build
devtools::install_github("jzhangc/git_RBioFS/RBioFS", repos = BiocManager::repositories(), ref = "nightly")
```

`install_github` forwards `ref` to the underlying `remotes::install_github`;
`ref` accepts a branch name (here, `beta` or `nightly`) and defaults to
`"HEAD"` (the repository's default branch, the stable release).

### From source

```r
# from a source checkout
R CMD INSTALL .

# or, build and install the tarball
R CMD build .
R CMD INSTALL RBioFS_<version>.tar.gz
```

Update log

    0.8.4 and beyond (Feature roadmap)
    (ICEBOX)
      - New PLSR function(s)
        - rbioReg_plsr() function added for PLS regression analysis
          - "rbiomvr" object from this function has model.type = "regression"
        - rbioReg_plsr_predict() function added for PLS regression analysis
        - All relevant classification only functions now only accepts "rbiomvr" object with model.type = "classification"
        - A bug fixed for rbioReg_plsr_perm() where the intercept term wasn't excluded

      - Update to SVM function(s)
        - rbioClass_svm_perm() plot output file name fixed

      - Update to PLS-DA function(s)
        - Multivariate Y modelling now possible with rbioFS_plsda
        - rbioFS_plsda_vip_plot() plot output file name fixed
        - rbioClass_plsda_perm() plot output file name fixed
        - rbioClass_plsda_roc_auc() plot.lineSize argument added
        - Print function for relevant functions to accommodate the new plsr functions
        - A bug fixed for rbioClass_plsda_perm() where the intercept term wasn't excluded

      - Update to the PCA function(s)
        - rbioFS_PCA() updated with S3 print method
        - rbioFS_PCA() updated with 3D score plots
        - rbioFS_PCA_app() updated with 3D score plots
        - When set, rbioFS_PCA() also displays loadingplot when using more than 2 PCs

    (ADDED)
      - Update to PLS-DA function(s)
        - rbioClass_plsda(), rbioReg_plsr() migrated to the zscore_minmax() transform: new zscore (default TRUE) and minmax (default FALSE) arguments replace the deprecated scale argument (kept as a backward-compatible alias); the stored model$centerX is now a zscore_minmax result (with a legacy scale field), and the new-data re-application in rbioClass_plsda_predict()/rbioClass_plsda_roc_auc() honors the min-max bounds via .apply_zscore_minmax(). minmax = TRUE requires validation = "none" (pls::mvrCv can only fit per-segment center + z-score, so min-max validation CV is unsupported and now raises an informative error). A latent bug in rbioClass_plsda_predict() was fixed: its input check referenced an undefined variable x, erroring on every call
        - Explicit legacy-object guard in rbioClass_plsda_perm(): objects saved by pre-fix RBioFS builds (before 20261209; detected via the missing centerX$zscore field) now trigger a warning stating that the stored validation RMSEP comes from the leaky whole-dataset-z-score CV while the perm refits use the current per-segment protocol, so the original-vs-null comparison mixes protocols and the p-value is not interpretable; the run still completes (warning, not stop, for backward compatibility) and recommends retraining with the current package
        - A bug fixed for rbioClass_plsda_perm() where both perm refit closures refit with the package default PLS algorithm instead of the object's stored method (object$method; repo-saved models are "oscorespls" while the default is "simpls"), so the perm null distribution could be generated with a different algorithm (and different loadings) than the stored model; the refits now pass method = object$method

      - Update to PLS function(s)
        - rbioClass_plsda() and rbioReg_plsr() updated with a new sampleIds argument for group-aware (repeated-measures) validation CV: with repeated sample IDs and validation = "CV", the validation segments are assigned group-aware (all rows of one subject stay in the same segment; per-class group stratification for PLS-DA via .assign_group_folds_stratified(), greedy group-mean balancing for PLSR via .assign_group_folds_simple(), through the new internal .assign_group_segments() helper) and handed to pls::plsr as a user-supplied segment list (pls:::mvrCv takes list segments as-is, so the per-segment leak-free center + z-score protocol is unchanged). The argument follows ... (name-only, zero positional-argument breakage); the guards mirror rbioClass_svm_ncv_fs_v3() (length stop, type stop with as.character() coercion, same-ID-different-label stop for PLS-DA, unique-IDs < segments warning); validation = "LOO" with supplied IDs stops (pls hardcodes row-level jackknife segments; the message points to validation = "CV"); the minmax = TRUE precedence is unchanged. Two new object items: sampleIds (coerced character vector or NULL) and validation_grouped (logical). When all supplied IDs are unique, the group path is not engaged and behavior is identical to the row-level path
          - rbioClass_plsda_perm() and rbioReg_plsr_perm() gained a sampleIds argument (default NULL resolves the IDs stored on the model object; an explicit vector overrides) and build the permutation null group-aware when repeated IDs exist: PLS-DA by_y permutes labels at the SUBJECT level (the subject-to-label mapping is permuted; all rows of a subject share one permuted label), PLSR by_y keeps row-level label permutation, and the IDs are forwarded into the refits with strict no-op gating (all-unique IDs forward NULL, byte-identical to the pre-change refits)
          - Explicit legacy-object guard in both perm functions: objects saved before this feature (no validation_grouped field) with no resolvable IDs trigger a warning that the stored validation CV was row-level (the p-value is optimistic if the data contains repeated subjects); sampleIds can be supplied explicitly to regenerate a group-aware null
          - The bootstrap refits of rbioReg_plsr_vip() remain row-level (sampleIds are not forwarded; only scores/loading.weights are consumed from them); a cluster bootstrap is documented as a limitation
        - Explicit legacy-object guard in rbioReg_plsr_perm(): same pre-fix object detection (missing centerX$zscore) and same protocol-mixing warning as in rbioClass_plsda_perm(), worded for the PLSR path
        - A bug fixed for rbioReg_plsr_perm() where the verbose progress messages (verbose = TRUE, the default) failed with "object 'perm.method' not found": the method name was referenced in the progress message and the output object but never bound anywhere in the function; "by_y" (label permutation, the only method implemented for regression) is now bound locally as the single source of truth for both
        - A bug fixed for rbioReg_plsr_vip() where the default plot = TRUE path errored with "'rbioReg_plsr_vip_plot' is not an exported object from 'namespace:RBioFS'": the plot call referenced a function that has never existed in the package and now targets rbioFS_plsda_vip_plot(), the shared classification plot function that has always documented support for model.type = "regression"
          - The bootstrap VIP path also named its response group with levels(object$inputY), which is NULL for a numeric (regression) y, leaving plot artifacts unnamed ("model..comp 1.vip.pdf"); the regression response is now named "Y", mirroring the non-bootstrap path
          - The oscorespls requirement error message now names rbioReg_plsr() instead of the classification rbioClass_plsda()
        - A bug fixed for rbioReg_plsr_perm() where the perm refit closure refit with the package default PLS algorithm instead of the object's stored method (object$method); the refit now passes method = object$method, mirroring the rbioClass_plsda_perm() fix
        - A bug fixed for rbioClass_plsda_perm() where the by_feature_per_y method rebuilt the permuted X with foreach %do% rbind over class subsets, returning class-block-reordered rows that were then paired with the labels (and any sample IDs) in the original row order, silently mispairing permuted features with the wrong labels unless the input happened to be sorted by class; the construction now permutes columns within each class block while preserving the source row order, mirroring the 2026-12-18 rbioClass_svm_perm() fix

      - Update to rRF-FS and CV-rRF-FS-SVM function(s)
        - New on_fold_error argument for rbioClass_svm_ncv_fs() and rbioClass_svm_ncv_fs_v3() (options "abort" (default, the previous fail-fast behavior), "skip" and "collect") controlling how outer-fold failures that escape the internal rRF-FS fallback are handled: "skip" runs all folds, records the failures in the new "fold_errors"/"n_folds_completed" items of the "rbiosvm_nestedcv" object, and computes all metrics over the surviving folds only (sd/sem denominators, fs.count.cutoff clamping and a final warning reflect the dropped folds; the print method reports them); "collect" runs all folds and then stops with one aggregated error message listing every fold failure; any run where every fold failed stops with an aggregated message. On the parallel (%dopar%) path a failing fold cannot fail fast in "skip"/"collect" mode
        - A bug fixed for the sampleIds validation of rbioClass_svm_ncv_fs_v3() where the class label conflict check ran unconditionally: for a continuous (regression) y, repeated rows of one subject legitimately differ (within-subject variation), so every group-aware regression run aborted with "Samples with the same sample ID have different class labels" before the regression fold-assignment branch (.assign_group_folds_simple(), folds balanced by group-mean y) could run. The check now runs for model_type == "classification" only, mirroring the gated checks in rbioClass_svm() and the ncv_fs/v2 wrappers
        - A bug fixed for rbioClass_svm_ncv_fs_v3() where the test fold was re-transformed with the full training-fold transform parameters instead of the parameters restricted to the selected features: whenever the feature selection kept fewer columns than the transform was fitted on, the per-column statistics were recycled positionally and the test fold received the wrong features' mean/SD (and min/max) while the model was trained on correctly-transformed data. The re-application now uses .subset_zscore_minmax(), matching rbioClass_svm_ncv_fs() and rbioClass_svm_ncv_fs_v2(); per-fold test metrics and downstream AUC/regression metrics computed from v3 objects change accordingly

      - Update to SVM assessment function(s)
        - rbioClass_svm_perm() updated with a group-aware permutation protocol for models fitted with repeated sample IDs (grouped/repeated-measures data): a new sampleIds argument (default NULL resolves the IDs stored on the model object, object$sampleIds; an explicit vector overrides, e.g. for legacy saved objects) drives the refit closures. When repeated IDs exist, by_y on classification permutes labels at the SUBJECT level (the subject-to-label mapping is permuted; all rows of a subject share one permuted label, keeping the refits consistent with the ID/label contract of rbioClass_svm()), and the IDs, the stored stratify flag and n_cores = 2 are forwarded into the refits (e1071mc ignores sampleIds for the final model's internal CV at n_cores <= 1, and the internal-CV accuracy is the permuted statistic), so the null is protocol-matched with the group-aware original statistic; by_y on regression keeps row-level label permutation with forwarded IDs; two caveats warn (tune.method = "boot" cannot be group-aware; unique IDs < svm.cross.k skips the group-aware internal CV to stay off the e1071mc empty-fold defect). When all IDs are unique, the group path is not engaged and behavior is unchanged
          - Boot-tuned models store tune.cross.k = NULL, which would trip rbioClass_svm()'s up-front unique-IDs < tune.cross.k check once IDs are forwarded, so the refits pass tune.cross.k = 1 in that case (bootstrap tuning ignores the cross count)
        - A bug fixed for rbioClass_svm_perm() where the by_feature_per_y method rebuilt the permuted X with foreach %do% rbind over class subsets, returning class-block-reordered rows that were then paired with the labels (and any sample IDs) in the original row order, silently mispairing permuted features with the wrong labels unless the input happened to be sorted by class; the construction now permutes columns within each class block while preserving the source row order
        - A bug fixed for rbioClass_svm_shap_aggregated() and rbioClass_svm_shap_individual() where randomState = 0 was silently converted to NULL (kernelshap accepts 0 as a legal seed) and randomState = NA (e.g. from as.numeric() of a non-numeric configuration value) hard-errored with "missing value where TRUE/FALSE needed"; NA is now tolerated as unseeded, any finite number including 0 passes through, and non-numeric, non-scalar or non-finite (e.g. Inf) input stops with an informative message

      - Other updates
        - Regression test added for the group-aware nested CV with a continuous y (test-rbioClass_svm_ncv_fs_v3_reg_group.R: within-group-variance regression + sampleIds completes with group-consistent folds and finite per-fold RMSE; the classification label-conflict stop still fires)
        - Regression test added for the on_fold_error contract of rbioClass_svm_ncv_fs() and rbioClass_svm_ncv_fs_v3() (test-rbioClass_svm_ncv_fs_fold_error.R: abort/default, skip partial result with recorded fold errors and surviving-fold-only metrics, collect aggregated stop, all-folds-fail stop, skip-mode happy path, parallel skip path, regression metric aggregation)
        - Regression test added for the v3 test-fold transform restricted to the selected features (test-rbioClass_svm_cv_transform.R: T1e z-score and T1f min-max, numeric gate against a manual fit -> subset -> apply reference, with non-vacuity and discriminability assertions)
        - Regression test added for the pre-fix perm compatibility fixes (test-perm_legacy_object_guard.R: the legacy-object warning fires on stripped rbioClass_plsda/rbioReg_plsr objects and perm results are still produced, does not fire on current objects, and trace-captured refit calls confirm the stored method (e.g. "kernelpls") is passed through instead of the package default "simpls")
        - Regression test added for the group-aware permutation protocol of rbioClass_svm_perm() (test-rbioClass_svm_perm_sampleids.R: sampleIds/stratify persistence on the model object, subject-level label permutation with refit forwarding captured via trace, by_feature_per_y row-order preservation, all-unique-IDs no-op gate, legacy objects without stored IDs, explicit sampleIds override with length validation, regression row-level permutation, and the boot/unique-IDs warnings)
        - Regression test added for the SHAP seed semantics (test-rbioClass_svm_shap_seed.R: randomState = 0 is a legal seed forwarded to kernelshap, NA tolerated as unseeded, finite seeds pass through, and non-numeric/non-scalar/non-finite input stops; both rbioClass_svm_shap_aggregated() and rbioClass_svm_shap_individual())
        - A bug fixed for pak dependency resolution ("Could not solve package dependencies ... jzhangc/e1071mc (>= 1.7-18)"): the "Remotes:" field entry for the RBioplot fork now carries the explicit package-name prefix ("RBioplot=jzhangc/git_R_STATS_KBS/package/rbioplot"), because pak matches a github Remotes entry to its dependency by repository name and the case mismatch between the repo (rbioplot) and the package (RBioplot) made the mapping fail silently, sending pak to search CRAN
          - mltools is now installed from its upstream GitHub repository ("mltools=github::ben519/mltools", v0.3.6) because mltools was removed from the current CRAN index (only the CRAN Archive keeps the old tarballs); the package is still required for one_hot() used by rbioUtil_onehotEncoding()
          - The default branch (master) of the e1071mc fork was updated to version 1.7-18 (merged from its nightly branch), so the ref-less "Remotes: jzhangc/e1071mc" entry now satisfies the e1071mc (>= 1.7-18) requirement; previously master still carried 1.7-17-2 and the pak solver could not find a satisfiable version

    0.8.3 (December.3.2026)
      - New rRF-FS and CV-rRF-FS-SVM function(s)
        - rbioClass_svm_ncv_fs_v3() added to acommodate samples with same sample IDs to be kept together in the same fold during cross-validation
        - rbioClass_svm_ncv_fs_v3() updated with more clearer messaging

      - New Util function(s)
        - Two helper functions ".assign_group_folds_stratified()" and ".assign_group_folds_simple()" added to support rbioClass_svm_ncv_fs_v3()
        - New zscore_minmax() function to replace the center_scale() function, with zscore and min-max transformations, more accurate documentation and better performance
        - New ".subset_zscore_minmax()" helper function added to restrict a fitted zscore_minmax() transform to a subset of columns, so the CV wrappers can re-apply the training-fold transform on the feature selection subset

      - Update to SVM and SVM assessment functions(s)
        - rbioClass_svm() updated with new zscore_minmax() function for data transformation, replacing the old center_scale() function, while ensure compatibility. The new transformation options (zscore and minmax) are properly integrated into the function, and documentation updated accordingly.
          - All functions calling rbioClass_svm(), such as, but not limited to, rbioClass_svm_cv(), rbioClass_svm_ncv_fs_v3() and rbioClass_svm_perm() have been updated to use the new zscore_minmax() function for data transformation, replacing the old center_scale() function, while ensure compatibility. The new transformation options (zscore and minmax) are properly integrated into these functions, and documentation updated accordingly.
        - rbioClass_svm has been updated with parallel computing support
        - Plot aesthetics updated for consistency for functions:
          - rbioClass_svm_roc_auc()
          - rbioClass_svm_roc_auc_inter()
          - rbioClass_svm_cv_roc_auc(), rbioClass_svm_cv_roc_auc_v2()
          - rbioClass_svm_cv_roc_auc_mean()
        - Center.scale behaviour updated for rbioClass_svm_roc_auc() and rbioClass_svm_roc_auc_inter()
          - center.scale = TRUE on a SVM model trained with center.scale = FALSE would no longer stop the function. Instead, a warning will be given and proceed with center.scale = FALSE
          - No newdata would no longer default center.scale to TRUE
        - rbioClass_svm_predict() updates:
          - The "center.scale.newdata" argument default now set to FALSE
          - When "center.scale.newdata = TRUE"" and no object$center.scaledX is found in the input rbiosvm object, instead of error, the function now throws a warning and sets "center.scale.newdata = FALSE" to proceed
        - Documentation updated for the stratify/sampleIds behaviour of the inner tuning CV: bootstrap resampling (tune.method = "boot") is not group-aware or stratified, so the flags apply to tune.method = "cross" only; with n_cores <= 1 the final model's internal CV (svm.cross.k > 0) does not support stratified or group-aware folds
        - The randomState argument of rbioClass_svm_cv() is now wired up: when set, set.seed(randomState) is called before the outer CV fold assignment (reproducible CV). Previously the argument was accepted but ignored
        - The duplicate "unique sample IDs < folds" warning in rbioClass_svm() is now deduplicated: the e1071mc-side duplicate (emitted during fold construction in tune()/tune_mc()) is suppressed by the internal .suppress_dup_ids_warning() helper, so only the RBioFS up-front warning is shown
        - Code formatting normalised for rbioClass_svm(), rbioClass_svm_ncv_fs_v2(), rbioClass_svm_ncv_fs_v3() and rbioClass_svm_cv(): continuation lines re-aligned under the first argument (the final svm()/svm_mc() blocks of rbioClass_svm() were aligned to each other's opening line), the rbioClass_svm_ncv_fs_v3() body re-indented to the 2-space standard, roxygen \examples blocks re-aligned. No logic changed
        - Typos fixed in rbioClass_svm.R code and documentation: "Parallal" -> "Parallel" in the n_cores > 1 message; "ploynomial" -> "polynomial" in the kernel options docs; the no-significant-features stop message now reads "Try running with larger uni.alpha value, or univariate.fs = FALSE"; rf.ifs.ntree/rf.sfs.ntree docs corrected to the actual default (1001, not 501); "predited.value" -> "predicted.value"
         - rbioClass_svm() now always calls e1071mc::svm_mc() / e1071mc::tune_mc() (previously it fell back to e1071mc::svm() / e1071mc::tune() when n_cores <= 1 or NULL): with n_cores <= 1 these delegate to the serial implementations internally, but the inner tuning CV folds are built by the same e1071mc:::.svm_mc_assign_folds() helper in both paths, so stratify / sampleIds (leakage-proof tuning) are honoured whether or not parallelization is used. n_cores = NULL is still treated as 1 (serial). The model object now always carries an $n_cores field. Note: the final model's internal CV (svm.cross.k > 0) remains only leakage-proof when n_cores > 1; the nested CV wrappers are unaffected (they use svm.cross.k = 0)
        - A bug fixed for rbio_shap_svm_label_prob() where the function crashes when the input SVM model was not trained with center.scale = FALSE
        - A bug fixed for rbioClass_svm() where class weights were silently not applied to the model (wrong argument name "class.weight", corrected to "class.weights")
        - A bug fixed for rbioClass_svm() where tune.method = "boot" was not normalised to "bootstrap" for the tune.control() sampling method

      - Update to PLS function(s)
        - Plot aesthetics updated for consistency for functions:
          - rbioClass_plsda_roc_auc()
          - rbioFS_plsda_vip_plot()
          - rbioClass_plsda_jackknife()
        - rbioReg_plsr_ncomp_select() updated with ggplot2 4.x support

      - Update to rRF-FS and CV-rRF-FS-SVM function(s)
        - Random state functionality added the following functions:
          - rbioFS_rf_initialFS(), rbioFS_rf_SFS()
          - rbioClass_svm_ncv_fs(), rbioClass_svm_ncv_fs_v2()
          - "rbiosvm_nestedcv" class updated with "sampleIds" and "sampleIdToFold" items for v1, v2, and v3 of rbioClass_svm_ncv_fs() functions
        - sampleIds validation and messaging added to rbioClass_svm_cv(), rbioClass_svm_ncv_fs() and rbioClass_svm_ncv_fs_v2(): length check, class label conflict check for classification modelling, and a warning that the outer CV folds are row-level (use rbioClass_svm_ncv_fs_v3() for group-aware outer folds); the input sampleIds is now stored in the "rbiosvm_nestedcv" object for rbioClass_svm_ncv_fs() and rbioClass_svm_ncv_fs_v2() (rbioClass_svm_cv() does not store it)
        - Univariate FS path updated for rbioClass_svm_ncv_fs(), rbioClass_svm_ncv_fs_v2() and rbioClass_svm_ncv_fs_v3():
          - Per-fold uni.sig.fs is now stored (previously the full nested CV list was referenced)
          - limma::contrasts.fit is now namespaced (the contrast path was dead in the installed package)
          - NA P.Values (e.g. from NaN expression values after the log2 transform) are dropped instead of surviving as NA feature names
        - Explicit NaN/Inf guard for the univariate FS path (uni.log2trans = TRUE) of rbioClass_svm_ncv_fs(), rbioClass_svm_ncv_fs_v2() and rbioClass_svm_ncv_fs_v3(): input values below -2 are now rejected with a message that names the affected feature count (previously they produced NaN entries, NA P.Values and silently dropped features)
         - rbioFS_rf_initialFS() and rbioFS_rf_SFS() now return early with all features kept when the input has fewer than 3 features, instead of letting randomForest hit a C-level error at p = 2 (mtry = 1) that the CV wrappers had to catch and recover from
        - A bug fixed for rbioClass_svm_cv(), rbioClass_svm_ncv_fs(), rbioClass_svm_ncv_fs_v2() and rbioClass_svm_ncv_fs_v3() where the z-score/min-max transform was fitted twice (once in the CV wrapper and again inside rbioClass_svm()): the transform is now fitted once on the outer-fold training rows, the inner model is trained on the already-transformed data (center.scale = FALSE), and the test fold is re-applied with the training-fold parameters
        - A bug fixed for rbioClass_svm_cv(), rbioClass_svm_ncv_fs(), rbioClass_svm_ncv_fs_v2() and rbioClass_svm_ncv_fs_v3() where the "best" RMSE summary item was stored as the accuracy summary for regression modelling
         - A bug fixed for the in-fold univariate feature selection of rbioClass_svm_ncv_fs(), rbioClass_svm_ncv_fs_v2() and rbioClass_svm_ncv_fs_v3() where, when exactly one feature passed the FDR screen, the selection (P.Value < pcutoff) excluded that feature itself (pcutoff equals its own raw P) and the fold stopped with "No statistically significant features found" even though a significant feature existed: the selection now uses P.Value <= pcutoff
         - A bug fixed for the outer feature selection loop of rbioClass_svm_ncv_fs() and rbioClass_svm_ncv_fs_v3() where a failing fold k only surfaced after the remaining folds had already run (deferred error propagation): the loop is now sequential and aborts at the failing fold

      - Update to PCA function(s)
        - rbioFS_PCA() now exports a "rbiofs_pca" class object
        - Updated with ggplot2 >= 3.5.0 compatibility
        - Y-axis duplication logic updated
      
      - Update to Util function(s)
        - Plot aesthetics updated for consistency for function(s):
          - rbioUtil_perm_plot()
        - Roxygen tags fixed: "#' Title <name>" -> "#' @title <name>" for rbioUtil_fscount_plot(), rbioUtil_classif_accuracy() and the rbioUtil_perm_plot() methods (the generated Rd titles were literally "Title <name>"); broken \link{rbioClass_svm_shap_aggreated} target corrected to rbioClass_svm_shap_aggregated
        - Typos fixed in rbioUtil.R code and documentation (e.g. "NA ration" -> "NA ratio", "inoput" -> "input", "trainined" -> "trained", wrong documented defaults for plot.probLabel.outside and multi_plot.ncol)
        - A bug fixed for rbioUtil_fscount_plot() where function crashes when plotting
        - A bug fixed for na_summary() where the by = "row" case on a data.frame/matrix input returned an empty vector (a loop over a length-0 vector): it now returns the per-row NA ratios like the by = "col" case

      - Other updates
        - e1071 is fully removed as a depencency, replaced by e1071mc (https://github.com/jzhangc/e1071mc)
        - README.md updated with installation via the pak package
        - testthat (>= 3.0.0) added to Suggests: (test-only dependency)
         - Regression test added for the in-fold univariate pcutoff edge and the fewer-than-3-features RF guard (test-rbioClass_svm_ncv_fs_uni_pcutoff.R)
        - man/ and NAMESPACE regenerated with roxygen2 after the roxygen comment fixes above (documentation-only changes)


    0.8.2 (August.30.2025)
      - New SVM function(s)
        - print method for "rbio_shap" object

      - Update to the SVM function(s)
        - Run time added to "rbio_shap" object
        - SHAP analysis functions updated to be compatible with kernelshap 0.9.x
          - Updated parallel computing logic for rbioClass_svm_shap_aggregated() and rbioClass_svm_shap_individual()
        - Random state settings added for rbioClass_svm_shap_aggregated() and rbioClass_svm_shap_individual()
        
      - Update to the RF function(s)
        - Run time calculation and display methods updated with HMS formating for both initialFS and SFS functions
        - Fixed typos in the manual page
        
    
    0.8.1 (June.8.2025)
      - New SVM function(s)
        - rbioClass_svm_roc_auc_inter() added for ROC-AUC with interpolation
        - rbioClass_svm_shap_aggregated() added for SHAP aggregated analysis for the SVM/R models
          - rbio_shap_svm_label_prob() added
        - rbioClass_svm_shap_individual() added for SHAP individual analysis for the SVM/R models
        - SHAP plotting helper functions added
        - "rbio_shap" class object added for both the "rbioClass_svm_shap_aggregated()" and "rbioClass_svm_shap_individual()" functions
      
      
    0.8.0 (May.8.2025)
      - General update
        - Package updated to require ggplot 2 >= 3.5.0
        - All the  plotting functions updated to the new features with ggplot 2, such as the ggplot 2 native support for axis duplication
        - data.table package becomes a dependency
        - Version bumped to 0.8.0
      
      - New FS function(s):
        - rbioClass_svm_ncv_fs_v2() added with a different paralelle computing implementation
        - rbioFS_rf_initialFS_v2() and rbioFS_rf_sfs_v2() added with returning output, instead of assigning
        
      - New utility functions(s):
        - rbioUtil_onehotEncoding(): one hot encoding function
          - helper: convertToFactor()
        - rbioUtil_fscount_plot(): bar graph for nested FS counts
          - function supports S3 class rbiosvm_nestedcv and data.frame
        - substr_right(): extract nth character from string from right
        - na_summary(): NA ratio calculation
        - rbioClass_svm_cv_roc_auc(): updated verbose behaviour
        - svm_cv_rocauc_helper(): ROC-AUC helper function for cross-validated SVM models

      - New SVM function(s):
        - rbioClass_svm_cv_roc_auc_iter() added to compute ROC curve with interporlation (0-1, 100 intervals)
        - rbioClass_svm_cv_roc_auc_mean() added to calculate CV ROC-AUC mean and mean ROC-AUC plot with SD ribbons
        - rbioClass_svm_cv_roc_auc_v2() added with substantially reduced code redundency
    
      - Update to SVM function(s):
        - rbioClass_svm_cv() now supports parallel computing
        - rbioClass_svm_roc_auc() updated with suppressing rbioFS_rf_initialFS() and rbioFS_rf_SFS() warning messages
        - rbioClass_svm_roc_auc() updated with enhanced compatibility with ggplot 3.5.x
        - rbioClass_svm_cv_roc_auc() updated with CV model validity check
        - rbioClass_svm_cv_roc_auc() updated with compatibility for CV segments without all group levels
        - rbioClass_svm_cv_roc_auc() updated with typo fixes
        - rbioClass_svm_ncv_fs() and rbioClass_svm_ncv_fs_v2() updated with features with no variance (i.e. constant value) will be removed from the nested cv training data
        - rbioClass_svm_ncv_fs() updated with parallel computing for SVM modelling during nested CV
        - "rbiosvm_cv" class now includes "final.cv.models" filtered by a "best model method" parameter
        - "rbiosvm_cv" class updated with correct cv test data "y" levels
        
      - Update to FS function(s):
        - rbioFS_rf_SFS() parallel computing updated with a new and faster implmentation
        - rbioClass_svm_ncv_fs() and rbioClass_svm_ncv_fs_v2() updated with better error messages
        - A bug fixed for rbioFS_rf_initialFS() and rbioFS_rf_SFS() parallel computing
        - A bug fixed for rbioFS() where imputation messaging was incorrect
        
      - Other Updates:
        - Outdated dependencies removed
      

    0.7.5-1 (March.24.2022)
      - A bug fixed where rbioClass_svm_cv() fails for regresssion study
      

    0.7.5 (May.3.2021)
      - Update to file processing function(s)
        - center.scale documentation updated with explanations for Z-score standardization and Min-Max normalization
 
      - Update to RF-FS function(s)
        - A bug fixed for rbioFS(), rbioFS_rf_initialFS() and rbioFS_rf_SFS() where number of cores cannot set be for parallel computing
      
      - Update to SVM function(s)
        - Functions rbioClass_svm_roc_auc() and rbioClass_svm_cv_roc_auc() now allow custom file names for export files
        - rbioClass_svm_ncv_fs() updated with error handling where no significant features are found when univariate.fs = TRUE: The current impolementation stops the function.
        - rbioClass_svm_predcit() updated with user customizable export name prefix
          - Also, the default name chagned from "object" string to the "new data string"
        - rbioClass_svm_roc_auc() now automatically center.scale the training data when no new data is provided
        - (testing, might revert back) rbioClass_svm_predcit() updated with new data matrix converting method

      - Update to the PLS function(s)
        - rbioClass_plsda_predcit() updated with user customizable export name prefix
          - Also, the default name chagned from "object" string to the "new data string"
        - (testing, might revert back) rbioClass_plsda_predcit() updated with new data matrix converting method
        
      - Update to PCA function(s)
        - rbioFS_PCA() now supports custom export name, via "export.name" argument
      
      - Update to Util function(s)
        - rbioUtil_classif_accuracy() now outputs confusion matrix and input data labels
        - Manual page updated for rbioUtil_classif_accuracy()
        - Default argument value fixed for rbioUtil_classplot()
        - rbioUtil_classplot() now supports optional customized export file name prefix via export.name argument
              
      - Other upates
        - The "prediction" object now contains a newdata.id item
        - Citatioin information updated
    

    0.7.4 (Aug.16.2020)
        - Update to the RF-FS function(s):
          - Error handling added for input data containing NA/missing data
            - Stops the function and suggests imputation when NA/missing data detected
          - Data center+scale functionality added for rbioFS() via the new "center.scale"" argument
        
        - Other updates
          - Typos fixed for documentations
    
    
    0.7.3 (Aug.14.2020)
        - New SVM function(s)
          - rbioClass_svm_cv() added for non-nested cross-validation, without feature selection
            - The function generates a "rbiosvm_cv" class object

        - General updates
          - All functions updated to be compatible with R version 4.0. 
          
        - Update to SVM function(s)
          - Error handling added for rRF_FS to rbioClass_svm_ncv_fs()
          - "rbiosvm_cv" class support added for rbioClass_svm_cv_roc_auc()
          - Regression model support removed from rbioClass_svm_roc_auc()
          - Regression model support removed from rbioClass_svm_cv_roc_auc()
          - rbioClass_svm_perm updated to accommodate SVM models without center.scaledX
        
        - Other updates
          - Small fixes
          - Additional citations added
          

    0.7.2 (Mar.12.2020)
        - Update to SVM function(s)
          - rbioClass_svm_ncv_fs() now conducts stratified k-fold CV for CV segmentation for classification modelling
          - Fixed a bug for rbioClass_svm_roc_auc() still displays redundant warning messages
          - Fixed a bug where rbioClass_svm_roc_auc() and rbioClass_svm_cv_roc_auc() would fail with more than two groups

    
    0.7.1
        - Update to SVM function(s)
          - rbioClass_svm_roc_auc() plot.lineSize argument added
          - rbioClass_svm_cv_roc_auc() now supports regression study
           
    
    0.7.0 
        - General update(s)
          - rbioUtil_perm_plot() updated to accommodate PLSR functions
          
        - New utility function(s)
          - rbioUtil_classif_accuracy(): calculates classification accuracy with new data

        - New SVM function(s)
          - rbioClass_svm_cv_roc_auc(): ROC-AUC analysis for K-fold cross-validation
          - rbioReg_svm_rmse(): calculates RMSE for the SVR model, either with newdata or training data
          - rbioReg_svm_r2(): calculate R2 for the SVR model with newdata
        
        - Update to file processing function(s)
          - center_scale() updated with more accurate function documentation
          
        - Update to SVM function(s)
          - rbioClass_svm_ncv_fs() now includes a limma-based univariate analysis component
          - rbioClass_svm_ncv_fs() now outputs the CV models and the sample partitioning status
            - rbiosvm_nestedcv class now incluldes nested.cv.models to include full CV models
            - rbiosvm_nestedcv class now also inlucdes CV test data within the nested.cv.models item
          - rbioClass_svm_ncv_fs() now can use "median" method to select the best CV models for feature selection
            - rbiosvm_nestedcv class now incluldes accuracy/RMSE/rsq/fs.count for the "best" cv models selected by the "median" method
          - R2 calculation added to rbioClass_svm_ncv_fs for regression study
          - print function updated accordingly for rbiosvm_nestedcv class\
          - rbioClass_svm_roc_auc() now outputs thresholds values
            - The svm_roc_auc class now includes the roc object from the pROC package named "svm.auc_object", with which the stats can be done to compare ROCs.
            - The svm_roc_auc class item "svm.auc" now changed to "svm.auc_dataframe"
          - rbioClass_svm_roc_auc() now computes 95% CI
          - rbioClass_svm_roc_auc() now used predicted probablity for ROC analysis (as opposed to predicted class)
          - rbioClass_svm_roc_auc() updated with control/case availability check

        - New PLSR function(s)
          - rbioReg_plsr() function added for PLS regression analysis
            - "rbiomvr" object from this function has model.type = "regression"
          - rbioReg_plsr_ncomp_select() added
          - rbioReg_plsr_perm() added
          - rbioReg_plsr_vip() added
            - NOTE: the plot function is the same as the classification model: rbioFS_plsda_vip_plot()

        - Update to PLS-DA function(s)
          - Print function for relevant functions to accommodate the new plsr functions
          - rbiomvr_vip object now also has a model.type variable
          - rbioFS_plsda_vip_plot() fixed for small aesthetic settings
          - rbioClass_plsda_roc_auc() now outputs thresholds values
          - rbioClass_plsda_roc_auc() now computes 95% CI
          - A bug fixed for rbioClass_plsda_perm() where intercept was counted for ncomp
          - A bug fixed for rbioFS_plsda_vip() where comps fixed to 1 when set bootstrap OFF
          - A bug fixed for rbioFS_plsda_vip() the function would crash when only two groups and when set bootstrap OFF

        - Version pump to 0.7.0
    
    
    0.6.3
        - General updates
          - match.arg() method added to relevant functions for better user experience
          - rbioUtil_classplot() updated accordingly to accommodate the regression study
          - Manual pages cominbed for S3 methods

        - Update to the PCA function(s)
          - rbioFS_PCA now can display more than six groups
          - (not final) rbioFS_PCA now can handle single variable data matrix
        
        - Update to SVM function(s)
          - rbioClass_svm() updated with support vector regression analysis support
            - "rbiosvm" class updated accordingly with the "model.type" item, to reflect "classification" or "regression"
          - The print function for "rbiosvm" class adjusted for better presentation
          - rbioClass_svm_ncv_fs() updated with support vector regression analysis support
            - "rbiosvm_nestedcv" class updated accordingly with the "model.type" item, to reflect "classification" or "regression"
            - The print function for "rbiosvm_nestedcv" updated accordingly with the regression study support
          - Parallel module re-written for rbioClass_svm_ncv_fs() for higher stability`
          - rbioClass_svm_ncv_fs() now records the run time
            - "rbiosvm_nestedcv" class now has a "run.time" item to store the run time
            - The print function for "rbiosvm_nestedcv" class updated to display the run time
          - rbioClass_svm_ncv_fs() now exports all iteration RF-FS results to both the working directory and the global environment
          - rbioClass_svm_perm() now supports regression SVM models
            - "rbiosvm_perm" class item names adjusted for the perforamce metric type according to the SVM model type
            - "rbiosvm_perm" class now has "model.type" to reflect regression or classification
          - rbioClass_svm_perm() now records run time
            - "rbiosvm_perm" class now has a "run.time" item to store the run time
          - rbioClass_svm_predict() updated with regression study support. In such case, the function also requires outcome y input and outputs total RMSE
            - Accordingly, the "prediction" class updated with new items "model.type", "tot.predict.RMSE", and "newdata.y"
            - Accordingly, the print function of the "prediction" adjusted for regression study
          - rbioClass_svm_roc_auc() now supports regression study
            - Accordingly, and due to the required by ROC-AUC analysis, new argument "y.threshold" and "newdata.y" arguments added to convert continuous variable into categorical
            - The output is now a S3 class "svm_roc_auc", with all the appropriate items
          - A bug fixed for rbioClass_svm_perm() where parallel computing fails to generate different random resampling results
          - A bug fixed for rbioClass_svm_perm() where "by_feature_per_y" method fails to permutate columns

        - Update to PLS-DA function(s)
          - "rbiomvr" class updated with new item "model.type" for compatibility with the regression study
          - The output from rbioClass_plsda_predict() now includes the updated "prediction" class
          - rbioClass_plsda_scoreplot() now supports more than six groups
          - A bug fixed for rbioClass_plsda_perm() where parallel computing fails to differ random resampling results
          - A bug fixed for rbioClass_plsda_perm() where "by_feature_per_y" method fails to permutate columns
          - A bug fixed for rbioFS_plsda_vip() where the function will crash if the input object only have one comp
          
        - Update to RF-FS function(s)
          - RF-FS now accepts regression analysis
          - The code base significantly improved for rbioFS_rf_initialFS() and rbioFS_rf_sfs()
          - Function run time added to the output classes for rbioFS_rf_initialFS() and rbioFS_rf_sfs()
          - rbioFS_rf_initialFS() now exports vi_summary into a CSV file
          - rbioFS_rf_sfs() now exports error_summary into a CSV file
          - New items added to the rf_ifs class: ntree, rf_iteration, initial_FS_run_time
          - New items added to the rf_sfs class: ntree, rf_iteration, SFS_run_time
          - Small syntax fixes   
          - A bug fixed for rbioFS_rf_SFS_plot() y-axis range
          
           
    0.6.2
        - Update to RF-FS functions:
          - When imputation option enabled, rbioFS() function now also ouputs impuated data.frame into the enviroment
          - Argument "annotVarNames" added so that rbioFS() is able to exclude all the annotation columns from the input data
          
        - Update to SVM functions
          - Additional argument check added to rbioClass_svm_roc_auc(), rbioClass_plsda() and rbioClass_plsda_scoreplot()
        
        - Update to PLS-DA functions
          - The output object from rbioClass_plsda_ncomp_select() now a "rbiomvr_ncomp_select" class
          - The "rbiomvr_ncomp_select" class now includes the "ncomp_selected" matrix
          - Print function added for the "rbiomvr_ncomp_select" class
          - The "newdata.y" argument changed to "newdata.label" for rbioClass_plsda_roc_auc()
          - The method "1sd" rbioClass_plsda_ncomp_select() changed to "1err"
          - A bug fixed for the verbose functionality for rbioClass_plsda_perm() and rbioClass_plsda_ncomp_select()
          
        - Other updates
          - CPU cores now can be set for the functions suppporting parallel computing
        
        - Other bug fixes


    0.6.1
        - New SVM functions:
          - rbioClass_svm_ncv_fs(): nested SVM cross-validation function with feature selection functionality
        
        - New PLS-DA functions:
          - rbioFS_plsda_vip_plot(): the function only accepts "rbiomvr_vip" class object
          
        - Update to SVM functions (non-Shiny):
          - S3 print method for relevant functions
          - Additional argument checks added for all functions
          - Fixed a bug where rbioClass_svm cannot handle group weight in the scenario of not all groups represent in the training data
          
        - Update to PLS-DA functions (non-Shiny):
          - Changes made to rbioClass_plsda() and rbioClass_plsda_perm() to acconmmodate validation = "LOO"
          - rbioFS_plsda_VIP() changed to rbioFS_plsda_vip()
          - Bootstraping option added for rbioFS_plsda_vip() so that VIP can use bootstrap data for SD/SEM errorbars
          - rbioFS_plsda_vip() now outputs a "rbiomvr_vip" class object
          - Plot module removed from rbioFS_plsda_vip() and now a separated function: rbioFS_plsda_vip_plot()
          - rbioClass_plsda_roc_auc() now accepts custom newdata
          - Relevant functions now also output results tst file to the directory
          - S3 print method for relevant functions
          - Additional argument checks
          
        - Update to RF-FS functions:
          - Boxplot for the rf_ifs object now has a horizontal line indicating the selection result
          - rf_ifs object now contains: feature_initial_FS, vi_at_threshold, vi_summary, initial_FS_OOB_err_summary, training_initial_FS
          - S3 print method for relevant functions
          - Updated method for export a list for rf_ifs and rf_sfs classes

        - Update to the PCA functions
          - Loadingplot disabled message when more than 2 PCs are used
          
        - Other updates
          - Documentation edits for rbioClass_plsda()
          - Functions updated for R Notebook/Markdown compatibility
          - Dependency ggplot2 now requires version 3.0.0
          - New bioconductor installation instructions added

        - Bug fixes
          

    0.6.0
        - New generic functions:
          - Generic plot function for permutation test: rbioUtil_perm_plot(). Current supported classes: rbiomvr_perm, rbiosvm_perm
          - Generic plot function for classification: rbioUtil_classplot(). Current supported class: prediction 
        
        - SVM functions added (non-Shiny):
          - rbioClass_svm()
          - rbioClass_svm_roc_auc()
          - rbioClass_svm_perm()
          - rbioClass_svm_predict()
        
        - New PLS-DA functions added (non-Shiny):
          - rbioClass_plsda_perm(): permutation test for plsda models, with two permutation methods
        
        - Update to SVM functions:
          - Class weight determination functionality added to rbioClass_svm()
          - Additional items added for the modelling settings to the SVM model object (i.e. rbiosvm object)
        
        - Update to PLS-DA functions (non-Shiny):
          - All PLS-DA function names updated with new prefix: rbioClass_, except for the VIP function, which is a FS function
          - Data centering and scaling argument "center.newdata"" added to rbioClass_plsda_predict()
            - When "center.newdata = TRUE", the function applies training data's col.mean and col.sd to the test data 
          - rbioClass_plsda_predict() new supports data.frame object as newdata
          - Additional argument checking added for rbioClass_plsda_perm()
          - rbioClass_plsda_roc_auc() now correctly uses the centered data from the rbiomvr object for ROC-AUC analysis
          - Argument checking functionality adjusted with correct class checking for all PLS-DA functions
          - Output object of rbioClass_class_perm() is now defined as "rbiomvr_perm" object
          - rbioClass_plsda_perm() updated with plotting capability, using rbioUtil_perm_plot method for class "rbiomvr_perm"
          - rbioClass_plsda_classplot() now changed to a generic function rbioUtil_classplot() applicable to other classifier predictions
        
        - Update to RF-FS functions:
          - All RF-FS function names updated with new prefix: rbioFS_rf_
          
        - verbose argument added for all the relavent functions so that user can silence the messages
        
        - Overall code base optimization
          
        - Bug fixes
          

    0.5.3
        - Update to rbioFS_PCA():
          - Legend style adjusted for the sample labels
        
        - Update to RF-FS functions:
          - For consistency, the dashed line indicators now in red in all the relevant functions

        - Update to PLS-DA functions (non-Shiny):
          - Bayesian probability option added to rbioFS_plsda_predict()
          - The entire probability calculation and classification module of rbioFS_plsda_classification() merged to rbioFS_plsda_predict()
          - The prediction object will now contain the following sections: predicted.value, probability.summary, probability.method
          - rbioFS_plsda_classification() is now changed to a plotting plot function: rbioFS_plsda_classplot()
          - Options to move probability labels out of the pies adedd for rbioFS_plsda_classplot()
          - rbioFS_plsda_predict(): the legend adjusted to "within threshold" and "outside of threshold"
          - Legend style adjusted for the sample labels for the relevant functions
        
        - Bug fixes
          

    0.5.2
        - New PLS-DA functions added (non-Shiny):
          - rbioFS_plsda_predict(): use the plsda model to calcualte predicted values for unknown data.
          - rbioFS_plsda_classification(): use the predicted values (produced by rbioFS_plsda_predict) to classify. Note: current probability method is "softmax". A "Bayesian" method will be added later. 
          
        - Update to RF-FS functions:
          - Plotting module separated from the functions
          - Boxplot for the rf_ifs object now horizontal
          - Plot file suffix for both VI boxplot and OOB plot now ".rffs.ifs.plot.pdf" and ".rffs.sfs.plot.pdf", respectively
          - Classes "rf_ifs" and "rf_sfs" created for the output of rbioRF_initial_FS() and rbioRF_SFS(), respectively
          - Display messages added for the functions
          - plots title and axis title are in bold
          
        - RF-FS analysis plotting module separated from rbioFS() function as functions:
          - rbioRF_initialFS_plot() 
          - rbioRF_SFS_plot()
          
        - Update to PLS-DA functions (non-Shiny):
          - Smooth functionality added for rbioFS_plsda_roc_auc()
          - Legend position now customizable for multi-plot for the relevant functions
          - rbioFS_plsda_jackknife(): options added for hiding the x-axis tick labels (useful in the case of many variables)
          - rbioFS_plsda_jackknife(): for plotting, x-axis margin adjusted
          - rbioFS_plsda_VIP(): options added for hiding the x-axis tick labels (useful in the case of many variables)
          - rbioFS_plsda_VIP() how outputs a list with VIP values as well as a vector containing features above the threshold
          - Error handling added for all the functions featuring multiplot, excluding the rbioFS_plsda_scoreplot()
          - Plot theme adjusted for functions:
            - rbioFS_plsda_ncomp_select()
            - rbioFS_plsda_tuplot()
          - Output (to R environment) object name suffix adjusted for all the relevant functions with added "_plsda"
          - xLabelSize and yLabelSize added for the functions
          - rbioFS_plsda_scoreplot(): sample labeling functionality added
          - Size option added for ggrepel label for the relevant functions
        
        - Bug fixes


    0.5.1
        - New PLS-DA functions added (non-Shiny):
          - rbioFS_plsda_VIP(): VIP, or variable importance in projection, is plsda's version of VI. Can be used independently from plsda functions
          - rbioFS_plsda_q2r2(): Q2-R2 calculation and plotting
          - rbioFS_plsda_aoc_auc(): ROC and AUC analysis and plotting
          
        - Update to PLS-DA functions (non-Shiny):
          - More information added to the manual page for rbioFS_plsda_ncomp_select()
          - Additional arugment checks added to rbioFS_plsda_ncomp_select()
          - Small changes made to message display pattern in rbioFS_plsda_jackknife()
          - Plot property auguments names unified for function only produce one type of plot
          - A bug fixed where rbioFS_plsda_jackknife() fails if no coefs are > (or <) 0
        
        - Update to RF-FS functions:
          - rbioFS() now accepts R objects, in addition to csv files
          - Group variable now customizable for rbioFS()
          - Arugment check added for rbioFS()
          - rbioFS() output element "SFS_matrix" changed to "SFS_training_data_matrix"
          - Function message display feature added to rbioFS()
        
        - Bug fixes
        

    0.5.0 
        - Data preprocessing functions added for modelling precedures such as PLS-DA, sPLS-DA, PCA, SVM, etc.
          - center_scale()
          - dummy()
          
        - PLS-DA functions added (non-Shiny):
          - rbioFS_plsda()
          - rbioFS_plsda_ncomp_select()
          - rbioFS_plsda_tuplot()
          - rbioFS_plsda_scoreplot()
          - rbioFS_plsda_jackknife()
          
        - rbioFS_PCA() re-written with the follwoing new functionalities:
          - The function now outputs a PCA object to the environment
          - PCA scoreplot now supports single component curve
          - PCA scoreplot now supports paired matrix, i.e. more than two components
          - PCA boxplot y upper limited adjusted for both shiny and non-shiny versions
          - PCA score plot now supports sample names for the samples
          
        - Rightside y-axis now uses a function from RBioplot pakcage, which now is a dependency
        
        - Bug fixes
        

    0.4.6
        - All the settings return to default upon "clear"
        - A bug fixed for rbioFS_app() where plots can't be regenerated on a new dataset upon "clear"
        - Other bug fixes
        

    0.4.4 - 0.4.5
        - fs_csv_generator() added
        - Bug fixes
        

    0.4.3
        - Web app verion of rbioFS_PCA() added: rbioFS_PCA_app()
        - Code update for rbioFS_PCA() for better input data compatibility
        - Parallel computing functionality added for rbioFS_app()
        - Quantile normalization functionality added for rbioFS_app()
        - Clear screen button added for rbioFS_app()
        - Parallel computing modules updated with the more efficient foreach method for rbioFS(), rbioRF_initialFS() and rbioRF_SFS()
        - Bug fixes
        

    0.4.1 - 0.4.2
        - Progress bar added for rbioFS_app()
        - Plotting buttons added for rbioFS_app() 
        - UI elements re-arranged for a better presentation for rbioFS_app()
        - Small icons added for the buttons for rbioFS_app()
        - "Summary" tabs re-labelled as "Results" tabs for rbioFS_app()
        - NA check added for the initial FS module in rbioFS_app()
        - Bug fixes for rbioFS_app()
        - Other minor bug fixes
        

    0.4.0
        - Web app version of the main fuction rbioFS() added: rbioFS_app()
        - A bug fixed for the plot subsetting functionality for rbioRF_SFS()
        - Other minor bug fixes
        

    0.3.3
        - zzz.R file added
        
  
    0.3.0 - 0.3.2
        - Principal Component Analysis (PCA) and visualization function rbioFS_PCA() added
        - Citation information added
        - Bug fixes
        
    
    0.2.0 - 0.2.5
        - All-in-one FS function added
        - Bug fixes
        
    
    0.1.11 - 0.1.12
        - Output results as txt files functionality added
        - Bug fixes
        
    
    0.1.10
        - Random Forest data imputation method added to the data imputation function
        - Round down now used for mtry augment
        
    
    0.1.9
        - Text fixes
        
    
    0.1.7 - 0.1.8
        - Name changed to RBioFS
        - Bug fixes
        
    
    0.1.6
        - rbioRF_iterOOB() updated
        
    
    0.1.5
        - Iterative OOB error rate computation function added
        
    
    0.1.4
        - Initial FS function completed
        
    
    0.1.3
        - Parallel computing added for rbioRF_vi()
        
    
    0.1.2
        - rbioRF_vi and rbioRF_viplot functions combined to steramline the workflow
        
    
    0.1.1
        - Data imputation function added
        - File processing functions added
        
    
    0.1.0
        - Initial commit
