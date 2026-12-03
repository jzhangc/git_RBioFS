# Regression tests for the D1 pcutoff boundary bug and the p < 3 RF guard.
#
# D1: when exactly one feature passed the in-fold FDR screen, pcutoff
# equaled that feature's own raw P and the strict `P.Value < pcutoff`
# selection excluded it, so the fold stopped with "No statistically
# significant features found" even though a significant feature existed.
# The selection now uses `<= pcutoff` (identical in every other case, since
# pcutoff is the max of the FDR raw-Ps and the FDR set is a subset of
# P <= pcutoff).
#
# p < 3 guard: randomForest hits a C-level "cptable" error with p = 2
# (mtry = 1). rbioFS_rf_initialFS / rbioFS_rf_SFS now return early with all
# features kept, making explicit the fallback the per-fold tryCatch in the
# ncv callers used to produce on the caught error.

# Classification problem with exactly ONE rank-informative feature (f1) among
# p noise features. The in-fold univariate screen quantile-normalizes the
# fold's training data, so the signal is engineered as a RANK difference
# (raw mean shifts would be erased):
#   class A: f1 is the largest value in every sample (rank 1 of 120)
#   class B: f1 sits mid-pack (4.8-5.2 inside noise drawn from 0-10)
# After quantile normalization f1 is at the top target in A (tiny within-A
# SD) and ~median in B, so limma gives f1 a very small P in every fold while
# noise Ps stay ~uniform: exactly one FDR survivor per fold, the pre-fix
# failing mode.
make_one_survivor_data <- function(seed = 1) {
  set.seed(seed)
  n <- 40
  p <- 120
  x <- matrix(runif(n * p, 0, 10), n, p,
              dimnames = list(paste0("s", seq_len(n)), paste0("f", seq_len(p))))
  y <- factor(rep(c("A", "B"), each = n / 2), levels = c("A", "B"))
  x[1:20, 1] <- runif(20, 50, 60)    # class A: f1 always rank 1
  x[21:40, 1] <- runif(20, 4.8, 5.2) # class B: f1 mid-pack
  list(x = x, y = y)
}

test_that("pcutoff edge: exactly one FDR survivor per fold no longer aborts (D1)", {
  withr::local_dir(withr::local_tempdir())  # rRF-FS writes iteration artifacts to the CWD
  d <- make_one_survivor_data()
  res <- rbioClass_svm_ncv_fs_v3(x = d$x, y = d$y, cross.k = 5,
                                 univariate.fs = TRUE, uni.log2trans = FALSE, uni.contrast = "B-A",
                                 uni.fdr = TRUE, uni.alpha = 0.05,
                                 tune.method = "fix",
                                 rf.ifs.ntree = 101, rf.sfs.ntree = 101,
                                 parallelComputing = FALSE, verbose = FALSE)
  # pre-fix, the whole run stopped at the first single-survivor fold
  expect_type(res, "list")
  expect_length(res$nested.cv.models, 5)
  fold_screen_sizes <- vapply(res$nested.cv.models, function(f) length(f$uni.sig.fs), integer(1))
  expect_true(all(fold_screen_sizes >= 1))
  # at least one fold sat exactly on the D1 edge (1 FDR survivor); that is
  # what makes this a regression test for the `<` -> `<=` change
  expect_true(any(fold_screen_sizes == 1))
  # the failing-mode feature survives end-to-end
  expect_true(length(res$selected.features) > 0)
  expect_true("f1" %in% res$selected.features)
})

test_that("rbioFS_rf_initialFS / rbioFS_rf_SFS keep all features for p < 3 (no cptable error)", {
  withr::local_dir(withr::local_tempdir())  # both functions write artifacts to the CWD
  set.seed(1)
  n <- 20
  x2 <- matrix(rnorm(n * 2), n, 2, dimnames = list(paste0("s", seq_len(n)), c("f1", "f2")))
  x2[, 1] <- x2[, 1] + 2 * as.numeric(rep(c(0, 1), each = n / 2))
  y2 <- factor(rep(c("A", "B"), each = n / 2), levels = c("A", "B"))

  ifs <- rbioFS_rf_initialFS(objTitle = "d1_guard_ifs", x = x2, y = y2,
                             nTimes = 5, nTree = 51,
                             parallelComputing = FALSE, plot = FALSE)
  expect_s3_class(ifs, "rf_ifs")
  expect_equal(ifs$feature_initial_FS, c("f1", "f2"))
  expect_equal(ncol(ifs$training_initial_FS), 2)
  expect_true(exists("d1_guard_ifs_initial_FS", envir = .GlobalEnv))

  sfs <- rbioFS_rf_SFS(objTitle = "d1_guard_sfs", x = x2, y = y2,
                       nTimes = 5, nTree = 51,
                       parallelComputing = FALSE, plot = FALSE)
  expect_s3_class(sfs, "rf_sfs")
  expect_equal(sfs$selected_features, c("f1", "f2"))
  expect_true(exists("d1_guard_sfs_SFS", envir = .GlobalEnv))
  rm(list = c("d1_guard_ifs_initial_FS", "d1_guard_sfs_SFS"), envir = .GlobalEnv)
})

test_that("rbioFS_rf_initialFS still stops for p = 1 (existing behavior)", {
  set.seed(1)
  n <- 20
  x1 <- matrix(rnorm(n), n, 1, dimnames = list(paste0("s", seq_len(n)), "f1"))
  y1 <- factor(rep(c("A", "B"), each = n / 2), levels = c("A", "B"))
  expect_error(
    rbioFS_rf_initialFS(objTitle = "d1_guard_p1", x = x1, y = y1,
                        nTimes = 5, nTree = 51,
                        parallelComputing = FALSE, plot = FALSE),
    regexp = "only one feature detected"
  )
})
