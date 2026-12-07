# Regression tests for group-aware nested CV with a continuous (regression) y.
#
# rbioClass_svm_ncv_fs_v3 enforced "samples sharing the same sample ID must
# have the same class label", a classification-only invariant. For continuous
# y, repeated rows of one subject legitimately differ (within-subject noise),
# so the guard aborted every group-aware regression run before the
# regression branch (.assign_group_folds_simple, folds balanced by group-mean
# y) could run. The check now only runs when model_type == "classification".

make_reg_group_data <- function(seed = 1, n_subj = 20, rows_per_subj = 3, p = 10) {
  set.seed(seed)
  subj_effect <- rnorm(n_subj)
  x <- matrix(rnorm(n_subj * rows_per_subj * p), n_subj * rows_per_subj, p,
              dimnames = list(NULL, paste0("f", seq_len(p))))
  y <- rep(subj_effect, each = rows_per_subj) + rnorm(n_subj * rows_per_subj, sd = 0.25)
  ids <- rep(sprintf("sub%02d", seq_len(n_subj)), each = rows_per_subj)
  list(x = x, y = y, ids = ids)
}

test_that("regression + sampleIds with within-group variance runs; folds are group-aware", {
  withr::local_dir(withr::local_tempdir()) # rRF-FS writes iteration artifacts to the CWD
  d <- make_reg_group_data()
  res <- rbioClass_svm_ncv_fs_v3(x = d$x, y = d$y, sampleIds = d$ids,
                                 cross.k = 5, univariate.fs = FALSE,
                                 tune.method = "fix",
                                 rf.ifs.ntree = 101, rf.sfs.ntree = 101,
                                 parallelComputing = FALSE, verbose = FALSE)
  # pre-fix, this call stopped with "Samples with the same sample ID have
  # different class labels" because every subject had within-subject noise
  expect_equal(res$model.type, "regression")
  # every sample ID maps to exactly one fold and every row inherits its group's fold
  expect_length(res$sampleIdToFold, 20)
  expect_true(all(res$cv.fold == res$sampleIdToFold[d$ids]))
  # nested-CV regression metrics are populated for every fold
  expect_length(res$nested.RMSE, 5)
  expect_true(all(is.finite(res$nested.RMSE)))
})

test_that("classification: conflicting labels within a sample ID still stop", {
  set.seed(2)
  n <- 30
  x <- matrix(rnorm(n * 8), n, 8)
  y <- factor(c(rep("A", 15), rep("B", 15)))
  ids <- rep(sprintf("g%02d", 1:15), each = 2)
  y[2] <- "B" # one sample ID carries both labels
  expect_error(
    rbioClass_svm_ncv_fs_v3(x = x, y = y, sampleIds = ids, cross.k = 5,
                            univariate.fs = FALSE, tune.method = "fix",
                            rf.ifs.ntree = 101, rf.sfs.ntree = 101,
                            parallelComputing = FALSE, verbose = FALSE),
    "different class labels"
  )
})