# Tests for the on_fold_error outer-fold failure contract of
# rbioClass_svm_ncv_fs (base) and rbioClass_svm_ncv_fs_v3:
#   "abort"   (default): stop at the failing fold with the original error
#                        (the pre-2026-12-07 behavior, unchanged)
#   "skip":   run all folds, record failures in $fold_errors / $n_folds_completed,
#             compute metrics over surviving folds only, warn; stop if all fail
#   "collect": run all folds, then stop with one aggregated message
#
# Deterministic failure injection: the uni.log2trans = TRUE NaN guard (a value
# below -2 makes log2(x + 2) non-finite and stops the fold) is used as the
# per-fold error source.
#   - bad = "one_row": a single poisoned row. Every fold EXCEPT the one that
#     holds the row out sees it in training and fails, so exactly one fold
#     survives regardless of the (randomized, seeded) fold assignment.
#   - bad = "all": f2 alternates -5/-6, which is non-constant in every subset
#     and below -2 everywhere, so every fold's training hits the guard.
# The surviving fold's screen passes because f1 carries a rank-engineered
# class signal (rank 1 in class A, mid-pack in class B) that survives the
# in-fold quantile normalization (same trick as the D1 fixture).

make_fold_error_fixture <- function(seed = 1, n = 30, p = 16,
                                    bad = c("one_row", "all")) {
  set.seed(seed)
  bad <- match.arg(bad)
  x <- matrix(runif(n * p, 0, 10), n, p,
              dimnames = list(paste0("s", seq_len(n)), paste0("f", seq_len(p))))
  y <- factor(rep(c("A", "B"), each = n / 2), levels = c("A", "B"))
  x[1:(n / 2), 1] <- runif(n / 2, 50, 60)    # class A: f1 rank 1
  x[(n / 2 + 1):n, 1] <- runif(n / 2, 4.8, 5.2) # class B: f1 mid-pack
  if (bad == "one_row") {
    x[1, 2] <- -5
  } else {
    x[, 2] <- ifelse(seq_len(n) %% 2 == 0, -5, -6)
  }
  list(x = x, y = y)
}

# common run arguments: minimal cost (fix tuning, small ntree, serial) so the
# single surviving fold's rRF-FS run stays cheap
fold_error_run <- function(fn, d, ..., extra = list()) {
  args <- c(list(x = d$x, y = d$y, cross.k = 3,
                 univariate.fs = TRUE, uni.log2trans = TRUE, uni.contrast = "B-A",
                 tune.method = "fix", stratify = FALSE,
                 rf.ifs.ntree = 51, rf.sfs.ntree = 51,
                 parallelComputing = FALSE, verbose = FALSE),
            extra, list(...))
  args <- args[!duplicated(names(args), fromLast = TRUE)]  # later args win
  do.call(fn, args)
}

# evaluate expr, capturing (and muffling) every warning into a character vector
collect_warnings <- function(expr) {
  ws <- character()
  val <- withCallingHandlers(expr,
    warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(value = val, warnings = ws)
}

# ---- rbioClass_svm_ncv_fs (base) ----

test_that("base ncv: on_fold_error = \"abort\" (and the default) stops at the failing fold", {
  withr::local_dir(withr::local_tempdir())  # rRF-FS writes iteration artifacts to the CWD
  d <- make_fold_error_fixture(bad = "one_row")
  expect_error(fold_error_run(rbioClass_svm_ncv_fs, d, on_fold_error = "abort"),
               regexp = "non-finite values")
  expect_error(fold_error_run(rbioClass_svm_ncv_fs, d),  # default must be "abort"
               regexp = "non-finite values")
})

test_that("base ncv: on_fold_error = \"skip\" returns a partial result with recorded fold errors", {
  withr::local_dir(withr::local_tempdir())
  d <- make_fold_error_fixture(bad = "one_row")
  cw <- collect_warnings(fold_error_run(rbioClass_svm_ncv_fs, d,
                                        on_fold_error = "skip", fs.count.cutoff = 3))
  res <- cw$value
  expect_s3_class(res, "rbiosvm_nestedcv")
  # exactly one fold survives (the one holding the poisoned row out)
  expect_equal(res$n_folds_completed, 1)
  expect_length(res$fold_errors, 2)
  expect_true(all(vapply(res$fold_errors, function(e) e$stage, character(1)) == "fs"))
  # metrics computed over the surviving fold only
  expect_length(res$nested.cv.models, 1)
  expect_length(res$nested.accuracy, 1)
  expect_equal(names(res$nested.cv.models),
               paste0("cv_fold_", setdiff(1:3, vapply(res$fold_errors, function(e) e$fold, integer(1)))))
  expect_equal(res$tot.nested.accuracy.summary[["tot.nested.accuracy"]],
               res$nested.accuracy[[1]])
  expect_true(is.na(res$tot.nested.accuracy.summary[["sem"]]))  # sd over 1 fold is NA
  # fs.count.cutoff clamped from 3 to the single completed fold
  expect_equal(res$fs.count.threshold, 1)
  # reporting contract: partial-result warning + clamp warning
  expect_true(any(grepl("failed and were excluded", cw$warnings)))
  expect_true(any(grepl("clamped to 1", cw$warnings)))
  # print method reports the failures
  po <- capture.output(print(res))
  expect_true(any(grepl("1 of 3 outer folds completed", po)))
  expect_true(any(grepl("failed \\(fs stage\\)", po)))
})

test_that("base ncv: on_fold_error = \"collect\" stops with one aggregated message", {
  withr::local_dir(withr::local_tempdir())
  d <- make_fold_error_fixture(bad = "one_row")
  expect_error(fold_error_run(rbioClass_svm_ncv_fs, d, on_fold_error = "collect"),
               regexp = "on_fold_error = \"collect\": 2 of 3 outer fold\\(s\\) failed")
  expect_error(fold_error_run(rbioClass_svm_ncv_fs, d, on_fold_error = "collect"),
               regexp = "fs stage")
})

test_that("base ncv: skip mode stops when ALL folds fail", {
  withr::local_dir(withr::local_tempdir())
  d <- make_fold_error_fixture(bad = "all")
  expect_error(fold_error_run(rbioClass_svm_ncv_fs, d, on_fold_error = "skip"),
               regexp = "All 3 outer folds failed")
})

test_that("base ncv: skip mode on a clean run is unchanged (fold_errors NULL)", {
  withr::local_dir(withr::local_tempdir())
  set.seed(1)
  n <- 30; p <- 16
  x <- matrix(runif(n * p, 0, 10), n, p, dimnames = list(paste0("s", 1:n), paste0("f", 1:p)))
  y <- factor(rep(c("A", "B"), each = n / 2), levels = c("A", "B"))
  x[1:(n / 2), 1] <- runif(n / 2, 50, 60)
  x[(n / 2 + 1):n, 1] <- runif(n / 2, 4.8, 5.2)
  res <- fold_error_run(rbioClass_svm_ncv_fs, list(x = x, y = y),
                        uni.log2trans = FALSE, on_fold_error = "skip")
  expect_s3_class(res, "rbiosvm_nestedcv")
  expect_null(res$fold_errors)
  expect_equal(res$n_folds_completed, 3)
  expect_length(res$nested.accuracy, 3)
  expect_false(is.na(res$tot.nested.accuracy.summary[["sem"]]))
  po <- capture.output(print(res))
  expect_false(any(grepl("NOTE", po)))
})

test_that("base ncv: skip mode works on the parallel (%dopar%) CV-M path", {
  withr::local_dir(withr::local_tempdir())
  d <- make_fold_error_fixture(seed = 2, bad = "one_row")
  # the partial-result and clamp warnings are expected here; the assertions
  # below check their effects on the returned object
  res <- suppressWarnings(fold_error_run(rbioClass_svm_ncv_fs, d, on_fold_error = "skip",
                                         extra = list(parallelComputing = TRUE, n_cores = 2,
                                                      clusterType = "FORK")))
  expect_s3_class(res, "rbiosvm_nestedcv")
  expect_equal(res$n_folds_completed, 1)
  expect_length(res$fold_errors, 2)
  expect_length(res$nested.cv.models, 1)
})

test_that("base ncv: regression metrics aggregate over surviving folds in skip mode", {
  withr::local_dir(withr::local_tempdir())
  set.seed(3)
  n <- 30
  yr <- rnorm(n)
  xr <- matrix(rnorm(n * 10), n, 10, dimnames = list(NULL, paste0("g", 1:10)))
  xr[, 1] <- xr[, 1] + 3 * yr
  res <- rbioClass_svm_ncv_fs(x = xr, y = yr, cross.k = 3,
                              tune.method = "fix", stratify = FALSE,
                              rf.ifs.ntree = 51, rf.sfs.ntree = 51,
                              parallelComputing = FALSE, verbose = FALSE,
                              on_fold_error = "skip")
  expect_s3_class(res, "rbiosvm_nestedcv")
  expect_equal(res$n_folds_completed, 3)
  expect_length(res$nested.RMSE, 3)
  expect_length(res$nested.rsq, 3)
  expect_equal(res$tot.nested.RMSE.summary[["tot.nested.RMSE"]], mean(res$nested.RMSE))
  expect_false(is.na(res$tot.nested.RMSE.summary[["sem"]]))
})

# ---- rbioClass_svm_ncv_fs_v3 ----

v3_ids <- function(d) list(sampleIds = rownames(d$x))

test_that("v3 ncv: on_fold_error = \"abort\" (and the default) stops at the failing fold", {
  withr::local_dir(withr::local_tempdir())
  d <- make_fold_error_fixture(bad = "one_row")
  expect_error(fold_error_run(rbioClass_svm_ncv_fs_v3, d, on_fold_error = "abort",
                              extra = v3_ids(d)),
               regexp = "non-finite values")
  expect_error(fold_error_run(rbioClass_svm_ncv_fs_v3, d, extra = v3_ids(d)),
               regexp = "non-finite values")
})

test_that("v3 ncv: on_fold_error = \"skip\" returns a partial result with recorded fold errors", {
  withr::local_dir(withr::local_tempdir())
  d <- make_fold_error_fixture(bad = "one_row")
  cw <- collect_warnings(fold_error_run(rbioClass_svm_ncv_fs_v3, d,
                                        on_fold_error = "skip", fs.count.cutoff = 3,
                                        extra = v3_ids(d)))
  res <- cw$value
  expect_s3_class(res, "rbiosvm_nestedcv")
  expect_equal(res$n_folds_completed, 1)
  expect_length(res$fold_errors, 2)
  expect_true(all(vapply(res$fold_errors, function(e) e$stage, character(1)) == "fs"))
  expect_length(res$nested.cv.models, 1)
  expect_length(res$nested.accuracy, 1)
  expect_true(is.na(res$tot.nested.accuracy.summary[["sem"]]))
  expect_equal(res$fs.count.threshold, 1)
  expect_true(any(grepl("failed and were excluded", cw$warnings)))
  expect_true(any(grepl("clamped to 1", cw$warnings)))
  po <- capture.output(print(res))
  expect_true(any(grepl("1 of 3 outer folds completed", po)))
})

test_that("v3 ncv: on_fold_error = \"collect\" stops with one aggregated message", {
  withr::local_dir(withr::local_tempdir())
  d <- make_fold_error_fixture(bad = "one_row")
  # suppressWarnings: v3's surviving fold emits the pre-existing (unrelated)
  # sweep STATS-length warning when re-applying the uns-subsetted transform
  expect_error(suppressWarnings(fold_error_run(rbioClass_svm_ncv_fs_v3, d,
                                               on_fold_error = "collect",
                                               extra = v3_ids(d))),
               regexp = "on_fold_error = \"collect\": 2 of 3 outer fold\\(s\\) failed")
})

test_that("v3 ncv: skip mode stops when ALL folds fail", {
  withr::local_dir(withr::local_tempdir())
  d <- make_fold_error_fixture(bad = "all")
  expect_error(fold_error_run(rbioClass_svm_ncv_fs_v3, d, on_fold_error = "skip",
                              extra = v3_ids(d)),
               regexp = "All 3 outer folds failed")
})