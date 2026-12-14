# Tests for the 2026-12-13 rbioReg_plsr_perm() verbose-branch fix (RBioFS
# 0.8.4-20261213). Before the fix, rbioReg_plsr_perm() had no perm.method
# binding anywhere in its environment, so any call with the default
# verbose = TRUE errored with "object 'perm.method' not found" before running
# a single permutation. The fix binds perm.method <- "by_y" locally (the
# function implements label permutation only; rbioClass_svm_perm() rejects
# by_feature_per_y for regression) and reuses it in the output list.
#
# Gates:
#   V1 verbose = TRUE call (package default) completes without error and its
#      output names the by_y method
#   V2 verbose = FALSE path is unchanged: rbiomvr_perm object with the same
#      p.value.summary shape and perm.method = "by_y"

mk_plsr_data_perm <- function() {
  set.seed(42)
  n <- 60; p <- 4
  x <- matrix(rnorm(n * p), ncol = p)
  y <- 1.5 * x[, 1] - 2 * x[, 2] + rnorm(n, sd = 0.5)
  list(x = x, y = y)
}

test_that("V1 default verbose = TRUE call runs and reports the by_y method", {
  d <- mk_plsr_data_perm()
  set.seed(123)
  m <- rbioReg_plsr(d$x, d$y, ncomp = 2, validation = "CV", segments = 5,
                    verbose = FALSE)
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  # the call writes _perm_intermediate.csv / _perm.csv into the working
  # directory; run in tempdir() and restore it above. A hard error inside
  # the captured call (the pre-fix behaviour) fails the test via
  # expect_no_error.
  out <- capture.output(
    expect_no_error(rbioReg_plsr_perm(object = m, nperm = 1,
                                      parallelComputing = FALSE,
                                      perm.plot = FALSE, verbose = TRUE))
  )
  out <- paste(out, collapse = "\n")
  expect_match(out, "by_y method", fixed = TRUE)
})

test_that("V2 verbose = FALSE path unchanged: perm object shape and method field", {
  d <- mk_plsr_data_perm()
  set.seed(123)
  m <- rbioReg_plsr(d$x, d$y, ncomp = 2, validation = "CV", segments = 5,
                    verbose = FALSE)
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  # rbioReg_plsr_perm() returns NULL when perm.plot = FALSE (the trailing
  # if() has no else); the result object is assigned to .GlobalEnv as
  # <modelname>_perm. Retrieve it from there.
  expect_no_error(rbioReg_plsr_perm(object = m, nperm = 1, parallelComputing = FALSE,
                                    perm.plot = FALSE, verbose = FALSE))
  res <- get("m_perm", envir = .GlobalEnv)
  on.exit(rm("m_perm", envir = .GlobalEnv), add = TRUE)
  expect_s3_class(res, "rbiomvr_perm")
  expect_equal(res$perm.method, "by_y")
  expect_named(res$p.value.summary,
               c("comparison", "original.RMSEP", "p.value"))
  expect_equal(nrow(res$p.value.summary),
               dim(pls::RMSEP(m)$val)[2])  # one row per comparison (as in the source)
  # p-value from a single permutation is bounded by construction
  expect_true(all(res$p.value.summary$p.value >= 1 / 2 &
                    res$p.value.summary$p.value <= 1))
})