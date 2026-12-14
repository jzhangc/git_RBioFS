# Tests for the 2026-12-13 rbioReg_plsr_vip() fixes (RBioFS 0.8.4-20261213):
#   1. plot = TRUE (the default) called the non-existent
#      rbioReg_plsr_vip_plot() and errored with
#      "'rbioReg_plsr_vip_plot' is not an exported object from 'namespace:RBioFS'".
#      The call now targets rbioFS_plsda_vip_plot(), the shared plot function
#      (its @details states it applies to model.type = "regression"), matching
#      the classification VIP path.
#   2. The bootstrap path named its response-group lists with
#      levels(object$inputY), which is NULL for a numeric (regression) y, so
#      plot artifacts came out unnamed ("mo..comp 1.vip.pdf"). The regression
#      y is now named "Y", mirroring the non-bootstrap path.
#
# Gates:
#   W1 default plot = TRUE path runs end-to-end and writes VIP pdf files
#   W2 bootstrap VIP object carries the "Y" group name (non-NULL)
#   W3 the oscorespls requirement error names rbioReg_plsr (not rbioClass_plsda)

mk_plsr_vip_data <- function() {
  set.seed(42)
  n <- 60; p <- 6
  x <- matrix(rnorm(n * p), ncol = p)
  colnames(x) <- paste0("f", seq_len(p))
  y <- 1.5 * x[, 1] - 2 * x[, 2] + 0.5 * x[, 3] + rnorm(n, sd = 0.5)
  list(x = x, y = y)
}

mk_plsr_vip_model <- function() {
  d <- mk_plsr_vip_data()
  rbioReg_plsr(d$x, d$y, method = "oscorespls", ncomp = 3,
               validation = "CV", segments = 5, verbose = FALSE)
}

test_that("W1 vip plot = TRUE (default) runs and writes pdf output", {
  m <- mk_plsr_vip_model()
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  pdfs_before <- list.files(pattern = "vip.*\\.pdf$")
  expect_no_error(rbioReg_plsr_vip(object = m, bootstrap = FALSE,
                                   plot = TRUE, plot.preview = FALSE,
                                   verbose = FALSE))
  pdfs_after <- list.files(pattern = "vip.*\\.pdf$")
  expect_gt(length(pdfs_after), length(pdfs_before))
})

test_that("W2 bootstrap VIP names the regression response group 'Y'", {
  m <- mk_plsr_vip_model()
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  expect_no_error(rbioReg_plsr_vip(object = m, bootstrap = TRUE, boot.n = 3,
                                   boot.parallelComputing = FALSE,
                                   plot = FALSE, verbose = FALSE))
  res <- get("m_plsr_vip", envir = .GlobalEnv)
  on.exit(rm("m_plsr_vip", envir = .GlobalEnv), add = TRUE)
  expect_named(res$vip_summary, "Y")
  expect_named(res$bootstrap.iteration.results, "Y")
  # the bootstrap summary carries sd/sem columns for the errorbar plot path
  expect_named(res$vip_summary[["Y"]][[1]], c("Features", "VIP", "sd", "sem"))
})

test_that("W3 non-oscorespls error names rbioReg_plsr", {
  d <- mk_plsr_vip_data()
  m <- rbioReg_plsr(d$x, d$y, method = "simpls", ncomp = 2,
                    validation = "CV", segments = 5, verbose = FALSE)
  expect_error(rbioReg_plsr_vip(object = m, plot = FALSE, verbose = FALSE),
               "rbioReg_plsr")
})