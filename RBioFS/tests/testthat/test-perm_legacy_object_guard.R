# Tests for the 2026-12-13 pre-fix RData perm compatibility fixes
# (RBioFS nightly; assessment: git_nmt_commandline/docs/sessions/
# session-20261213-prefix_rdata_perm_compat_assessment.md).
#
# Fix summary:
# - Finding A: rbioClass_plsda_perm() / rbioReg_plsr_perm() now warn when the
#   object was saved by a pre-fix build (centerX$zscore is NULL), because the
#   original RMSEP comes from the leaky whole-dataset-z-score validation CV
#   while the perm null uses the current per-segment protocol (mixed-protocol
#   p-value, not interpretable). Warning only; no stop (backward compatible).
# - Finding B: the perm refit closures now pass method = object$method to
#   rbioClass_plsda()/rbioReg_plsr() instead of letting the package default
#   ("simpls") override the stored algorithm (e.g. "oscorespls").
#
# Perm functions write intermediate CSVs to the working directory, so all
# perm runs happen in tempdir() with parallelComputing = FALSE and small nperm
# (same pattern as test-rbioClass_plsda_leakfree_cv.R T4).

small_cls_model <- function(method = "oscorespls") {
  set.seed(42)
  n <- 40; p <- 4
  x <- matrix(rnorm(n * p), ncol = p)
  x[, 1] <- x[, 1] + ifelse(1:n <= n / 2, 1, -1)
  y <- factor(rep(c("a", "b"), each = n / 2))
  rbioClass_plsda(x, y, ncomp = 2, validation = "CV", segments = 5,
                  method = method, verbose = FALSE)
}

small_reg_model <- function(method = "oscorespls") {
  set.seed(42)
  n <- 40; p <- 4
  x <- matrix(rnorm(n * p), ncol = p)
  yr <- 1.5 * x[, 1] - 2 * x[, 2] + rnorm(n, sd = 0.5)
  rbioReg_plsr(x, yr, ncomp = 2, validation = "CV", segments = 5,
               method = method, verbose = FALSE)
}

# Synthesize a pre-fix object: drop the current centerX fields, keep legacy
# scale (pre-fix schema: centerX/meanX/scale/columnSD only).
strip_to_legacy <- function(m) {
  m$centerX$zscore <- NULL
  m$centerX$minmax <- NULL
  m
}

collect_warnings <- function(expr) {
  ws <- character()
  withCallingHandlers(
    force(expr),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  ws
}

test_that("P1 legacy object: classification perm warns, still produces results", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  m <- strip_to_legacy(small_cls_model())
  expect_true(is.null(m$centerX$zscore))  # legacy discriminator

  warns <- collect_warnings(
    rbioClass_plsda_perm(object = m, nperm = 1, parallelComputing = FALSE,
                         perm.plot = FALSE, verbose = FALSE)
  )
  expect_true(any(grepl("pre-fix RBioFS", warns)))

  # results are still produced (exported to .GlobalEnv as <name>_perm)
  res <- get("m_perm", envir = globalenv())
  expect_s3_class(res, "rbiomvr_perm")
  expect_equal(res$nperm, 1)
  expect_true(!is.null(res$p.value.summary))
  expect_true(all(res$p.value.summary$p.value > 0 &
                    res$p.value.summary$p.value <= 1))
})

test_that("P2 current object: classification perm does NOT fire the legacy warning", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  m <- small_cls_model()
  expect_false(is.null(m$centerX$zscore))

  warns <- collect_warnings(
    rbioClass_plsda_perm(object = m, nperm = 1, parallelComputing = FALSE,
                         perm.plot = FALSE, verbose = FALSE)
  )
  expect_false(any(grepl("pre-fix RBioFS", warns)))
  res <- get("m_perm", envir = globalenv())
  expect_s3_class(res, "rbiomvr_perm")
})

test_that("P3 legacy object: regression perm warns, still produces results", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  m <- strip_to_legacy(small_reg_model())
  expect_true(is.null(m$centerX$zscore))

  warns <- collect_warnings(
    rbioReg_plsr_perm(object = m, nperm = 1, parallelComputing = FALSE,
                      perm.plot = FALSE, verbose = FALSE)
  )
  expect_true(any(grepl("pre-fix RBioFS", warns)))

  # results are still produced (exported to .GlobalEnv as <name>_perm)
  res <- get("m_perm", envir = globalenv())
  expect_s3_class(res, "rbiomvr_perm")
  expect_equal(res$nperm, 1)
  expect_true(!is.null(res$p.value.summary))
})

test_that("P4 current object: regression perm does NOT fire the legacy warning", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  m <- small_reg_model()

  warns <- collect_warnings(
    rbioReg_plsr_perm(object = m, nperm = 1, parallelComputing = FALSE,
                      perm.plot = FALSE, verbose = FALSE)
  )
  expect_false(any(grepl("pre-fix RBioFS", warns)))
  res <- get("m_perm", envir = globalenv())
  expect_s3_class(res, "rbiomvr_perm")
})

test_that("P5 perm refits use the stored PLS method (classification + regression pass-through)", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)

  # capture the `method` argument of every refit call perm makes. The tracer
  # is evaluated inside the traced function frame (namespace scoping), so the
  # capture lives in .GlobalEnv under temp names instead of a local env.
  assign(".permcap_cls", character(), envir = globalenv())
  assign(".permcap_reg", character(), envir = globalenv())
  trace("rbioClass_plsda",
        tracer = quote(.GlobalEnv$.permcap_cls <- c(.GlobalEnv$.permcap_cls, method)),
        where = asNamespace("RBioFS"))
  trace("rbioReg_plsr",
        tracer = quote(.GlobalEnv$.permcap_reg <- c(.GlobalEnv$.permcap_reg, method)),
        where = asNamespace("RBioFS"))
  on.exit({
    invisible(untrace("rbioClass_plsda", where = asNamespace("RBioFS")))
    invisible(untrace("rbioReg_plsr", where = asNamespace("RBioFS")))
    rm(".permcap_cls", ".permcap_reg", envir = globalenv())
  }, add = TRUE)

  # non-default method: the perm null must be generated with kernelpls,
  # not the package default simpls
  mc <- small_cls_model(method = "kernelpls")
  rbioClass_plsda_perm(object = mc, nperm = 2, perm.method = "by_y",
                       parallelComputing = FALSE, perm.plot = FALSE,
                       verbose = FALSE)
  expect_equal(get(".permcap_cls", envir = globalenv()),
               rep("kernelpls", 2))  # one refit per permutation

  mr <- small_reg_model(method = "kernelpls")
  rbioReg_plsr_perm(object = mr, nperm = 2, parallelComputing = FALSE,
                    perm.plot = FALSE, verbose = FALSE)
  expect_equal(get(".permcap_reg", envir = globalenv()),
               rep("kernelpls", 2))

  # behavioral mirror of T4 for a non-default method: a manual refit with
  # method = object$method reproduces the original full fit exactly
  pm <- rbioClass_plsda(x = mc$inputX, y = mc$inputY, ncomp = mc$ncomp,
                        method = mc$method, zscore = mc$centerX$zscore,
                        minmax = mc$centerX$minmax,
                        validation = mc$validation_method,
                        segments = length(mc$validation$segments),
                        verbose = FALSE)
  expect_lt(max(abs(pm$coefficients - mc$coefficients)), 1e-10)
})