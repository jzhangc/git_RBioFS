# Tests for the 2026-12-10 PLS-DA/PLSR zscore_minmax migration (RBioFS
# 0.8.4-20261210, Phase A). Design doc:
# git_nmt_commandline/docs/session_20261210_pls_zscore_minmax_plan_and_zcore_typo_rename.md (Part 2).
#
# NOTE: version labels are historical annotations; the nightly branch stays
# on 0.8.4-<YYYYMMDD> (0.8.x minor bumps are reserved for master/beta releases).
#
# Gates:
#   P1 default-path artifact equality (vs explicit zscore = TRUE and the
#      legacy scale = TRUE call; the pre-change BUILD comparison runs
#      externally against a saved baseline RDS)
#   P2 stored-field compatibility + legacy-object perm-refit fallback
#   P3 minmax = TRUE + validation = "none": coefficients equal a manual
#      zscore_minmax pre-transform + plsr(scale = FALSE, center = FALSE);
#      new-data re-application equals manual .apply_zscore_minmax
#   P4 minmax = TRUE + validation = "CV"/"LOO" -> stop()
#   P5 center-only path (zscore = FALSE, minmax = FALSE) equals
#      center_scale(x, scale = FALSE) output and the legacy scale = FALSE call
#   P6 min-max-only full fit (zscore = FALSE, minmax = TRUE)
#
# The leak-free gate is T1-T6 in test-rbioClass_plsda_leakfree_cv.R and must
# pass unchanged. R gotcha (RC3): NEVER center with column recycling; use
# sweep(..., 2, mu, "-").

mk_plsda_data <- function() {
  set.seed(42)
  n <- 100; p <- 5
  x <- matrix(rnorm(n * p), ncol = p)
  x[, 1] <- x[, 1] + ifelse(1:n <= n / 2, 1, -1)
  y <- factor(rep(c("a", "b"), each = n / 2))
  list(x = x, y = y)
}

mk_plsr_data <- function() {
  set.seed(42)
  n <- 100; p <- 5
  x <- matrix(rnorm(n * p), ncol = p)
  y <- 1.5 * x[, 1] - 2 * x[, 2] + rnorm(n, sd = 0.5)
  list(x = x, y = y)
}

# manual reference fit: pre-transformed X, plsr with no further center/scale
manual_plsr_fit <- function(X, Y, ncomp, dfm_extra = list()) {
  dfm <- data.frame(n = paste("row", 1:nrow(Y), sep = ""))
  dfm$Y <- Y
  dfm$X <- X
  pls::plsr(Y ~ X, data = dfm, ncomp = ncomp, method = "oscorespls",
            scale = FALSE, center = FALSE, validation = "none",
            maxit = 10000)
}

# ---------------------------------------------------------------- P1 ----

test_that("P1 default path equals explicit zscore = TRUE and legacy scale = TRUE (classification)", {
  d <- mk_plsda_data()
  # validation = "CV" draws random segments from the RNG: reset the seed
  # before every fit so all three calls see the same segment assignment
  fit <- function(...) { set.seed(123); rbioClass_plsda(..., verbose = FALSE) }
  m_def <- fit(d$x, d$y, ncomp = 2, validation = "CV", segments = 10,
               method = "oscorespls")
  m_z   <- fit(d$x, d$y, ncomp = 2, zscore = TRUE, validation = "CV",
               segments = 10, method = "oscorespls")
  m_leg <- fit(d$x, d$y, ncomp = 2, scale = TRUE, validation = "CV",
               segments = 10, method = "oscorespls")
  expect_lt(max(abs(m_def$coefficients - m_z$coefficients)), 1e-12)
  expect_lt(max(abs(m_def$coefficients - m_leg$coefficients)), 1e-12)
  expect_lt(max(abs(m_def$validation$PRESS - m_z$validation$PRESS)), 1e-12)
  expect_lt(max(abs(m_def$validation$PRESS - m_leg$validation$PRESS)), 1e-12)
  # stored transform equals the zscore_minmax fit of the whole dataset
  ref <- zscore_minmax(d$x, zscore = TRUE, minmax = FALSE, verbose = FALSE)
  expect_equal(m_def$centerX$meanX, ref$meanX, tolerance = 1e-12)
  expect_equal(m_def$centerX$columnSD, ref$columnSD, tolerance = 1e-12)
  expect_lt(max(abs(m_def$centerX$centerX - ref$centerX)), 1e-12)
})

test_that("P1 default path equals explicit zscore = TRUE and legacy scale = TRUE (regression)", {
  d <- mk_plsr_data()
  fit <- function(...) { set.seed(123); rbioReg_plsr(..., verbose = FALSE) }
  m_def <- fit(d$x, d$y, ncomp = 2, validation = "CV", segments = 10,
               method = "oscorespls")
  m_z   <- fit(d$x, d$y, ncomp = 2, zscore = TRUE, validation = "CV",
               segments = 10, method = "oscorespls")
  m_leg <- fit(d$x, d$y, ncomp = 2, scale = TRUE, validation = "CV",
               segments = 10, method = "oscorespls")
  expect_lt(max(abs(m_def$coefficients - m_z$coefficients)), 1e-12)
  expect_lt(max(abs(m_def$coefficients - m_leg$coefficients)), 1e-12)
  expect_lt(max(abs(m_def$validation$PRESS - m_leg$validation$PRESS)), 1e-12)
})

test_that("P1b conflicting zscore + scale warns and zscore wins", {
  d <- mk_plsda_data()
  m_def <- rbioClass_plsda(d$x, d$y, ncomp = 2, validation = "none",
                           method = "oscorespls", verbose = FALSE)
  expect_warning(
    m_mix <- rbioClass_plsda(d$x, d$y, ncomp = 2, scale = FALSE, zscore = TRUE,
                             validation = "none", method = "oscorespls",
                             verbose = FALSE),
    "deprecated"
  )
  expect_lt(max(abs(m_def$coefficients - m_mix$coefficients)), 1e-12)
  # legacy `scale` field mirrors the effective zscore (zscore = TRUE won)
  expect_true(m_mix$centerX$scale)
})

# ---------------------------------------------------------------- P2 ----

test_that("P2 stored fields are a superset of the legacy params and legacy objects fall back in perm refits", {
  d <- mk_plsda_data()
  m <- rbioClass_plsda(d$x, d$y, ncomp = 2, validation = "CV", segments = 10,
                       method = "oscorespls", verbose = FALSE)
  cx <- m$centerX
  # new fields present; legacy field kept and equal to zscore
  expect_true(all(c("zscore", "minmax", "colMin", "colMax", "n.na", "scale") %in% names(cx)))
  expect_true(cx$zscore); expect_false(cx$minmax)
  expect_null(cx$colMin); expect_null(cx$colMax)
  expect_true(cx$scale); expect_equal(cx$scale, cx$zscore)

  # pre-migration object shape (center_scale output): perm refit must fall
  # back to the legacy `scale` field without error
  m_legacy <- m
  m_legacy$centerX <- list(centerX = m$centerX$centerX, meanX = m$centerX$meanX,
                           scale = TRUE, columnSD = m$centerX$columnSD)
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  expect_no_error(rbioClass_plsda_perm(object = m_legacy, nperm = 2,
                                       parallelComputing = FALSE,
                                       perm.plot = FALSE, verbose = FALSE))
})

test_that("P2b legacy-shaped object falls back in the regression perm refit", {
  d <- mk_plsr_data()
  m <- rbioReg_plsr(d$x, d$y, ncomp = 2, validation = "CV", segments = 10,
                    method = "oscorespls", verbose = FALSE)
  m_legacy <- m
  m_legacy$centerX <- list(centerX = m$centerX$centerX, meanX = m$centerX$meanX,
                           scale = TRUE, columnSD = m$centerX$columnSD)
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  expect_no_error(rbioReg_plsr_perm(object = m_legacy, nperm = 2,
                                    parallelComputing = FALSE,
                                    perm.plot = FALSE, verbose = FALSE))
})

# ---------------------------------------------------------------- P3 ----

test_that("P3 minmax + validation = none: coefficients and stored transform match the manual pre-transform fit (classification)", {
  d <- mk_plsda_data()
  m <- rbioClass_plsda(d$x, d$y, ncomp = 2, minmax = TRUE, validation = "none",
                       method = "oscorespls", verbose = FALSE)
  zres <- zscore_minmax(d$x, zscore = TRUE, minmax = TRUE, verbose = FALSE)
  m_ref <- manual_plsr_fit(zres$centerX, RBioFS::dummy(d$y), 2)
  expect_lt(max(abs(m$coefficients - m_ref$coefficients)), 1e-10)
  # stored transform carries the min-max bounds
  expect_true(m$centerX$minmax); expect_true(m$centerX$zscore)
  expect_equal(m$centerX$colMin, zres$colMin, tolerance = 1e-12)
  expect_equal(m$centerX$colMax, zres$colMax, tolerance = 1e-12)
  expect_true(m$centerX$scale)
})

test_that("P3b new-data re-application in rbioClass_plsda_predict honors the min-max bounds", {
  d <- mk_plsda_data()
  m <- rbioClass_plsda(d$x, d$y, ncomp = 2, minmax = TRUE, validation = "none",
                       method = "oscorespls", verbose = FALSE)
  set.seed(7)
  newx <- matrix(rnorm(10 * 5), ncol = 5)
  z_manual <- RBioFS:::.apply_zscore_minmax(newx, params = m$centerX, verbose = FALSE)
  out <- rbioClass_plsda_predict(m, newdata = newx, predplot = FALSE,
                                 prob.method = "softmax",
                                 export.name = "p3b_test", verbose = FALSE)
  expect_lt(max(abs(unname(out$center.scaled.newdata) - unname(z_manual))), 1e-12)
  # NOTE: mirror the wrapper's scalar ncomp = comps call: pls:::predict.mvr
  # returns the ncomp-component prediction in slice 1 for a scalar ncomp,
  # but per-component slices for the default vector 1:ncomp
  pred_manual <- predict(m, newdata = z_manual, ncomp = m$ncomp,
                         type = "response")[, , 1]
  expect_lt(max(abs(unname(out$predicted.value) - unname(pred_manual))), 1e-10)
  # bounds must matter: re-application WITHOUT the min-max step differs
  z_only <- sweep(sweep(newx, 2, m$centerX$meanX, "-"), 2,
                  m$centerX$columnSD, "/")
  expect_gt(max(abs(unname(out$center.scaled.newdata) - unname(z_only))), 1e-6)
})

test_that("P3c rbioClass_plsda_roc_auc runs on a min-max model (newdata re-application path)", {
  d <- mk_plsda_data()
  m <- rbioClass_plsda(d$x, d$y, ncomp = 2, minmax = TRUE, validation = "none",
                       method = "oscorespls", verbose = FALSE)
  set.seed(7)
  newx <- matrix(rnorm(20 * 5), ncol = 5)
  newy <- factor(rep(c("a", "b"), each = 10))
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  expect_no_error(rbioClass_plsda_roc_auc(object = m, newdata = newx,
                                          newdata.label = newy, rocplot = FALSE,
                                          verbose = FALSE))
})

test_that("P3d minmax + validation = none: coefficients match the manual pre-transform fit (regression)", {
  d <- mk_plsr_data()
  m <- rbioReg_plsr(d$x, d$y, ncomp = 2, minmax = TRUE, validation = "none",
                    method = "oscorespls", verbose = FALSE)
  zres <- zscore_minmax(d$x, zscore = TRUE, minmax = TRUE, verbose = FALSE)
  m_ref <- manual_plsr_fit(zres$centerX, matrix(d$y, ncol = 1), 2)
  expect_lt(max(abs(m$coefficients - m_ref$coefficients)), 1e-10)
  expect_true(m$centerX$minmax)
  expect_equal(m$centerX$colMin, zres$colMin, tolerance = 1e-12)
  expect_equal(m$centerX$colMax, zres$colMax, tolerance = 1e-12)
})

# ---------------------------------------------------------------- P4 ----

test_that("P4 minmax + CV/LOO is rejected (classification and regression)", {
  d <- mk_plsda_data()
  expect_error(rbioClass_plsda(d$x, d$y, ncomp = 2, minmax = TRUE,
                               validation = "CV", verbose = FALSE),
               "minmax")
  expect_error(rbioClass_plsda(d$x, d$y, ncomp = 2, minmax = TRUE,
                               validation = "LOO", verbose = FALSE),
               "minmax")
  dr <- mk_plsr_data()
  expect_error(rbioReg_plsr(dr$x, dr$y, ncomp = 2, minmax = TRUE,
                            validation = "CV", verbose = FALSE),
               "minmax")
  expect_error(rbioReg_plsr(dr$x, dr$y, ncomp = 2, minmax = TRUE,
                            validation = "LOO", verbose = FALSE),
               "minmax")
})

# ---------------------------------------------------------------- P5 ----

test_that("P5 center-only path equals center_scale(scale = FALSE) and the legacy scale = FALSE call (classification)", {
  d <- mk_plsda_data()
  fit <- function(...) { set.seed(123); rbioClass_plsda(..., verbose = FALSE) }
  m <- fit(d$x, d$y, ncomp = 2, zscore = FALSE, validation = "CV",
           segments = 10, method = "oscorespls")
  ref <- center_scale(d$x, scale = FALSE)
  expect_lt(max(abs(m$centerX$centerX - ref$centerX)), 1e-12)
  expect_equal(m$centerX$meanX, ref$meanX, tolerance = 1e-12)
  expect_false(m$centerX$zscore); expect_false(m$centerX$minmax)
  expect_false(m$centerX$scale)
  expect_null(m$centerX$columnSD)
  m_leg <- fit(d$x, d$y, ncomp = 2, scale = FALSE, validation = "CV",
               segments = 10, method = "oscorespls")
  expect_lt(max(abs(m$coefficients - m_leg$coefficients)), 1e-12)
  expect_lt(max(abs(m$validation$PRESS - m_leg$validation$PRESS)), 1e-12)
})

test_that("P5b center-only path (regression)", {
  d <- mk_plsr_data()
  m <- rbioReg_plsr(d$x, d$y, ncomp = 2, zscore = FALSE, validation = "CV",
                    segments = 10, method = "oscorespls", verbose = FALSE)
  ref <- center_scale(d$x, scale = FALSE)
  expect_lt(max(abs(m$centerX$centerX - ref$centerX)), 1e-12)
  expect_false(m$centerX$zscore); expect_false(m$centerX$scale)
  expect_null(m$centerX$columnSD)
})

# ---------------------------------------------------------------- P6 ----

test_that("P6 min-max-only fit (zscore = FALSE, minmax = TRUE)", {
  d <- mk_plsda_data()
  m <- rbioClass_plsda(d$x, d$y, ncomp = 2, zscore = FALSE, minmax = TRUE,
                       validation = "none", method = "oscorespls", verbose = FALSE)
  zres <- zscore_minmax(d$x, zscore = FALSE, minmax = TRUE, verbose = FALSE)
  m_ref <- manual_plsr_fit(zres$centerX, RBioFS::dummy(d$y), 2)
  expect_lt(max(abs(m$coefficients - m_ref$coefficients)), 1e-10)
  expect_false(m$centerX$zscore); expect_true(m$centerX$minmax)
  expect_false(m$centerX$scale)
  expect_null(m$centerX$columnSD)
  dr <- mk_plsr_data()
  mr <- rbioReg_plsr(dr$x, dr$y, ncomp = 2, zscore = FALSE, minmax = TRUE,
                     validation = "none", method = "oscorespls", verbose = FALSE)
  zres_r <- zscore_minmax(dr$x, zscore = FALSE, minmax = TRUE, verbose = FALSE)
  mr_ref <- manual_plsr_fit(zres_r$centerX, matrix(dr$y, ncol = 1), 2)
  expect_lt(max(abs(mr$coefficients - mr_ref$coefficients)), 1e-10)
})