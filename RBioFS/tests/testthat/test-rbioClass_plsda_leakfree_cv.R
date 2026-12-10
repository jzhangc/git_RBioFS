# Targeted tests for the 2026-12-09 leak-free validation CV fix in
# rbioClass_plsda / rbioReg_plsr (RBioFS 0.8.4-20261209).
#
# NOTE: version labels are historical annotations; the nightly branch stays
# on 0.8.4-<YYYYMMDD> (0.8.x minor bumps are reserved for master/beta releases).
#
# Fix summary: X is now centered ONLY before pls::plsr, and plsr is called
# with scale = <scale>, center = TRUE, so pls::mvrCv fits the per-segment
# SD on the segment's training rows and the fit function re-centers per
# segment. The validation PRESS must therefore equal a manual per-segment
# train-only z-score computation, while the full-model fit (coefficients,
# predictions) stays identical to the legacy whole-dataset-z-score path.
#
# R gotcha (see RC3 in docs/session_20261209_cv_only_plsda_val_leak_fix_plan.md):
# NEVER center with `x[tr, ] - mu_tr` (length-p vector recycles
# column-major down the rows). Use sweep(..., 2, mu_tr, "-").

# Manual per-segment CV PRESS: for each segment, fit on the segment's
# training rows after a train-only z-score (sweep, never recycling),
# predict the held-out rows with the same parameters.
manual_press_cv_leakfree <- function(x, Y, segs, ncomp) {
  n <- nrow(x)
  press <- matrix(0, nrow = ncol(Y), ncol = ncomp)
  for (s in seq_along(segs)) {
    te <- segs[[s]]
    tr <- setdiff(1:n, te)
    mu_tr <- colMeans(x[tr, , drop = FALSE])
    sd_tr <- apply(x[tr, , drop = FALSE], 2, sd)
    Ztr <- sweep(sweep(x[tr, , drop = FALSE], 2, mu_tr, "-"), 2, sd_tr, "/")
    Zte <- sweep(sweep(x[te, , drop = FALSE], 2, mu_tr, "-"), 2, sd_tr, "/")
    fit <- pls:::oscorespls.fit(Ztr, Y[tr, , drop = FALSE], ncomp, stripped = TRUE, maxit = 10000)
    for (a in seq_len(ncomp)) for (j in seq_len(ncol(Y))) {
      predj <- Zte %*% fit$coefficients[, j, a] + fit$Ymeans[j]
      press[j, a] <- press[j, a] + sum((predj - Y[te, j])^2)
    }
  }
  press
}

test_that("T1 rbioClass_plsda CV validation PRESS equals manual per-segment train-only z-score", {
  set.seed(42)
  n <- 100; p <- 5
  x <- matrix(rnorm(n * p), ncol = p)
  x[, 1] <- x[, 1] + ifelse(1:n <= n / 2, 1, -1)
  y <- factor(rep(c("a", "b"), each = n / 2))
  m <- rbioClass_plsda(x, y, ncomp = 2, validation = "CV", segments = 10,
                       method = "oscorespls", verbose = FALSE)
  segs <- m$validation$segments
  Y <- m$dummy_y
  expect_equal(length(segs), 10)
  press <- manual_press_cv_leakfree(x, Y, segs, 2)
  expect_lt(max(abs(press - m$validation$PRESS)), 1e-8)
})

test_that("T2 rbioReg_plsr CV validation PRESS equals manual per-segment train-only z-score", {
  set.seed(42)
  n <- 100; p <- 5
  x <- matrix(rnorm(n * p), ncol = p)
  y <- 1.5 * x[, 1] - 2 * x[, 2] + rnorm(n, sd = 0.5)
  m <- rbioReg_plsr(x, y, ncomp = 2, validation = "CV", segments = 10,
                    method = "oscorespls", verbose = FALSE)
  segs <- m$validation$segments
  Y <- matrix(m$inputY, ncol = 1)
  expect_equal(length(segs), 10)
  press <- manual_press_cv_leakfree(x, Y, segs, 2)
  expect_lt(max(abs(press - m$validation$PRESS)), 1e-8)
})

test_that("T3 full-model artifact unchanged vs legacy whole-dataset z-score path (classification)", {
  set.seed(42)
  n <- 100; p <- 5
  x <- matrix(rnorm(n * p), ncol = p)
  x[, 1] <- x[, 1] + ifelse(1:n <= n / 2, 1, -1)
  y <- factor(rep(c("a", "b"), each = n / 2))

  # new path: validation = "none" isolates the full fit
  m_new <- rbioClass_plsda(x, y, ncomp = 1, validation = "none",
                           method = "oscorespls", verbose = FALSE)

  # legacy path: pre-z-scored X, plsr with scale = FALSE, center = FALSE
  Y <- RBioFS::dummy(y)
  dfm <- data.frame(n = paste("row", 1:nrow(Y), sep = ""))
  dfm$Y <- Y
  dfm$X <- scale(x)
  m_legacy <- pls::plsr(Y ~ X, data = dfm, ncomp = 1, method = "oscorespls",
                        scale = FALSE, center = FALSE, validation = "none",
                        maxit = 10000)

  expect_lt(max(abs(m_new$coefficients - m_legacy$coefficients)), 1e-10)

  # predictions: transform newdata with the TRAINING-fit statistics (as
  # rbioClass_plsda_roc_auc does via object$centerX; base scale(newx) would
  # re-standardize by the new batch's own stats and is NOT comparable).
  # The legacy path stores Ymeans = 0 (center = FALSE) and its predictions
  # carry no intercept; the fixed path stores the one-hot column means and
  # adds them as the intercept. The two prediction paths therefore differ by
  # EXACTLY Ymeans (constant per response column: rankings, AUC and all
  # threshold-free artifacts are unchanged; absolute predictions are
  # calibrated to the [0, 1] target scale by the fix).
  set.seed(7)
  newx <- matrix(rnorm(10 * p), ncol = p)
  add_ymean <- function(M, ymeans) {
    M + matrix(rep(ymeans, each = nrow(M)), nrow = nrow(M), ncol = length(ymeans))
  }
  Z <- sweep(sweep(newx, 2, m_new$centerX$meanX, "-"), 2,
             m_new$centerX$columnSD, "/")
  pred_new <- add_ymean(Z %*% m_new$coefficients[, , 1], m_new$Ymeans)
  pred_legacy <- Z %*% m_legacy$coefficients[, , 1]
  expect_lt(max(abs(sweep(pred_new, 2, m_new$Ymeans) - pred_legacy)), 1e-10)
  # the fixed-path predictions are the calibrated ones: they reproduce the
  # object's own fitted values on the training rows
  Ztr <- sweep(sweep(x, 2, m_new$centerX$meanX, "-"), 2,
               m_new$centerX$columnSD, "/")
  pred_train <- add_ymean(Ztr %*% m_new$coefficients[, , 1], m_new$Ymeans)
  expect_lt(max(abs(pred_train - m_new$fitted.values[, , 1])), 1e-10)
})

test_that("T4 permutation refit protocol reproduces the original full fit (classification)", {
  set.seed(42)
  n <- 100; p <- 5
  x <- matrix(rnorm(n * p), ncol = p)
  x[, 1] <- x[, 1] + ifelse(1:n <= n / 2, 1, -1)
  y <- factor(rep(c("a", "b"), each = n / 2))
  m <- rbioClass_plsda(x, y, ncomp = 2, validation = "CV", segments = 10,
                       method = "oscorespls", verbose = FALSE)

  # must not error (broken object$out_model$validation_segments_type reference
  # fixed). Run in a temp dir: the perm function writes intermediate CSVs to
  # the working directory.
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  expect_no_error(rbioClass_plsda_perm(object = m, nperm = 2,
                                        parallelComputing = FALSE,
                                        perm.plot = FALSE, verbose = FALSE))

  # each perm refit now runs on raw inputX with the same whole-dataset
  # transform and the same per-segment CV protocol; the full fit of that
  # refit must equal the original model's fit exactly
  pm <- rbioClass_plsda(x = m$inputX, y = m$inputY, ncomp = m$ncomp,
                        method = m$method, scale = m$centerX$scale,
                        validation = m$validation_method,
                        segments = length(m$validation$segments),
                        verbose = FALSE)
  expect_lt(max(abs(pm$coefficients - m$coefficients)), 1e-10)
})

test_that("T5 segments.type is honored by the validation CV (segment.type plumbing fix)", {
  set.seed(43)
  n <- 30; p <- 4; k <- 5
  x <- matrix(rnorm(n * p), ncol = p)
  y <- factor(rep(c("a", "b"), each = n / 2))
  for (st in c("interleaved", "consecutive")) {
    m <- rbioClass_plsda(x, y, ncomp = 1, validation = "CV", segments = k,
                         segments.type = st, method = "oscorespls",
                         verbose = FALSE)
    expect_equal(unlist(m$validation$segments),
                 unlist(pls:::cvsegments(n, k, type = st)))
  }
})

test_that("T6 LOO validation PRESS equals manual leave-one-out train-only z-score", {
  set.seed(44)
  n <- 30; p <- 4
  x <- matrix(rnorm(n * p), ncol = p)
  x[, 1] <- x[, 1] + ifelse(1:n <= n / 2, 1, -1)
  y <- factor(rep(c("a", "b"), each = n / 2))
  ncomp <- 2
  m <- rbioClass_plsda(x, y, ncomp = ncomp, validation = "LOO",
                       method = "oscorespls", verbose = FALSE)
  Y <- m$dummy_y
  press <- matrix(0, nrow = ncol(Y), ncol = ncomp)
  for (i in 1:n) {
    tr <- setdiff(1:n, i)
    mu_tr <- colMeans(x[tr, , drop = FALSE])
    sd_tr <- apply(x[tr, , drop = FALSE], 2, sd)
    Ztr <- sweep(sweep(x[tr, , drop = FALSE], 2, mu_tr, "-"), 2, sd_tr, "/")
    Zte <- (x[i, ] - mu_tr) / sd_tr
    fit <- pls:::oscorespls.fit(Ztr, Y[tr, , drop = FALSE], ncomp, stripped = TRUE, maxit = 10000)
    for (a in seq_len(ncomp)) for (j in seq_len(ncol(Y))) {
      predj <- Zte %*% fit$coefficients[, j, a] + fit$Ymeans[j]
      press[j, a] <- press[j, a] + (predj - Y[i, j])^2
    }
  }
  expect_lt(max(abs(press - m$validation$PRESS)), 1e-8)
})