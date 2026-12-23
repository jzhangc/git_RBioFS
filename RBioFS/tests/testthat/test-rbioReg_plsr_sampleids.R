# Tests for the 2026-12-22 group-aware validation CV support in
# rbioReg_plsr() (RBioFS nightly; plan: docs/sessions/
# session-20261222-plsda-plsr-sampleids-group-cv-plan.md).
#
# Regression twin of test-rbioClass_plsda_sampleids.R. Regression-specific
# differences from the classification gates:
# - segment assignment uses .assign_group_folds_simple (greedy mean
#   balancing, deterministic up to tie order);
# - NO same-ID-different-label stop (within-subject y variation is
#   legitimate for a continuous response);
# - empty validation segments (unique IDs < segments) are TOLERATED by
#   pls:::mvrCv for the single response column (unlike the multi-column
#   dummy Y of classification, where they crash -- see the plan-gap note
#   in test-rbioClass_plsda_sampleids.R G6c), so the warning case
#   completes here.
#
# rbioReg_plsr() writes no artifacts to the CWD, so no withr::local_dir
# guard is needed in this batch.

make_plsr_grp_fixture <- function() {
  # 12 subjects x 4 rows = 48 rows; y carries a strong subject effect
  # (within-subject correlation) + noise; 30 features.
  set.seed(20261223)
  n_subj <- 12L; per <- 4L; n <- n_subj * per; p <- 30L
  subj <- rep(seq_len(n_subj), each = per)
  ids <- paste0("s", subj)
  y <- 2.0 * subj + rnorm(n, sd = 0.5)
  x <- matrix(rnorm(n * p), ncol = p,
              dimnames = list(NULL, paste0("f", seq_len(p))))
  x[, 1] <- x[, 1] + 0.8 * y                        # informative feature
  list(x = x, y = y, ids = ids, n = n)
}

# Manual per-segment CV PRESS reference mirroring pls:::mvrCvSeg (same as
# the classification file / test-rbioClass_plsda_leakfree_cv.R).
manual_press_group_ref <- function(x, Y, segs, ncomp) {
  n <- nrow(x)
  press <- matrix(0, nrow = ncol(Y), ncol = ncomp)
  for (s in seq_along(segs)) {
    te <- segs[[s]]
    tr <- setdiff(seq_len(n), te)
    mu_tr <- colMeans(x[tr, , drop = FALSE])
    sd_tr <- apply(x[tr, , drop = FALSE], 2, sd)
    Ztr <- sweep(sweep(x[tr, , drop = FALSE], 2, mu_tr, "-"), 2, sd_tr, "/")
    Zte <- sweep(sweep(x[te, , drop = FALSE], 2, mu_tr, "-"), 2, sd_tr, "/")
    fit <- pls:::oscorespls.fit(Ztr, Y[tr, , drop = FALSE], ncomp,
                                stripped = TRUE, maxit = 10000)
    for (a in seq_len(ncomp)) for (j in seq_len(ncol(Y))) {
      predj <- Zte %*% fit$coefficients[, j, a] + fit$Ymeans[j]
      press[j, a] <- press[j, a] + sum((predj - Y[te, j])^2)
    }
  }
  press
}

test_that("R1 row-level no-op: sampleIds = NULL path unchanged and self-consistent", {
  fx <- make_plsr_grp_fixture()
  set.seed(11)
  m1 <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                     verbose = FALSE)
  set.seed(11)
  m2 <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                     verbose = FALSE)
  expect_identical(m1$validation$PRESS, m2$validation$PRESS)
  expect_identical(m1$validation$pred, m2$validation$pred)
  expect_identical(m1$validation$segments, m2$validation$segments)
  expect_null(m1$sampleIds)
  expect_identical(m1$validation_grouped, FALSE)
})

test_that("R2 structure: group-path validation object mirrors the row-level one", {
  fx <- make_plsr_grp_fixture()
  k <- 5L
  set.seed(11)
  m_row <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV",
                        segments = k, verbose = FALSE)
  set.seed(11)
  m_grp <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV",
                        segments = k, sampleIds = fx$ids, verbose = FALSE)
  expect_identical(names(m_grp$validation), names(m_row$validation))
  expect_identical(dim(m_grp$validation$pred), dim(m_row$validation$pred))
  expect_identical(dim(m_grp$validation$PRESS), dim(m_row$validation$PRESS))
  expect_identical(dim(m_grp$validation$adj), dim(m_row$validation$adj))
  expect_length(m_grp$validation$segments, k)
  expect_equal(attr(m_grp$validation$segments, "type"), "user supplied")
  part <- sort(unlist(m_grp$validation$segments))
  expect_identical(part, seq_len(fx$n))
  expect_identical(as.character(m_grp$sampleIds), as.character(fx$ids))
  expect_identical(m_grp$validation_grouped, TRUE)
  expect_equal(dim(pls::RMSEP(m_grp)$val), dim(pls::RMSEP(m_row)$val))
})

test_that("R3 no subject leakage across validation segments (non-vacuous fixture)", {
  fx <- make_plsr_grp_fixture()
  expect_true(length(unique(fx$ids)) < fx$n)
  expect_true(length(unique(fx$ids)) > 1L)
  set.seed(11)
  m_grp <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV",
                        segments = 5, sampleIds = fx$ids, verbose = FALSE)
  segs <- m_grp$validation$segments
  for (s in seq_along(segs)) {
    va_rows <- segs[[s]]
    tr_rows <- setdiff(seq_len(fx$n), va_rows)
    expect_length(intersect(fx$ids[va_rows], fx$ids[tr_rows]), 0L)
  }
})

test_that("R4 numeric reference: group-path PRESS equals the manual mvrCvSeg mirror", {
  fx <- make_plsr_grp_fixture()
  set.seed(11)
  m_grp <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV",
                        segments = 5, sampleIds = fx$ids,
                        method = "oscorespls", verbose = FALSE)
  segs <- m_grp$validation$segments
  Y <- matrix(fx$y, ncol = 1)
  press_ref <- manual_press_group_ref(fx$x, Y, segs, 2)
  expect_lt(max(abs(press_ref - m_grp$validation$PRESS)), 1e-10)
})

test_that("R5 discriminability: group-aware validation differs from row-level", {
  fx <- make_plsr_grp_fixture()
  # the subject effect lives in y itself: row-level CV lets the held-out
  # subject's signal leak through its other rows' y values
  set.seed(11)
  m_row <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV",
                        segments = 5, verbose = FALSE)
  set.seed(11)
  m_grp <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV",
                        segments = 5, sampleIds = fx$ids, verbose = FALSE)
  press_diff <- max(abs(m_grp$validation$PRESS - m_row$validation$PRESS))
  expect_gt(press_diff, 1e-6)
  rmsep_row <- pls::RMSEP(m_row)$val[, 1, 2]
  rmsep_grp <- pls::RMSEP(m_grp)$val[, 1, 2]
  expect_gt(max(abs(rmsep_grp - rmsep_row)), 1e-6)
})

test_that("R6a contract: length-mismatch and bad-type stops (no label-conflict stop for regression)", {
  fx <- make_plsr_grp_fixture()
  expect_error(
    rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                 sampleIds = fx$ids[-1], verbose = FALSE),
    regexp = "sampleIds must have the same length as the number of rows in x\\."
  )
  expect_error(
    rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                 sampleIds = as.list(fx$ids), verbose = FALSE),
    regexp = "sampleIds must be a character, factor, or numeric vector\\."
  )
  # NA IDs fail fast (post-review fix W1): without the guard the regression
  # group-mean lookup fails with a cryptic subscript error
  bad_ids <- fx$ids
  bad_ids[3] <- NA
  expect_error(
    rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                 sampleIds = bad_ids, verbose = FALSE),
    regexp = "sampleIds must not contain NA values\\."
  )
  # regression-specific: within-subject y variation is legitimate -- the
  # classification same-ID-different-label stop must NOT fire (the fixture
  # y already varies within subject; this asserts the run completes)
  m <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    sampleIds = fx$ids, verbose = FALSE)
  expect_identical(m$validation_grouped, TRUE)
})

test_that("R6b contract: unique IDs < segments warning fires AND the run completes (regression tolerates empty segments)", {
  # 3 subjects, segments = 5 -> two empty segments. pls:::mvrCvSeg tolerates
  # empty segments for the single response column (PRESS contribution 0);
  # the classification path cannot (see test-rbioClass_plsda_sampleids.R
  # G6c plan-gap note).
  set.seed(31)
  n <- 12L
  x <- matrix(rnorm(n * 6), ncol = 6)
  x[, 1] <- x[, 1] + rnorm(n)
  y <- 1.5 * rep(c(1, 2, 3), each = 4L) + rnorm(n, sd = 0.3)
  ids3 <- c(rep("s1", 3L), rep("s2", 3L), rep("s3", 6L))
  expect_warning(
    m <- rbioReg_plsr(x, y, ncomp = 2, validation = "CV", segments = 5,
                      sampleIds = ids3, verbose = FALSE),
    regexp = "Number of unique sample IDs \\(3\\) is less than segments \\(5\\)\\. Some validation segments will be empty\\."
  )
  expect_identical(m$validation_grouped, TRUE)
  expect_length(m$validation$segments, 5L)
  # empty segments exist in the stored list (they contribute zero PRESS)
  seg_lens <- vapply(m$validation$segments, length, integer(1))
  expect_true(any(seg_lens == 0L))
})

test_that("R6c contract: LOO + sampleIds stops pointing to validation = \"CV\" (D-loo)", {
  fx <- make_plsr_grp_fixture()
  expect_error(
    rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "LOO",
                 sampleIds = fx$ids, verbose = FALSE),
    regexp = "validation = \"LOO\""
  )
  expect_error(
    rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "LOO",
                 sampleIds = fx$ids, verbose = FALSE),
    regexp = "validation = \"CV\""
  )
})

test_that("R6d contract: minmax precedence over the group path", {
  fx <- make_plsr_grp_fixture()
  expect_error(
    rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                 minmax = TRUE, sampleIds = fx$ids, verbose = FALSE),
    regexp = "minmax = TRUE is only supported"
  )
})

test_that("R6e contract: all-unique IDs are a row-level no-op (D-P3 analogy)", {
  fx <- make_plsr_grp_fixture()
  uniq_ids <- paste0("u", seq_len(fx$n))
  set.seed(11)
  m_null <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV",
                         segments = 5, verbose = FALSE)
  set.seed(11)
  m_uniq <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV",
                         segments = 5, sampleIds = uniq_ids, verbose = FALSE)
  expect_identical(m_uniq$validation_grouped, FALSE)
  expect_identical(as.character(m_uniq$sampleIds), uniq_ids)
  expect_identical(m_uniq$validation$PRESS, m_null$validation$PRESS)
  expect_identical(m_uniq$validation$pred, m_null$validation$pred)
})

test_that("R6f contract: validation = \"none\" + IDs stores the IDs without engaging the group path", {
  # review follow-up S1: the group path (warning + message + assignment) is
  # restricted to validation = "CV"; with "none" the IDs are stored for the
  # object record only (validation_grouped = FALSE, no validation object)
  fx <- make_plsr_grp_fixture()
  out <- capture.output(
    m <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "none",
                      sampleIds = fx$ids, verbose = TRUE)
  )
  expect_identical(m$validation_grouped, FALSE)
  expect_identical(as.character(m$sampleIds), as.character(fx$ids))
  expect_null(m$validation)
  expect_false(any(grepl("Group-aware fold assignment", out, fixed = TRUE)))
})

test_that("R7 reproducibility: deterministic greedy assignment -> identical segments and PRESS across calls", {
  fx <- make_plsr_grp_fixture()
  # the regression group assignment is deterministic (.assign_group_folds_simple
  # greedy mean balancing); two calls WITHOUT re-seeding must agree
  g1 <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                     sampleIds = fx$ids, verbose = FALSE)
  g2 <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                     sampleIds = fx$ids, verbose = FALSE)
  expect_identical(g1$validation$segments, g2$validation$segments)
  expect_identical(g1$validation$PRESS, g2$validation$PRESS)
  # and with the same seed
  set.seed(77)
  g3 <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                     sampleIds = fx$ids, verbose = FALSE)
  set.seed(77)
  g4 <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                     sampleIds = fx$ids, verbose = FALSE)
  expect_identical(g3$validation$segments, g4$validation$segments)
  expect_identical(g3$validation$PRESS, g4$validation$PRESS)
})

test_that("R7b verbose message: group-aware fold assignment announced", {
  fx <- make_plsr_grp_fixture()
  out <- capture.output(
    rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                 sampleIds = fx$ids, verbose = TRUE)
  )
  expect_true(any(grepl("Group-aware fold assignment: ON", out, fixed = TRUE)))
})

test_that("R8 group-mean pairing: greedy balancing uses each group's OWN mean regardless of ID order", {
  # 3 subjects appearing in the NON-alphabetical first-appearance order
  # s3, s1, s2 with exact group means s3 = 9, s1 = 1, s2 = 5 (string-sorted
  # level order s1 < s2 < s3 differs from the first-appearance order).
  # .assign_group_folds_simple pairs groups[j] with group_mean_y[j]
  # POSITIONALLY; if the means were taken in split()'s sorted-level order
  # (the pre-fix .assign_group_segments behavior), the wrong subjects get
  # balanced. Correct greedy assignment with k = 2: s3 (9) -> fold 1;
  # s2 (5) -> fold 2; s1 (1) -> fold 2  =>  segment 1 = the s3 rows only.
  ids <- c("s3", "s1", "s2", "s3", "s1", "s2", "s3", "s1", "s2")
  y <- c(9, 1, 5, 9, 1, 5, 9, 1, 5)
  segs <- RBioFS:::.assign_group_segments(ids, y, k = 2,
                                          model_type = "regression")
  expect_identical(segs[[1]], c(1L, 4L, 7L))               # rows of s3
  expect_identical(segs[[2]], c(2L, 3L, 5L, 6L, 8L, 9L))   # rows of s1 + s2
  # non-vacuity: the pre-fix (mispaired) assignment puts the s2 rows in
  # segment 1 instead (s2 <-> the largest mean 9 positionally)
  expect_false(identical(segs[[1]], c(3L, 6L, 9L)))
})

# ---------------------------------------------------------------- perm ----
# RP gates (plan section 6): group-aware permutation wiring of
# rbioReg_plsr_perm() (row-level by_y with forwarded IDs; regression mirrors
# P1/P2/P4/P5 of the classification file). Perm runs write CSVs to the CWD,
# so they run under withr::local_dir(withr::local_tempdir()) with
# parallelComputing = FALSE, small nperm, perm.plot = FALSE, verbose = FALSE.
# Refit-call capture copies the P5 pattern of test-perm_legacy_object_guard.R
# (capture env in .GlobalEnv under temp names).

with_plsr_refit_capture <- function(expr) {
  assign(".plsr_cap", list(), envir = globalenv())
  trace("rbioReg_plsr",
        tracer = quote(.GlobalEnv$.plsr_cap <- c(.GlobalEnv$.plsr_cap, list(list(
          y = if (missing(y)) NULL else y,
          x = if (missing(x)) NULL else x,
          sampleIds = if (missing(sampleIds)) NULL else sampleIds)))),
        where = asNamespace("RBioFS"))
  on.exit({
    invisible(untrace("rbioReg_plsr", where = asNamespace("RBioFS")))
    rm(".plsr_cap", envir = globalenv())
  }, add = TRUE)
  force(expr)
  get(".plsr_cap", envir = globalenv())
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

test_that("RP1 perm with repeated stored IDs: refits receive the IDs; by_y stays row-level", {
  withr::local_dir(withr::local_tempdir())
  fx <- make_plsr_grp_fixture()
  m <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    sampleIds = fx$ids, verbose = FALSE)
  expect_identical(m$validation_grouped, TRUE)
  caps <- with_plsr_refit_capture(
    rbioReg_plsr_perm(object = m, nperm = 2,
                      parallelComputing = FALSE, perm.plot = FALSE,
                      verbose = FALSE)
  )
  expect_length(caps, 2)
  for (cap in caps) {
    expect_equal(as.character(cap$sampleIds), as.character(fx$ids))
    # row-level permutation: numeric y values permuted across rows
    expect_equal(sort(as.numeric(cap$y)), sort(fx$y))
  }
  # row-level (not subject-level): at least one refit must give the two rows
  # of some subject different y values
  uid <- unique(fx$ids)
  row_level <- any(vapply(caps, function(cap) {
    any(vapply(uid, function(id)
      length(unique(as.numeric(cap$y[fx$ids == id]))) > 1L, logical(1)))
  }, logical(1)))
  expect_true(row_level)
})

test_that("RP2 perm with all-unique stored IDs: refits carry sampleIds = NULL (D-P3)", {
  withr::local_dir(withr::local_tempdir())
  fx <- make_plsr_grp_fixture()
  uniq_ids <- paste0("u", seq_len(fx$n))
  m <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    sampleIds = uniq_ids, verbose = FALSE)
  expect_identical(m$validation_grouped, FALSE)
  caps <- with_plsr_refit_capture(
    rbioReg_plsr_perm(object = m, nperm = 1,
                      parallelComputing = FALSE, perm.plot = FALSE,
                      verbose = FALSE)
  )
  expect_length(caps, 1)
  expect_null(caps[[1]]$sampleIds)   # no forwarding: byte-identical to pre-change
})

test_that("RP4 perm on an object without the post-fix fields: D-legacy warning fires, results still produced", {
  withr::local_dir(withr::local_tempdir())
  fx <- make_plsr_grp_fixture()
  m <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    sampleIds = fx$ids, verbose = FALSE)
  # simulate a pre-feature saved object: strip both post-fix fields
  m_legacy <- m
  m_legacy$sampleIds <- NULL
  m_legacy$validation_grouped <- NULL

  warns <- collect_warnings(
    rbioReg_plsr_perm(object = m_legacy, nperm = 1,
                      parallelComputing = FALSE, perm.plot = FALSE,
                      verbose = FALSE)
  )
  expect_true(any(grepl("predates the group-aware validation CV feature", warns, fixed = TRUE)))
  res <- get("m_legacy_perm", envir = globalenv())
  expect_s3_class(res, "rbiomvr_perm")
  expect_equal(res$nperm, 1)
  # and the refits stay row-level (no IDs resolvable); warning collected so
  # the suite warning count does not drift
  caps <- with_plsr_refit_capture(
    collect_warnings(
      rbioReg_plsr_perm(object = m_legacy, nperm = 1,
                        parallelComputing = FALSE, perm.plot = FALSE,
                        verbose = FALSE)
    )
  )
  expect_null(caps[[1]]$sampleIds)
  # suite hygiene (review follow-up S4): the perm result is exported to
  # .GlobalEnv; do not leak it into subsequent tests
  rm("m_legacy_perm", envir = globalenv())
})

test_that("RP5 perm explicit sampleIds override + wrong-length stop", {
  withr::local_dir(withr::local_tempdir())
  fx <- make_plsr_grp_fixture()
  m <- rbioReg_plsr(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    sampleIds = fx$ids, verbose = FALSE)
  m_legacy <- m
  m_legacy$sampleIds <- NULL
  m_legacy$validation_grouped <- NULL
  caps <- with_plsr_refit_capture(
    rbioReg_plsr_perm(object = m_legacy, nperm = 1,
                      sampleIds = fx$ids,
                      parallelComputing = FALSE, perm.plot = FALSE,
                      verbose = FALSE)
  )
  expect_length(caps, 1)
  expect_equal(as.character(caps[[1]]$sampleIds), as.character(fx$ids))
  expect_error(
    rbioReg_plsr_perm(object = m_legacy, nperm = 1,
                      sampleIds = fx$ids[1:8],
                      parallelComputing = FALSE, perm.plot = FALSE,
                      verbose = FALSE),
    regexp = "same length"
  )
  # suite hygiene (review follow-up S4): clean the .GlobalEnv export
  rm("m_legacy_perm", envir = globalenv())
})
