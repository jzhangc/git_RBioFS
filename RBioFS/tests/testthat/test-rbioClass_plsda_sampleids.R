# Tests for the 2026-12-22 group-aware validation CV support in
# rbioClass_plsda() (RBioFS nightly; plan: docs/sessions/
# session-20261222-plsda-plsr-sampleids-group-cv-plan.md).
#
# Feature summary:
# - New `sampleIds` formal (after `...`, before `verbose`; name-only, so zero
#   positional-argument breakage). With repeated IDs and validation = "CV",
#   the validation segments are computed group-aware (.assign_group_segments:
#   .assign_group_folds_stratified for classification) and handed to pls::plsr
#   as a list of validation-row index vectors (pls:::mvrCv takes list segments
#   as-is, attr type = "user supplied"). The row-level (sampleIds = NULL)
#   path is untouched (G1 no-op gate).
# - New object fields: $sampleIds (coerced character vector or NULL) and
#   $validation_grouped (logical).
# - D-loo: validation = "LOO" + supplied sampleIds stops (pls hardcodes
#   row-level jackknife segments; message points to validation = "CV").
#
# Gates implemented here (plan section 6): G1 row-level no-op, G2 object
# structure, G3 no subject leakage, G4 numeric PRESS/pred reference against a
# manual mvrCvSeg-mirroring computation, G5 discriminability (group vs
# row-level RMSEP differ on a correlated-repeated-subject fixture), G6
# contract (length/type/label-conflict stops, unique-IDs < segments warning,
# LOO stop, minmax precedence, all-unique no-op), G7 reproducibility.
#
# Suite hygiene: rbioClass_plsda() writes no artifacts to the CWD (unlike the
# perm functions), so no withr::local_dir guard is needed in this batch.

make_plsda_grp_fixture <- function() {
  # 12 subjects x 4 rows = 48 rows, 2 classes, 30 features; strong
  # within-subject correlation via a subject fingerprint on f2 (class signal
  # on f1). Repeated IDs throughout (G3 non-vacuity depends on it).
  set.seed(20261222)
  n_subj <- 12L; per <- 4L; n <- n_subj * per; p <- 30L
  subj <- rep(seq_len(n_subj), each = per)
  ids <- paste0("s", subj)
  lab_of_subj <- ifelse(seq_len(n_subj) <= 6L, "a", "b")  # by SUBJECT number
  y <- factor(lab_of_subj[subj], levels = c("a", "b"))
  x <- matrix(rnorm(n * p), ncol = p,
              dimnames = list(NULL, paste0("f", seq_len(p))))
  x[, 1] <- x[, 1] + ifelse(y == "a", 1.2, -1.2)  # class signal
  x[, 2] <- x[, 2] + 2.5 * subj                    # subject fingerprint
  list(x = x, y = y, ids = ids, n = n)
}

# Manual per-segment CV PRESS reference mirroring pls:::mvrCvSeg (same
# pattern as manual_press_cv_leakfree in test-rbioClass_plsda_leakfree_cv.R):
# per segment, z-score the training rows (sweep, never recycling), fit with
# the object's PLS method, predict the held-out rows with the same
# parameters, accumulate squared errors. X input is the RAW x (the
# whole-dataset centering rbioClass_plsda applies folds into the per-segment
# train-mean subtraction, so a full per-segment z-score of raw x matches).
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

test_that("G1 row-level no-op: sampleIds = NULL path unchanged and self-consistent", {
  fx <- make_plsda_grp_fixture()
  # two NULL-supplying calls under the same seed: identical validation output
  set.seed(11)
  m1 <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                        verbose = FALSE)
  set.seed(11)
  m2 <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                        verbose = FALSE)
  expect_identical(m1$validation$PRESS, m2$validation$PRESS)
  expect_identical(m1$validation$pred, m2$validation$pred)
  expect_identical(m1$validation$segments, m2$validation$segments)
  # no group fields engaged on the row-level path
  expect_null(m1$sampleIds)
  expect_identical(m1$validation_grouped, FALSE)
})

test_that("G2 structure: group-path validation object mirrors the row-level one", {
  fx <- make_plsda_grp_fixture()
  k <- 5L
  set.seed(11)
  m_row <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV",
                           segments = k, verbose = FALSE)
  set.seed(11)
  m_grp <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV",
                           segments = k, sampleIds = fx$ids, verbose = FALSE)
  # identical validation list shape (names) as the row-level object
  expect_identical(names(m_grp$validation), names(m_row$validation))
  expect_identical(dim(m_grp$validation$pred), dim(m_row$validation$pred))
  expect_identical(dim(m_grp$validation$PRESS), dim(m_row$validation$PRESS))
  expect_identical(dim(m_grp$validation$adj), dim(m_row$validation$adj))
  # user-supplied segment list taken as-is by mvrCv
  expect_length(m_grp$validation$segments, k)
  expect_equal(attr(m_grp$validation$segments, "type"), "user supplied")
  # full partition of the 48 rows, no row lost or duplicated
  part <- sort(unlist(m_grp$validation$segments))
  expect_identical(part, seq_len(fx$n))
  # new object fields
  expect_identical(as.character(m_grp$sampleIds), as.character(fx$ids))
  expect_identical(m_grp$validation_grouped, TRUE)
  # RMSEP consumes the group object without change
  expect_equal(dim(pls::RMSEP(m_grp)$val), dim(pls::RMSEP(m_row)$val))
})

test_that("G3 no subject leakage across validation segments (non-vacuous fixture)", {
  fx <- make_plsda_grp_fixture()
  # non-vacuity: the fixture really has repeated IDs
  expect_true(length(unique(fx$ids)) < fx$n)
  expect_true(length(unique(fx$ids)) > 1L)
  set.seed(11)
  m_grp <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV",
                           segments = 5, sampleIds = fx$ids, verbose = FALSE)
  segs <- m_grp$validation$segments
  for (s in seq_along(segs)) {
    va_rows <- segs[[s]]
    tr_rows <- setdiff(seq_len(fx$n), va_rows)
    ids_va <- fx$ids[va_rows]
    ids_tr <- fx$ids[tr_rows]
    # no subject appears in both a segment's validation rows and its
    # training rows
    expect_length(intersect(ids_va, ids_tr), 0L)
  }
})

test_that("G4 numeric reference: group-path PRESS/pred equal the manual mvrCvSeg mirror", {
  fx <- make_plsda_grp_fixture()
  set.seed(11)
  m_grp <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV",
                           segments = 5, sampleIds = fx$ids,
                           method = "oscorespls", verbose = FALSE)
  segs <- m_grp$validation$segments
  Y <- m_grp$dummy_y
  press_ref <- manual_press_group_ref(fx$x, Y, segs, 2)
  expect_lt(max(abs(press_ref - m_grp$validation$PRESS)), 1e-10)
  # spot-checked pred slice: segment 1's held-out rows
  te <- segs[[1]]
  mu_tr <- colMeans(fx$x[setdiff(seq_len(fx$n), te), , drop = FALSE])
  sd_tr <- apply(fx$x[setdiff(seq_len(fx$n), te), , drop = FALSE], 2, sd)
  Ztr <- sweep(sweep(fx$x[setdiff(seq_len(fx$n), te), , drop = FALSE],
                     2, mu_tr, "-"), 2, sd_tr, "/")
  Zte <- sweep(sweep(fx$x[te, , drop = FALSE], 2, mu_tr, "-"), 2, sd_tr, "/")
  fit <- pls:::oscorespls.fit(Ztr, Y[setdiff(seq_len(fx$n), te), , drop = FALSE],
                              2, stripped = TRUE, maxit = 10000)
  pred1 <- Zte %*% fit$coefficients[, , 1] + matrix(fit$Ymeans,
                                                    nrow = length(te), ncol = ncol(Y), byrow = TRUE)
  expect_lt(max(abs(pred1 - m_grp$validation$pred[te, , 1])), 1e-10)
})

test_that("G5 discriminability: group-aware validation differs from row-level on the correlated fixture", {
  fx <- make_plsda_grp_fixture()
  # row-level CV lets the subject fingerprint (f2) leak: the training rows
  # of a held-out segment still carry 3/4 of that subject's fingerprint, so
  # the row-level CV estimate is optimistic. The group-aware hold-out removes
  # the whole subject. The two PRESS matrices must therefore differ by more
  # than floating-point noise (direction-agnostic: the difference is real).
  set.seed(11)
  m_row <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV",
                           segments = 5, verbose = FALSE)
  set.seed(11)
  m_grp <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV",
                           segments = 5, sampleIds = fx$ids, verbose = FALSE)
  press_diff <- max(abs(m_grp$validation$PRESS - m_row$validation$PRESS))
  expect_gt(press_diff, 1e-6)
  rmsep_row <- pls::RMSEP(m_row)$val[, 1, 2]
  rmsep_grp <- pls::RMSEP(m_grp)$val[, 1, 2]
  expect_gt(max(abs(rmsep_grp - rmsep_row)), 1e-6)
})

test_that("G6a contract: length-mismatch and bad-type stops", {
  fx <- make_plsda_grp_fixture()
  expect_error(
    rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    sampleIds = fx$ids[-1], verbose = FALSE),
    regexp = "sampleIds must have the same length as the number of rows in x\\."
  )
  expect_error(
    rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    sampleIds = as.list(fx$ids), verbose = FALSE),
    regexp = "sampleIds must be a character, factor, or numeric vector\\."
  )
  # NA IDs fail fast (post-review fix W1): without the guard, NA-ID rows
  # would be silently dropped from every validation segment by which()
  bad_ids <- fx$ids
  bad_ids[3] <- NA
  expect_error(
    rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    sampleIds = bad_ids, verbose = FALSE),
    regexp = "sampleIds must not contain NA values\\."
  )
})

test_that("G6b contract: same-ID-different-label stop (v3 wording verbatim)", {
  fx <- make_plsda_grp_fixture()
  bad_ids <- fx$ids
  bad_ids[1] <- "s7"  # row 1 (class a) now shares ID s7 with class-b rows
  expect_error(
    rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    sampleIds = bad_ids, verbose = FALSE),
    regexp = "Samples with the same sample ID have different class labels"
  )
  expect_error(
    rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    sampleIds = bad_ids, verbose = FALSE),
    regexp = "must have the same class label for proper cross-validation"
  )
})

test_that("G6c contract: unique IDs < segments warning fires; empty segments cannot be fitted (classification)", {
  # 3 subjects (s1, s2 = class a; s3 = class b) x rows = 12 rows,
  # segments = 5 -> two empty segments.
  #
  # PLAN-GAP EVIDENCE (2026-12-22, recorded in the implementation session
  # summary): the plan adapted the v3 warning ("Some validation segments
  # will be empty") assuming the run continues with empty segments, but
  # pls:::mvrCvSeg builds a segment's training set as X[-seg, ], which is
  # ZERO rows for an empty seg (in R, -integer(0) == integer(0)); the
  # degenerate fitFunc call then errors for the multi-column dummy Y of
  # classification ("infinite or missing values in 'x'" from eigen). The
  # plan's section-1.1 live probe never exercised empty segments. The
  # warning is kept exactly as planned (no improvised stop); the actual
  # contract is: warning fires, then the run errors inside pls. Regression
  # (single response column) tolerates empty segments -- gated in
  # test-rbioReg_plsr_sampleids.R.
  set.seed(31)
  n <- 12L
  x <- matrix(rnorm(n * 6), ncol = 6)
  x[, 1] <- x[, 1] + ifelse(1:n <= 6, 1, -1)
  y <- factor(rep(c("a", "b"), each = n / 2))
  ids3 <- c(rep("s1", 3L), rep("s2", 3L), rep("s3", 6L))  # 3 unique IDs < 5 segments
  warned <- FALSE
  err <- tryCatch(
    withCallingHandlers(
      rbioClass_plsda(x, y, ncomp = 2, validation = "CV", segments = 5,
                      sampleIds = ids3, verbose = FALSE),
      warning = function(w) {
        if (grepl("Number of unique sample IDs (3) is less than segments (5). Some validation segments will be empty.",
                  conditionMessage(w), fixed = TRUE))
          warned <<- TRUE
        invokeRestart("muffleWarning")
      }),
    error = function(e) e)
  expect_true(warned)
  expect_s3_class(err, "error")  # the run does NOT complete (pls limitation)
})

test_that("G6d contract: LOO + sampleIds stops pointing to validation = \"CV\" (D-loo)", {
  fx <- make_plsda_grp_fixture()
  expect_error(
    rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "LOO",
                    sampleIds = fx$ids, verbose = FALSE),
    regexp = "validation = \"LOO\""
  )
  expect_error(
    rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "LOO",
                    sampleIds = fx$ids, verbose = FALSE),
    regexp = "validation = \"CV\""
  )
})

test_that("G6e contract: minmax precedence over the group path", {
  fx <- make_plsda_grp_fixture()
  # the existing minmax stop fires before the group guards (no group warning
  # or stop intervenes)
  expect_error(
    rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    minmax = TRUE, sampleIds = fx$ids, verbose = FALSE),
    regexp = "minmax = TRUE is only supported"
  )
})

test_that("G6f contract: all-unique IDs are a row-level no-op (D-P3 analogy)", {
  fx <- make_plsda_grp_fixture()
  uniq_ids <- paste0("u", seq_len(fx$n))
  set.seed(11)
  m_null <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV",
                            segments = 5, verbose = FALSE)
  set.seed(11)
  m_uniq <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV",
                            segments = 5, sampleIds = uniq_ids, verbose = FALSE)
  expect_identical(m_uniq$validation_grouped, FALSE)
  expect_identical(as.character(m_uniq$sampleIds), uniq_ids)
  # byte-identical validation output to the NULL-supplying call
  expect_identical(m_uniq$validation$PRESS, m_null$validation$PRESS)
  expect_identical(m_uniq$validation$pred, m_null$validation$pred)
})

test_that("G6g contract: validation = \"none\" + IDs stores the IDs without engaging the group path", {
  # review follow-up S1: the group path (warning + message + assignment) is
  # restricted to validation = "CV"; with "none" the IDs are stored for the
  # object record only (validation_grouped = FALSE, no validation object)
  fx <- make_plsda_grp_fixture()
  out <- capture.output(
    m <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "none",
                         sampleIds = fx$ids, verbose = TRUE)
  )
  expect_identical(m$validation_grouped, FALSE)
  expect_identical(as.character(m$sampleIds), as.character(fx$ids))
  expect_null(m$validation)
  expect_false(any(grepl("Group-aware fold assignment", out, fixed = TRUE)))
})

test_that("G6h contract: a many-rows subject can force pls's ncomp reduction, warning passes through", {
  # plan section 7 risk row (large subjects enlarge the max validation
  # segment; mvrCv reduces ncomp to nobj - max(segment lengths) - 1).
  # Fixture: 30 rows, one 27-row subject (class a) + 3 single-row class-b
  # subjects, segments = 3 -> a segment of >= 28 rows -> validation ncomp
  # reduced below the requested 3; pls's own warning passes through.
  set.seed(7)
  n <- 30L; p <- 5L
  x <- matrix(rnorm(n * p), ncol = p)
  y <- factor(c(rep("a", 27L), rep("b", 3L)), levels = c("a", "b"))
  subj <- c(rep("big", 27L), paste0("s", 1:3))
  ws <- character()
  withCallingHandlers(
    m <- rbioClass_plsda(x, y, ncomp = 3, validation = "CV", segments = 3,
                         sampleIds = subj, method = "oscorespls", verbose = FALSE),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("ncomp' reduced", ws, fixed = TRUE)))
  expect_lt(m$validation$ncomp, 3)
  # group contract still holds under reduction: all 27 rows of the big
  # subject sit in ONE segment (so max segment >= 27, which is what forces
  # the reduction: 30 - 27 - 1 = 2 < 3, seed-independent)
  segs <- m$validation$segments
  big_seg <- which(vapply(segs, function(s) 1L %in% s, logical(1)))
  expect_length(big_seg, 1L)
  expect_true(all(1:27 %in% segs[[big_seg]]))
  expect_gte(length(segs[[big_seg]]), 27L)
})

test_that("G7 reproducibility: same seed -> identical group segments and PRESS", {
  fx <- make_plsda_grp_fixture()
  set.seed(77)
  g1 <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                        sampleIds = fx$ids, verbose = FALSE)
  set.seed(77)
  g2 <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                        sampleIds = fx$ids, verbose = FALSE)
  expect_identical(g1$validation$segments, g2$validation$segments)
  expect_identical(g1$validation$PRESS, g2$validation$PRESS)
})

test_that("G7b verbose message: group-aware fold assignment announced", {
  fx <- make_plsda_grp_fixture()
  out <- capture.output(
    rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                    sampleIds = fx$ids, verbose = TRUE)
  )
  expect_true(any(grepl("Group-aware fold assignment: ON", out, fixed = TRUE)))
})

# ---------------------------------------------------------------- perm ----
# P1-P5 (plan section 6): group-aware permutation wiring of
# rbioClass_plsda_perm(). Perm runs write <name>.perm.csv + intermediate CSVs
# to the CWD, so they run under withr::local_dir(withr::local_tempdir()) with
# parallelComputing = FALSE, small nperm, perm.plot = FALSE, verbose = FALSE
# (suite hygiene, same pattern as test-rbioClass_svm_perm_sampleids.R).
# Refit-call capture copies the P5 pattern of test-perm_legacy_object_guard.R:
# tracer bodies evaluate under namespace scoping, so the capture lives in
# .GlobalEnv under temp names.

with_plsda_refit_capture <- function(expr) {
  assign(".plsda_cap", list(), envir = globalenv())
  trace("rbioClass_plsda",
        tracer = quote(.GlobalEnv$.plsda_cap <- c(.GlobalEnv$.plsda_cap, list(list(
          y = if (missing(y)) NULL else y,
          x = if (missing(x)) NULL else x,
          sampleIds = if (missing(sampleIds)) NULL else sampleIds)))),
        where = asNamespace("RBioFS"))
  on.exit({
    invisible(untrace("rbioClass_plsda", where = asNamespace("RBioFS")))
    rm(".plsda_cap", envir = globalenv())
  }, add = TRUE)
  force(expr)
  get(".plsda_cap", envir = globalenv())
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

test_that("P1 perm with repeated stored IDs: refits receive the IDs (trace capture)", {
  withr::local_dir(withr::local_tempdir())
  fx <- make_plsda_grp_fixture()
  m <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                       sampleIds = fx$ids, verbose = FALSE)
  expect_identical(m$validation_grouped, TRUE)
  caps <- with_plsda_refit_capture(
    rbioClass_plsda_perm(object = m, perm.method = "by_y", nperm = 2,
                         parallelComputing = FALSE, perm.plot = FALSE,
                         verbose = FALSE)
  )
  expect_length(caps, 2)  # one refit per permutation
  for (cap in caps) {
    expect_equal(as.character(cap$sampleIds), as.character(fx$ids))
  }
})

test_that("P2 perm with all-unique stored IDs: refits carry sampleIds = NULL (D-P3)", {
  withr::local_dir(withr::local_tempdir())
  fx <- make_plsda_grp_fixture()
  uniq_ids <- paste0("u", seq_len(fx$n))
  m <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                       sampleIds = uniq_ids, verbose = FALSE)
  expect_identical(m$validation_grouped, FALSE)
  caps <- with_plsda_refit_capture(
    rbioClass_plsda_perm(object = m, perm.method = "by_y", nperm = 1,
                         parallelComputing = FALSE, perm.plot = FALSE,
                         verbose = FALSE)
  )
  expect_length(caps, 1)
  expect_null(caps[[1]]$sampleIds)   # no forwarding: byte-identical to pre-change
})

test_that("P3 perm by_y with repeated IDs: subject-level label permutation", {
  withr::local_dir(withr::local_tempdir())
  fx <- make_plsda_grp_fixture()
  m <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                       sampleIds = fx$ids, verbose = FALSE)
  uid <- unique(fx$ids)
  subj_lab0 <- fx$y[vapply(uid, function(id) which(fx$ids == id)[1], integer(1))]
  caps <- with_plsda_refit_capture(
    rbioClass_plsda_perm(object = m, perm.method = "by_y", nperm = 2,
                         parallelComputing = FALSE, perm.plot = FALSE,
                         verbose = FALSE)
  )
  expect_length(caps, 2)
  perm_changes <- 0L
  for (cap in caps) {
    py <- as.character(cap$y)
    # one permuted label per subject (constant within subject): the refit
    # never violates the same-ID-same-label contract
    lab_per_subj <- vapply(uid, function(id) {
      labs <- unique(py[fx$ids == id])
      expect_length(labs, 1)
      labs
    }, character(1))
    # the subject-label multiset is preserved (valid permutation);
    # unname(): lab_per_subj carries uid names, the reference does not
    expect_equal(unname(sort(lab_per_subj)), unname(sort(as.character(subj_lab0))))
    perm_changes <- perm_changes + sum(lab_per_subj != as.character(subj_lab0))
  }
  # non-vacuity: the subject permutation actually reassigns labels
  expect_true(perm_changes > 0L)
})

test_that("P3b perm by_feature_per_y keeps source row order (2026-12-18 SVM-perm fix pattern)", {
  withr::local_dir(withr::local_tempdir())
  fx <- make_plsda_grp_fixture()
  m <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                       sampleIds = fx$ids, verbose = FALSE)
  Xsrc <- m$inputX
  caps <- with_plsda_refit_capture(
    rbioClass_plsda_perm(object = m, perm.method = "by_feature_per_y", nperm = 2,
                         parallelComputing = FALSE, perm.plot = FALSE,
                         verbose = FALSE)
  )
  expect_length(caps, 2)
  row_changes <- 0L
  for (cap in caps) {
    px <- cap$x
    expect_equal(dim(px), dim(Xsrc))
    # each refit row must be a column permutation of the SAME source row
    # (pre-fix, foreach %do% rbind reordered rows into class blocks)
    row_ok <- vapply(seq_len(nrow(px)), function(i)
      isTRUE(all.equal(sort(as.numeric(px[i, ])), sort(as.numeric(Xsrc[i, ])))), logical(1))
    expect_true(all(row_ok))
    expect_equal(as.character(cap$sampleIds), as.character(fx$ids))
    # non-vacuity: at least one row must actually be reordered
    same_order <- vapply(seq_len(nrow(px)), function(i)
      isTRUE(all.equal(as.numeric(px[i, ]), as.numeric(Xsrc[i, ]))), logical(1))
    row_changes <- row_changes + sum(!same_order)
  }
  expect_true(row_changes > 0L)
})

test_that("P4 perm on an object without the post-fix fields: D-legacy warning fires, results still produced", {
  withr::local_dir(withr::local_tempdir())
  fx <- make_plsda_grp_fixture()
  m <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                       sampleIds = fx$ids, verbose = FALSE)
  # simulate a pre-feature saved object: strip both post-fix fields
  m_legacy <- m
  m_legacy$sampleIds <- NULL
  m_legacy$validation_grouped <- NULL
  expect_null(m_legacy$sampleIds)
  expect_null(m_legacy$validation_grouped)

  warns <- collect_warnings(
    rbioClass_plsda_perm(object = m_legacy, nperm = 1,
                         parallelComputing = FALSE, perm.plot = FALSE,
                         verbose = FALSE)
  )
  expect_true(any(grepl("predates the group-aware validation CV feature", warns, fixed = TRUE)))
  # results are still produced (exported to .GlobalEnv as <name>_perm)
  res <- get("m_legacy_perm", envir = globalenv())
  expect_s3_class(res, "rbiomvr_perm")
  expect_equal(res$nperm, 1)
  expect_true(all(res$p.value.summary$p.value > 0 & res$p.value.summary$p.value <= 1))
  # and the refits stay row-level (no IDs resolvable); the D-legacy warning
  # fires again here and is collected so the suite warning count does not drift
  caps <- with_plsda_refit_capture(
    collect_warnings(
      rbioClass_plsda_perm(object = m_legacy, nperm = 1,
                           parallelComputing = FALSE, perm.plot = FALSE,
                           verbose = FALSE)
    )
  )
  expect_null(caps[[1]]$sampleIds)
  # suite hygiene (review follow-up S4): the perm result is exported to
  # .GlobalEnv; do not leak it into subsequent tests
  rm("m_legacy_perm", envir = globalenv())
})

test_that("P5 perm explicit sampleIds override + wrong-length stop", {
  withr::local_dir(withr::local_tempdir())
  fx <- make_plsda_grp_fixture()
  m <- rbioClass_plsda(fx$x, fx$y, ncomp = 2, validation = "CV", segments = 5,
                       sampleIds = fx$ids, verbose = FALSE)
  m_legacy <- m
  m_legacy$sampleIds <- NULL       # legacy object: ids only available via the arg
  m_legacy$validation_grouped <- NULL
  caps <- with_plsda_refit_capture(
    rbioClass_plsda_perm(object = m_legacy, perm.method = "by_y", nperm = 1,
                         sampleIds = fx$ids,
                         parallelComputing = FALSE, perm.plot = FALSE,
                         verbose = FALSE)
  )
  expect_length(caps, 1)
  expect_equal(as.character(caps[[1]]$sampleIds), as.character(fx$ids))
  # wrong-length arg errors loudly (mirrors rbioClass_svm_perm's check)
  expect_error(
    rbioClass_plsda_perm(object = m_legacy, perm.method = "by_y", nperm = 1,
                         sampleIds = fx$ids[1:8],
                         parallelComputing = FALSE, perm.plot = FALSE,
                         verbose = FALSE),
    regexp = "same length"
  )
  # suite hygiene (review follow-up S4): clean the .GlobalEnv export
  rm("m_legacy_perm", envir = globalenv())
})
