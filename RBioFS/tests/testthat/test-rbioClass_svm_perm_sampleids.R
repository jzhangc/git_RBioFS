# Tests for the 2026-12-17 group-aware SVM permutation fix
# (RBioFS nightly; plan: docs/sessions/
# session-20261217-package_followups_perm_group_aware_shap_seed.md).
#
# Fix summary:
# - B-N5 / follow-up item 1: rbioClass_svm_perm() now resolves sample IDs
#   (explicit `sampleIds` arg, else `object$sampleIds`), and when repeated IDs
#   exist (grouped/repeated-measures data):
#   * by_y classification: SUBJECT-level label permutation (D-P1: one permuted
#     label per subject; all rows of a subject share it) with `sampleIds`,
#     `stratify` and `n_cores = 2` forwarded into the refits (D-P3: e1071mc
#     drops sampleIds at n_cores <= 1 for the final model's internal CV, and
#     the internal-CV accuracy IS the perm statistic).
#   * by_y regression: row-level y permutation + forwarded ids (no label
#     conflict check exists for regression).
#   * by_feature_per_y: row-order mispairing fixed (N-PF-1 / D-P5) and ids
#     forwarded the same way.
#   * all-unique IDs: group path not engaged; behavior byte-identical to
#     pre-fix (parity gates T4/T5).
# - Follow-up item 2: rbioClass_svm() persists $sampleIds/$stratify
#   (already true pre-fix; asserted here as T1).
#
# Suite hygiene: perm runs happen in tempdir() (perm writes <name>.perm.csv to
# the CWD) with parallelComputing = FALSE, nperm = 2, perm.plot = FALSE,
# verbose = FALSE. Refit-call capture copies the P5 pattern of
# test-perm_legacy_object_guard.R: tracer bodies evaluate under namespace
# scoping, so the capture lives in .GlobalEnv under temp names.

make_grp_fixture <- function() {
  # 8 subjects x 2 rows = 16 rows, 4 features, class-interleaved row order
  # (NOT sorted by class -- required for the N-PF-1 red), subject fingerprint
  # offset on f3.
  per <- 2L
  subj <- rep(seq_len(8L), each = per)
  ids <- paste0("s", subj)
  lab_of_subj <- ifelse(subj %% 2 == 1, "a", "b")  # s1,s3,s5,s7 -> a
  y_rows <- factor(lab_of_subj[subj], levels = c("a", "b"))
  set.seed(1)
  x <- matrix(rnorm(16L * 4L), ncol = 4L,
              dimnames = list(NULL, paste0("f", 1:4)))
  x[, 1] <- x[, 1] + ifelse(y_rows == "a", 1.5, -1.5)  # class signal
  x[, 3] <- x[, 3] + 0.8 * subj                        # subject fingerprint
  m <- rbioClass_svm(x = x, y = y_rows, svm.cross.k = 4,
                     tune.method = "cross", tune.cross.k = 4, n_cores = 1,
                     stratify = TRUE, sampleIds = ids, verbose = FALSE)
  list(m = m, x = x, y = y_rows, ids = ids)
}
make_uniq_fixture <- function() {
  # same size, all-unique IDs (group path must NOT engage)
  f <- make_grp_fixture()
  f$ids <- paste0("u", seq_along(f$y))
  f$m <- rbioClass_svm(x = f$x, y = f$y, svm.cross.k = 4,
                       tune.method = "cross", tune.cross.k = 4, n_cores = 1,
                       stratify = TRUE, sampleIds = f$ids, verbose = FALSE)
  f
}

make_reg_fixture <- function() {
  # regression, repeated IDs
  per <- 2L
  subj <- rep(seq_len(8L), each = per)
  ids <- paste0("s", subj)
  set.seed(2)
  x <- matrix(rnorm(16L * 4L), ncol = 4L,
              dimnames = list(NULL, paste0("f", 1:4)))
  yr <- 1.5 * x[, 1] + rnorm(16L, sd = 0.3)
  m <- rbioClass_svm(x = x, y = yr, svm.cross.k = 4,
                     tune.method = "cross", tune.cross.k = 4, n_cores = 1,
                     stratify = TRUE, sampleIds = ids, verbose = FALSE)
  list(m = m, x = x, y = yr, ids = ids)
}

# capture every rbioClass_svm() refit call perm makes (P5 pattern of
# test-perm_legacy_object_guard.R)
with_refit_capture <- function(expr) {
  assign(".svmcap", list(), envir = globalenv())
  trace("rbioClass_svm",
        tracer = quote(.GlobalEnv$.svmcap <- c(.GlobalEnv$.svmcap, list(list(
          y = if (missing(y)) NULL else y,
          x = if (missing(x)) NULL else x,
          sampleIds = if (missing(sampleIds)) NULL else sampleIds,
          stratify = if (missing(stratify)) NULL else stratify,
          n_cores = if (missing(n_cores)) NULL else n_cores)))),
        where = asNamespace("RBioFS"))
  on.exit({
    invisible(untrace("rbioClass_svm", where = asNamespace("RBioFS")))
    rm(".svmcap", envir = globalenv())
  }, add = TRUE)
  force(expr)
  get(".svmcap", envir = globalenv())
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

test_that("T1 persistence regression: rbioClass_svm stores sampleIds/stratify", {
  fx <- make_grp_fixture()
  expect_equal(as.character(fx$m$sampleIds), as.character(fx$ids))
  expect_true(isTRUE(fx$m$stratify))
})

test_that("T2 by_y with repeated IDs: subject-level perm + ids/n_cores forwarded", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  fx <- make_grp_fixture()
  m <- fx$m
  caps <- with_refit_capture(
    rbioClass_svm_perm(object = m, perm.method = "by_y", nperm = 2,
                       parallelComputing = FALSE, perm.plot = FALSE,
                       verbose = FALSE)
  )
  expect_length(caps, 2)  # one refit per permutation
  uid <- unique(fx$ids)
  subj_lab0 <- fx$y[vapply(uid, function(id) which(fx$ids == id)[1], integer(1))]
  perm_changes <- 0L
  for (cap in caps) {
    # D-P3: ids + stratify forwarded, n_cores forced to 2
    expect_equal(as.character(cap$sampleIds), as.character(fx$ids))
    expect_true(isTRUE(cap$stratify))
    expect_equal(cap$n_cores, 2)
    # D-P1: subject-level permutation -- one label per subject ...
    py <- cap$y
    lab_per_subj <- vapply(uid, function(id) {
      labs <- unique(as.character(py[fx$ids == id]))
      expect_length(labs, 1)
      labs
    }, character(1))
    # ... and the subject-label multiset is preserved (valid permutation);
    # unname(): lab_per_subj carries uid names, the reference does not
    expect_equal(unname(sort(lab_per_subj)), unname(sort(as.character(subj_lab0))))
    perm_changes <- perm_changes + sum(lab_per_subj != as.character(subj_lab0))
  }
  # non-vacuity: the subject permutation actually reassigns labels (an
  # identity draw would satisfy every assertion above)
  expect_true(perm_changes > 0L)
})

test_that("T3 by_feature_per_y keeps source row order (N-PF-1)", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  fx <- make_grp_fixture()
  m <- fx$m
  Xsrc <- m$center.scaledX$centerX
  caps <- with_refit_capture(
    rbioClass_svm_perm(object = m, perm.method = "by_feature_per_y", nperm = 2,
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
    # as.numeric(): feature names ride along with the permuted values, so
    # the comparison must be on values only
    row_ok <- vapply(seq_len(nrow(px)), function(i)
      isTRUE(all.equal(sort(as.numeric(px[i, ])), sort(as.numeric(Xsrc[i, ])))), logical(1))
    expect_true(all(row_ok))
    expect_equal(as.character(cap$sampleIds), as.character(fx$ids))
    # non-vacuity: at least one row must actually be reordered (a no-op
    # column permutation would satisfy the row-multiset check above)
    same_order <- vapply(seq_len(nrow(px)), function(i)
      isTRUE(all.equal(as.numeric(px[i, ]), as.numeric(Xsrc[i, ]))), logical(1))
    row_changes <- row_changes + sum(!same_order)
  }
  expect_true(row_changes > 0L)

  # single-feature fixture: the column permutation is the identity, so the
  # refit x must be identical() to the source (row order + values)
  set.seed(3)
  x1 <- matrix(rnorm(16L), ncol = 1L)
  x1[, 1] <- x1[, 1] + ifelse(fx$y == "a", 1.5, -1.5)
  m1 <- rbioClass_svm(x = x1, y = fx$y, svm.cross.k = 4, tune.method = "cross",
                      tune.cross.k = 4, n_cores = 1, stratify = TRUE,
                      sampleIds = fx$ids, verbose = FALSE)
  caps1 <- with_refit_capture(
    rbioClass_svm_perm(object = m1, perm.method = "by_feature_per_y", nperm = 1,
                       parallelComputing = FALSE, perm.plot = FALSE,
                       verbose = FALSE)
  )
  expect_identical(caps1[[1]]$x, m1$center.scaledX$centerX)
})

test_that("T4 all-unique IDs: group path not engaged (parity gate)", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  fx <- make_uniq_fixture()
  caps <- with_refit_capture(
    rbioClass_svm_perm(object = fx$m, perm.method = "by_y", nperm = 1,
                       parallelComputing = FALSE, perm.plot = FALSE,
                       verbose = FALSE)
  )
  expect_length(caps, 1)
  expect_null(caps[[1]]$sampleIds)   # no forwarding
  expect_null(caps[[1]]$stratify)    # no forwarding (rbioClass_svm default applies)
  expect_null(caps[[1]]$n_cores)     # no forced n_cores
})

test_that("T5 legacy object (IDs stripped): completes without forwarding", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  fx <- make_grp_fixture()
  m <- fx$m
  m$sampleIds <- NULL  # pre-persistence saved object
  expect_null(m$sampleIds)
  caps <- with_refit_capture(
    rbioClass_svm_perm(object = m, perm.method = "by_y", nperm = 1,
                       parallelComputing = FALSE, perm.plot = FALSE,
                       verbose = FALSE)
  )
  expect_length(caps, 1)
  expect_null(caps[[1]]$sampleIds)
})

test_that("T6 explicit sampleIds override + misalignment stop", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  fx <- make_grp_fixture()
  m <- fx$m
  m$sampleIds <- NULL  # legacy object: ids only available via the arg
  caps <- with_refit_capture(
    rbioClass_svm_perm(object = m, perm.method = "by_y", nperm = 1,
                       sampleIds = fx$ids,
                       parallelComputing = FALSE, perm.plot = FALSE,
                       verbose = FALSE)
  )
  expect_length(caps, 1)
  expect_equal(as.character(caps[[1]]$sampleIds), as.character(fx$ids))
  # wrong-length arg errors loudly (mirrors rbioClass_svm's own check)
  expect_error(
    rbioClass_svm_perm(object = m, perm.method = "by_y", nperm = 1,
                       sampleIds = fx$ids[1:8],
                       parallelComputing = FALSE, perm.plot = FALSE,
                       verbose = FALSE),
    regexp = "same length"
  )
})

test_that("T7 regression with repeated IDs: row-level perm + ids forwarded", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  fx <- make_reg_fixture()
  caps <- with_refit_capture(
    rbioClass_svm_perm(object = fx$m, perm.method = "by_y", nperm = 2,
                       parallelComputing = FALSE, perm.plot = FALSE,
                       verbose = FALSE)
  )
  expect_length(caps, 2)
  for (cap in caps) {
    expect_equal(as.character(cap$sampleIds), as.character(fx$ids))
    expect_equal(cap$n_cores, 2)
    # row-level permutation: numeric y values permuted across rows
    expect_equal(sort(cap$y), sort(fx$y))
  }
  # row-level (not subject-level): at least one refit must give the two rows
  # of some subject different y values
  uid_reg <- unique(fx$ids)
  row_level <- any(vapply(caps, function(cap) {
    any(vapply(uid_reg, function(id)
      length(unique(as.numeric(cap$y[fx$ids == id]))) > 1L, logical(1)))
  }, logical(1)))
  expect_true(row_level)
})

test_that("T8 warnings: boot caveat fires; unique-ID runs are warning-free", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  # boot-tuned model with repeated IDs
  per <- 2L
  subj <- rep(seq_len(8L), each = per)
  ids <- paste0("s", subj)
  y_rows <- factor(ifelse(subj %% 2 == 1, "a", "b")[subj], levels = c("a", "b"))
  set.seed(4)
  x <- matrix(rnorm(16L * 3L), ncol = 3L)
  x[, 1] <- x[, 1] + ifelse(y_rows == "a", 1.5, -1.5)
  mb <- rbioClass_svm(x = x, y = y_rows, svm.cross.k = 4, tune.method = "boot",
                      tune.cross.k = 4, tune.boot.n = 2, n_cores = 1,
                      stratify = TRUE, sampleIds = ids, verbose = FALSE)
  warns_boot <- collect_warnings(
    rbioClass_svm_perm(object = mb, perm.method = "by_y", nperm = 1,
                       parallelComputing = FALSE, perm.plot = FALSE,
                       verbose = FALSE)
  )
  expect_true(any(grepl("boot", warns_boot, fixed = TRUE)))
  # unique-ID run emits no new warnings (group path not engaged)
  fxu <- make_uniq_fixture()
  warns_uniq <- collect_warnings(
    rbioClass_svm_perm(object = fxu$m, perm.method = "by_y", nperm = 1,
                       parallelComputing = FALSE, perm.plot = FALSE,
                       verbose = FALSE)
  )
  expect_length(warns_uniq, 0)
})
