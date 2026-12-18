# Tests for the 2026-12-17 SHAP randomState fix (D-P4/D-P6; plan:
# docs/sessions/session-20261217-package_followups_perm_group_aware_shap_seed.md).
#
# Fix summary: both rbioClass_svm_shap_aggregated() and
# rbioClass_svm_shap_individual() dropped the `if (randomState == 0)
# randomState <- NULL` line. New semantics: NULL = unseeded; NA (e.g. from
# as.numeric() of a non-numeric config value) is tolerated as unseeded; any
# finite number INCLUDING 0 is passed to kernelshap (kernelshap 0.9.1 does
# `if (!is.null(seed)) set.seed(seed)`, so 0 is a legal seed natively);
# non-numeric or length > 1 stops with an informative message.
#
# Seed capture: trace kernelshap.default inside asNamespace("kernelshap")
# (same namespace-scoping discipline as test-perm_legacy_object_guard.R P5).
# Do NOT assert shap-value determinism as the red mechanism: with bg_X
# supplied and bg_n <= nrow(bg_X), kernelshap may be deterministic even
# unseeded; the trace gate is the deterministic contract check.

make_shap_model <- function() {
  set.seed(7)
  n <- 20L; p <- 3L
  x <- matrix(rnorm(n * p), ncol = p, dimnames = list(NULL, paste0("f", 1:p)))
  y <- factor(rep(c("a", "b"), each = n / 2), levels = c("a", "b"))
  x[, 1] <- x[, 1] + ifelse(y == "a", 1.5, -1.5)
  m <- rbioClass_svm(x = x, y = y, kernel = "linear", svm.cross.k = 0,
                     tune.method = "fix", stratify = FALSE, verbose = FALSE)
  list(m = m, x = x)
}

with_seed_capture <- function(expr) {
  assign(".kcap", list(), envir = globalenv())
  trace("kernelshap.default",
        tracer = quote(.GlobalEnv$.kcap <- c(.GlobalEnv$.kcap,
                                             list(if (missing(seed)) NULL else seed))),
        where = asNamespace("kernelshap"))
  on.exit({
    invisible(untrace("kernelshap.default", where = asNamespace("kernelshap")))
    rm(".kcap", envir = globalenv())
  }, add = TRUE)
  force(expr)
  get(".kcap", envir = globalenv())
}

seeded_seeds <- function(caps) vapply(caps, function(s) {
  if (is.null(s)) NA_real_ else as.numeric(s)
}, numeric(1))
test_that("S1 aggregated: randomState = 0 is a legal seed (D6)", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  fx <- make_shap_model()
  Xs <- fx$x[1:6, ]
  caps <- with_seed_capture(
    rbioClass_svm_shap_aggregated(model = fx$m, X = Xs, bg_X = Xs, bg_n = 6L,
                                  parallelComputing = FALSE, randomState = 0,
                                  plot = FALSE, verbose = FALSE)
  )
  expect_true(length(caps) >= 1)  # one kernelshap call per class
  seeds <- seeded_seeds(caps)
  expect_true(all(seeds == 0))  # pre-fix: seed was NULL (0 -> NULL drop)
})

test_that("S2 aggregated: randomState = NA tolerated as unseeded", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  fx <- make_shap_model()
  Xs <- fx$x[1:6, ]
  caps <- with_seed_capture(
    rbioClass_svm_shap_aggregated(model = fx$m, X = Xs, bg_X = Xs, bg_n = 6L,
                                  parallelComputing = FALSE, randomState = NA,
                                  plot = FALSE, verbose = FALSE)
  )
  # pre-fix: `if (NA)` -> "missing value where TRUE/FALSE needed"
  expect_true(length(caps) >= 1)
  expect_true(all(vapply(caps, is.null, logical(1))))
})

test_that("S3 aggregated: randomState = 42 passes through (parity gate)", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  fx <- make_shap_model()
  Xs <- fx$x[1:6, ]
  caps <- with_seed_capture(
    rbioClass_svm_shap_aggregated(model = fx$m, X = Xs, bg_X = Xs, bg_n = 6L,
                                  parallelComputing = FALSE, randomState = 42,
                                  plot = FALSE, verbose = FALSE)
  )
  expect_true(all(seeded_seeds(caps) == 42))
})

test_that("S4 aggregated: garbage randomState stops informatively", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  fx <- make_shap_model()
  Xs <- fx$x[1:6, ]
  expect_error(
    rbioClass_svm_shap_aggregated(model = fx$m, X = Xs, bg_X = Xs, bg_n = 6L,
                                  parallelComputing = FALSE, randomState = "abc",
                                  plot = FALSE, verbose = FALSE),
    regexp = "single number"
  )
  expect_error(
    rbioClass_svm_shap_aggregated(model = fx$m, X = Xs, bg_X = Xs, bg_n = 6L,
                                  parallelComputing = FALSE, randomState = c(1, 2),
                                  plot = FALSE, verbose = FALSE),
    regexp = "single number"
  )
  # non-finite numeric: docs promise "finite"; Inf must stop, not reach set.seed()
  expect_error(
    rbioClass_svm_shap_aggregated(model = fx$m, X = Xs, bg_X = Xs, bg_n = 6L,
                                  parallelComputing = FALSE, randomState = Inf,
                                  plot = FALSE, verbose = FALSE),
    regexp = "single number"
  )
})

test_that("S5 individual: same seed semantics (D-P6 twin)", {
  old_wd <- setwd(tempdir())
  on.exit(setwd(old_wd), add = TRUE)
  fx <- make_shap_model()
  Xs <- fx$x[1:6, ]
  X1 <- fx$x[1:2, , drop = FALSE]
  # S1 mirror: 0 is a legal seed
  caps0 <- with_seed_capture(
    rbioClass_svm_shap_individual(model = fx$m, X = X1, bg_X = Xs, bg_n = 6L,
                                  parallelComputing = FALSE, randomState = 0,
                                  verbose = FALSE)
  )
  expect_length(caps0, 1)
  expect_identical(caps0[[1]], 0)
  # S2 mirror: NA tolerated
  capsNA <- with_seed_capture(
    rbioClass_svm_shap_individual(model = fx$m, X = X1, bg_X = Xs, bg_n = 6L,
                                  parallelComputing = FALSE, randomState = NA,
                                  verbose = FALSE)
  )
  expect_true(is.null(capsNA[[1]]))
  # S3 mirror: 42 parity
  caps42 <- with_seed_capture(
    rbioClass_svm_shap_individual(model = fx$m, X = X1, bg_X = Xs, bg_n = 6L,
                                  parallelComputing = FALSE, randomState = 42,
                                  verbose = FALSE)
  )
  expect_identical(caps42[[1]], 42)
  # S4 mirror: garbage stops
  expect_error(
    rbioClass_svm_shap_individual(model = fx$m, X = X1, bg_X = Xs, bg_n = 6L,
                                  parallelComputing = FALSE, randomState = "abc",
                                  verbose = FALSE),
    regexp = "single number"
  )
  expect_error(
    rbioClass_svm_shap_individual(model = fx$m, X = X1, bg_X = Xs, bg_n = 6L,
                                  parallelComputing = FALSE, randomState = c(1, 2),
                                  verbose = FALSE),
    regexp = "single number"
  )
})
