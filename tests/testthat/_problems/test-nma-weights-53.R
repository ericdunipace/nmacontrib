# Extracted from test-nma-weights.R:53

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- make_triangle_contrasts()
fixed <- list(X = X, weights = c(2, 3, 1), study = letters[1:3])
expect_identical(check_nma_weights(fixed), fixed)
fixed_fac <- modifyList(fixed, list(study = factor(letters[1:3])))
expect_identical(check_nma_weights(fixed_fac)$study, letters[1:3])
fixed_nostudy <- list(X = X, weights = c(2, 3, 1))
expect_identical(check_nma_weights(fixed_nostudy), fixed_nostudy)
expect_error(check_nma_weights(1), "list")
expect_error(check_nma_weights(list(X, c(2, 3, 1))), "names")
expect_error(check_nma_weights(list(X = X, weights = c(2, 3, 1), weights = c(2, 3, 1))), "unique")
for (bad_field in c("w", "grid", "probs", "draw", "draws", "studies", "estimate")) {
    bad <- c(fixed_nostudy, stats::setNames(list(1), bad_field))
    expect_error(check_nma_weights(bad), paste0("subset.*", bad_field))
  }
expect_error(check_nma_weights(list(X = X)), "weights")
expect_error(check_nma_weights(list(weights = c(2, 3, 1))), "X")
for (bad_X in list(empty_contrasts(), unname(X), make_triangle_contrasts(c("A", "A", "B")))) {
    expect_error(check_nma_weights(list(X = bad_X, weights = c(2, 3, 1))), "X")
  }
expect_error(check_nma_weights(list(X = X, weights = c(1, Inf, 2))), "weights")
expect_error(check_nma_weights(list(X = X, weights = identity)), "weights")
for (bad_study in list("one", list(1, 2, 3), c("a", NA, "b"), matrix(1:3))) {
    expect_error(check_nma_weights(list(X = X, weights = c(2, 3, 1), study = bad_study)), "study")
  }
expect_no_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = list(c(1, 2, 3))))))
expect_no_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = weight_draws(identity, list(c(1, 2, 3)))))))
expect_no_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = weight_grid(identity, function(level) c(0, 1))))))
expect_no_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = weight_grid(identity, function(...) c(0, 1))))))
expect_no_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = no_interval_draws("nope")))))
for (bad_iw in list(
    numeric(0),
    c(1, 2, 3),
    list(),
    data.frame(a = 1:2),
    matrix(1:4, 2, 2),
    function(level, n) list(c(1, 2, 3)),
    structure(list(fn = 1, samples = 1), class = "nma_weight_draws"),
    structure(list(fn = identity, region = 1), class = "nma_weight_grid")
  )) {
    expect_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = bad_iw))), "interval_weights")
  }
