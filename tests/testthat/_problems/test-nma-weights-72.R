# Extracted from test-nma-weights.R:72

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
expect_error(weight_draws(1, 1:3), "fn")
expect_no_error(weight_draws(function(...) 1, 1:3))
for (bad_samples in list(
    numeric(0),
    list(),
    data.frame(a = numeric(0)),
    matrix(numeric(0), 0, 2),
    array(1:8, dim = c(2, 2, 2)),
    NULL
  )) {
    expect_error(weight_draws(identity, bad_samples), "samples")
  }
