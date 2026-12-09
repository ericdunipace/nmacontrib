# Extracted from test-q-profile.R:109

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
expect_error(
    q_profile(c(1, 2), design = diag(2), weights = function(tau) c(1, 1)),
    "positive"
  )
for (level in c(-0.1, 0, 1, 1.2)) {
    expect_error(
      q_profile(c(1, 2, 3), design = matrix(1, 3, 1), weights = function(tau) rep(1, 3), level = level)
    )
  }
expect_error(
    q_profile(c(1, 2, 3), design = matrix(1, 3, 1), weights = function(tau) rep(1, 3), typo = 1),
    "Unused argument"
  )
