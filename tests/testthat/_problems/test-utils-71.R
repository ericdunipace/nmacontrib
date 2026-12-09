# Extracted from test-utils.R:71

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
x <- diag(c(1e6, 1e-4))
expect_equal(pseudo_inv_sym(x), diag(c(1e-6, 1e4)))
