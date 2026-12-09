# Extracted from test-nma-weights.R:108

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- make_triangle_contrasts()
plain <- list(X = X, weights = c(2, 3, 1))
expect_identical(nma_weights(plain), plain)
expect_error(nma_weights(plain, extra = 1), "Unused argument")
