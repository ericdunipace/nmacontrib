# Extracted from test-contrib.R:569

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- make_triangle_contrasts()
plain_fixed <- list(X = X, weights = c(2, 3, 1), study = letters[1:3])
expect_identical(contrib(plain_fixed), contrib(X, c(2, 3, 1)))
expect_equal(unname(rowSums(contrib(plain_fixed, by = "study"))), rep(1, 3))
expect_error(contrib(plain_fixed, interval = TRUE), "no `interval_weights`")
