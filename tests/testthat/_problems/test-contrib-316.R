# Extracted from test-contrib.R:316

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- make_triangle_contrasts()
expect_error(contrib(X, c(1, 1)), "length 3")
expect_error(contrib(X, c(1, NA, 1)), "missing")
expect_error(contrib(X, c(1, Inf, 1)), "finite")
expect_error(contrib(X, diag(2)), "3 rows")
expect_error(contrib(X, matrix(c(1, 0, 0, 1, 1, 0, 0, 0, 1), 3)), "symmetric")
expect_error(contrib(X, list(c(1, 1, 1))), "numeric")
expect_error(contrib(X, c(1, 1, 1), comparisons = all_pairs(4)), "one column per treatment")
expect_error(contrib(X, c(1, 1, 1), b = all_pairs(3)), "Unused argument: `b`")
