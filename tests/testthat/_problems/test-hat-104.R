# Extracted from test-hat.R:104

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- make_triangle_contrasts()
expect_error(hat_matrix(X, c(1, 1)), "length 3")
expect_error(hat_matrix(X, c(1, NaN, 1)), "missing|finite")
expect_error(hat_matrix(X, diag(2)), "3 rows")
expect_error(hat_matrix(X, matrix(c(1, 0, 0, 1, 1, 0, 0, 0, 1), 3)), "symmetric")
expect_error(hat_matrix(X, c(1, 1, 1), comparisons = all_pairs(4)), "one column per treatment")
expect_error(hat_matrix(X, c(1, 1, 1), bb = X), "Unused argument: `bb`")
