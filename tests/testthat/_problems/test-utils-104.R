# Extracted from test-utils.R:104

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
adj <- matrix(FALSE, 5, 5)
adj[cbind(c(1, 3, 4), c(3, 4, 1))] <- TRUE
adj <- adj | t(adj)
expect_identical(components(adj), c(1L, 2L, 1L, 1L, 5L))
expect_identical(components(matrix(FALSE, 2, 2)), 1:2)
