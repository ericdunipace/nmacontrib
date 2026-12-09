# Extracted from test-contrib.R:126

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- make_triangle_contrasts()
expect_error(contrib(matrix(c(1, 1, 0), nrow = 1), 1))
expect_error(contrib(X, c(1, 1, 1), comparisons = matrix(c(1, 1, 0), nrow = 1)))
expect_error(
    contrib(X, c(-1, 2, 2)),
    "Negative weight"
  )
X_disc <- rbind(c(-1, 1, 0, 0), c(0, 0, -1, 1))
colnames(X_disc) <- c("A", "B", "C", "D")
expect_error(
    contrib(X_disc, c(1, 1)),
    "Flow and comparison matrix do not align"
  )
