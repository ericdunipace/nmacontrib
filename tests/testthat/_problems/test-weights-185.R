# Extracted from test-weights.R:185

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- contrast_matrix(from = c("A", "A", "B"), to = c("B", "C", "C"))
V <- rbind(
    c(0.20, 0.08, 0.00),
    c(0.08, 0.25, 0.00),
    c(0.00, 0.00, 0.15)
  )
study <- c("s1", "s1", "s2")
expect_error(pairwise_weights(empty_contrasts(), numeric(0), character(0)), "at least 1 row")
expect_error(pairwise_weights(unname(X), V, study), "colnames\\(X\\)")
expect_error(pairwise_weights(X, V, c("s1", "s2")), "length 3")
expect_error(pairwise_weights(X, V, study, tau = -0.1), "tau")
expect_error(pairwise_weights(X, c(0.2, 0.25, 0.15), study), "covariance matrix")
V_asym <- V
V_asym[1, 2] <- 0.01
expect_error(pairwise_weights(X, V_asym, study), "symmetric")
V_cross <- V
V_cross[1, 3] <- V_cross[3, 1] <- 0.01
expect_error(pairwise_weights(X, V_cross, study), "between studies")
V_npd <- V
V_npd[1, 2] <- V_npd[2, 1] <- 0.5
err <- expect_error(pairwise_weights(X, V_npd, study), "positive definite")
