# Extracted from test-hat.R:42

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- rbind(c(-1, 1, 0), c(-1, 0, 1))
Sigma <- matrix(c(0.3, 0.1, 0.1, 0.5), 2, 2)
W <- solve(Sigma)
targets <- all_pairs(3)
H <- hat_matrix(X, W, comparisons = targets)
L_pinv <- pseudo_inv_sym(t(X) %*% W %*% X)
