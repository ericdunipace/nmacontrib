# Extracted from test-utils.R:5

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- make_triangle_contrasts()
L <- crossprod(X, diag(c(2, 3, 5)) %*% X)
L_pinv <- pseudo_inv_sym(L)
