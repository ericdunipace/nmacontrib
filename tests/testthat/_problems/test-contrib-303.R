# Extracted from test-contrib.R:303

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- rbind(make_triangle_contrasts(), c(0, -1, 1))
colnames(X) <- c("A", "B", "C")
fit <- make_custom_fit(
    X = X,
    v = c(1, 1, 2.5, 0.1),
    study = c("s1", "s1", "s1", "s2"),
    tau = 0
  )
e <- nma_weights(fit)
expect_lt(e$weights[3], 0)
edge_c <- contrib(fit, by = "edge")
expect_true(all(edge_c >= 0))
expect_error(contrib(fit, by = "study"), "Study contributions are undefined")
expect_error(contrib(fit, by = "study"), "s1.*B:C")
