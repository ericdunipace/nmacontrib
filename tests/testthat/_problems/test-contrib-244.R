# Extracted from test-contrib.R:244

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
fit <- make_custom_fit(
    X = make_triangle_contrasts(),
    v = c(1, 1, 2.5),
    study = c("s1", "s1", "s1"),
    tau = 0
  )
expect_error(contrib(fit), "s1")
