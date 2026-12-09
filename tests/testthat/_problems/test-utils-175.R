# Extracted from test-utils.R:175

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
fit <- structure(list(), class = "nmacontrib_test_saved_fit")
expect_error(
    need_method("as.array", fit, "nmacontribNotAPackage"),
    "nmacontribNotAPackage.*required"
  )
