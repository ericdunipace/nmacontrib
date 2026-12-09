# Extracted from test-plot.R:126

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
skip_if_not_installed("ggplot2")
X <- rbind(c(-1, 1, 0), c(0, -1, 1))
colnames(X) <- c("A", "B", "C")
cm <- contrib(X, weights = c(2, 7))
expect_error(plot(cm, foo = 1), "Unused argument")
