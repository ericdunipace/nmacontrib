# Extracted from test-contrib.R:518

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- rbind(
    c(-1, 1, 0),
    c(-1, 0, 1),
    c(0, -1, 1)
  )
colnames(X) <- c("A", "B", "C")
fit <- list(
    X = X,
    weights = c(2, 3, 1),
    interval_weights = list(c(1, 3, 2), c(3, 2, 1))
  )
iv <- contrib(fit, interval = TRUE)
expect_snapshot(ret <- print(iv))
expect_identical(ret, iv)
iv_pct <- contrib(fit, interval = TRUE, level = 0.975)
out_pct <- capture.output(print(iv_pct))
expect_match(out_pct[1], "^# 97\\.5% contribution intervals: 3 comparisons x 3 sources$")
