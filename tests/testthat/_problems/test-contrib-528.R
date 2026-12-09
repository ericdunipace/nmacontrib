# Extracted from test-contrib.R:528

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
iv_1x1 <- iv[1L, ]
out_1x1 <- capture.output(print(iv_1x1))
expect_match(out_1x1[1], "^# 95% contribution intervals: 1 comparison x 1 source$")
for (bad_level in list(NULL, NA_real_, 1.5, "0.95")) {
    iv_bad <- iv
    attr(iv_bad, "level") <- bad_level
    out_bad <- capture.output(print(iv_bad))
    expect_match(out_bad[1], "^# Contribution intervals: 3 comparisons x 3 sources$")
  }
