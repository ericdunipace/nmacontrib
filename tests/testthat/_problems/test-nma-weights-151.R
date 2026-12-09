# Extracted from test-nma-weights.R:151

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
mixed <- make_arms_data()
arms <- modifyList(mixed, list(X = empty_contrasts(), v = numeric(), study = character()))
for (d in list(mixed, arms, mixed[names(mixed) != "arms"])) {
    res <- gaussian_weights(d, 0.2)
    expected <- weights_at(d, 0.2)
    expect_identical(res$X, expected$X)
    expect_identical(res$study, expected$study)
    expect_identical(res$weights, expected$w)
    expect_null(res$interval_weights)
  }
v <- c(0.04, 0.09, 0.0625)
d <- list(X = make_triangle_contrasts(), v = v, study = c("s1", "s2", "s3"))
samps <- c(0.1, 0.2, 0.4)
res_samps <- gaussian_weights(d, stats::median(samps), draws = samps)
expect_identical(res_samps$weights, 1 / (v + stats::median(samps)^2))
expect_s3_class(res_samps$interval_weights, "nma_weight_draws")
expect_identical(res_samps$interval_weights$samples, samps)
expect_identical(res_samps$interval_weights$fn(0.5), 1 / (v + 0.5^2))
for (bad_tau in list(-0.1, NA_real_, Inf, c(0.1, 0.2), "0.1")) {
    expect_error(res_samps$interval_weights$fn(bad_tau), "tau")
  }
