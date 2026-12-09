# Extracted from test-contrib.R:689

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
fit <- make_working_fit()
draws <- fit$draws
for (by in c("edge", "study")) {
    n_calls <- 0L
    fit$draws <- weight_draws(
      function(th) {
        n_calls <<- n_calls + 1L
        th
      },
      draws
    )
    expect_identical(contrib(fit, by = by), contrib(fit$X, fit$weights) |> edge_to_study_contrib(fit$X, fit$weights, fit$study, by))
    expect_identical(n_calls, 0L) # lazy: not called when interval = FALSE
    iv <- contrib(fit, interval = TRUE, by = by)
    expect_identical(n_calls, length(draws)) # once per draw
    expect_identical(iv$estimate, as.vector(t(contrib(fit, by = by))))
    expect_true(any(iv$lower < iv$upper))
  }
