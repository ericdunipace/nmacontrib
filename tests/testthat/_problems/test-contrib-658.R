# Extracted from test-contrib.R:658

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- make_triangle_contrasts()
seen <- list()
mk <- function(samples) {
    seen <<- list()
    list(
      X = X,
      weights = c(2, 2, 1),
      interval_weights = weight_draws(
        function(th) {
          seen <<- c(seen, list(th))
          if (is.list(th)) c(th$a, 2, 1) else c(th, 2, 1)
        },
        samples
      )
    )
  }
short_num <- c(1, 2, 3, 4)
contrib(mk(short_num), interval = TRUE, n_draws = 10)
expect_identical(unlist(seen), short_num)
long_num <- seq(1, 10, length.out = 30)
contrib(mk(long_num), interval = TRUE, n_draws = 5)
expect_identical(
    unlist(seen),
    stats::quantile(long_num, stats::ppoints(5), names = FALSE)
  )
bad_long <- c(NA_real_, long_num)
err_na <- expect_error(contrib(mk(bad_long), interval = TRUE, n_draws = 5), "missing")
expect_identical(conditionCall(err_na), quote(contrib(mk(bad_long), interval = TRUE, n_draws = 5)))
