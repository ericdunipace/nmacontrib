# Extracted from test-contrib.R:344

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- make_triangle_contrasts()
w <- c(2, 3, 6)
labs <- c("C:A", "A:B")
expected <- contrib(X, w, contrast_matrix(c("C", "A"), c("A", "B"), treatments = colnames(X)))
res <- contrib(X, weights = w, comparisons = labs)
expect_identical(res, expected)
expect_identical(rownames(res), labs)
fit <- make_custom_fit()
expect_identical(
    contrib(fit, comparisons = c("C:A", "A:B")),
    contrib(fit, comparisons = contrast_matrix(c("C", "A"), c("A", "B"), treatments = colnames(fit$X)))
  )
expect_identical(
    contrib(fit, comparisons = "C:A", interval = TRUE),
    contrib(fit, comparisons = contrast_matrix("C", "A", treatments = colnames(fit$X)), interval = TRUE)
  )
expect_error(contrib(X, w, comparisons = "AB"), "in `comparisons`: \"AB\"")
expect_error(contrib(fit, comparisons = "AB"), "in `comparisons`: \"AB\"")
expect_error(contrib(X, w, comparisons = c("A:B", "A:B")), "Duplicate.*A:B")
