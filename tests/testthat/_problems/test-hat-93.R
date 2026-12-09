# Extracted from test-hat.R:93

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- make_triangle_contrasts()
w <- c(2, 3, 5)
labs <- c("C:A", "A:B")
H_chr <- hat_matrix(X, weights = w, comparisons = labs)
H_mat <- hat_matrix(X, w, contrast_matrix(c("C", "A"), c("A", "B"), treatments = colnames(X)))
expect_identical(H_chr, H_mat)
expect_identical(rownames(H_chr), labs)
expect_equal(
    unname(hat_matrix(X, w, "A:B")),
    -unname(hat_matrix(X, w, "B:A"))
  )
fit <- make_custom_fit()
expect_identical(
    hat_matrix(fit, comparisons = labs),
    hat_matrix(fit, comparisons = contrast_matrix(c("C", "A"), c("A", "B"), treatments = colnames(fit$X)))
  )
expect_error(hat_matrix(X, w, comparisons = "AB"), "in `comparisons`: \"AB\"")
expect_error(hat_matrix(fit, comparisons = "AB"), "in `comparisons`: \"AB\"")
expect_error(hat_matrix(X, w, comparisons = c("A:B", "A:B")), "Duplicate.*A:B")
expect_error(hat_matrix(X, w, b = X), "Unused argument: `b`")
