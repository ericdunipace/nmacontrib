# Extracted from test-utils.R:142

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- make_triangle_contrasts()
expect_identical(
    check_targets(c("A:B", "C:A"), X),
    rbind("A:B" = c(A = -1, B = 1, C = 0), "C:A" = c(A = 1, B = 0, C = -1))
  )
expect_error(check_targets(c("A:B", "A:B"), X), "Duplicate.*A:B")
expect_error(check_targets(character(0), X), "length >= 1")
expect_error(check_targets(c("A:B", NA_character_), X), "missing")
expect_error(check_targets(matrix("A:B", 1, 1), X), "contrast matrix or a character vector")
