test_that("hat matrix is a projection", {
  X <- make_triangle_contrasts()
  w <- c(2, 3, 5)
  H <- hat_matrix(X, w)

  expect_equal(dim(H), c(3L, 3L))
  # Idempotent when comparisons = x
  expect_equal(H %*% H, H)
  # Reproduces consistent contrasts exactly
  expect_equal(H %*% X, X)
  # W %*% H is symmetric
  WH <- diag(w) %*% H
  expect_equal(WH, t(WH))

  # Vector weights and diagonal matrix weights are identical
  expect_equal(H, hat_matrix(X, diag(w)))
})

test_that("hat_matrix with custom comparisons", {
  # Chain: 2 observed contrasts, 3 target contrasts (nrow(x) < nrow(comparisons))
  X_chain <- rbind(c(-1, 1, 0), c(0, -1, 1))
  b_all <- all_pairs(3)
  H_tall <- hat_matrix(X_chain, c(1, 2), comparisons = b_all)
  expect_equal(dim(H_tall), c(3L, 2L))
  expect_equal(H_tall %*% X_chain, b_all)

  # Triangle: 3 observed contrasts, 1 target contrast (nrow(x) >= nrow(comparisons))
  X_tri <- make_triangle_contrasts()
  b_one <- rbind(c(-1, 0, 1))
  H_wide <- hat_matrix(X_tri, c(2, 3, 5), comparisons = b_one)
  expect_equal(dim(H_wide), c(1L, 3L))
  expect_equal(unname(H_wide %*% X_tri), b_one)
})

test_that("hat_matrix with precision matrix weights", {
  X <- rbind(c(-1, 1, 0), c(-1, 0, 1))
  Sigma <- matrix(c(0.3, 0.1, 0.1, 0.5), 2, 2)
  W <- solve(Sigma)
  targets <- all_pairs(3)

  H <- hat_matrix(X, W, comparisons = targets)
  J <- matrix(1 / 3, 3, 3)
  L_pinv <- solve(t(X) %*% W %*% X + J) - J
  expected <- targets %*% L_pinv %*% t(X) %*% W
  expect_equal(H, expected)
})

test_that("hat_matrix.matrix validates contrast matrices", {
  X <- make_triangle_contrasts()
  expect_error(hat_matrix(matrix(c(1, 1, 0), nrow = 1), 1))
  expect_error(hat_matrix(X, c(1, 1, 1), comparisons = matrix(c(1, 1, 0), nrow = 1)))
})

test_that("hat_matrix on a custom fit", {
  fit <- make_custom_fit()
  H <- hat_matrix(fit)

  expected_labels <- c("s1 A:B", "s2 A:C", "s3 B:C")
  expect_equal(rownames(H), expected_labels)
  expect_equal(colnames(H), expected_labels)
  expect_equal(H %*% H, H)

  # Custom comparisons passed through ...
  targets <- rbind("A:C" = c(-1, 0, 1))
  H_sub <- hat_matrix(fit, comparisons = targets)
  expect_equal(rownames(H_sub), "A:C")
  expect_equal(colnames(H_sub), expected_labels)
})

test_that("hat_matrix with character comparisons", {
  X <- make_triangle_contrasts()
  w <- c(2, 3, 5)
  labs <- c("C:A", "A:B")
  H_chr <- hat_matrix(X, weights = w, comparisons = labs)
  H_mat <- hat_matrix(X, w, contrast_matrix(c("C", "A"), c("A", "B"), treatments = colnames(X)))
  expect_identical(H_chr, H_mat)
  expect_identical(rownames(H_chr), labs)

  # Direction sets the sign: B - A vs A - B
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
  expect_error(hat_matrix(X, w, b = X), "must be empty")
  expect_error(hat_matrix(fit, b = X), "must be empty")
})

test_that("hat_matrix checks weights and comparisons", {
  X <- make_triangle_contrasts()
  expect_error(hat_matrix(X, c(1, 1)), "length 3")
  expect_error(hat_matrix(X, c(1, NaN, 1)), "missing|finite")
  expect_error(hat_matrix(X, diag(2)), "3 rows")
  expect_error(hat_matrix(X, matrix(c(1, 0, 0, 1, 1, 0, 0, 0, 1), 3)), "symmetric")
  expect_error(hat_matrix(X, c(1, 1, 1), comparisons = all_pairs(4)), "one column per treatment")
  expect_error(hat_matrix(X, c(1, 1, 1), bb = X), "must be empty")
  expect_error(hat_matrix(make_custom_fit(), bb = X), "must be empty")
})

test_that("hat_matrix with weights on very different scales", {
  X <- make_triangle_contrasts()
  for (w in list(c(2, 3, 6), c(1e6, 1e-2, 1e-4))) {
    H <- hat_matrix(X, w)
    expect_equal(H %*% X, X, tolerance = 1e-6)
    expect_equal(H %*% H, H, tolerance = 1e-6)
  }
})

test_that("hat matrices accept precision weights without study labels", {
  fit <- make_precision_fit()
  X <- fit$X
  rownames(X) <- c("A:B", "A:C", "B:C")
  expect_identical(hat_matrix(fit), hat_matrix(X, fit$weights))
})

test_that("hat_matrix ignores rounding error between disconnected parts", {
  X <- rbind(c(-1, 1, 0, 0), c(0, 0, -1, 1))
  colnames(X) <- c("A", "B", "C", "D")
  W <- matrix(c(1, 5e-16, 5e-16, 1), 2, 2)
  H <- hat_matrix(X, W)
  expect_lt(max(abs(unname(H) - diag(2))), 1e-12)
})
