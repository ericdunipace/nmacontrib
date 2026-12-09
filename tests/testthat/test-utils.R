test_that("gauss_legendre is exact up to degree 2m - 1", {
  for (m in c(1L, 2L, 4L, 7L)) {
    q <- gauss_legendre(m)
    expect_length(q$x, m)
    expect_length(q$w, m)
    expect_true(all(q$x > 0 & q$x < 1))
    expect_equal(sum(q$w), 1)

    for (deg in 0:(2L * m - 1L)) {
      approx <- sum(q$w * q$x^deg)
      exact <- 1 / (deg + 1)
      expect_equal(approx, exact, tolerance = 1e-12)
    }
  }
})

test_that("all_pairs", {
  for (k in 2:5) {
    P <- all_pairs(k)
    expect_equal(dim(P), c(choose(k, 2), k))
    expect_no_error(check_contrasts(P))
    # Each pair is unique
    ends <- contrast_ends(P)
    expect_true(all(ends$from < ends$to))
    expect_equal(length(unique(paste(ends$from, ends$to))), choose(k, 2))
  }
})

test_that("contrast_ends", {
  X <- rbind(c(-1, 1, 0), c(0, 1, -1))
  expect_identical(contrast_ends(X), list(from = c(1L, 3L), to = c(2L, 2L)))
  expect_identical(
    contrast_ends(matrix(numeric(0), 0, 3)),
    list(from = integer(0), to = integer(0))
  )
})

test_that("check_contrasts", {
  X <- make_triangle_contrasts()
  expect_true(check_contrasts(X))

  expect_type(check_contrasts(c(-1, 1, 0)), "character")
  expect_type(check_contrasts(matrix(c("-1", "1"), nrow = 1)), "character")
  expect_type(check_contrasts(matrix(c(-1, NA, 1), nrow = 1)), "character")

  # Wrong row sum / extra nonzero / missing -1
  bad1 <- rbind(c(-1, 1, 0), c(1, 1, 0))
  expect_match(check_contrasts(bad1), "2")

  bad2 <- rbind(c(-1, 1, 1), c(-1, 2, -1))
  expect_match(check_contrasts(bad2), "1, 2")
})

test_that("pseudo_inv_laplacian is the Moore-Penrose inverse", {
  X <- unname(make_triangle_contrasts())
  # The second set of weights spans 1e10, so it is only accurate to ~1e10 * eps.
  for (w in list(c(2, 3, 6), c(1e6, 1e-2, 1e-4))) {
    L <- crossprod(X, w * X)
    L_pinv <- pseudo_inv_laplacian(L)
    expect_equal(L %*% L_pinv %*% L, L, tolerance = 1e-5)
    expect_equal(L_pinv %*% L %*% L_pinv, L_pinv, tolerance = 1e-5)
    expect_equal(L_pinv %*% L, diag(3) - 1 / 3, tolerance = 1e-5)
  }
  # Two components: A-B and C-D
  X_disc <- rbind(c(-1, 1, 0, 0), c(0, 0, -1, 1))
  L <- crossprod(X_disc, c(2, 4) * X_disc)
  L_pinv <- pseudo_inv_laplacian(L)
  expect_equal(L %*% L_pinv %*% L, L)
  expect_equal(L_pinv %*% L %*% L_pinv, L_pinv)
  expect_equal(L_pinv %*% L, t(L_pinv %*% L))
  expect_equal(L %*% L_pinv, t(L %*% L_pinv))

  expect_equal(pseudo_inv_laplacian(matrix(0, 3, 3)), matrix(0, 3, 3))
})

test_that("components", {
  adj <- matrix(FALSE, 5, 5)
  adj[cbind(c(1, 3, 4), c(3, 4, 1))] <- TRUE
  adj <- adj | t(adj)
  expect_equal(components(adj), c(1, 2, 1, 1, 3))
  expect_equal(components(matrix(FALSE, 2, 2)), 1:2)
})

test_that("check_weights", {
  expect_true(check_weights(c(1, 2, 3), 3))
  expect_match(check_weights(c(1, 2), 3), "length 3")
  expect_match(check_weights(c(1, NA, 3), 3), "missing")
  expect_match(check_weights(c(1, Inf, 3), 3), "finite")
  expect_match(check_weights(c("1", "2", "3"), 3), "numeric")

  W <- matrix(c(2, 1, 1, 3), 2, 2)
  expect_true(check_weights(W, 2))
  expect_match(check_weights(W, 3), "3 rows")
  expect_match(check_weights(matrix(1, 2, 3), 2), "2 cols")
  expect_match(check_weights(matrix(c(2, 1, 0, 3), 2, 2), 2), "symmetric")
  expect_match(check_weights(matrix(c(2, NA, NA, 3), 2, 2), 2), "missing")
})

test_that("check_targets with a matrix", {
  X <- make_triangle_contrasts()
  expect_identical(check_targets(all_pairs(3), X), all_pairs(3))
  expect_error(check_targets(matrix(numeric(0), 0, 3), X), "at least 1 row")
  expect_error(check_targets(all_pairs(4), X), "one column per treatment")
  expect_error(check_targets(matrix(c(1, 1, 0), 1), X), "one -1, one \\+1")
})

test_that("check_targets with labels", {
  X <- make_triangle_contrasts()
  expect_identical(
    check_targets(c("A:B", "C:A"), X),
    rbind("A:B" = c(A = -1, B = 1, C = 0), "C:A" = c(A = 1, B = 0, C = -1))
  )
  # Validation errors
  expect_error(check_targets(character(0), X), "length >= 1")
  expect_error(check_targets(c("A:B", NA_character_), X), "missing")
  expect_error(check_targets("A:B", unname(X)), "named treatment columns")
  expect_error(check_targets("A:Z", X), "A:Z")
  expect_error(check_targets("A:A", X), "itself")
  expect_error(check_targets("AB", X), "AB")

  # Treatment names containing ":" are rejected
  X_colon <- X
  colnames(X_colon)[1] <- "A:1"
  expect_error(check_targets("B:C", X_colon), "not contain ':'")
})

test_that("check_level", {
  expect_true(check_level(0.95))
  expect_match(check_level(0), "strictly between")
  expect_match(check_level(1), "strictly between")
  expect_type(check_level(1.5), "character")
  expect_type(check_level(NA_real_), "character")
  expect_type(check_level(c(0.5, 0.9)), "character")
})

test_that("need_package", {
  expect_no_error(need_package("stats"))
  expect_error(need_package("nmacontribNotAPackage"), "install.packages")
})
