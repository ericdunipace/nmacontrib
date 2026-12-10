test_that("check_nma_weights", {
  X <- make_triangle_contrasts()
  fixed <- list(X = X, weights = c(2, 3, 1), study = letters[1:3])
  expect_identical(check_nma_weights(fixed), fixed)

  # Factor study is coerced to character; study is optional
  fixed_fac <- modifyList(fixed, list(study = factor(letters[1:3])))
  expect_identical(check_nma_weights(fixed_fac)$study, letters[1:3])
  fixed_nostudy <- list(X = X, weights = c(2, 3, 1))
  expect_identical(check_nma_weights(fixed_nostudy), fixed_nostudy)

  # Non-list, unnamed, duplicate names, unknown/misspelled fields
  expect_error(check_nma_weights(1), "list")
  expect_error(check_nma_weights(list(X, c(2, 3, 1))), "names")
  expect_error(check_nma_weights(list(X = X, weights = c(2, 3, 1), weights = c(2, 3, 1))), "unique")
  for (bad_field in c("w", "grid", "probs", "draw", "draws", "studies", "estimate")) {
    bad <- c(fixed_nostudy, stats::setNames(list(1), bad_field))
    expect_error(check_nma_weights(bad), paste0("subset.*", bad_field))
  }

  # Missing required fields
  expect_error(check_nma_weights(list(X = X)), "weights")
  expect_error(check_nma_weights(list(weights = c(2, 3, 1))), "X")

  # Invalid X, weights, study
  for (bad_X in list(empty_contrasts(), unname(X), make_triangle_contrasts(c("A", "A", "B")))) {
    expect_error(check_nma_weights(list(X = bad_X, weights = c(2, 3, 1))), "X")
  }
  expect_error(check_nma_weights(list(X = X, weights = c(1, Inf, 2))), "weights")
  expect_error(check_nma_weights(list(X = X, weights = identity)), "weights")
  for (bad_study in list("one", list(1, 2, 3), c("a", NA, "b"), matrix(1:3))) {
    expect_error(check_nma_weights(list(X = X, weights = c(2, 3, 1), study = bad_study)), "study")
  }

  # Valid interval_weights: plain list, weight_draws(), weight_grid(), no_interval_draws()
  expect_no_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = list(c(1, 2, 3))))))
  expect_no_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = weight_draws(identity, list(c(1, 2, 3)))))))
  expect_no_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = weight_grid(identity, function(level) c(0, 1))))))
  expect_no_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = weight_grid(identity, function(...) c(0, 1))))))
  expect_no_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = no_interval_draws("nope")))))

  # Invalid interval_weights in check_nma_weights (including eager validation on interval = FALSE)
  for (bad_iw in list(
    numeric(0),
    c(1, 2, 3),
    list(),
    data.frame(a = 1:2),
    matrix(1:4, 2, 2),
    function(level, n) list(c(1, 2, 3))
  )) {
    expect_error(check_nma_weights(c(fixed_nostudy, list(interval_weights = bad_iw))), "interval_weights")
  }
  expect_error(
    contrib(list(X = X, weights = c(2, 3, 1), interval_weights = list())),
    "interval_weights"
  )
})

test_that("weight_draws and weight_grid arguments", {
  expect_error(weight_draws(1, 1:3), "fn")
  expect_no_error(weight_draws(function(...) 1, 1:3))
  expect_identical(weight_draws(identity, 1:3)$point, "mean")
  expect_identical(weight_draws(identity, 1:3, point = "plug_in")$point, "plug_in")
  expect_error(weight_draws(identity, 1:3, point = "median"), "point")
  for (bad_samples in list(
    numeric(0),
    list(),
    data.frame(a = numeric(0)),
    matrix(numeric(0), 0, 2),
    NULL
  )) {
    expect_error(weight_draws(identity, bad_samples), "samples")
  }

  expect_error(weight_grid(1, function(level) c(0, 1)), "fn")
  expect_error(weight_grid(identity, 1), "region")
  expect_no_error(weight_grid(identity, function(level) c(0, 1)))
  expect_no_error(weight_grid(identity, function(...) c(0, 1)))
})

test_that("draws as vector, list, matrix or data frame", {
  # Atomic vector
  expect_identical(draws_to_list(c(0.1, 0.2)), list(0.1, 0.2))
  # List
  expect_identical(draws_to_list(list(a = c(1, 2), b = c(3, 4))), list(a = c(1, 2), b = c(3, 4)))
  # 1-column data frame preserves column name
  df1 <- data.frame(tau = c(0.1, 0.2))
  expect_identical(draws_to_list(df1), list(list(tau = 0.1), list(tau = 0.2)))
  # Multi-column data frame
  df2 <- data.frame(a = c(1, 2), b = c(3, 4))
  expect_identical(draws_to_list(df2), list(list(a = 1, b = 3), list(a = 2, b = 4)))
  # Named matrix rows (including 1-column matrices)
  m_named <- rbind(c(1, 2), c(3, 4))
  colnames(m_named) <- c("x", "y")
  expect_identical(draws_to_list(m_named), list(c(x = 1, y = 2), c(x = 3, y = 4)))
  m1_named <- matrix(c(0.1, 0.2), ncol = 1, dimnames = list(NULL, "a"))
  expect_identical(draws_to_list(m1_named), list(c(a = 0.1), c(a = 0.2)))
  # Unnamed matrix rows
  m_unnamed <- unname(m_named)
  expect_identical(draws_to_list(m_unnamed), list(c(1, 2), c(3, 4)))
  expect_identical(draws_to_list(unname(m1_named)), list(0.1, 0.2))
})

test_that("nma_weights on lists and other classes", {
  X <- make_triangle_contrasts()
  plain <- list(X = X, weights = c(2, 3, 1))
  expect_identical(nma_weights(plain), plain)
  expect_error(nma_weights(plain, extra = 1), "must be empty")

  # Classed objects inheriting from "list" do not accidentally match nma_weights.list
  classed_list <- structure(plain, class = c("my_unknown_fit", "list"))
  expect_error(nma_weights(classed_list), "my_unknown_fit")
  expect_error(nma_weights(classed_list), "extending")

  # Unsupported non-list objects
  obj <- structure(list(), class = "unknown_model")
  expect_error(contrib(obj), "unknown_model")
  expect_error(hat_matrix(obj), "unknown_model")
  expect_error(contrib(classed_list), "my_unknown_fit")
})

test_that("gaussian_weights", {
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

  grid_fn <- function(level) c(0, 0.5)
  res_fn <- gaussian_weights(d, 0.1, draws = grid_fn)
  expect_s3_class(res_fn$interval_weights, "nma_weight_grid")
  expect_identical(res_fn$interval_weights$region, grid_fn)
  expect_identical(ls(environment(res_fn$interval_weights$fn)), "d")
})

test_that("contrast_matrix", {
  # Basic construction: to gets +1, from gets -1, rownames are from:to
  X <- contrast_matrix(c("A", "A", "B"), c("B", "C", "C"))
  expect_identical(colnames(X), c("A", "B", "C"))
  expect_identical(rownames(X), c("A:B", "A:C", "B:C"))
  expect_identical(unname(X), rbind(c(-1, 1, 0), c(-1, 0, 1), c(0, -1, 1)))

  # Recycling length-1 from or to
  X_from1 <- contrast_matrix("Placebo", c("B", "C"))
  expect_identical(rownames(X_from1), c("Placebo:B", "Placebo:C"))
  expect_identical(colnames(X_from1), c("B", "C", "Placebo"))
  expect_identical(X_from1[, "Placebo"], c("Placebo:B" = -1, "Placebo:C" = -1))
  expect_identical(X_from1["Placebo:B", "B"], 1)

  X_to1 <- contrast_matrix(c("B", "C"), "Placebo")
  expect_identical(rownames(X_to1), c("B:Placebo", "C:Placebo"))
  expect_identical(X_to1[, "Placebo"], c("B:Placebo" = 1, "C:Placebo" = 1))

  # Custom treatments order
  X_ord <- contrast_matrix("Placebo", c("B", "C"), treatments = c("Placebo", "C", "B", "D"))
  expect_identical(colnames(X_ord), c("Placebo", "C", "B", "D"))
  expect_identical(X_ord["Placebo:B", ], c(Placebo = -1, C = 0, B = 1, D = 0))

  # Zero-row matrix with explicit treatments has NULL rownames
  X_zero <- contrast_matrix(character(), character(), treatments = c("Placebo", "B", "C"))
  expect_identical(dim(X_zero), c(0L, 3L))
  expect_identical(colnames(X_zero), c("Placebo", "B", "C"))
  expect_null(rownames(X_zero))

  # Factor and integer inputs
  X_fac <- contrast_matrix(factor(c("A", "A")), factor(c("B", "C")))
  expect_identical(colnames(X_fac), c("A", "B", "C"))
  X_int <- contrast_matrix(c(1L, 1L), c(2L, 3L))
  expect_identical(colnames(X_int), c("1", "2", "3"))

  # Validation errors
  expect_error(contrast_matrix(c("A", "B"), c("C", "D", "E")), "same length")
  expect_error(contrast_matrix("A", character()), "same length")
  expect_error(contrast_matrix(c("A", "B"), c("A", "C")), "itself")
  expect_error(contrast_matrix("A", "Z", treatments = c("A", "B")), "subset")
  expect_error(contrast_matrix("A", "B", treatments = c("A", "A", "B")), "unique")
  expect_error(contrast_matrix("A", "B", treatments = character()), "length >= 1")
  expect_error(contrast_matrix(character(), character()), "treatments")
})

test_that("comparisons are matched by column name", {
  X <- contrast_matrix(
    from = c("Placebo", "Placebo", "B", "C"),
    to = c("B", "C", "C", "D"),
    treatments = c("Placebo", "B", "C", "D")
  )
  w <- c(2, 3, 1, 4)

  # Subset of columns and permuted column order
  b_sub <- contrast_matrix("Placebo", c("C", "D"))
  expect_identical(colnames(b_sub), c("C", "D", "Placebo"))

  b_full <- contrast_matrix("Placebo", c("C", "D"), treatments = colnames(X))
  expect_identical(contrib(X, w, comparisons = b_sub), contrib(X, w, comparisons = b_full))
  expect_identical(hat_matrix(X, w, comparisons = b_sub), hat_matrix(X, w, comparisons = b_full))

  # Also works through a fitted object / plain list
  res <- list(X = X, weights = w, study = paste0("s", 1:4))
  expect_identical(contrib(res, comparisons = b_sub), contrib(res, comparisons = b_full))
  expect_identical(hat_matrix(res, comparisons = b_sub), hat_matrix(res, comparisons = b_full))

  # Unknown treatment names error
  b_bad <- contrast_matrix("Placebo", "Unknown")
  expect_error(contrib(X, w, comparisons = b_bad), "subset")
  expect_error(hat_matrix(X, w, comparisons = b_bad), "subset")

  # Named comparisons against unnamed or duplicate-named X errors
  expect_error(contrib(unname(X), w, comparisons = b_sub), "unnamed")
  expect_error(hat_matrix(unname(X), w, comparisons = b_sub), "unnamed")
  X_dup <- X
  colnames(X_dup) <- c("Placebo", "B", "B", "D")
  expect_error(contrib(X_dup, w, comparisons = b_sub), "unique")
  expect_error(hat_matrix(X_dup, w, comparisons = b_sub), "unique")

  # Unnamed comparisons keeps positional matching
  b_pos <- unname(b_full)
  expect_equal(unname(contrib(X, w, comparisons = b_pos)), unname(contrib(X, w, comparisons = b_full)))
  expect_equal(unname(hat_matrix(X, w, comparisons = b_pos)), unname(hat_matrix(X, w, comparisons = b_full)))
})
