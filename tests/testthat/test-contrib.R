test_that("contrib with two treatments", {
  X <- matrix(c(-1, 1), nrow = 1, dimnames = list(NULL, c("A", "B")))
  res <- contrib(X, weights = 4)
  expect_equal(dim(res), c(1L, 1L))
  expect_equal(dimnames(res), list("A:B", "A:B"))
  expect_equal(as.numeric(res), 1)
})

test_that("contrib on a chain", {
  X <- rbind(c(-1, 1, 0), c(0, -1, 1))
  colnames(X) <- c("A", "B", "C")

  # Chain contributions do not depend on positive edge weights
  res <- contrib(X, weights = c(2, 7))
  expected <- rbind(
    "A:B" = c("A:B" = 1, "B:C" = 0),
    "A:C" = c("A:B" = 0.5, "B:C" = 0.5),
    "B:C" = c("A:B" = 0, "B:C" = 1)
  )
  expect_s3_class(res, c("nma_contrib", "matrix", "array"))
  expect_true(is.matrix(res))
  expect_equal(unclass(res), expected)
})

test_that("contrib on a triangle", {
  X <- make_triangle_contrasts()

  # Equal weights: direct = 2/3, each indirect edge = 1/6
  res_eq <- contrib(X, weights = c(1, 1, 1))
  expected_eq <- matrix(
    c(2 / 3, 1 / 6, 1 / 6,
      1 / 6, 2 / 3, 1 / 6,
      1 / 6, 1 / 6, 2 / 3),
    nrow = 3, byrow = TRUE,
    dimnames = list(c("A:B", "A:C", "B:C"), c("A:B", "A:C", "B:C"))
  )
  expect_equal(unclass(res_eq), expected_eq)

  # Unequal weights: w_AB = 2, w_AC = 3, w_BC = 6
  w <- c(2, 3, 6)
  res <- contrib(X, weights = w)
  p_ab <- w[1] / (w[1] + (w[2] * w[3]) / (w[2] + w[3]))
  p_ac <- w[2] / (w[2] + (w[1] * w[3]) / (w[1] + w[3]))
  p_bc <- w[3] / (w[3] + (w[1] * w[2]) / (w[1] + w[2]))

  expected <- rbind(
    "A:B" = c("A:B" = p_ab, "A:C" = (1 - p_ab) / 2, "B:C" = (1 - p_ab) / 2),
    "A:C" = c("A:B" = (1 - p_ac) / 2, "A:C" = p_ac, "B:C" = (1 - p_ac) / 2),
    "B:C" = c("A:B" = (1 - p_bc) / 2, "A:C" = (1 - p_bc) / 2, "B:C" = p_bc)
  )
  expect_equal(unclass(res), expected)
  expect_equal(unname(rowSums(res)), rep(1, 3))
})

test_that("contrib on a loop with a bridge", {
  # Triangle A-B-C plus bridge C-D
  X <- rbind(
    c(-1, 1, 0, 0),
    c(-1, 0, 1, 0),
    c(0, -1, 1, 0),
    c(0, 0, -1, 1)
  )
  colnames(X) <- c("A", "B", "C", "D")
  res <- contrib(X, weights = c(1, 1, 1, 2))

  expect_true(all(res >= 0))
  expect_equal(unname(rowSums(res)), rep(1, nrow(res)))
  # Bridge edge C:D gets 100% for C:D and 0% for comparisons inside A-B-C
  expect_equal(unname(res["C:D", "C:D"]), 1)
  expect_equal(unname(res[c("A:B", "A:C", "B:C"), "C:D"]), c(0, 0, 0))
})

test_that("vector and diagonal matrix weights agree", {
  X <- make_triangle_contrasts()
  w_vec <- c(2, 3, 5)
  expect_equal(contrib(X, w_vec), contrib(X, diag(w_vec)))

  # 3-arm study precision matrix vs pairwise-adjusted edge weights
  # Arm variances vA = 0.1, vB = 0.2, vC = 0.4
  v_arm <- c(0.1, 0.2, 0.4)
  X_base <- rbind(c(-1, 1, 0), c(-1, 0, 1))
  colnames(X_base) <- c("A", "B", "C")
  Sigma <- matrix(c(v_arm[1] + v_arm[2], v_arm[1], v_arm[1], v_arm[1] + v_arm[3]), 2, 2)
  W_prec <- solve(Sigma)

  v_pairs <- c(v_arm[1] + v_arm[2], v_arm[1] + v_arm[3], v_arm[2] + v_arm[3])
  w_pairs <- adjust_pair_weights(0, v_pairs, X, rep("s1", 3))
  expect_equal(contrib(X_base, W_prec), contrib(X, w_pairs))
})

test_that("contrib with custom comparisons", {
  X <- make_triangle_contrasts()
  targets <- rbind(
    rev_ab = c(1, -1, 0),
    ac = c(-1, 0, 1)
  )
  res <- contrib(X, c(1, 1, 1), comparisons = targets)
  expect_equal(rownames(res), c("rev_ab", "ac"))
  expect_equal(unname(res["rev_ab", ]), c(2 / 3, 1 / 6, 1 / 6))
  expect_equal(unname(res["ac", ]), c(1 / 6, 2 / 3, 1 / 6))

  # Unnamed x falls back to integer treatment labels
  X_unnamed <- unname(X)
  res_unnamed <- contrib(X_unnamed, c(1, 1, 1))
  expect_equal(rownames(res_unnamed), c("1:2", "1:3", "2:3"))
  expect_equal(colnames(res_unnamed), c("1:2", "1:3", "2:3"))
})

test_that("contrib errors on bad networks", {
  X <- make_triangle_contrasts()
  expect_error(contrib(matrix(c(1, 1, 0), nrow = 1), 1))
  expect_error(contrib(X, c(1, 1, 1), comparisons = matrix(c(1, 1, 0), nrow = 1)))

  # Negative edge weight
  expect_error(
    contrib(X, c(-1, 2, 2)),
    "Negative weight"
  )

  # Disconnected network: (A, B) and (C, D) with no bridge
  X_disc <- rbind(c(-1, 1, 0, 0), c(0, 0, -1, 1))
  colnames(X_disc) <- c("A", "B", "C", "D")
  expect_error(
    contrib(X_disc, c(1, 1)),
    "No studies connect"
  )
})

test_that("contrib by edge and by study", {
  # Two studies on A:B, one on A:C, one on B:C
  X <- rbind(
    c(-1, 1, 0),
    c(-1, 1, 0),
    c(-1, 0, 1),
    c(0, -1, 1)
  )
  colnames(X) <- c("A", "B", "C")
  fit <- make_custom_fit(
    X = X,
    v = c(0.04, 0.16, 0.09, 0.09),
    study = c("s1", "s2", "s3", "s4"),
    tau = 0.1
  )

  edge_c <- contrib(fit, by = "edge")
  study_c <- contrib(fit, by = "study")

  expect_equal(colnames(edge_c), c("A:B", "A:C", "B:C"))
  expect_equal(sort(colnames(study_c)), c("s1", "s2", "s3", "s4"))
  expect_equal(unname(rowSums(study_c)), rep(1, nrow(study_c)))
  # Studies on A:B sum to the A:B edge contribution in proportion to weights
  expect_equal(study_c[, "s1"] + study_c[, "s2"], edge_c[, "A:B"])
  w_s1 <- 1 / (0.04 + 0.1^2)
  w_s2 <- 1 / (0.16 + 0.1^2)
  expect_equal(study_c[, "s1"] / (study_c[, "s1"] + study_c[, "s2"]),
               setNames(rep(w_s1 / (w_s1 + w_s2), 3), rownames(study_c)))

  # Passing comparisons through ...
  b_sub <- rbind("A:C" = c(-1, 0, 1))
  sub_c <- contrib(fit, comparisons = b_sub)
  expect_equal(nrow(sub_c), 1L)
  expect_equal(sub_c["A:C", ], edge_c["A:C", ])

  # Intervals are ordered by (comparison, source)
  iv_edge <- contrib(fit, by = "edge", interval = TRUE)
  expect_s3_class(iv_edge, "data.frame")
  expect_named(iv_edge, c("comparison", "source", "estimate", "lower", "upper"))
  expect_equal(iv_edge$comparison, rep(rownames(edge_c), each = ncol(edge_c)))
  expect_equal(iv_edge$source, rep(colnames(edge_c), times = nrow(edge_c)))
  expect_equal(iv_edge$estimate, as.vector(t(edge_c)))
  expect_true(all(iv_edge$lower <= iv_edge$estimate + 1e-10))
  expect_true(all(iv_edge$estimate <= iv_edge$upper + 1e-10))

  iv_study <- contrib(fit, by = "study", interval = TRUE)
  expect_equal(iv_study$comparison, rep(rownames(study_c), each = ncol(study_c)))
  expect_equal(iv_study$source, rep(colnames(study_c), times = nrow(study_c)))
  expect_equal(iv_study$estimate, as.vector(t(study_c)))
  expect_true(all(iv_study$lower <= iv_study$upper + 1e-10))

  # Single-row target comparisons with interval = TRUE
  iv_sub <- contrib(fit, comparisons = b_sub, interval = TRUE)
  expect_equal(iv_sub$comparison, rep("A:C", ncol(edge_c)))
  expect_equal(iv_sub$source, colnames(edge_c))
  expect_equal(iv_sub$estimate, unname(as.numeric(sub_c)))

  # Custom n_draws
  iv_small <- contrib(fit, interval = TRUE, n_draws = 5)
  expect_equal(nrow(iv_small), nrow(iv_edge))
  expect_error(contrib(fit, interval = TRUE, n_draws = 1), "n_draws")

  expect_error(contrib(fit, by = "invalid"))
  expect_error(contrib(fit, interval = "yes"))
  for (level in c(-0.1, 0, 1, 1.5)) {
    expect_error(contrib(fit, interval = TRUE, level = level))
  }

  # Class without interval_weights fails fast on interval = TRUE
  no_grid <- structure(unclass(fit), class = "test_no_grid_fit")
  expect_no_error(contrib(no_grid))
  expect_error(contrib(no_grid, interval = TRUE), "no interval_weights")
  expect_error(contrib(no_grid, interval = TRUE, n_draws = 10), "no interval_weights")
})

test_that("contrib on an arm-level fit", {
  arms <- data.frame(
    study = c("s1", "s1", "s1", "s2", "s2", "s3", "s3"),
    trt = c("A", "B", "C", "A", "B", "B", "C"),
    v = c(0.04, 0.09, 0.0625, 0.05, 0.08, 0.06, 0.07),
    re = c(FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE),
    anchor = "A",
    intercept_variance = 0.5
  )
  fit <- make_custom_fit(
    X = empty_contrasts(), v = numeric(0), study = character(0), tau = 0.2, arms = arms
  )

  edge_c <- contrib(fit)
  study_c <- contrib(fit, by = "study")
  expect_equal(unname(rowSums(edge_c)), rep(1, 3))
  expect_equal(sort(colnames(study_c)), c("s1", "s2", "s3"))
  expect_equal(unname(rowSums(study_c)), rep(1, 3))

  iv <- contrib(fit, interval = TRUE)
  expect_equal(iv$estimate, as.vector(t(edge_c)))
  expect_true(all(iv$lower <= iv$estimate + 1e-10 & iv$estimate <= iv$upper + 1e-10))

  H <- hat_matrix(fit)
  expect_equal(H %*% H, H)
  # s3 lacks its anchor, so the prior adds rows A:B and A:C
  expect_equal(
    rownames(H),
    c("s1 A:B", "s1 A:C", "s1 B:C", "s2 A:B", "s3 A:B", "s3 A:C", "s3 B:C")
  )
})

test_that("contrib rejects a negative edge weight", {
  # A three-arm study whose pair variances imply a negative B:C weight
  fit <- make_custom_fit(
    X = make_triangle_contrasts(),
    v = c(1, 1, 2.5),
    study = c("s1", "s1", "s1"),
    tau = 0
  )
  expect_error(contrib(fit), "Negative weight")
})

test_that("contrib with weights on very different scales", {
  # Large trial (se = 0.001), small study (se = 10), and vague prior (sd = 100)
  X <- make_triangle_contrasts()
  closed_form <- function(w) {
    p <- c(
      w[1] / (w[1] + (w[2] * w[3]) / (w[2] + w[3])),
      w[2] / (w[2] + (w[1] * w[3]) / (w[1] + w[3])),
      w[3] / (w[3] + (w[1] * w[2]) / (w[1] + w[2]))
    )
    out <- matrix((1 - p) / 2, 3, 3)
    diag(out) <- p
    out
  }
  for (w in list(c(1e6, 1e-2, 1e-4), c(1e6, 1e-4, 1e-2), c(1e8, 1e-4, 1e-2))) {
    res <- contrib(X, w)
    expect_equal(unclass(unname(res)), closed_form(w), tolerance = 1e-5)
  }
})

test_that("contrib keeps a genuine weak edge", {
  X <- rbind(c(-1, 1, 0), c(0, -1, 1))
  colnames(X) <- c("A", "B", "C")
  res <- contrib(X, c(1e6, 1e-6))
  expect_equal(colnames(res), c("A:B", "B:C"))
  expect_equal(unname(res["A:C", ]), c(0.5, 0.5))
})

test_that("disconnected network error names the comparison", {
  X_disc <- rbind(c(-1, 1, 0, 0), c(0, 0, -1, 1))
  colnames(X_disc) <- c("A", "B", "C", "D")
  expect_error(contrib(X_disc, c(1, 1)), "No studies connect.*A:C")

  # Comparisons within a part are still defined.
  targets <- rbind("A:B" = c(-1, 1, 0, 0), "C:D" = c(0, 0, -1, 1))
  res <- contrib(X_disc, c(1, 1), comparisons = targets)
  expect_equal(unclass(unname(res)), diag(2))
})

test_that("negative study weights with by = 'study'", {
  # A three-arm study with a negative B:C weight, outweighed on B:C by a
  # two-arm study, so the edge weight is positive.
  X <- rbind(make_triangle_contrasts(), c(0, -1, 1))
  colnames(X) <- c("A", "B", "C")
  fit <- make_custom_fit(
    X = X,
    v = c(1, 1, 2.5, 0.1),
    study = c("s1", "s1", "s1", "s2"),
    tau = 0
  )
  e <- nma_weights(fit)
  expect_lt(e$weights[3], 0)

  edge_c <- contrib(fit, by = "edge")
  expect_true(all(edge_c >= 0))
  expect_error(contrib(fit, by = "study"), "Study contributions are undefined")
  expect_error(contrib(fit, by = "study"), "s1")
})

test_that("contrib checks weights and comparisons", {
  X <- make_triangle_contrasts()
  expect_error(contrib(X, c(1, 1)), "length 3")
  expect_error(contrib(X, c(1, NA, 1)), "missing")
  expect_error(contrib(X, c(1, Inf, 1)), "finite")
  expect_error(contrib(X, diag(2)), "3 rows")
  expect_error(contrib(X, matrix(c(1, 0, 0, 1, 1, 0, 0, 0, 1), 3)), "symmetric")
  expect_error(contrib(X, list(c(1, 1, 1))), "numeric")
  expect_error(contrib(X, c(1, 1, 1), comparisons = all_pairs(4)), "one column per treatment")

  expect_error(contrib(X, c(1, 1, 1), b = all_pairs(3)), "must be empty")
  expect_error(contrib(X, c(1, 1, 1), by = "study"), "must be empty")
  fit <- make_custom_fit()
  expect_error(contrib(fit, b = all_pairs(3)), "must be empty")
  expect_error(contrib(fit, bb = all_pairs(3)), "must be empty")
})

test_that("contrib with character comparisons", {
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
  expect_error(contrib(X, w, comparisons = "A:Z"), "A:Z")
  expect_error(contrib(X, w, comparisons = "A:A"), "itself")
  expect_error(contrib(X, w, comparisons = NA_character_), "missing")
  expect_error(contrib(X, w, comparisons = character()), "length >= 1")
  expect_error(contrib(unname(X), w, comparisons = "A:B"), "named treatment columns")

  expect_error(contrast_matrix("A:1", "B"), "not contain ':'")
  X_colon <- X
  colnames(X_colon)[1] <- "A:1"
  expect_error(contrib(X_colon, w, "B:C"), "not contain ':'")
})

test_that("subsetting keeps the class for matrices", {
  X <- rbind(c(-1, 1, 0), c(0, -1, 1))
  colnames(X) <- c("A", "B", "C")
  res <- contrib(X, weights = c(1, 2))

  sub <- res[, 1:2]
  expect_s3_class(sub, c("nma_contrib", "matrix", "array"))
  expect_identical(unclass(sub), unclass(res)[, 1:2])
  expect_s3_class(res[1, , drop = FALSE], "nma_contrib")

  expect_false(inherits(res[1, ], "nma_contrib"))
  expect_identical(res[1, ], unclass(res)[1, ])
  expect_identical(res[2, 2], unclass(res)[2, 2])
})

test_that("print.nma_contrib", {
  X <- rbind(c(-1, 1, 0), c(0, -1, 1))
  colnames(X) <- c("A", "B", "C")
  res <- contrib(X, weights = c(1, 1))
  expect_s3_class(res, c("nma_contrib", "matrix", "array"))

  out <- capture.output(ret <- print(res))
  expect_identical(ret, res)
  expect_true(any(grepl("1\\.000", out)))
  expect_true(any(grepl("0\\.500", out)))
  expect_true(any(grepl("\\.", out)))

  out2 <- capture.output(print(res, digits = 2, zero.print = ""))
  expect_true(any(grepl("0\\.50", out2)))
  expect_false(any(grepl("\\s\\.(\\s|$)", out2)))
})

test_that("format and as.matrix for intervals", {
  # Triangle A-B-C plus bridge C-D so some cells are exact zeros and some vary with tau
  X <- rbind(
    c(-1, 1, 0, 0),
    c(-1, 0, 1, 0),
    c(0, -1, 1, 0),
    c(0, 0, -1, 1)
  )
  colnames(X) <- c("A", "B", "C", "D")
  fit <- make_custom_fit(
    X = X,
    v = c(0.04, 0.16, 0.09, 0.05),
    study = c("s1", "s2", "s3", "s4"),
    tau = 0.2
  )

  iv <- contrib(fit, interval = TRUE, level = 0.90)
  expect_s3_class(iv, c("nma_contrib_interval", "data.frame"))
  expect_equal(attr(iv, "level"), 0.90)

  m <- format(iv)
  expect_true(is.matrix(m))
  expect_s3_class(m, "noquote")
  expect_equal(names(class(m)), "right")
  expect_equal(rownames(m), unique(iv$comparison))
  expect_equal(colnames(m), unique(iv$source))

  expect_equal(unclass(m)["A:B", "C:D"], ".")
  expect_equal(unclass(m)["C:D", "C:D"], "1.00 (1.00, 1.00)")

  row_ab <- iv[iv$comparison == "A:B" & iv$source == "A:B", ]
  expect_equal(
    unclass(m)["A:B", "A:B"],
    sprintf("%.2f (%.2f, %.2f)", row_ab$estimate, row_ab$lower, row_ab$upper)
  )

  m3 <- format(iv, digits = 3, zero.print = "")
  expect_equal(unclass(m3)["A:B", "C:D"], "")
  expect_equal(
    unclass(m3)["A:B", "A:B"],
    sprintf("%.3f (%.3f, %.3f)", row_ab$estimate, row_ab$lower, row_ab$upper)
  )

  out <- capture.output(print(m[, 1:2]))
  expect_false(any(grepl('"', out)))
  expect_true(any(grepl("\\(", out)))

  sub_iv <- subset(iv, comparison %in% c("C:D", "A:B"))
  expect_s3_class(sub_iv, c("nma_contrib_interval", "data.frame"))
  m_sub <- format(sub_iv)
  expect_equal(rownames(m_sub), c("A:B", "C:D"))
  expect_equal(unclass(m_sub), unclass(m)[c("A:B", "C:D"), ])

  sparse_iv <- iv[c(1L, nrow(iv)), ]
  m_sparse <- format(sparse_iv)
  expect_equal(dim(m_sparse), c(2L, 2L))
  expect_true(is.na(m_sparse[1L, 2L]))
  expect_true(is.na(m_sparse[2L, 1L]))

  # Non-zero upper bound with zero estimate/lower should not collapse to zero.print
  partial_zero <- new_nma_contrib_interval(
    data.frame(
      comparison = "A:B",
      source = "A:B",
      estimate = 0,
      lower = 0,
      upper = 0.04
    )
  )
  expect_equal(unclass(format(partial_zero))["A:B", "A:B"], "0.00 (0.00, 0.04)")

  m_empty <- format(iv[0L, ])
  expect_equal(dim(m_empty), c(0L, 0L))
  expect_s3_class(m_empty, "noquote")

  expect_error(format(iv, foo = 3), "must be empty")

  # as.matrix() gives plain numeric matrices of each bound in the same layout
  est <- as.matrix(iv)
  expect_true(is.matrix(est))
  expect_type(est, "double")
  expect_null(attr(est, "class"))
  expect_equal(dimnames(est), dimnames(unclass(m)))
  expect_equal(est, unclass(contrib(fit)), ignore_attr = TRUE)
  expect_equal(est["A:B", "A:B"], row_ab$estimate)
  expect_equal(est["A:B", "C:D"], 0)
  expect_equal(as.matrix(iv, "lower")["A:B", "A:B"], row_ab$lower)
  expect_equal(as.matrix(iv, value = "upper")["A:B", "A:B"], row_ab$upper)

  expect_equal(as.matrix(sub_iv), est[c("A:B", "C:D"), ])
  est_sparse <- as.matrix(sparse_iv)
  expect_equal(dim(est_sparse), c(2L, 2L))
  expect_true(is.na(est_sparse[1L, 2L]))
  expect_true(is.na(est_sparse[2L, 1L]))

  est_empty <- as.matrix(iv[0L, ])
  expect_equal(dim(est_empty), c(0L, 0L))
  expect_type(est_empty, "double")

  expect_error(as.matrix(iv, foo = 3), "must be empty")
  expect_error(as.matrix(iv, "median"), "should be one of")
})

test_that("print.nma_contrib_interval", {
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

  # Non-integer percentage, singular counts, and missing/invalid level
  iv_pct <- contrib(fit, interval = TRUE, level = 0.975)
  out_pct <- capture.output(print(iv_pct))
  expect_match(out_pct[1], "^# 97\\.5% contribution intervals$")

  iv_1x1 <- iv[1L, ]
  out_1x1 <- capture.output(print(iv_1x1))
  expect_match(out_1x1[1], "^# 95% contribution intervals$")

  iv_nolevel <- iv
  attr(iv_nolevel, "level") <- NULL
  expect_match(capture.output(print(iv_nolevel))[1], "^# Contribution intervals$")

  # ... is forwarded to print()
  out_max <- capture.output(print(iv, max = 3))
  expect_true(any(grepl("omitted", out_max)))

  # Row subsets print as a compact table
  out_row <- capture.output(print(iv[iv$comparison == "A:B", ]))
  expect_match(out_row[1], "^# 95% contribution intervals$")

  # Frames missing columns fall back to plain data.frame printing
  iv_cols <- iv[, c("comparison", "estimate")]
  out_cols <- capture.output(ret_cols <- print(iv_cols))
  expect_identical(ret_cols, iv_cols)
  expect_false(any(grepl("^# .*contribution intervals", out_cols)))
  expect_match(out_cols[1], "comparison\\s+estimate")
})

test_that("contrib on a plain list", {
  X <- make_triangle_contrasts()
  plain_fixed <- list(X = X, weights = c(2, 3, 1), study = letters[1:3])
  expect_identical(contrib(plain_fixed), contrib(X, c(2, 3, 1)))
  expect_equal(unname(rowSums(contrib(plain_fixed, by = "study"))), rep(1, 3))

  # interval = TRUE without interval_weights fails fast
  expect_error(contrib(plain_fixed, interval = TRUE), "no interval_weights")

  # Plain list with weight_draws() passes straight into contrib() and hat_matrix()
  v <- c(0.04, 0.09, 0.0625)
  w_fn <- function(tau) 1 / (v + tau^2)
  taus <- seq(0.05, 0.4, length.out = 20)
  res <- list(
    X = X,
    weights = w_fn(stats::median(taus)),
    study = c("s1", "s2", "s3"),
    interval_weights = weight_draws(w_fn, taus)
  )
  expect_equal(unname(rowSums(contrib(res))), rep(1, 3))
  iv <- contrib(res, interval = TRUE)
  expect_s3_class(iv, "nma_contrib_interval")
  expect_equal(hat_matrix(res) %*% hat_matrix(res), hat_matrix(res))
})

test_that("draws give quantiles, grids give a range", {
  X <- make_triangle_contrasts()
  v <- c(0.04, 0.16, 0.09)
  study <- c("s1", "s2", "s3")
  w_fn <- function(tau) 1 / (v + tau^2)
  vals <- seq(0.1, 0.5, length.out = 21)

  res_samples <- list(
    X = X, weights = w_fn(0.0), study = study,
    interval_weights = weight_draws(w_fn, vals)
  )
  res_grid <- list(
    X = X, weights = w_fn(0.0), study = study,
    interval_weights = weight_grid(w_fn, function(level) c(0.1, 0.5))
  )

  iv_samp_95 <- contrib(res_samples, interval = TRUE, level = 0.95)
  iv_samp_50 <- contrib(res_samples, interval = TRUE, level = 0.50)
  iv_fn <- contrib(res_grid, interval = TRUE, level = 0.50, n_draws = 21)

  # Changing level changes sample intervals
  expect_true(any(iv_samp_50$lower > iv_samp_95$lower))
  expect_true(any(iv_samp_50$upper < iv_samp_95$upper))

  # Grid takes full range AND includes estimate (tau = 0.0 outside [0.1, 0.5])
  expect_true(all(iv_fn$lower <= iv_fn$estimate + 1e-10))
  expect_true(all(iv_fn$estimate <= iv_fn$upper + 1e-10))
  expect_true(any(iv_fn$lower < iv_samp_95$lower | iv_fn$upper > iv_samp_95$upper))

  # Region function with `...` is called with (level) and expanded to n_draws points
  res_dots <- list(
    X = X, weights = w_fn(0.0), study = study,
    interval_weights = weight_grid(w_fn, function(level, ...) c(0.1, 0.5))
  )
  expect_identical(contrib(res_dots, interval = TRUE, level = 0.50, n_draws = 21), iv_fn)
})

test_that("thinning draws", {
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

  # Short numeric vector (<= n_draws): uses all draws directly, no upsampling
  short_num <- c(1, 2, 3, 4)
  contrib(mk(short_num), interval = TRUE, n_draws = 10)
  expect_identical(unlist(seen), short_num)

  # Long numeric vector (> n_draws): uses quantile(draws, ppoints(n_draws))
  long_num <- seq(1, 10, length.out = 30)
  contrib(mk(long_num), interval = TRUE, n_draws = 5)
  expect_identical(
    unlist(seen),
    stats::quantile(long_num, stats::ppoints(5), names = FALSE)
  )

  # List draws: all draws when <= n_draws, evenly spaced indices when > n_draws
  long_list <- as.list(seq(1, 10, length.out = 10))
  contrib(mk(long_list), interval = TRUE, n_draws = 10)
  expect_identical(seen, long_list)
  contrib(mk(long_list), interval = TRUE, n_draws = 4)
  expect_identical(seen, long_list[round(seq(1, 10, length.out = 4))])

  # Data frame draws: evenly spaced indices when > n_draws
  df <- data.frame(a = seq(1, 10, length.out = 10))
  contrib(mk(df), interval = TRUE, n_draws = 4)
  expected_idx <- round(seq(1, 10, length.out = 4))
  expect_identical(seen, lapply(expected_idx, function(i) list(a = df$a[i])))
})

test_that("weights are computed once per draw", {
  fit <- make_working_fit()
  draws <- fit$draws
  for (by in c("edge", "study")) {
    n_calls <- 0L
    counting_fn <- function(th) {
      n_calls <<- n_calls + 1L
      th
    }

    # plug_in: lazy, the draws are only used for intervals
    fit$draws <- weight_draws(counting_fn, draws, point = "plug_in")
    expected <- contrib(fit$X, fit$weights)
    if (by == "study") expected <- edge_to_study_contrib(expected, fit$X, fit$weights, fit$study)
    expect_identical(contrib(fit, by = by), expected)
    expect_identical(n_calls, 0L) # lazy: not called when interval = FALSE
    iv <- contrib(fit, interval = TRUE, by = by)
    expect_identical(n_calls, length(draws)) # once per draw
    expect_identical(iv$estimate, as.vector(t(expected)))
    expect_true(any(iv$lower < iv$upper))

    # mean (default): the point estimate needs every draw, once each
    n_calls <- 0L
    fit$draws <- weight_draws(counting_fn, draws)
    est <- contrib(fit, by = by)
    expect_identical(n_calls, length(draws))
    n_calls <- 0L
    iv <- contrib(fit, interval = TRUE, by = by)
    expect_identical(n_calls, length(draws))
    expect_identical(iv$estimate, as.vector(t(est)))
  }

  # Invalid weights for a draw names its index and attributes call to contrib()
  fit$draws <- weight_draws(
    function(th) if (identical(th, draws[[2]])) NA_real_ else th,
    draws
  )
  err <- expect_error(contrib(fit, interval = TRUE), "draw 2")
  expect_identical(conditionCall(err), quote(contrib(fit, interval = TRUE)))
})

test_that("edge contributions without study labels", {
  fit <- make_precision_fit()
  expect_identical(contrib(fit), contrib(fit$X, fit$weights))
  iv <- contrib(fit, interval = TRUE)
  expect_true(any(iv$lower < iv$upper))
  fit$study <- letters[1:3]
  expect_error(contrib(fit, by = "study"), "weight vector")
  fit$weights <- diag(fit$weights)
  err <- expect_error(contrib(fit, by = "study", interval = TRUE), "weight vector")
  expect_identical(conditionCall(err), quote(contrib(fit, by = "study", interval = TRUE)))
  fit$study <- NULL
  expect_error(contrib(fit, by = "study"), "study.*labels")
})

test_that("a single draw gives zero-width intervals", {
  X1 <- make_triangle_contrasts()[1, 1:2, drop = FALSE]
  for (d in list(
    list(2),
    weight_draws(identity, 2),
    weight_grid(identity, function(level) c(2, 2))
  )) {
    res <- list(X = X1, weights = 2, interval_weights = d)
    iv <- contrib(res, interval = TRUE)
    expect_identical(iv$lower, iv$estimate)
    expect_identical(iv$upper, iv$estimate)
  }
})

test_that("zero-weight edges are aligned by name across draws", {
  fit <- make_working_fit()
  fit$weights <- c(1, 1, 0)
  fit$draws <- list(c(0, 1, 1))
  iv <- contrib(fit, interval = TRUE)
  expect_true(all(iv$estimate[iv$source == "B:C"] == 0))
  expect_true(all(iv$upper[iv$source == "A:B"] == 0))
  expect_equal(iv$upper[iv$source == "B:C" & iv$comparison == "B:C"], 1)
})

test_that("a draw that disconnects the network is caught", {
  X <- contrast_matrix(c("A", "B"), c("B", "C"))
  fit <- list(X = X, weights = c(1, 1), interval_weights = list(c(1, 1), c(1, 0)))
  expect_error(contrib(fit, interval = TRUE), "No studies connect")
})

test_that("interval limits match quantile() and the range of the draws", {
  X <- make_triangle_contrasts()
  set.seed(1)
  draws <- replicate(37, runif(3, 0.5, 5), simplify = FALSE)
  each <- sapply(draws, function(w) as.vector(t(contrib(X, w))))

  fit <- list(X = X, weights = c(1, 2, 3), interval_weights = draws)
  iv <- contrib(fit, interval = TRUE, level = 0.8)
  expect_equal(iv$lower, apply(each, 1, stats::quantile, 0.1, names = FALSE))
  expect_equal(iv$upper, apply(each, 1, stats::quantile, 0.9, names = FALSE))

  fit$interval_weights <- weight_grid(function(i) draws[[i]], function(level) c(1, 37))
  iv <- contrib(fit, interval = TRUE, n_draws = 37)
  est <- as.vector(t(contrib(X, c(1, 2, 3))))
  expect_equal(iv$lower, pmin(apply(each, 1, min), est))
  expect_equal(iv$upper, pmax(apply(each, 1, max), est))
})

# Cell-wise mean of per-draw contributions, counting missing sources as 0.
mean_contrib <- function(X, ws, study = NULL, by = "edge") {
  per_draw <- lapply(ws, function(w) {
    cm <- contrib(X, w)
    if (by == "study") cm <- edge_to_study_contrib(cm, X, w, study)
    unclass(cm)
  })
  sources <- Reduce(union, lapply(per_draw, colnames))
  aligned <- lapply(per_draw, function(m) {
    out <- matrix(0, nrow(m), length(sources), dimnames = list(rownames(m), sources))
    out[, colnames(m)] <- m
    out
  })
  Reduce(`+`, aligned) / length(aligned)
}

test_that("weight_draws() point estimate is the posterior mean", {
  X <- make_triangle_contrasts()
  study <- c("s1", "s2", "s3")
  v <- c(0.04, 0.16, 0.09)
  # Vector-valued parameter: one tau per study
  w_fn <- function(th) 1 / (v + th^2)
  set.seed(1)
  draws <- matrix(abs(rnorm(30, 0.2, 0.15)), ncol = 3)
  res <- list(
    X = X, weights = w_fn(c(0, 0, 0)), study = study,
    interval_weights = weight_draws(w_fn, draws)
  )
  ws <- lapply(seq_len(nrow(draws)), function(i) w_fn(draws[i, ]))
  for (by in c("edge", "study")) {
    est <- contrib(res, by = by)
    expect_s3_class(est, "nma_contrib")
    expect_equal(unclass(est), mean_contrib(X, ws, study, by))
    expect_equal(unname(rowSums(est)), rep(1, nrow(est)))
    iv <- contrib(res, by = by, interval = TRUE)
    expect_equal(iv$estimate, as.vector(t(unclass(est))))
  }

  # n_draws thins the draws the mean uses
  est3 <- contrib(res, n_draws = 3)
  idx <- round(seq(1, nrow(draws), length.out = 3))
  expect_equal(unclass(est3), mean_contrib(X, ws[idx]))
})

test_that("posterior mean counts a missing edge as 0", {
  X <- make_triangle_contrasts()
  ws <- list(c(1, 1, 0), c(1, 1, 1), c(2, 1, 3))
  res <- list(X = X, weights = c(1, 1, 1), interval_weights = weight_draws(identity, ws))
  est <- contrib(res)
  expect_equal(unclass(est), mean_contrib(X, ws))
  expect_equal(unname(rowSums(est)), rep(1, 3))
  iv <- contrib(res, interval = TRUE)
  expect_equal(iv$estimate, as.vector(t(unclass(est))))
})

test_that("plug_in, plain lists and grids keep the plug-in estimate", {
  X <- make_triangle_contrasts()
  v <- c(0.04, 0.16, 0.09)
  w_fn <- function(tau) 1 / (v + tau^2)
  taus <- seq(0.1, 0.5, length.out = 21)
  plug <- contrib(X, w_fn(0.2))
  for (iw in list(
    weight_draws(w_fn, taus, point = "plug_in"),
    lapply(taus, w_fn),
    weight_grid(w_fn, function(level) c(0.1, 0.5))
  )) {
    res <- list(X = X, weights = w_fn(0.2), interval_weights = iw)
    expect_identical(contrib(res), plug)
    iv <- contrib(res, interval = TRUE)
    expect_identical(iv$estimate, as.vector(t(plug)))
  }

  # Plain-list and plug_in draws give the same intervals
  iv_list <- contrib(list(X = X, weights = w_fn(0.2), interval_weights = lapply(taus, w_fn)), interval = TRUE)
  iv_plug <- contrib(
    list(X = X, weights = w_fn(0.2), interval_weights = weight_draws(w_fn, taus, point = "plug_in")),
    interval = TRUE
  )
  expect_identical(iv_list, iv_plug)

  # Wrapping a plain list gives the mean
  res_wrap <- list(X = X, weights = w_fn(0.2), interval_weights = weight_draws(identity, lapply(taus, w_fn)))
  expect_equal(unclass(contrib(res_wrap)), mean_contrib(X, lapply(taus, w_fn)))
})
