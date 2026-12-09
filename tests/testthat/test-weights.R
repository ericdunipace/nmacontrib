test_that("adjust_pair_weights for two-arm studies", {
  X <- make_triangle_contrasts()
  v <- c(0.1, 0.2, 0.5)
  study <- c("s1", "s2", "s3")

  expect_equal(adjust_pair_weights(0, v, X, study), 1 / v)
  expect_equal(adjust_pair_weights(0.04, v, X, study), 1 / (v + 0.04))

  # Zero total variance gives weight 0 rather than Inf
  expect_equal(adjust_pair_weights(0, c(0, 0.2, 0.5), X, study), c(0, 5, 2))
})

test_that("adjust_pair_weights for multi-arm studies", {
  # 4-arm study with known arm variances
  v_arm <- c(0.1, 0.2, 0.3, 0.5)
  tau2 <- 0.05
  X <- all_pairs(4)
  colnames(X) <- c("A", "B", "C", "D")
  ends <- contrast_ends(X)
  v_pairs <- v_arm[ends$from] + v_arm[ends$to]
  study <- rep("s1", nrow(X))

  w <- adjust_pair_weights(tau2, v_pairs, X, study)
  L_reduced <- crossprod(X, w * X)

  # Exact covariance of contrasts against arm 1 (B-A, C-A, D-A):
  # Var(y_j - y_1) = v_1 + v_j + tau2; Cov(y_j - y_1, y_k - y_1) = v_1 + tau2 / 2
  X_base <- rbind(c(-1, 1, 0, 0), c(-1, 0, 1, 0), c(-1, 0, 0, 1))
  Sigma <- matrix(v_arm[1] + tau2 / 2, 3, 3)
  diag(Sigma) <- v_arm[1] + v_arm[-1] + tau2
  L_exact <- t(X_base) %*% solve(Sigma) %*% X_base

  expect_equal(unname(L_reduced), L_exact)

  # Row permutation invariance
  perm <- c(4, 1, 6, 2, 5, 3)
  w_perm <- adjust_pair_weights(tau2, v_pairs[perm], X[perm, ], study[perm])
  expect_equal(w_perm, w[perm])
})

test_that("arm_weights", {
  arms <- make_arms_data()$arms
  trts <- c("A", "B", "C")

  w0 <- arm_weights(arms, trts, 0)
  w1 <- arm_weights(arms, trts, 1)
  expect_identical(w0$X, w1$X)
  expect_identical(w0$study, w1$study)
  expect_false(isTRUE(all.equal(w0$w, w1$w)))
  # a1 has A and C; a2 lacks its anchor A but has an informative prior.
  expect_equal(w0$study, c("a1", "a2", "a2", "a2"))
  expect_equal(edge_labels(w0$X), c("A:C", "A:B", "A:C", "B:C"))

  # Two arms with fixed effects and a flat prior: the inverse of the summed variances
  expect_equal(w0$w[1], 1 / (0.04 + 0.09))
  # With fixed effects, w_kl = p_k p_l / (sum(p) + q), and an arm's weight to an
  # absent anchor is p_k q / (sum(p) + q).
  p <- 1 / c(0.05, 0.06)
  q <- 1 / 0.25
  expect_equal(w0$w[2:4], c(p[1] * q, p[2] * q, p[1] * p[2]) / (sum(p) + q))

  # A flat prior drops the pairs with an absent anchor.
  arms$intercept_variance <- Inf
  expect_equal(arm_weights(arms, trts, 0.5)$study, c("a1", "a2"))

  # A study with one treatment and no prior adds nothing.
  one <- arms[arms$study == "a1" & arms$trt == "A", ]
  expect_equal(nrow(arm_weights(one, trts, 0.5)$X), 0L)
})

test_that("weights_at stacks arm-level rows on the contrast-level rows", {
  d <- make_arms_data()
  e <- weights_at(d, 0.2)
  expect_equal(e$study, c("a1", "a2", "a2", "a2", "c1"))
  expect_equal(colnames(e$X), c("A", "B", "C"))
  expect_equal(e$w[5], 1 / (0.1 + 0.2^2))

  d$arms <- NULL
  expect_equal(weights_at(d, 0.2), list(X = d$X, w = 1 / (0.1 + 0.2^2), study = "c1"))
})

test_that("pairwise_weights matches adjust_pair_weights", {
  # 2-arm studies with variance vector or diagonal matrix
  X2 <- make_triangle_contrasts()
  v2 <- c(0.1, 0.2, 0.5)
  s2 <- c("s1", "s2", "s3")
  res_vec <- pairwise_weights(X2, v2, s2, tau = 0.2)
  res_mat <- pairwise_weights(X2, diag(v2), s2, tau = 0.2)
  expect_equal(res_vec, res_mat)
  expect_equal(res_vec$weights, 1 / (v2 + 0.04))
  expect_identical(res_vec$study, s2)
  expect_identical(colnames(res_vec$X), c("A", "B", "C"))

  # 4-arm study with known arm variances: compare against adjust_pair_weights()
  v_arm <- c(0.1, 0.2, 0.3, 0.5)
  tau <- 0.25
  tau2 <- tau^2
  X_base <- contrast_matrix("A", c("B", "C", "D"), treatments = c("A", "B", "C", "D"))
  V_base <- matrix(v_arm[1], 3, 3)
  diag(V_base) <- v_arm[1] + v_arm[-1]
  pw <- pairwise_weights(X_base, V_base, rep("s1", 3), tau = tau)

  X_all <- all_pairs(4)
  colnames(X_all) <- c("A", "B", "C", "D")
  ends <- contrast_ends(X_all)
  v_pairs <- v_arm[ends$from] + v_arm[ends$to]
  expect_equal(pw$weights, adjust_pair_weights(tau2, v_pairs, X_all, rep("s1", 6)))
  expect_identical(pw$X, X_all)
  expect_identical(pw$study, rep("s1", 6))

  # Invariance to contrast coding: chained contrasts (B-A, C-B, D-C) give identical result
  X_chain <- contrast_matrix(c("A", "B", "C"), c("B", "C", "D"), treatments = c("A", "B", "C", "D"))
  # Cov(y_j - y_{j-1}) from independent arm variances v_arm
  V_chain <- X_chain %*% diag(v_arm) %*% t(X_chain)
  pw_chain <- pairwise_weights(X_chain, V_chain, rep("s1", 3), tau = tau)
  expect_equal(pw_chain$weights, pw$weights)
  expect_identical(pw_chain$X, pw$X)
  expect_identical(pw_chain$study, pw$study)
})

test_that("pairwise_weights with contrib and hat_matrix", {
  X <- contrast_matrix(from = c("A", "A", "B"), to = c("B", "C", "C"))
  V <- rbind(
    c(0.20, 0.08, 0.00),
    c(0.08, 0.25, 0.00),
    c(0.00, 0.00, 0.15)
  )
  study <- c("s1", "s1", "s2")
  tau <- 0.15

  res <- pairwise_weights(X, V, study, tau = tau)
  expect_equal(nrow(res$X), 4L) # 3 pairs for s1 + 1 pair for s2
  expect_identical(res$study, c("s1", "s1", "s1", "s2"))

  # Edge contributions match passing the exact total precision matrix directly
  Sigma <- V + (tau^2 / 2) * (tcrossprod(X) * outer(study, study, "=="))
  expect_equal(contrib(res), contrib(X, solve(Sigma)))

  # Study contributions and hat_matrix work cleanly
  cm_study <- contrib(res, by = "study")
  expect_identical(colnames(cm_study), c("s1", "s2"))
  expect_equal(unname(rowSums(cm_study)), rep(1, 3))
  H <- hat_matrix(res)
  expect_equal(H %*% H, H)

  # Composes with weight_draws()
  res$interval_weights <- weight_draws(
    function(t) pairwise_weights(X, V, study, tau = t)$weights,
    seq(0.05, 0.3, length.out = 20)
  )
  iv <- contrib(res, by = "study", interval = TRUE)
  expect_s3_class(iv, "nma_contrib_interval")
  expect_true(all(iv$lower <= iv$upper + 1e-10))
})

test_that("pairwise_weights input checks", {
  X <- contrast_matrix(from = c("A", "A", "B"), to = c("B", "C", "C"))
  V <- rbind(
    c(0.20, 0.08, 0.00),
    c(0.08, 0.25, 0.00),
    c(0.00, 0.00, 0.15)
  )
  study <- c("s1", "s1", "s2")

  expect_error(pairwise_weights(empty_contrasts(), numeric(0), character(0)), "at least 1 row")
  expect_error(pairwise_weights(unname(X), V, study), "colnames\\(X\\)")
  expect_error(pairwise_weights(X, V, c("s1", "s2")), "length 3")
  expect_error(pairwise_weights(X, V, study, tau = -0.1), "tau")

  # Vector V rejected when any study has multiple rows
  expect_error(pairwise_weights(X, c(0.2, 0.25, 0.15), study), "covariance matrix")

  # Asymmetric V or between-study covariances rejected
  V_asym <- V
  V_asym[1, 2] <- 0.01
  expect_error(pairwise_weights(X, V_asym, study), "symmetric")

  V_cross <- V
  V_cross[1, 3] <- V_cross[3, 1] <- 0.01
  expect_error(pairwise_weights(X, V_cross, study), "between studies")

  # Non-positive-definite covariance rejected
  V_npd <- V
  V_npd[1, 2] <- V_npd[2, 1] <- 0.5
  expect_error(pairwise_weights(X, V_npd, study), "not positive")
  expect_error(pairwise_weights(make_triangle_contrasts(), c(0, 0.1, 0.2), letters[1:3]), "positive variances")

  # Every pair supplied for a 3-arm study (redundant contrasts)
  V_pairs <- X %*% diag(c(0.1, 0.2, 0.3)) %*% t(X)
  expect_error(pairwise_weights(X, V_pairs, rep("s1", 3), tau = 0.1), "2 linearly independent contrasts")

  # Contrasts that don't connect a study's treatments
  X_split <- contrast_matrix(from = c("A", "C"), to = c("B", "D"))
  expect_error(pairwise_weights(X_split, diag(c(0.1, 0.2)), c("s1", "s1")), "3 linearly independent contrasts")
})

test_that("pairwise_weights with non-adjacent treatment columns", {
  trts <- c("A", "B", "C", "D", "E")
  v_arm <- c(A = 0.1, C = 0.2, E = 0.4)
  X <- contrast_matrix("A", c("C", "E"), treatments = trts)
  V <- matrix(v_arm[["A"]], 2, 2)
  diag(V) <- v_arm[["A"]] + v_arm[c("C", "E")]
  res <- pairwise_weights(X, V, c("s1", "s1"), tau = 0.2)

  expected_X <- contrast_matrix(c("A", "A", "C"), c("C", "E", "E"), treatments = trts)
  expect_equal(unname(res$X), unname(expected_X))
  expect_identical(colnames(res$X), trts)
  v_pairs <- c(v_arm[["A"]] + v_arm[["C"]], v_arm[["A"]] + v_arm[["E"]], v_arm[["C"]] + v_arm[["E"]])
  expect_equal(res$weights, adjust_pair_weights(0.2^2, v_pairs, expected_X, rep("s1", 3)))
})
