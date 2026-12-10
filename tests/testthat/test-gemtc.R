test_that("gemtc_data is the same for arm, contrast and mixed data", {
  skip_if_not_installed("gemtc")

  edge_w <- function(fit, study_map = NULL) {
    d <- gemtc_data(fit$model$network, Inf)
    e <- weights_at(d, 0.2)
    study <- if (is.null(study_map)) e$study else study_map[e$study]
    stats::setNames(e$w, paste(study, edge_labels(e$X)))
  }

  w_ab <- edge_w(make_gemtc_fit(gemtc::parkinson))
  # gemtc::parkinson_diff moves the 3-arm study 3 to study 7
  w_re <- edge_w(
    make_gemtc_fit(gemtc::parkinson_diff),
    c("1" = "1", "2" = "2", "3" = "4", "4" = "5", "5" = "6", "6" = "7", "7" = "3")
  )
  w_sh <- edge_w(make_gemtc_fit(gemtc::parkinson_shared))

  expect_setequal(names(w_re), names(w_ab))
  expect_setequal(names(w_sh), names(w_ab))
  expect_lt(max(abs(w_re[names(w_ab)] / w_ab - 1)), 0.01)
  expect_lt(max(abs(w_sh[names(w_ab)] / w_ab - 1)), 0.01)
})

test_that("gemtc_fit_data priors", {
  skip_if_not_installed("gemtc")

  fit <- make_gemtc_fit(gemtc::parkinson, re.prior.sd = 1)
  d <- gemtc_fit_data(fit)
  expect_true(is.matrix(d$X))

  prior_rows <- grepl("^prior_", d$study)
  expected_pars <- grep("^d\\.", fit$model$monitors$enabled, value = TRUE)
  expect_setequal(sub("^prior_", "", d$study[prior_rows]), expected_pars)
  expect_equal(d$v[prior_rows], rep(1, sum(prior_rows)))
  expect_false(any(d$add_tau[prior_rows]))

  ab <- gemtc::parkinson$data.ab
  ab$se <- ab$std.dev / sqrt(ab$sampleSize)
  expect_setequal(d$arms$study, unique(ab$study))
  expect_false(any(d$arms$study %in% d$study))
  expect_equal(d$arms$intercept_variance, rep(1, nrow(ab)))

  # The intercept sits on each study's first arm, which has no random effect.
  base <- !duplicated(ab$study)
  expect_equal(d$arms$re, !base)
  expect_equal(d$arms$anchor, as.character(ab$treatment[base][match(ab$study, ab$study[base])]))

  # With fixed effects the prior merges into the baseline arm.
  e <- weights_at(d, 0)
  # Study "1" has arms A and C (baseline A)
  s1 <- ab[ab$study == "1", ]
  se1A <- s1$se[s1$treatment == "A"]
  se1C <- s1$se[s1$treatment == "C"]
  expect_equal(e$w[e$study == "1"], 1 / (1 / (1 / se1A^2 + 1) + se1C^2))

  # Study "4" has arms C and D (no arm A; baseline is C)
  s4 <- ab[ab$study == "4", ]
  se4C <- s4$se[s4$treatment == "C"]
  se4D <- s4$se[s4$treatment == "D"]
  expect_equal(e$w[e$study == "4"], 1 / (1 / (1 / se4C^2 + 1) + se4D^2))
})

test_that("gemtc_fit_data validates model compatibility", {
  skip_if_not_installed("gemtc")

  fit <- make_gemtc_fit(gemtc::parkinson)

  bad_lik <- fit
  bad_lik$model$likelihood <- "binom"
  expect_error(gemtc_fit_data(bad_lik), "normal")
  bad_lik$samples <- list(matrix(0))
  expect_error(nma_weights(bad_lik), "normal")

  bad_link <- fit
  bad_link$model$link <- "logit"
  expect_error(gemtc_fit_data(bad_link), "identity")

  for (bad_type in c("ume", "nodesplit", "regression")) {
    bad <- fit
    bad$model$type <- bad_type
    expect_error(gemtc_fit_data(bad), "consistency")
  }

  bad_pow <- fit
  bad_pow$model$powerAdjust <- "w"
  expect_error(gemtc_fit_data(bad_pow), "Power")

  bad_multi <- fit
  bad_multi$model$likelihood <- "binom"
  bad_multi$model$powerAdjust <- "w"
  expect_error(gemtc_fit_data(bad_multi), "normal.*Power")
})

test_that("contrib and hat_matrix on gemtc fits", {
  skip_if_not_installed("gemtc")

  fit_fe <- make_gemtc_fit(gemtc::parkinson, linearModel = "fixed")
  expect_identical(nma_weights(fit_fe)$weights, weights_at(gemtc_fit_data(fit_fe), 0)$w)
  expect_s3_class(nma_weights(fit_fe)$interval_weights, "nma_no_interval")
  expect_error(contrib(fit_fe, interval = TRUE), "random-effects")

  fit <- make_gemtc_fit(gemtc::parkinson)
  cm_edge <- contrib(fit, by = "edge")
  expect_equal(unname(rowSums(cm_edge)), rep(1, nrow(cm_edge)))

  cm_study <- contrib(fit, by = "study")
  expect_equal(unname(rowSums(cm_study)), rep(1, nrow(cm_study)))
  expected_priors <- paste0("prior_", grep("^d\\.", fit$model$monitors$enabled, value = TRUE))
  expect_true(all(expected_priors %in% colnames(cm_study)))

  e <- nma_weights(fit)
  expect_s3_class(e$interval_weights, "nma_weight_draws")
  expect_identical(e$interval_weights$samples, sd_d_draws(fit))
  d <- gemtc_fit_data(fit)
  taus <- sd_d_draws(fit)
  expect_identical(e$weights, weights_at(d, stats::median(taus))$w)
  for (tau in c(taus[1], taus[length(taus)])) {
    expect_identical(e$interval_weights$fn(tau), weights_at(d, tau)$w)
  }
  expect_error(contrib(fit, interval = TRUE, level = 1), "strictly between")

  iv <- contrib(fit, by = "edge", interval = TRUE, level = 0.95)
  expect_s3_class(iv, "data.frame")
  expect_equal(iv$estimate, as.vector(t(cm_edge)))
  expect_true(all(iv$lower <= iv$upper + 1e-10))

  # The estimate is the mean of the contributions at the thinned tau draws
  thetas <- resolve_interval_weights(e$interval_weights, level = 0.95, n_draws = NULL)$thetas
  per_draw <- lapply(thetas, function(tau) unclass(contrib(e$X, e$interval_weights$fn(tau))))
  expect_equal(unclass(cm_edge), Reduce(`+`, per_draw) / length(per_draw))

  H <- hat_matrix(fit)
  expect_equal(H %*% H, H)
})
