test_that("prior_variance", {
  expect_identical(prior_variance(NULL, "prior_trt"), Inf)
  expect_identical(prior_variance(list(fun = "flat"), "prior_trt"), Inf)
  expect_equal(prior_variance(list(fun = "normal", scale = 5), "prior_trt"), 25)
  expect_error(
    prior_variance(list(fun = "student_t", scale = 5), "prior_trt"),
    "prior_trt"
  )
  expect_error(
    prior_variance(list(fun = "cauchy", scale = 2.5), "prior_intercept"),
    "prior_intercept"
  )
})

test_that("add_trt_prior adds pseudo-data rows", {
  d <- list(
    X = make_triangle_contrasts(c("A", "B", "C")),
    v = c(0.1, 0.2, 0.3),
    study = c("s1", "s2", "s3"),
    add_tau = c(TRUE, TRUE, TRUE)
  )

  expect_identical(add_trt_prior(d, Inf, "A", c("B", "C"), c("p1", "p2")), d)

  out <- add_trt_prior(
    d, s2 = 100,
    from = c("A", "A"),
    to = c("B", "C"),
    label = c("prior_trt[B]", "prior_trt[C]")
  )
  expect_equal(nrow(out$X), 5L)
  expect_equal(out$X[4:5, ], rbind(c(-1, 1, 0), c(-1, 0, 1)), ignore_attr = TRUE)
  expect_equal(out$v[4:5], c(100, 100))
  expect_equal(out$study[4:5], c("prior_trt[B]", "prior_trt[C]"))
  expect_equal(out$add_tau, c(TRUE, TRUE, TRUE, FALSE, FALSE))

  expect_equal(
    add_trt_prior(d, 4, "B", "C", "p")$X[4, ],
    c(0, -1, 1),
    ignore_attr = TRUE
  )
})

test_that("multinma_data splits arm and contrast data", {
  # Contrast data: s1 is 3-arm with baseline SE; s2 is 2-arm omitting baseline SE
  con <- data.frame(
    .study = c("s1", "s1", "s1", "s2", "s2"),
    .trt = c("A", "B", "C", "B", "C"),
    .y = c(NA, 0.5, 1.0, NA, 0.3),
    .se = c(0.2, sqrt(0.2^2 + 0.3^2), sqrt(0.2^2 + 0.4^2), NA, 0.5),
    stringsAsFactors = FALSE
  )
  arm <- data.frame(
    .study = c("s3", "s3", "s4", "s4"),
    .trt = c("A", "B", "B", "C"),
    .se = c(0.1, 0.2, 0.3, 0.4),
    stringsAsFactors = FALSE
  )
  net <- list(
    agd_arm = arm,
    agd_contrast = con,
    treatments = factor(c("A", "B", "C"), levels = c("A", "B", "C"))
  )

  d <- multinma_data(net, intercept_variance = 4)
  expect_equal(nrow(d$X), 4L) # 3 from s1 + 1 from s2
  expect_equal(colnames(d$X), c("A", "B", "C"))
  expect_true(all(d$add_tau))
  expect_equal(d$v[d$study == "s2"], 0.25)
  # s1 variances: A-B = 0.2^2 + 0.3^2, A-C = 0.2^2 + 0.4^2, B-C = 0.3^2 + 0.4^2
  expect_equal(sort(d$v[d$study == "s1"]), sort(c(0.13, 0.20, 0.25)))

  expect_equal(d$arms$study, c("s3", "s3", "s4", "s4"))
  expect_equal(d$arms$v, c(0.1, 0.2, 0.3, 0.4)^2)
  expect_equal(d$arms$re, c(FALSE, TRUE, TRUE, TRUE))
  expect_equal(d$arms$anchor, rep("A", 4))
  expect_equal(d$arms$intercept_variance, rep(4, 4))
})

test_that("stan_nma_data checks the model and gets priors", {
  fit <- make_mock_stan_nma()
  d <- stan_nma_data(fit)
  expect_true(is.matrix(d$X))

  # Fixed-effect fit evaluates weights at tau = 0
  fit_fe <- make_mock_stan_nma(trt_effects = "fixed")
  expect_identical(nma_weights(fit_fe)$weights, weights_at(stan_nma_data(fit_fe), 0)$w)

  # Normal priors add pseudo-data
  fit_priors <- make_mock_stan_nma(
    priors = list(
      prior_intercept = list(fun = "normal", scale = 10),
      prior_trt = list(fun = "normal", scale = 5)
    )
  )
  d_priors <- stan_nma_data(fit_priors)
  expect_true(all(c("prior_trt[B]", "prior_trt[C]") %in% d_priors$study))
  expect_false(any(d_priors$add_tau[d_priors$study %in% c("prior_trt[B]", "prior_trt[C]")]))

  # Unsupported configurations
  expect_error(stan_nma_data(make_mock_stan_nma(likelihood = "binomial")), "normal")
  expect_error(stan_nma_data(make_mock_stan_nma(link = "logit")), "identity")
  expect_error(stan_nma_data(make_mock_stan_nma(consistency = "ume")), "consistency")
  expect_error(stan_nma_data(make_mock_stan_nma(class_effects = "common")), "Class effects")
  expect_error(stan_nma_data(make_mock_stan_nma(regression = ~x)), "Regression")
  expect_error(stan_nma_data(make_mock_stan_nma(ipd = data.frame(x = 1))), "Individual patient data")

  # Multiple violations reported together
  bad_multi <- make_mock_stan_nma(likelihood = "binomial", regression = ~x)
  expect_error(stan_nma_data(bad_multi), "normal.*Regression")
  bad_multi$tau_draws <- NA_real_
  expect_error(nma_weights(bad_multi), "normal")
})

test_that("contrib and hat_matrix on a mocked stan_nma", {
  fit_fe <- make_mock_stan_nma(trt_effects = "fixed")
  expect_s3_class(nma_weights(fit_fe)$interval_weights, "nma_no_interval")
  expect_error(contrib(fit_fe, interval = TRUE), "random-effects")

  fit <- make_mock_stan_nma(
    priors = list(
      prior_intercept = list(fun = "flat"),
      prior_trt = list(fun = "normal", scale = 10)
    )
  )
  e <- nma_weights(fit)
  expect_s3_class(e$interval_weights, "nma_weight_draws")
  expect_identical(e$interval_weights$samples, fit$tau_draws)
  d <- stan_nma_data(fit)
  expect_identical(e$weights, weights_at(d, stats::median(fit$tau_draws))$w)
  for (tau in c(fit$tau_draws[1], fit$tau_draws[length(fit$tau_draws)])) {
    expect_identical(e$interval_weights$fn(tau), weights_at(d, tau)$w)
  }
  expect_error(contrib(fit, interval = TRUE, level = 1), "strictly between")

  cm_edge <- contrib(fit, by = "edge")
  expect_equal(unname(rowSums(cm_edge)), rep(1, nrow(cm_edge)))

  cm_study <- contrib(fit, by = "study")
  expect_true(all(c("prior_trt[B]", "prior_trt[C]") %in% colnames(cm_study)))
  expect_equal(unname(rowSums(cm_study)), rep(1, nrow(cm_study)))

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

test_that("multinma_data matches netmeta", {
  skip_if_not_installed("multinma")

  park <- multinma::parkinsons
  arm <- multinma::set_agd_arm(
    park,
    study = studyn,
    trt = trtn,
    y = y,
    se = se,
    trt_ref = 1
  )
  contrast <- multinma::set_agd_contrast(
    park,
    study = studyn,
    trt = trtn,
    y = diff,
    se = se_diff,
    trt_ref = 1
  )
  tau <- 0.2
  edge_w <- function(network) {
    e <- weights_at(multinma_data(network), tau)
    w <- stats::setNames(e$w, paste(e$study, edge_labels(e$X)))
    w[order(names(w))]
  }
  w_arm <- edge_w(arm)
  w_contrast <- edge_w(contrast)
  expect_equal(names(w_arm), names(w_contrast))
  expect_lt(max(abs(w_arm / w_contrast - 1)), 0.01)

  skip_if_not_installed("netmeta")
  skip_if_not_installed("meta")
  pw_arm <- meta::pairwise(
    treat = trtn,
    n = n,
    mean = y,
    sd = se * sqrt(n),
    studlab = studyn,
    data = park,
    sm = "MD"
  )
  nma_arm <- netmeta::netmeta(pw_arm, reference.group = "1")
  w_net <- adjust_pair_weights(tau^2, nma_arm$seTE^2, nma_arm$B.matrix, nma_arm$studlab)
  net_at_tau <- contrib(nma_arm$B.matrix, w_net)
  d_arm <- multinma_data(arm)
  e <- weights_at(d_arm, tau)
  stan_at_tau <- contrib(e$X, e$w)
  expect_equal(
    net_at_tau[rownames(stan_at_tau), colnames(stan_at_tau)],
    stan_at_tau,
    ignore_attr = TRUE
  )
})
