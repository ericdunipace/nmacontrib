# Posterior precision of the treatment effects in multinma and gemtc fits,
# worked out from each fit's data rather than with the package's own code.

exact_arm_block <- function(trt, v, re, anchor, q, tau, trts) {
  n <- length(trt)
  A <- outer(trt, trts, "==") - matrix(as.numeric(trts == anchor), n, length(trts), byrow = TRUE)
  colnames(A) <- trts

  S <- diag(v, nrow = n)
  R_tilde <- matrix(0.5, n, n)
  diag(R_tilde) <- 1
  R_tilde[!re, ] <- 0
  R_tilde[, !re] <- 0

  Q <- solve(S + tau^2 * R_tilde)
  Q1 <- rowSums(Q)
  # Schur complement of the joint precision of (mu, d) onto d
  P_arms <- Q - tcrossprod(Q1) / (sum(Q1) + q)
  crossprod(A, P_arms %*% A)
}

exact_contrast_block <- function(trt, se, is_base, tau, trts) {
  base_trt <- trt[is_base]
  stopifnot(length(base_trt) == 1L)
  non_base <- !is_base
  m <- sum(non_base)

  A <- outer(trt[non_base], trts, "==") -
    matrix(as.numeric(trts == base_trt), m, length(trts), byrow = TRUE)
  colnames(A) <- trts

  # For a 2-arm study (m = 1), Sigma is just se_k^2 and baseline SE is unused.
  Sigma <- matrix(if (m > 1L) se[is_base]^2 else 0, m, m)
  diag(Sigma) <- se[non_base]^2

  R <- matrix(0.5, m, m)
  diag(R) <- 1

  C <- Sigma + tau^2 * R
  crossprod(A, solve(C, A))
}

add_laplacian_edge <- function(P, from, to, weight) {
  P[from, from] <- P[from, from] + weight
  P[to, to] <- P[to, to] + weight
  P[from, to] <- P[from, to] - weight
  P[to, from] <- P[to, from] - weight
  P
}

exact_multinma <- function(fit, tau, all_re = FALSE) {
  trts <- levels(fit$network$treatments)
  anchor <- trts[1]

  p_int <- fit$priors$prior_intercept
  q <- if (is.null(p_int) || identical(p_int$fun, "flat")) 0 else 1 / p_int$scale^2

  blocks <- list()
  arm <- as.data.frame(fit$network$agd_arm)
  if (nrow(arm) > 0L) {
    for (s_name in unique(as.character(arm$.study))) {
      s <- arm[as.character(arm$.study) == s_name, , drop = FALSE]
      trt <- as.character(s$.trt)
      # Rule from multinma:::which_RE(type = "reftrt"): arms not on treatment 1 get an RE.
      re <- if (all_re) rep(TRUE, length(trt)) else trt != anchor
      blocks[[s_name]] <- exact_arm_block(trt, s$.se^2, re, anchor, q, tau, trts)
    }
  }

  con <- as.data.frame(fit$network$agd_contrast)
  if (nrow(con) > 0L) {
    for (s_name in unique(as.character(con$.study))) {
      s <- con[as.character(con$.study) == s_name, , drop = FALSE]
      blocks[[s_name]] <- exact_contrast_block(
        as.character(s$.trt), s$.se, is.na(s$.y), tau, trts
      )
    }
  }

  P_prior <- matrix(0, length(trts), length(trts), dimnames = list(trts, trts))
  p_trt <- fit$priors$prior_trt
  if (!is.null(p_trt) && identical(p_trt$fun, "normal")) {
    w_trt <- 1 / p_trt$scale^2
    for (t in trts[-1]) {
      P_prior <- add_laplacian_edge(P_prior, anchor, t, w_trt)
    }
  }
  blocks[["prior"]] <- P_prior
  blocks
}

exact_gemtc <- function(fit, tau) {
  dat <- fit$model$data
  net <- fit$model$network
  trts <- as.character(net$treatments$id)
  study_names <- unique(c(as.character(net$data.ab$study), as.character(net$data.re$study)))
  q <- 1 / dat$re.prior.sd^2

  blocks <- list()
  for (i in dat$studies.a) {
    k <- dat$na[i]
    trt <- trts[dat$t[i, seq_len(k)]]
    v <- dat$e[i, seq_len(k)]^2
    # gemtc.randomeffects.txt: delta[i, 1] <- 0; REs on arms 2..na[i]
    re <- c(FALSE, rep(TRUE, k - 1L))
    blocks[[study_names[i]]] <- exact_arm_block(trt, v, re, trt[1], q, tau, trts)
  }

  for (i in c(dat$studies.r2, dat$studies.rm)) {
    k <- dat$na[i]
    trt <- trts[dat$t[i, seq_len(k)]]
    se <- dat$e[i, seq_len(k)]
    # gemtc.releffect.likelihood.rm.txt / r2.txt: arm 1 is baseline
    is_base <- c(TRUE, rep(FALSE, k - 1L))
    blocks[[study_names[i]]] <- exact_contrast_block(trt, se, is_base, tau, trts)
  }

  P_prior <- matrix(0, length(trts), length(trts), dimnames = list(trts, trts))
  edges <- igraph::as_edgelist(fit$model$tree)
  for (r in seq_len(nrow(edges))) {
    P_prior <- add_laplacian_edge(P_prior, edges[r, 1], edges[r, 2], q)
  }
  blocks[["prior"]] <- P_prior
  blocks
}

nmacontrib_blocks <- function(fit, tau) {
  d <- if (inherits(fit, "stan_nma")) {
    stan_nma_data(fit)
  } else if (inherits(fit, "mtc.result")) {
    gemtc_fit_data(fit)
  } else {
    fit
  }
  e <- weights_at(d, tau)
  w <- e$w
  trts <- colnames(e$X)
  is_prior <- grepl("^prior_", e$study)

  blocks <- list()
  for (s_name in unique(e$study[!is_prior])) {
    idx <- which(!is_prior & e$study == s_name)
    X_s <- e$X[idx, , drop = FALSE]
    blocks[[s_name]] <- crossprod(X_s, X_s * w[idx])
  }

  if (any(is_prior)) {
    X_p <- e$X[is_prior, , drop = FALSE]
    blocks[["prior"]] <- crossprod(X_p, X_p * w[is_prior])
  } else {
    blocks[["prior"]] <- matrix(0, length(trts), length(trts), dimnames = list(trts, trts))
  }
  blocks
}

expect_blocks_equal <- function(fit, taus = c(0, 0.3, 1), tolerance = 1e-10) {
  exact_fn <- if (inherits(fit, "stan_nma")) exact_multinma else exact_gemtc
  max_diff <- 0

  for (tau in taus) {
    ref <- exact_fn(fit, tau)
    pkg <- nmacontrib_blocks(fit, tau)
    expect_setequal(names(pkg), names(ref))
    for (nm in names(ref)) {
      expect_equal(pkg[[nm]], ref[[nm]], tolerance = tolerance)
      max_diff <- max(max_diff, max(abs(pkg[[nm]] - ref[[nm]])))
    }

    P_ref <- Reduce("+", ref)[-1, -1, drop = FALSE]
    P_pkg <- Reduce("+", pkg[names(ref)])[-1, -1, drop = FALSE]
    if (rcond(P_ref) > 1e-12) {
      cov_ref <- solve(P_ref)
      cov_pkg <- solve(P_pkg)
      expect_equal(cov_pkg, cov_ref, tolerance = tolerance)
      max_diff <- max(max_diff, max(abs(cov_pkg - cov_ref)))
    }
  }
  invisible(max_diff)
}

test_that("multinma mock", {
  priors <- list(
    prior_intercept = list(fun = "normal", scale = 0.5),
    prior_trt = list(fun = "normal", scale = 1)
  )
  fit_re <- make_mock_stan_nma(priors = priors, trt_effects = "random")
  expect_blocks_equal(fit_re, taus = c(0, 0.3, 1))

  fit_fe <- make_mock_stan_nma(priors = priors, trt_effects = "fixed")
  expect_blocks_equal(fit_fe, taus = 0)
})

test_that("multinma studies without the reference treatment", {
  arm <- data.frame(
    .study = c("s1", "s1", "s2", "s2", "s2", "s3", "s3"),
    .trt = c("B", "C", "B", "C", "D", "A", "B"),
    .se = c(0.2, 0.25, 0.15, 0.3, 0.2, 0.18, 0.22),
    stringsAsFactors = FALSE
  )
  trts <- factor(c("A", "B", "C", "D"), levels = c("A", "B", "C", "D"))
  fit <- make_mock_stan_nma(
    agd_arm = arm,
    treatments = trts,
    priors = list(
      prior_intercept = list(fun = "normal", scale = 0.5),
      prior_trt = list(fun = "normal", scale = 1)
    )
  )
  expect_blocks_equal(fit, taus = c(0, 0.3, 1))
})

test_that("multinma with a flat intercept prior", {
  fit1 <- make_mock_stan_nma(
    priors = list(
      prior_intercept = list(fun = "flat"),
      prior_trt = list(fun = "normal", scale = 1)
    )
  )
  expect_blocks_equal(fit1, taus = c(0, 0.3, 1))

  arm <- data.frame(
    .study = c("s1", "s1", "s2", "s2", "s2", "s3", "s3"),
    .trt = c("B", "C", "B", "C", "D", "A", "B"),
    .se = c(0.2, 0.25, 0.15, 0.3, 0.2, 0.18, 0.22),
    stringsAsFactors = FALSE
  )
  fit2 <- make_mock_stan_nma(
    agd_arm = arm,
    treatments = factor(c("A", "B", "C", "D"), levels = c("A", "B", "C", "D")),
    priors = list(
      prior_intercept = list(fun = "flat"),
      prior_trt = list(fun = "normal", scale = 1)
    )
  )
  expect_blocks_equal(fit2, taus = c(0, 0.3, 1))
})

test_that("multinma contrast and mixed data", {
  con <- data.frame(
    .study = c("c1", "c1", "c2", "c2", "c2"),
    .trt = c("B", "C", "A", "B", "C"),
    .y = c(NA, 0.3, NA, 0.5, 1.0),
    .se = c(NA, 0.4, 0.2, sqrt(0.2^2 + 0.3^2), sqrt(0.2^2 + 0.35^2)),
    stringsAsFactors = FALSE
  )
  fit_con <- make_mock_stan_nma(
    agd_arm = data.frame(
      .study = character(0), .trt = character(0), .se = numeric(0),
      stringsAsFactors = FALSE
    ),
    agd_contrast = con,
    priors = list(
      prior_intercept = list(fun = "normal", scale = 0.5),
      prior_trt = list(fun = "normal", scale = 1)
    )
  )
  expect_blocks_equal(fit_con, taus = c(0, 0.3, 1))

  arm <- data.frame(
    .study = c("a1", "a1", "a2", "a2"),
    .trt = c("A", "B", "B", "C"),
    .se = c(0.2, 0.25, 0.3, 0.35),
    stringsAsFactors = FALSE
  )
  fit_mix <- make_mock_stan_nma(
    agd_arm = arm,
    agd_contrast = con,
    priors = list(
      prior_intercept = list(fun = "normal", scale = 0.5),
      prior_trt = list(fun = "normal", scale = 1)
    )
  )
  expect_blocks_equal(fit_mix, taus = c(0, 0.3, 1))
})

test_that("multinma::parkinsons", {
  skip_if_not_installed("multinma")

  net <- multinma::set_agd_arm(
    multinma::parkinsons,
    study = studyn, trt = trtn, y = y, se = se, trt_ref = 1
  )
  fit <- make_mock_stan_nma(
    agd_arm = net$agd_arm,
    treatments = net$treatments,
    priors = list(
      prior_intercept = list(fun = "normal", scale = 0.5),
      prior_trt = list(fun = "normal", scale = 1)
    )
  )
  expect_blocks_equal(fit, taus = c(0, 0.3, 1))
})

test_that("gemtc::parkinson", {
  skip_if_not_installed("gemtc")

  fit_re <- make_gemtc_fit(gemtc::parkinson, linearModel = "random", re.prior.sd = 0.5)
  expect_blocks_equal(fit_re, taus = c(0, 0.3, 1))

  fit_fe <- make_gemtc_fit(gemtc::parkinson, linearModel = "fixed", re.prior.sd = 0.5)
  expect_blocks_equal(fit_fe, taus = 0)
})

test_that("gemtc::parkinson_shared and parkinson_diff", {
  skip_if_not_installed("gemtc")

  fit_sh <- make_gemtc_fit(gemtc::parkinson_shared, linearModel = "random", re.prior.sd = 0.5)
  expect_blocks_equal(fit_sh, taus = c(0, 0.3, 1))

  fit_df <- make_gemtc_fit(gemtc::parkinson_diff, linearModel = "random", re.prior.sd = 0.5)
  expect_blocks_equal(fit_df, taus = c(0, 0.3, 1))
})

test_that("gemtc with unsorted data.ab rows", {
  skip_if_not_installed("gemtc")

  ab <- data.frame(
    study = c("s1", "s1", "s1", "s2", "s2"),
    treatment = c("C", "A", "B", "C", "B"),
    mean = c(1.0, 0.2, 0.6, 0.8, 0.5),
    std.err = c(0.25, 0.2, 0.3, 0.22, 0.18),
    stringsAsFactors = FALSE
  )
  net <- gemtc::mtc.network(data.ab = ab)
  fit <- make_gemtc_fit(net, linearModel = "random", re.prior.sd = 0.5)
  expect_blocks_equal(fit, taus = c(0, 0.3, 1))
})

test_that("intercept prior matters when a study lacks the anchor", {
  arm <- data.frame(
    .study = c("s1", "s1", "s2", "s2", "s2", "s3", "s3"),
    .trt = c("B", "C", "B", "C", "D", "A", "B"),
    .se = c(0.2, 0.25, 0.15, 0.3, 0.2, 0.18, 0.22),
    stringsAsFactors = FALSE
  )
  fit <- make_mock_stan_nma(
    agd_arm = arm,
    treatments = factor(c("A", "B", "C", "D"), levels = c("A", "B", "C", "D")),
    priors = list(
      prior_intercept = list(fun = "normal", scale = 0.5),
      prior_trt = list(fun = "normal", scale = 1)
    )
  )
  d <- stan_nma_data(fit)
  # s1 lacks the anchor A, so a flat prior removes its rows involving A.
  d$arms$intercept_variance[d$arms$study == "s1"] <- Inf
  bad_fit <- make_custom_fit(
    X = d$X, v = d$v, study = d$study, tau = 0.3, add_tau = d$add_tau, arms = d$arms
  )
  ref <- exact_multinma(fit, tau = 0.3)
  pkg <- nmacontrib_blocks(bad_fit, tau = 0.3)
  expect_false(isTRUE(all.equal(pkg[["s1"]], ref[["s1"]])))
})

test_that("multinma study with two arms on one treatment", {
  arm <- data.frame(
    .study = c("s1", "s1", "s1", "s2", "s2", "s3", "s3", "s3"),
    .trt = c("A", "A", "B", "A", "C", "B", "B", "C"),
    .se = c(0.2, 0.25, 0.3, 0.2, 0.25, 0.22, 0.18, 0.3),
    stringsAsFactors = FALSE
  )
  priors <- list(
    prior_intercept = list(fun = "normal", scale = 0.5),
    prior_trt = list(fun = "normal", scale = 1)
  )
  fit <- make_mock_stan_nma(agd_arm = arm, priors = priors)
  expect_blocks_equal(fit, taus = c(0, 0.3, 1))

  # Each study folds into one row per pair of distinct treatments.
  e <- weights_at(stan_nma_data(fit), 0.3)
  expect_equal(sum(e$study == "s1"), 1L)
  expect_equal(sum(e$study == "s3"), 3L) # B:C plus the anchor pairs A:B and A:C
  expect_no_error(contrib(fit))
})

# A model the pseudo-arm trick can't express: every arm, including the anchor
# arm, has a random effect, and the intercept prior is informative.
make_all_re_fit <- function(tau = 0.3) {
  arms <- data.frame(
    study = c("s1", "s1", "s1", "s2", "s2"),
    trt = c("A", "B", "C", "A", "B"),
    v = c(0.04, 0.09, 0.0625, 0.05, 0.08),
    re = TRUE,
    anchor = "A",
    intercept_variance = 0.25
  )
  make_custom_fit(
    X = empty_contrasts(), v = numeric(0), study = character(0), tau = tau, arms = arms
  )
}

test_that("random effect on the anchor arm", {
  fit <- make_all_re_fit()
  arms <- fit$arms
  trts <- c("A", "B", "C")
  for (tau in c(0, 0.3, 0.6, 1)) {
    pkg <- nmacontrib_blocks(fit, tau)
    for (s_name in c("s1", "s2")) {
      s <- arms[arms$study == s_name, ]
      ref <- exact_arm_block(s$trt, s$v, s$re, "A", 1 / 0.25, tau, trts)
      expect_equal(pkg[[s_name]], ref, tolerance = 1e-10)
    }
  }
})
