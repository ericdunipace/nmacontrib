# A contrast matrix with no rows, for fits whose studies are all in `arms`
empty_contrasts <- function(trts = c("A", "B", "C")) {
  matrix(numeric(0), 0, length(trts), dimnames = list(NULL, trts))
}

# Gaussian-model data with one contrast-level study and two arm-level studies
make_arms_data <- function() {
  list(
    X = make_triangle_contrasts()[1, , drop = FALSE],
    v = 0.1,
    study = "c1",
    arms = data.frame(
      study = c("a1", "a1", "a2", "a2"),
      trt = c("A", "C", "B", "C"),
      v = c(0.04, 0.09, 0.05, 0.06),
      re = c(FALSE, TRUE, TRUE, TRUE),
      anchor = "A",
      intercept_variance = c(Inf, Inf, 0.25, 0.25)
    )
  )
}

make_triangle_contrasts <- function(trts = c("A", "B", "C")) {
  X <- rbind(
    c(-1, 1, 0),
    c(-1, 0, 1),
    c(0, -1, 1)
  )
  colnames(X) <- trts
  X
}

# Custom S3 fit class with nma_weights() (supporting interval = TRUE)
make_custom_fit <- function(
  X = make_triangle_contrasts(),
  v = c(0.04, 0.09, 0.0625),
  study = c("s1", "s2", "s3"),
  tau = 0.1,
  add_tau = NULL,
  arms = NULL,
  tau_range = c(0, 0.5)
) {
  structure(
    list(
      X = X,
      v = v,
      study = study,
      tau = tau,
      add_tau = add_tau,
      arms = arms,
      tau_range = tau_range
    ),
    class = "test_custom_fit"
  )
}

nma_weights.test_custom_fit <- function(x, ...) {
  d <- list(
    X = x$X,
    v = x$v,
    study = as.character(x$study),
    add_tau = x$add_tau,
    arms = x$arms
  )
  gaussian_weights(d, x$tau, draws = function(level) x$tau_range)
}
.S3method("nma_weights", "test_custom_fit", nma_weights.test_custom_fit)

nma_weights.test_no_grid_fit <- function(x, ...) {
  d <- list(
    X = x$X,
    v = x$v,
    study = as.character(x$study),
    add_tau = x$add_tau,
    arms = x$arms
  )
  gaussian_weights(d, x$tau)
}
.S3method("nma_weights", "test_no_grid_fit", nma_weights.test_no_grid_fit)

# Working weights can vary even for a fixed-effect fit.
make_working_fit <- function() {
  structure(
    list(
      X = make_triangle_contrasts(),
      study = letters[1:3],
      weights = c(2, 3, 1),
      draws = list(c(1, 3, 2), c(3, 2, 1))
    ),
    class = "test_nongaussian_fit"
  )
}

make_precision_fit <- function() {
  fit <- make_working_fit()
  fit$study <- NULL
  fit$weights <- diag(fit$weights)
  fit$weights[1, 2] <- fit$weights[2, 1] <- 0.25
  fit$draws <- list(fit$weights, diag(3))
  class(fit) <- c("test_prec_matrix_fit", class(fit))
  fit
}

.S3method("nma_weights", "test_nongaussian_fit", function(x, ...) {
  out <- list(X = x$X, weights = x$weights, interval_weights = x$draws)
  if (!is.null(x$study)) out$study <- x$study
  out
})

# Lightweight mock stan_nma object for fast multinma unit tests without Stan
make_mock_stan_nma <- function(
  agd_arm = data.frame(
    .study = c("s1", "s1", "s2", "s2", "s3", "s3", "s3"),
    .trt = c("A", "B", "A", "C", "A", "B", "C"),
    .se = c(0.2, 0.25, 0.3, 0.2, 0.15, 0.2, 0.25),
    stringsAsFactors = FALSE
  ),
  agd_contrast = data.frame(
    .study = character(0),
    .trt = character(0),
    .y = numeric(0),
    .se = numeric(0),
    stringsAsFactors = FALSE
  ),
  treatments = factor(c("A", "B", "C"), levels = c("A", "B", "C")),
  ipd = data.frame(),
  likelihood = "normal",
  link = "identity",
  consistency = "consistency",
  class_effects = "independent",
  regression = NULL,
  trt_effects = "random",
  priors = list(
    prior_intercept = list(fun = "flat"),
    prior_trt = list(fun = "flat")
  ),
  tau_draws = seq(0.05, 0.5, length.out = 200)
) {
  structure(
    list(
      network = list(
        agd_arm = agd_arm,
        agd_contrast = agd_contrast,
        treatments = treatments,
        ipd = ipd
      ),
      likelihood = likelihood,
      link = link,
      consistency = consistency,
      class_effects = class_effects,
      regression = regression,
      trt_effects = trt_effects,
      priors = priors,
      tau_draws = tau_draws
    ),
    class = c("mock_stan_nma", "stan_nma")
  )
}

as.array.mock_stan_nma <- function(x, pars = NULL, ...) {
  array(x$tau_draws, dim = c(length(x$tau_draws), 1L, 1L))
}
.S3method("as.array", "mock_stan_nma", as.array.mock_stan_nma)

# A gemtc fit without running JAGS: a real mtc.model and made-up draws of sd.d.
make_gemtc_fit <- function(network, ..., sd_d = seq(0.05, 0.5, length.out = 200)) {
  model <- gemtc::mtc.model(network, likelihood = "normal", link = "identity", ...)
  structure(
    list(samples = list(cbind(sd.d = sd_d)), model = model),
    class = "mtc.result"
  )
}
