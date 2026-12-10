prior_variance <- function(prior, name, call = parent.frame()) {
  if (is.null(prior) || identical(prior$fun, "flat")) return(Inf)
  if (!identical(prior$fun, "normal")) {
    cli::cli_abort("Only normal and flat {.arg {name}} priors are supported.", call = call)
  }
  prior$scale^2
}

# Arm-level studies go in `arms`: the intercept is the mean on treatment 1, and
# every arm on another treatment has a random effect (multinma's "reftrt"
# rule). Contrast-level studies become pairs.
multinma_data <- function(network, intercept_variance = Inf) {
  arm <- as.data.frame(network$agd_arm)
  con <- as.data.frame(network$agd_contrast)
  trts <- levels(network$treatments)

  d <- contrast_pairs(con$.study, con$.trt, con$.se, is.na(con$.y), trts)
  if (nrow(arm) > 0) {
    trt <- as.character(arm$.trt)
    d$arms <- data.frame(
      study = as.character(arm$.study),
      trt = trt,
      v = arm$.se^2,
      re = trt != trts[1],
      anchor = rep(trts[1], length(trt)),
      intercept_variance = rep(intercept_variance, length(trt))
    )
  }
  d
}

#' @export
nma_weights.stan_nma <- function(x, ...) {
  rlang::check_dots_empty()
  d <- stan_nma_data(x)
  if (x$trt_effects != "random") {
    draws <- no_interval_draws(c(
      "Intervals require a random-effects fit.",
      x = cli::format_inline("This fit has {.code trt_effects = \"{x$trt_effects}\"}."),
      i = "Refit with {.code trt_effects = \"random\"} or use {.code interval = FALSE}."
    ))
    return(gaussian_weights(d, 0, draws = draws))
  }
  taus <- tau_draws(x)
  gaussian_weights(d, stats::median(taus), draws = taus)
}

stan_nma_data <- function(x) {
  # The weights are only valid for a plain normal model on aggregate data.
  problems <- c(
    if (x$likelihood != "normal") {
      "The likelihood must be {.val normal}, not {.val {x$likelihood}}."
    },
    if (x$link != "identity") {
      "The link must be {.val identity}, not {.val {x$link}}."
    },
    if (x$consistency != "consistency") {
      "The model must assume consistency, not {.val {x$consistency}}."
    },
    if (x$class_effects != "independent") {
      "Class effects are not supported."
    },
    if (!is.null(x$regression)) {
      "Regression terms are not supported."
    },
    if (NROW(x$network$ipd) > 0) {
      "Individual patient data are not supported."
    }
  )
  if (length(problems) > 0) {
    cli::cli_abort(c(
      "Can't calculate weights for this {.pkg multinma} fit.",
      stats::setNames(problems, rep("x", length(problems)))
    ))
  }

  v_intercept <- prior_variance(x$priors$prior_intercept, "prior_intercept")
  v_trt <- prior_variance(x$priors$prior_trt, "prior_trt")
  trts <- levels(x$network$treatments)

  multinma_data(x$network, v_intercept) |>
    add_trt_prior(
      v_trt,
      from = rep(trts[1], length(trts) - 1),
      to = trts[-1],
      label = paste0("prior_trt[", trts[-1], "]")
    )
}

tau_draws <- function(x) {
  if (is.null(utils::getS3method("as.array", class(x)[1], optional = TRUE))) {
    need_package("multinma")
  }
  as.numeric(as.array(x, pars = "tau"))
}
