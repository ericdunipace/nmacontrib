#' @export
nma_weights.mtc.result <- function(x, ...) {
  rlang::check_dots_empty()
  d <- gemtc_fit_data(x)
  if (x$model$linearModel != "random") {
    draws <- no_interval_draws(c(
      "Intervals require a random-effects fit.",
      x = cli::format_inline("This fit has {.code linearModel = \"{x$model$linearModel}\"}."),
      i = "Refit with {.code linearModel = \"random\"} or use {.code interval = FALSE}."
    ))
    return(gaussian_weights(d, 0, draws = draws))
  }
  taus <- sd_d_draws(x)
  gaussian_weights(d, stats::median(taus), draws = taus)
}

gemtc_fit_data <- function(x) {
  model <- x$model
  # The weights are only valid for a plain normal consistency model.
  problems <- c(
    if (model$likelihood != "normal") {
      "The likelihood must be {.val normal}, not {.val {model$likelihood}}."
    },
    if (model$link != "identity") {
      "The link must be {.val identity}, not {.val {model$link}}."
    },
    if (model$type != "consistency") {
      "The model type must be {.val consistency}, not {.val {model$type}}."
    },
    if (!is.null(model$powerAdjust) && !is.na(model$powerAdjust)) {
      "Power adjustment is not supported."
    }
  )
  if (length(problems) > 0) {
    cli::cli_abort(c(
      "Can't calculate weights for this {.pkg gemtc} fit.",
      stats::setNames(problems, rep("x", length(problems)))
    ))
  }

  # Study baselines and basic parameters share one normal prior.
  s2 <- model$re.prior.sd^2
  # The basic parameters are the edges of a spanning tree.
  edges <- igraph::as_edgelist(model$tree)

  gemtc_data(model$network, s2) |>
    add_trt_prior(
      s2,
      from = edges[, 1],
      to = edges[, 2],
      label = paste0("prior_d.", edges[, 1], ".", edges[, 2])
    )
}

# Arm-level studies go in `arms`. Each study's intercept is the mean on its
# baseline arm, the first row of the study, and every other arm has a random
# effect. Contrast-level studies become pairs.
gemtc_data <- function(network, intercept_variance) {
  ab <- network$data.ab
  re <- network$data.re
  d <- contrast_pairs(
    re$study, re$treatment, re$std.err, is.na(re$diff),
    as.character(network$treatments$id)
  )
  if (!is.null(ab) && nrow(ab) > 0) {
    study <- as.character(ab$study)
    trt <- as.character(ab$treatment)
    base <- !duplicated(study)
    d$arms <- data.frame(
      study = study,
      trt = trt,
      v = ab$std.err^2,
      re = !base,
      anchor = trt[base][match(study, study[base])],
      intercept_variance = rep(intercept_variance, length(study))
    )
  }
  d
}

# Works without coda loaded, e.g. for a fit read back from an RDS file.
sd_d_draws <- function(x) {
  lapply(x$samples, function(chain) chain[, "sd.d"]) |>
    unlist(use.names = FALSE) |>
    as.numeric()
}
