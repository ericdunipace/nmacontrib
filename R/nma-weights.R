#' Weights for contribution and hat matrices
#'
#' [contrib()] and [hat_matrix()] call `nma_weights()` to get the contrast
#' matrix and weights from a fit. Write a method for your own class of fit, or
#' pass a plain list in the same format. See
#' `vignette("extending", package = "nmacontrib")`.
#'
#' @param x A fit, or a list in the format below.
#' @param ... Passed to methods.
#'
#' @returns
#' A list with
#' \describe{
#'   \item{X}{Contrast matrix with one named column per treatment.}
#'   \item{weights}{Weights for the rows of `X`: a vector, or a precision
#'     matrix.}
#'   \item{study}{Optional study labels for the rows of `X`. Needed for
#'     `contrib(by = "study")`, which also needs vector weights.}
#'   \item{interval_weights}{Optional, for `contrib(interval = TRUE)`. A list
#'     of weights, one per draw, or the result of [weight_draws()] or
#'     [weight_grid()]. With a plain list the point estimate is the
#'     contributions at `weights`. Wrap it as `weight_draws(identity, list)`
#'     to use the mean over the draws instead.}
#' }
#'
#' @seealso [weight_draws()], [weight_grid()], [pairwise_weights()],
#'   [contrast_matrix()]
#' @export
#' @examples
#' # Plain list without defining any S3 class
#' X <- contrast_matrix(c("A", "A", "B"), c("B", "C", "C"))
#' res <- list(
#'   X = X,
#'   weights = c(2, 3, 1),
#'   interval_weights = list(c(1, 3, 2), c(3, 2, 1))
#' )
#' contrib(res)
#' contrib(res, interval = TRUE)
#'
#' # Custom S3 class with lazy weight evaluation
#' fit <- structure(
#'   list(X = X, v = c(0.2, 0.3, 0.25)^2, tau = 0.2, tau_draws = c(0.1, 0.2, 0.3)),
#'   class = "example_fit"
#' )
#' nma_weights.example_fit <- function(x, ...) {
#'   w_fn <- function(tau) 1 / (x$v + tau^2)
#'   list(
#'     X = x$X,
#'     weights = w_fn(x$tau),
#'     interval_weights = weight_draws(w_fn, x$tau_draws)
#'   )
#' }
#' .S3method("nma_weights", "example_fit")
#'
#' contrib(fit)
#' contrib(fit, interval = TRUE)
nma_weights <- function(x, ...) {
  UseMethod("nma_weights")
}

#' @export
nma_weights.list <- function(x, ...) {
  rlang::check_dots_empty()
  if (is.object(x)) {
    nma_weights_unsupported(x)
  }
  x
}

#' @export
nma_weights.default <- function(x, ...) {
  nma_weights_unsupported(x)
}

get_nma_weights <- function(x, call = parent.frame()) {
  nma_weights(x) |> check_nma_weights(call = call)
}

nma_weights_unsupported <- function(x, call = parent.frame()) {
  cli::cli_abort(
    c(
      "No {.fn nma_weights} method for class {.cls {class(x)}}.",
      i = "See {.code vignette(\"extending\", package = \"nmacontrib\")} for adding other models."
    ),
    call = call
  )
}

#' Weights that depend on a parameter, for intervals
#'
#' Use these for `interval_weights` in an [nma_weights()] result when the
#' weights are a function of a parameter such as `tau`. `weight_draws()` takes
#' posterior or bootstrap draws of the parameter, and `weight_grid()` takes a
#' function giving its confidence interval. The weights for each draw or grid
#' point are calculated only when [contrib()] needs them.
#'
#' @details
#' With `weight_draws()`, [contrib()] uses up to `n_draws` of the draws (500
#' by default) and reports pointwise quantiles of the contributions. By
#' default (`point = "mean"`) its point estimate is the posterior mean of the
#' contributions over the same draws. Each draw's rows sum to 1, so the mean's
#' rows do too. This means even `contrib()` without `interval = TRUE`
#' evaluates the weights at up to `n_draws` draws. Use `point = "plug_in"`
#' for bootstrap draws, or whenever you want the point estimate to be the
#' contributions at `weights`.
#'
#' With `weight_grid()`, it calls `region(level)` to get the interval, uses
#' `n_draws` evenly spaced points across it (50 by default), and reports the
#' range of the contributions, including those at the point estimate, which
#' is the contributions at `weights`.
#'
#' @param fn A function of the parameter that returns weights for the rows of
#'   `X`.
#' @param samples Draws of the parameter: a vector or list with one element per
#'   draw, or a matrix or data frame with one row per draw.
#' @param point The point estimate [contrib()] reports: the posterior mean of
#'   the contributions over the draws (`"mean"`), or the contributions at
#'   `weights` (`"plug_in"`).
#' @param region A function of `level` that returns `c(lower, upper)`.
#'
#' @returns An object to use as `interval_weights`.
#'
#' @seealso [nma_weights()], [contrib()]
#' @export
#' @examples
#' X <- contrast_matrix(c("A", "A", "B"), c("B", "C", "C"))
#' v <- c(0.2, 0.3, 0.25)^2
#' w_fn <- function(tau) 1 / (v + tau^2)
#'
#' # Posterior samples: posterior mean and pointwise quantiles
#' taus <- seq(0.05, 0.4, length.out = 200)
#' res_bayes <- list(
#'   X = X,
#'   weights = w_fn(0.2),
#'   interval_weights = weight_draws(w_fn, taus)
#' )
#' contrib(res_bayes)
#' contrib(res_bayes, interval = TRUE)
#'
#' # Bootstrap samples: estimate at the fitted weights
#' res_boot <- res_bayes
#' res_boot$interval_weights <- weight_draws(w_fn, taus, point = "plug_in")
#' contrib(res_boot, interval = TRUE)
#'
#' # Confidence region (min/max range)
#' res_freq <- list(
#'   X = X,
#'   weights = w_fn(0.2),
#'   interval_weights = weight_grid(w_fn, function(level) c(0, 0.5))
#' )
#' contrib(res_freq, interval = TRUE)
weight_draws <- function(fn, samples, point = c("mean", "plug_in")) {
  checkmate::check_function(fn) |> check_arg("fn")
  if (NROW(samples) < 1) cli::cli_abort("{.arg samples} must not be empty.")
  point <- rlang::arg_match(point)
  structure(list(fn = fn, samples = samples, point = point), class = "nma_weight_draws")
}

#' @rdname weight_draws
#' @export
weight_grid <- function(fn, region) {
  checkmate::check_function(fn) |> check_arg("fn")
  checkmate::check_function(region) |> check_arg("region")
  structure(list(fn = fn, region = region), class = "nma_weight_grid")
}

# Check an nma_weights() result ------------------------------------------------

check_nma_weights <- function(res, call = parent.frame()) {
  if (!is.list(res)) {
    cli::cli_abort("{.fn nma_weights} must return a list.", call = call)
  }
  checkmate::check_names(
    names(res),
    type = "unique",
    subset.of = c("X", "weights", "study", "interval_weights"),
    must.include = c("X", "weights")
  ) |>
    check_arg("names of nma_weights() result", call = call)
  check_contrasts(res$X, min.rows = 1) |> check_arg("X", call = call)
  check_treatments(colnames(res$X)) |> check_arg("colnames(X)", call = call)
  check_weights(res$weights, nrow(res$X)) |> check_arg("weights", call = call)

  if (!is.null(res[["study"]])) {
    checkmate::check_atomic_vector(res$study, any.missing = FALSE, len = nrow(res$X)) |>
      check_arg("study", call = call)
    res$study <- as.character(res$study)
  }
  iw <- res[["interval_weights"]]
  if (!is.null(iw) && !inherits(iw, c("nma_no_interval", "nma_weight_draws", "nma_weight_grid")) &&
    !(is.list(iw) && !is.object(iw) && length(iw) > 0)) {
    cli::cli_abort(
      "{.field interval_weights} must be a non-empty list of weights, or come from {.fn weight_draws} or {.fn weight_grid}.",
      call = call
    )
  }
  res
}

draws_to_list <- function(draws, idx = NULL) {
  if (is.data.frame(draws)) {
    idx <- idx %||% seq_len(nrow(draws))
    lapply(idx, function(i) as.list(draws[i, , drop = FALSE]))
  } else if (is.matrix(draws)) {
    idx <- idx %||% seq_len(nrow(draws))
    nms <- colnames(draws)
    lapply(idx, function(i) stats::setNames(draws[i, ], nms))
  } else if (is.list(draws)) {
    if (is.null(idx)) draws else draws[idx]
  } else {
    as.list(if (is.null(idx)) draws else draws[idx])
  }
}

eval_weights <- function(fn, theta, n_rows, label, call = parent.frame()) {
  w <- fn(theta)
  check_weights(w, n_rows) |> check_arg(paste("weights for", label), call = call)
  w
}

# Returned by built-in fits that can't give intervals, so that
# contrib(interval = TRUE) can say why.
no_interval_draws <- function(msg) {
  structure(list(msg = msg), class = "nma_no_interval")
}
