#' Random-walk contributions to network treatment comparisons
#'
#' Calculate how much each direct comparison, or each study, contributes to
#' the network estimates, using the random-walk approach of Davies et al.
#' (2022).
#'
#' @details
#' We think of the network as an electrical circuit, with the weights as
#' conductances (Rücker, 2012). A random walk that follows the flow between
#' two treatments picks out paths through the network, and each path's
#' probability is split equally among its edges. So the contributions are
#' non-negative and each row sums to 1. With `by = "study"`, an edge's
#' contribution is split between its studies in proportion to their weights.
#'
#' @param x A contrast matrix, or a fit from [netmeta::netmeta()],
#'   [metafor::rma.mv()], [multinma::nma()], [gemtc::mtc.run()], or anything
#'   else with an [nma_weights()] method.
#' @param weights Weights for the rows of `x`: a vector, or a precision matrix.
#' @param comparisons Comparisons to calculate contributions for: a contrast
#'   matrix, or labels like `"A:B"` for the contrast B - A. Defaults to all
#'   pairs of treatments.
#' @param ... For a fit, arguments passed on to the matrix method, such as
#'   `comparisons`.
#' @param by Columns for direct comparisons (`"edge"`) or studies (`"study"`).
#' @param interval If `TRUE`, return intervals that reflect uncertainty in the
#'   weights.
#' @param level Confidence or credible level.
#' @param n_draws Number of draws or grid points for the intervals, and the
#'   number of posterior draws the posterior-mean estimate averages over.
#'   Defaults to 500 for posterior draws and 50 for a grid.
#' @returns A matrix of class `nma_contrib` with one row per comparison and one
#'   column per edge or study. With `interval = TRUE`, a data frame of class
#'   `nma_contrib_interval` with columns `comparison`, `source`, `estimate`,
#'   `lower`, and `upper`. See [print.nma_contrib()] for ways to view it.
#' @section Intervals:
#' For the built-in models the intervals only reflect uncertainty in `tau`,
#' with the study standard errors treated as known. For `netmeta` and `rma.mv`
#' fits we take the range of the contributions over a grid of `tau` values
#' across its confidence interval, plus the estimate. For `multinma` and
#' `gemtc` fits we take pointwise quantiles over posterior draws of `tau`, and
#' the point estimate is the posterior mean of the contributions over the same
#' draws, so it is calculated from the draws even when `interval = FALSE`.
#' Every draw's rows sum to 1, so the mean's rows do too. The mean usually
#' falls inside its credible interval, but this isn't guaranteed, for example
#' for an edge that is missing from almost every draw. See [weight_draws()]
#' for other fits, and the vignette for each model.
#' @section Supported models:
#' * [netmeta::netmeta()]: `vignette("netmeta", package = "nmacontrib")`
#' * [metafor::rma.mv()]: `vignette("metafor", package = "nmacontrib")`
#' * [multinma::nma()]: `vignette("multinma", package = "nmacontrib")`
#' * [gemtc::mtc.run()]: `vignette("gemtc", package = "nmacontrib")`
#'
#' For other models, see `vignette("extending", package = "nmacontrib")`.
#' @seealso [print.nma_contrib()], [plot.nma_contrib()], [hat_matrix()],
#'   [nma_weights()]
#'
#' @references
#' Davies AL, Papakonstantinou T, Nikolakopoulou A, Rücker G, Galla T (2022).
#' Network meta-analysis and random walks. *Statistics in Medicine*, 41(12),
#' 2091-2114.
#'
#' Papakonstantinou T, Nikolakopoulou A, Rücker G, Chaimani A, Schwarzer G,
#' Egger M, Salanti G (2018). Estimating the contribution of studies in network
#' meta-analysis: paths, flows and streams. *F1000Research*, 7, 610.
#'
#' Rücker G (2012). Network meta-analysis, electrical networks and graph theory.
#' *Research Synthesis Methods*, 3(4), 312-324.
#'
#' @export
#' @examples
#' x <- matrix(
#'   c(-1,  1, 0,
#'      0, -1, 1,
#'     -1,  0, 1),
#'   nrow = 3, byrow = TRUE,
#'   dimnames = list(NULL, c("A", "B", "C"))
#' )
#' w <- c(2, 3, 1)
#' contrib(x, w)
#'
#' @examplesIf requireNamespace("netmeta", quietly = TRUE) && requireNamespace("meta", quietly = TRUE)
#' contrasts <- meta::pairwise(
#'   treat = treatment, mean = mean, sd = sd, n = n,
#'   studlab = study, data = parkinsons_nma, sm = "MD"
#' )
#' fit <- netmeta::netmeta(contrasts)
#' \donttest{
#'   contrib(fit)
#'   contrib(fit, by = "study")
#'   contrib(fit, interval = TRUE)
#' }
contrib <- function(x, ...) {
  UseMethod("contrib")
}

#' @rdname contrib
#' @export
contrib.matrix <- function(x, weights, comparisons = all_pairs(ncol(x)), ...) {
  rlang::check_dots_empty()
  check_contrasts(x) |> check_arg("x")
  if (!missing(comparisons)) {
    comparisons <- check_targets(comparisons, x, arg = "comparisons")
  }
  check_weights(weights, nrow(x)) |> check_arg("weights")
  contrib_calc(x, edge_weight_matrix(x, weights), comparisons)
}

#' @rdname contrib
#' @export
contrib.default <- function(
  x,
  ...,
  by = c("edge", "study"),
  interval = FALSE,
  level = 0.95,
  n_draws = NULL
) {
  by <- match.arg(by)
  checkmate::check_flag(interval) |> check_arg("interval")
  check_level(level) |> check_arg("level")
  if (!is.null(n_draws)) {
    checkmate::check_int(n_draws, lower = 2) |> check_arg("n_draws")
  }

  call <- environment()
  e <- get_nma_weights(x, call = call)
  if (by == "study" && is.null(e$study)) {
    cli::cli_abort("{.code by = \"study\"} needs {.field study} labels from {.fn nma_weights}.")
  }
  # Posterior draws summarize to their mean, so the estimate comes from the
  # draws and the plug-in weights aren't used.
  use_mean <- inherits(e$interval_weights, "nma_weight_draws") && identical(e$interval_weights[["point"]], "mean")
  if (interval && is.null(e$interval_weights)) {
    cli::cli_abort("Intervals are not available for this fit: it has no {.field interval_weights}.")
  }
  if (interval || use_mean) {
    spec <- resolve_interval_weights(e$interval_weights, level = level, n_draws = n_draws, call = call)
  }

  comparisons <- resolve_contrib_comparisons(e$X, ..., call = call)
  quad <- gauss_legendre(ncol(e$X) %/% 2)
  # The edges are usually the same in every draw, so find the components of
  # the network once and only redo it for draws where the edges change.
  adj <- edge_weight_matrix(e$X, e$weights) > 0
  net <- list(adj = adj, component = components(adj))
  if (!use_mean) {
    estimate <- contrib_with_weights(e$weights, e$X, comparisons, e$study, by, quad, net, call = call)
    if (!interval) {
      return(estimate)
    }
  }

  thetas <- spec$thetas
  draws <- lapply(seq_along(thetas), function(i) {
    w <- eval_weights(spec$fn, thetas[[i]], nrow(e$X), label = paste("draw", i), call = call)
    contrib_with_weights(w, e$X, comparisons, e$study, by, quad, net, call = call)
  })

  # An edge whose weight is 0 in some draws is missing from those draws'
  # columns (and counts as 0), so line up the columns before summarizing.
  init <- if (use_mean) character(0) else colnames(estimate)
  sources <- Reduce(union, lapply(draws, colnames), init = init)
  template <- matrix(0, nrow(draws[[1]]), length(sources), dimnames = list(rownames(draws[[1]]), sources))
  align_sources <- function(m) {
    out <- template
    out[, colnames(m)] <- m
    out
  }
  nd <- length(draws)
  M <- vapply(draws, align_sources, template) |> matrix(ncol = nd)
  nr <- nrow(template)
  nc <- ncol(template)
  if (use_mean) {
    # Cells are in column-major order, as vapply() stacks them.
    estimate <- matrix(rowMeans(M), nr, nc, dimnames = dimnames(template))
    if (!interval) {
      return(new_nma_contrib(estimate))
    }
  } else {
    estimate <- align_sources(estimate)
  }

  # One row per cell of the estimate, one column per draw, with each row
  # sorted. Sorting everything in one go is much faster than quantile() per cell.
  M <- matrix(M[order(rep(seq_len(nrow(M)), nd), M, method = "radix")], ncol = nd, byrow = TRUE)
  if (spec$kind == "range") {
    lower <- pmin(M[, 1], estimate)
    upper <- pmax(M[, nd], estimate)
  } else {
    # quantile() type 7
    index <- 1 + (nd - 1) * c(1 - level, 1 + level) / 2
    q <- function(i) {
      h <- index[i] - floor(index[i])
      (1 - h) * M[, floor(index[i])] + h * M[, ceiling(index[i])]
    }
    lower <- q(1)
    upper <- q(2)
  }
  lower_mat <- matrix(lower, nr, nc)
  upper_mat <- matrix(upper, nr, nc)

  data.frame(
    comparison = rep(rownames(estimate), each = nc),
    source = rep(colnames(estimate), times = nr),
    estimate = as.vector(t(estimate)),
    lower = as.vector(t(lower_mat)),
    upper = as.vector(t(upper_mat))
  ) |>
    new_nma_contrib_interval(level = level)
}

resolve_contrib_comparisons <- function(X, comparisons = all_pairs(ncol(X)), ..., call = parent.frame()) {
  rlang::check_dots_empty(call = call)
  if (missing(comparisons)) {
    return(comparisons)
  }
  check_targets(comparisons, X, arg = "comparisons", call = call)
}

# Turn interval_weights into a list of parameter values (thetas) to evaluate
# the weight function at, and how to summarize the results.
resolve_interval_weights <- function(iw, level, n_draws, call = parent.frame()) {
  if (inherits(iw, "nma_no_interval")) {
    cli::cli_abort(iw$msg, call = call)
  }

  if (inherits(iw, "nma_weight_grid")) {
    limits <- iw$region(level)
    thetas <- seq(limits[1], limits[2], length.out = n_draws %||% 50) |> unique() |> as.list()
    return(list(fn = iw$fn, thetas = thetas, kind = "range"))
  }

  if (inherits(iw, "nma_weight_draws")) {
    fn <- iw$fn
    samples <- iw$samples
  } else {
    fn <- identity
    samples <- iw
  }

  # Thin to n draws: quantiles for a numeric vector, evenly spaced rows otherwise.
  n <- n_draws %||% 500
  if (is.numeric(samples) && is.null(dim(samples))) {
    vals <- if (length(samples) > n) stats::quantile(samples, stats::ppoints(n), names = FALSE) else samples
    thetas <- as.list(vals)
  } else {
    N <- NROW(samples)
    idx <- if (N > n) round(seq(1, N, length.out = n)) else seq_len(N)
    thetas <- draws_to_list(samples, idx)
  }
  list(fn = fn, thetas = thetas, kind = "quantile")
}

contrib_with_weights <- function(w, X, comparisons, study, by, quad, net, call = parent.frame()) {
  edge_weights <- edge_weight_matrix(X, w)
  if (by == "study") {
    if (is.matrix(w)) {
      cli::cli_abort("{.code by = \"study\"} needs a weight vector, not a precision matrix.", call = call)
    }
    # Each edge is split between its studies in proportion to their weights,
    # which only makes sense if no study has a negative weight.
    neg <- w < -zero_tol(edge_weights)
    if (any(neg)) {
      cli::cli_abort(
        c(
          "Study contributions are undefined when a study has a negative weight.",
          x = "Negative weights for {.val {unique(study[neg])}}.",
          i = "Use {.code by = \"edge\"} instead."
        ),
        call = call
      )
    }
  }
  out <- contrib_calc(X, edge_weights, comparisons, quad = quad, net = net, call = call)
  if (by == "study") out <- edge_to_study_contrib(out, X, w, study)
  out
}

# Random-walk edge contributions (Davies et al. 2022) for observed contrasts x,
# symmetric direct-comparison weights edge_weights, and target contrasts b.
contrib_calc <- function(
  x,
  edge_weights,
  b,
  quad = gauss_legendre(ncol(x) %/% 2),
  net = NULL,
  call = parent.frame()
) {
  trt <- colnames(x) %||% seq_len(ncol(x))
  if (any(edge_weights < 0)) {
    neg <- which(edge_weights < 0 & upper.tri(edge_weights), arr.ind = TRUE)
    cli::cli_abort(
      c(
        "Contributions are undefined when edge weights are negative.",
        x = "Negative weight for {.val {paste(trt[neg[, 1]], trt[neg[, 2]], sep = ':')}}.",
        i = "Check the weights, or the standard errors of any multi-arm studies."
      ),
      call = call
    )
  }

  ends <- contrast_ends(b)
  from <- ends$from
  to <- ends$to
  labels <- rownames(b) %||% paste(trt[from], trt[to], sep = ":")
  adj <- edge_weights > 0
  component <- if (identical(adj, net$adj)) net$component else components(adj)
  apart <- component[from] != component[to]
  if (any(apart)) {
    cli::cli_abort("No studies connect {.val {labels[apart]}}.", call = call)
  }

  # Potentials phi = L+ b' give the unit flow from `from` to `to` (Rucker 2012).
  L <- diag(rowSums(edge_weights), nrow(edge_weights)) - edge_weights
  phi <- tcrossprod(pseudo_inv_laplacian(L, component), b)

  # The C code needs the integral of x^(len - 1) over [0, 1] for walks of
  # length up to n - 1; Gauss-Legendre with n %/% 2 nodes is exact for that.
  edges <- which(edge_weights > 0 & upper.tri(edge_weights), arr.ind = TRUE)
  out <- .Call(C_random_walk, edge_weights, phi, from, to, edges, quad$x, quad$w)
  dimnames(out) <- list(labels, paste(trt[edges[, 1]], trt[edges[, 2]], sep = ":"))
  new_nma_contrib(out)
}

# Split each edge's contribution between its studies in proportion to their
# weights.
edge_to_study_contrib <- function(out, X, w, study) {
  tab <- tapply(pmax(w, 0), list(edge_labels(X), study), sum, default = 0)
  shares <- tab[colnames(out), , drop = FALSE]
  shares <- shares / rowSums(shares)
  new_nma_contrib(out %*% shares)
}
