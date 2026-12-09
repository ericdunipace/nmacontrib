#' Hat matrices for network meta-analysis
#'
#' Calculate how much each observed contrast contributes to each network
#' estimate.
#'
#' @details
#' For multi-arm studies the columns depend on which contrasts were used to
#' code the study, so they aren't edge-level contributions. Use [contrib()]
#' for those. For `multinma` and `gemtc` fits the priors act as pseudo-data,
#' so they add rows and columns.
#'
#' @inheritParams contrib
#' @param comparisons Comparisons to calculate the hat matrix for: a contrast
#'   matrix, or labels like `"A:B"` for the contrast B - A. Defaults to `x`.
#'
#' @returns A matrix with one row per comparison and one column per row of `x`.
#'
#' @references
#' König J, Krahn U, Binder H (2013). Visualizing the flow of evidence in
#' network meta-analysis and characterizing mixed treatment comparisons.
#' *Statistics in Medicine*, 32(30), 5414-5429.
#'
#' @export
#' @examples
#' x <- matrix(c(-1, 0, 1, -1, 0, 1), nrow = 2, ncol = 3)
#' w <- c(1, 1)
#' targets <- matrix(c(-1, 0, -1, 1, -1, 0, 0, 1, 1), nrow = 3, ncol = 3)
#' hat_matrix(x, w)
#' hat_matrix(x, w, targets)
hat_matrix <- function(x, ...) {
  UseMethod("hat_matrix")
}

#' @rdname hat_matrix
#' @export
hat_matrix.matrix <- function(x, weights, comparisons = x, ...) {
  rlang::check_dots_empty()
  check_contrasts(x) |> check_arg("x")
  if (!missing(comparisons)) {
    comparisons <- check_targets(comparisons, x, arg = "comparisons")
  }
  check_weights(weights, nrow(x)) |> check_arg("weights")

  # H = B L+ X'W, with L = X'WX
  lap <- network_laplacian(x, weights)
  off <- lap$L
  diag(off) <- 0
  component <- components(abs(off) > zero_tol(off))
  comparisons %*% pseudo_inv_laplacian(lap$L, component) %*% lap$xtw
}

#' @rdname hat_matrix
#' @export
hat_matrix.default <- function(x, ...) {
  call <- environment()
  e <- get_nma_weights(x, call = call)

  ends <- contrast_ends(e$X)
  from <- colnames(e$X)[ends$from]
  to <- colnames(e$X)[ends$to]
  rownames(e$X) <- if (!is.null(e$study)) {
    paste0(e$study, " ", from, ":", to)
  } else {
    paste0(from, ":", to)
  }

  hat_matrix(e$X, e$weights, ...)
}
