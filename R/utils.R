# Linear algebra and graph helpers --------------------------------------------

# Weighted network Laplacian L = X' W X (symmetrized) alongside X' W.
network_laplacian <- function(x, w) {
  xtw <- if (is.matrix(w)) crossprod(x, w) else t(x * w)
  L <- xtw %*% x
  list(L = (L + t(L)) / 2, xtw = xtw)
}

# Symmetric matrix of direct-comparison weights: negative off-diagonal of
# X' W X, with rounding noise set to 0.
edge_weight_matrix <- function(x, w) {
  edge_weights <- -network_laplacian(x, w)$L
  diag(edge_weights) <- 0
  edge_weights[abs(edge_weights) <= zero_tol(edge_weights)] <- 0
  edge_weights
}

# Edge weights at or below this are rounding error. Kept at machine precision
# so that a vague prior next to a very precise trial still counts as an edge.
zero_tol <- function(edge_weights) {
  nrow(edge_weights) * .Machine$double.eps * max(rowSums(abs(edge_weights)), 0)
}

# Moore-Penrose inverse of a Laplacian, L+ = (L + J/n)^-1 - J/n (Rucker 2012),
# with one J/n block per connected component and L scaled to order 1.
pseudo_inv_laplacian <- function(L, component = components(L != 0)) {
  s <- max(abs(diag(L)))
  if (s == 0) {
    return(matrix(0, nrow(L), ncol(L)))
  }
  P <- outer(component, component, "==") / tabulate(component)[component]
  solve(L / s + P) / s - P / s
}

# Connected component of each vertex, from a symmetric adjacency matrix.
components <- function(adj) {
  g <- igraph::graph_from_adjacency_matrix(adj * 1, mode = "undirected", diag = FALSE)
  igraph::components(g)$membership
}

# Nodes and weights of the m-point Gauss-Legendre rule on [0, 1], from the
# eigendecomposition of the Jacobi matrix (Golub and Welsch 1969).
gauss_legendre <- function(m) {
  i <- seq_len(m - 1)
  J <- matrix(0, m, m)
  J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- i / sqrt(4 * i^2 - 1)
  e <- eigen(J, symmetric = TRUE)
  list(x = (e$values + 1) / 2, w = e$vectors[1, ]^2)
}

# Argument checks ---------------------------------------------------------------

# Turn a checkmate::check_*() result (TRUE or a message) into an error.
check_arg <- function(res, arg, call = parent.frame()) {
  if (!isTRUE(res)) {
    cli::cli_abort("{.arg {arg}}: {res}.", call = call)
  }
  invisible()
}

# Treatment names must be unique and can't contain ":", which separates
# treatments in "from:to" labels.
check_treatments <- function(x) {
  res <- checkmate::check_names(x, type = "unique")
  if (isTRUE(res) && any(grepl(":", x, fixed = TRUE))) {
    return("Must not contain ':'")
  }
  res
}

check_contrasts <- function(x, min.rows = 0) {
  res <- checkmate::check_matrix(x, mode = "numeric", min.rows = min.rows, any.missing = FALSE)
  if (!isTRUE(res)) return(res)
  bad <- which(!(rowSums(x == -1) == 1 & rowSums(x == 1) == 1 & rowSums(x != 0) == 2))
  if (length(bad) == 0) return(TRUE)
  sprintf("Each row must have one -1, one +1, and zeros elsewhere (bad rows: %s)", toString(bad))
}

check_level <- function(x) {
  res <- checkmate::check_number(x, lower = 0, upper = 1, finite = TRUE)
  if (isTRUE(res) && (x <= 0 || x >= 1)) {
    return("Must be strictly between 0 and 1")
  }
  res
}

# A weight vector with one entry per row of the contrast matrix, or a
# symmetric n x n precision matrix.
check_weights <- function(x, n) {
  if (is.matrix(x)) {
    res <- checkmate::check_matrix(x, mode = "numeric", nrows = n, ncols = n, any.missing = FALSE)
    if (!isTRUE(res)) return(res)
    if (any(!is.finite(x))) return("Must contain only finite values")
    if (!isSymmetric(unname(x))) return("Must be a symmetric matrix")
    return(TRUE)
  }
  if (!is.null(dim(x))) return("Must be a vector or matrix")
  checkmate::check_numeric(x, len = n, finite = TRUE, any.missing = FALSE)
}

# Requiring the namespace also registers its S3 methods, which a fit read back
# from an RDS file needs (e.g. confint() for metafor, as.array() for multinma).
need_package <- function(pkg, reason = "for this fit", call = parent.frame()) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cli::cli_abort(
      "The {.pkg {pkg}} package is required {reason}. Install it with {.code install.packages(\"{pkg}\")}.",
      call = call
    )
  }
  invisible()
}
