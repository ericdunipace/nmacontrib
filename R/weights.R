#' Pairwise weights from study covariance matrices
#'
#' Turn each study's contrast covariance matrix into Rücker's (2012) adjusted
#' weights, one for each pair of treatments in the study. The result is a list
#' in the [nma_weights()] format that can go straight into [contrib()] or
#' [hat_matrix()].
#'
#' @details
#' For study \eqn{s} with contrasts \eqn{X_s} and sampling covariance
#' \eqn{V_s}, the total covariance is
#' \deqn{\Sigma_s = V_s + \frac{\tau^2}{2} X_s X_s^\top}{Sigma_s = V_s + (tau^2 / 2) X_s X_s'}
#' and the study adds \eqn{L_s = X_s^\top \Sigma_s^{-1} X_s}{L_s = X_s' Sigma_s^{-1} X_s}
#' to the network Laplacian. The adjusted weights are minus the off-diagonal
#' entries of \eqn{L_s}, which don't depend on how the study's contrasts were
#' coded.
#'
#' With the default `tau = 0`, `V` is used as is, so it can be any total
#' covariance matrix.
#'
#' For intervals, wrap it in a function of `tau`:
#' `weight_draws(function(tau) pairwise_weights(X, V, study, tau)$weights, tau_draws)`.
#'
#' Weights for multi-arm studies can be negative if `V` isn't the covariance
#' of contrasts between independent arms, and [contrib()] gives an error for
#' those.
#'
#' @param X Contrast matrix. A study with \eqn{k} treatments needs \eqn{k - 1}
#'   linearly independent contrasts, for example all against one baseline.
#' @param V Sampling covariance of the rows of `X`, with no covariance between
#'   studies. Can be a vector of variances if every study has one row.
#' @param study Study labels for the rows of `X`.
#' @param tau Heterogeneity standard deviation.
#'
#' @returns A list with `X`, `weights`, and `study`, with one row for each pair
#'   of treatments in each study. The rows are grouped by study, so they don't
#'   line up with the rows of the input.
#'
#' @references
#' Rücker G (2012). Network meta-analysis, electrical networks and graph theory.
#' *Research Synthesis Methods*, 3(4), 312-324.
#'
#' @seealso [nma_weights()], [contrast_matrix()], [weight_draws()],
#'   [weight_grid()], [contrib()]
#' @export
#' @examples
#' # One 3-arm study (2 baseline contrasts) and one 2-arm study
#' X <- contrast_matrix(from = c("A", "A", "B"), to = c("B", "C", "C"))
#' V <- rbind(
#'   c(0.20, 0.08, 0.00),
#'   c(0.08, 0.25, 0.00),
#'   c(0.00, 0.00, 0.15)
#' )
#' study <- c("s1", "s1", "s2")
#'
#' res <- pairwise_weights(X, V, study, tau = 0.1)
#' contrib(res, by = "study")
#'
#' # Posterior mean and intervals over posterior draws of tau
#' res$interval_weights <- weight_draws(
#'   function(tau) pairwise_weights(X, V, study, tau)$weights,
#'   seq(0.05, 0.3, length.out = 50)
#' )
#' contrib(res, by = "study", interval = TRUE)
pairwise_weights <- function(X, V, study, tau = 0) {
  call <- environment()
  check_contrasts(X, min.rows = 1) |> check_arg("X")
  check_treatments(colnames(X)) |> check_arg("colnames(X)")
  n <- nrow(X)
  checkmate::check_atomic_vector(study, any.missing = FALSE, len = n) |> check_arg("study")
  study <- as.character(study)
  checkmate::check_number(tau, lower = 0, finite = TRUE) |> check_arg("tau")

  check_weights(V, n) |> check_arg("V")
  if (is.matrix(V)) {
    nz <- which(V != 0, arr.ind = TRUE)
    if (any(study[nz[, 1]] != study[nz[, 2]])) {
      cli::cli_abort("{.arg V} must not have covariances between studies.")
    }
  } else {
    if (any(V <= 0)) cli::cli_abort("{.arg V} must contain positive variances.")
    if (anyDuplicated(study) > 0) {
      cli::cli_abort("A covariance matrix {.arg V} is required when any study has multiple rows.")
    }
  }

  rows <- split(seq_len(n), factor(study, unique(study)))
  blocks <- Map(function(idx, s) {
    Xs <- X[idx, , drop = FALSE]
    nodes <- which(colSums(abs(Xs)) > 0)
    k <- length(nodes)
    if (nrow(Xs) != k - 1 || qr(Xs)$rank != k - 1) {
      cli::cli_abort(
        c(
          "Study {.val {s}} must have {k - 1} linearly independent contrast{?s} for its {k} treatments.",
          i = "Supply contrasts against one baseline (or a chain), not every pair."
        ),
        call = call
      )
    }
    Vs <- if (is.matrix(V)) V[idx, idx, drop = FALSE] else matrix(V[idx], 1, 1)
    P <- chol2inv(chol(Vs + (tau^2 / 2) * tcrossprod(Xs)))
    Xs_sub <- Xs[, nodes, drop = FALSE]
    L <- crossprod(Xs_sub, P %*% Xs_sub)
    L <- (L + t(L)) / 2
    ij <- utils::combn(k, 2)
    m <- ncol(ij)
    X_s <- matrix(0, m, ncol(X))
    X_s[cbind(seq_len(m), nodes[ij[1, ]])] <- -1
    X_s[cbind(seq_len(m), nodes[ij[2, ]])] <- 1
    list(X = X_s, w = -L[t(ij)], study = rep(s, m))
  }, rows, names(rows))

  X_out <- blocks |> lapply(`[[`, "X") |> do.call(what = rbind)
  colnames(X_out) <- colnames(X)
  list(
    X = X_out,
    weights = blocks |> lapply(`[[`, "w") |> unlist(use.names = FALSE),
    study = blocks |> lapply(`[[`, "study") |> unlist(use.names = FALSE)
  )
}

# Gaussian-model weight engine (netmeta, multinma, gemtc) ---------------------

gaussian_weight_fn <- function(d) {
  force(d)
  function(tau) weights_at(d, tau)$w
}

# Build an nma_weights() list from internal Gaussian-model study data.
gaussian_weights <- function(d, tau, draws = NULL) {
  base <- if (is.null(d$arms)) {
    list(X = d$X, study = d$study)
  } else {
    a <- arm_contrasts(d$arms, colnames(d$X))
    list(X = rbind(a$X, d$X), study = c(a$study, d$study))
  }
  w_fn <- gaussian_weight_fn(d)
  draws_spec <- if (is.null(draws) || inherits(draws, "nma_no_interval")) {
    draws
  } else if (is.function(draws)) {
    weight_grid(w_fn, draws)
  } else {
    weight_draws(w_fn, draws)
  }
  list(
    X = base$X,
    weights = w_fn(tau),
    study = base$study,
    interval_weights = draws_spec
  )
}

# Contrasts, weights, and study labels at a given tau. Arm-level studies come first.
weights_at <- function(d, tau) {
  add_tau <- d$add_tau %||% rep(TRUE, nrow(d$X))
  w <- adjust_pair_weights(tau^2 * add_tau, d$v, d$X, d$study)
  if (is.null(d$arms)) {
    return(list(X = d$X, w = w, study = d$study))
  }
  a <- arm_weights(d$arms, colnames(d$X), tau)
  list(X = rbind(a$X, d$X), w = c(a$w, w), study = c(a$study, d$study))
}

# Rücker's (2012) adjusted pairwise weights when every treatment pair in each
# study is supplied as its own row with variance `v` (as in netmeta).
# `tau2` may be a scalar or a per-row vector (0 for prior pseudo-data).
adjust_pair_weights <- function(tau2, v, X, study) {
  v <- v + tau2
  ends <- contrast_ends(X)
  i <- ends$to
  j <- ends$from
  # Two-arm studies have one row, so weight is 1 / v (0 if v == 0).
  w <- ifelse(v > 0, 1 / v, 0)
  multi <- which(duplicated(study) | duplicated(study, fromLast = TRUE))
  for (s in split(multi, study[multi], drop = TRUE)) {
    arms <- unique(c(i[s], j[s]))
    n <- length(arms)
    ij <- cbind(match(i[s], arms), match(j[s], arms))
    D <- matrix(0, n, n)
    D[ij] <- v[s]
    D <- D + t(D)
    # Pivot on the most precise arm (smallest row sum) for numerical stability.
    base <- which.min(rowSums(D))
    other <- setdiff(seq_len(n), base)
    # Covariance of contrasts against the pivot arm, then invert to precision.
    cov <- (outer(D[other, base], D[other, base], "+") - D[other, other]) / 2
    precision <- solve(cov)
    # Expand contrast precision to the n x n treatment Laplacian: off-diagonals
    # give pairwise weights (-precision, and rowSums against the baseline arm).
    W <- matrix(0, n, n)
    W[other, other] <- -precision
    W[base, other] <- W[other, base] <- rowSums(precision)
    w[s] <- W[ij]
  }
  w
}

# Pair weights for arm-level studies at a given tau. Each study's weights are
# the negative off-diagonals of the exact precision it adds for the treatment
# effects once its intercept and random effects are integrated out. The rows
# depend on the data and the intercept prior, not on tau.
arm_weights <- function(arms, trts, tau) {
  arm_blocks(arms, trts, function(s) arm_study_weights(s, trts, tau))
}

arm_contrasts <- function(arms, trts) {
  arm_blocks(arms, trts, function(s) arm_study_contrasts(s, trts))[c("X", "study")]
}

arm_blocks <- function(arms, trts, fn) {
  blocks <- split(arms, factor(arms$study, unique(arms$study))) |> lapply(fn)
  X <- c(list(matrix(0, 0, length(trts))), lapply(blocks, `[[`, "X")) |> do.call(what = rbind)
  colnames(X) <- trts
  list(
    X = X,
    w = blocks |> lapply(`[[`, "w") |> unlist(use.names = FALSE),
    study = blocks |> lapply(`[[`, "study") |> unlist(use.names = FALSE)
  )
}

arm_study_contrasts <- function(s, trts) {
  # The anchor only gains weight from a study that lacks it through the prior.
  nodes <- unique(s$trt)
  if (is.finite(s$intercept_variance[1])) {
    nodes <- union(nodes, s$anchor[1])
  }
  nodes <- trts[trts %in% nodes]
  if (length(nodes) < 2) {
    return(list(
      X = matrix(0, 0, length(trts)),
      study = character(0),
      nodes = nodes,
      ij = matrix(integer(0), 2, 0)
    ))
  }
  ij <- utils::combn(length(nodes), 2)
  X <- outer(nodes[ij[2, ]], trts, "==") - outer(nodes[ij[1, ]], trts, "==")
  list(X = X, study = rep(s$study[1], ncol(ij)), nodes = nodes, ij = ij)
}

# One study: y ~ N(mu + d[trt] - d[anchor] + delta, v) with
# delta ~ MVN(0, tau^2 R) on the arms with random effects and
# mu ~ N(., intercept_variance).
arm_study_weights <- function(s, trts, tau) {
  con <- arm_study_contrasts(s, trts)
  nodes <- con$nodes
  if (length(nodes) < 2) {
    return(list(X = con$X, w = numeric(0), study = con$study))
  }

  anchor <- s$anchor[1]
  q <- 1 / s$intercept_variance[1]
  A <- outer(s$trt, nodes, "==")
  # With a flat prior (q == 0), subtracting anchor cancels in the Schur complement.
  if (q > 0) {
    A <- A - outer(rep(anchor, nrow(s)), nodes, "==")
  }
  Q <- solve(diag(s$v, nrow(s)) + tau^2 * re_cor(s$re))
  Q1 <- rowSums(Q)
  # Schur complement onto d; P is a Laplacian on `nodes`, so -P gives edge weights.
  P <- crossprod(A, (Q - tcrossprod(Q1) / (sum(Q1) + q)) %*% A)

  list(X = con$X, w = -P[t(con$ij)], study = con$study)
}

# Correlation of the random effects within a study: 1 on the diagonal and 1/2
# off it among arms with random effects, 0 elsewhere.
re_cor <- function(re) {
  R <- outer(re, re) / 2
  diag(R) <- as.numeric(re)
  R
}

# Helpers shared by Bayesian backends (gemtc and multinma) -------------------

# All pairwise contrasts within each study from a one-row-per-arm contrast
# table, where non-baseline rows carry contrast SEs against baseline and the
# baseline row carries the shared baseline-arm SE (or NA for two-arm studies).
contrast_pairs <- function(study, trt, se, is_base, trts) {
  study <- as.character(study)
  v_base <- se[is_base][match(study, study[is_base])]^2
  v_base[is.na(v_base)] <- 0
  arms <- data.frame(
    id = seq_along(study),
    study = study,
    trt = as.character(trt),
    v = ifelse(is_base, v_base, se^2 - v_base)
  )
  pairs <- merge(arms, arms, by = "study")
  pairs <- pairs[pairs$id.x < pairs$id.y, ]
  X <- outer(pairs$trt.y, trts, "==") - outer(pairs$trt.x, trts, "==")
  colnames(X) <- trts
  list(
    X = X,
    v = pairs$v.x + pairs$v.y,
    study = pairs$study,
    add_tau = rep(TRUE, nrow(pairs))
  )
}

# A normal prior on the effect of `to` against `from` acts like a two-arm study
# with variance s2. It describes the average effect, so no tau^2.
add_trt_prior <- function(d, s2, from, to, label) {
  if (is.infinite(s2)) return(d)
  trts <- colnames(d$X)
  n <- length(to)
  d$X <- rbind(d$X, outer(to, trts, "==") - outer(from, trts, "=="))
  d$v <- c(d$v, rep(s2, n))
  d$study <- c(d$study, label)
  d$add_tau <- c(d$add_tau, rep(FALSE, n))
  d
}
