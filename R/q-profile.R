#' Q-profile interval for heterogeneity
#'
#' Calculates a confidence interval for the heterogeneity standard deviation
#' using the residual Q statistic. Study standard errors are treated as known.
#'
#' @param x A `netmeta` fit or a numeric outcome vector.
#' @param design Design matrix, possibly including covariates.
#' @param weights Function of `tau`, the heterogeneity standard deviation,
#'   returning a weight vector or precision matrix.
#' @param df Residual degrees of freedom; defaults to `length(x)` minus the
#'   rank of `design`.
#' @param level Confidence level, strictly between 0 and 1.
#' @param ... Further arguments to methods.
#' @returns A named numeric vector containing the lower and upper limits for `tau`.
#' @references
#' Viechtbauer W (2007). Confidence intervals for the amount of heterogeneity
#' in meta-analysis. *Statistics in Medicine*, 26(1), 37-52.
#' @name q_profile
#' @order 1
#' @export
#' @examples
#' y <- c(-1.2, -0.3, 0.4, 1.1, 1.8, 2.5)
#' v <- c(0.05, 0.08, 0.06, 0.07, 0.09, 0.04)
#' q_profile(y, design = matrix(1, length(y), 1), weights = function(tau) 1 / (v + tau^2))
#'
#' @examplesIf requireNamespace("netmeta", quietly = TRUE) && requireNamespace("meta", quietly = TRUE)
#' contrasts <- meta::pairwise(
#'   treat = treatment, mean = mean, sd = sd, n = n,
#'   studlab = study, data = parkinsons_nma, sm = "MD"
#' )
#' fit <- netmeta::netmeta(contrasts)
#' q_profile(fit)
q_profile <- function(x, ...) UseMethod("q_profile")

#' @rdname q_profile
#' @order 2
#' @export
q_profile.default <- function(
  x,
  design,
  weights,
  df = length(x) - qr(design)$rank,
  level = 0.95,
  ...
) {
  call <- environment()
  rlang::check_dots_empty()
  if (!is.function(weights)) {
    cli::cli_abort("{.arg weights} must be a function of tau.")
  }
  w2 <- function(tau2) weights(sqrt(tau2))
  q_profile_calc(x, design = design, w2 = w2, df = df, level = level, call = call)
}

# Internal Q-profile engine parameterized by tau^2 (variance).
q_profile_calc <- function(y, design, w2, df, level, ..., call = parent.frame()) {
  rlang::check_dots_empty(call = call)
  check_level(level) |> check_arg("level", call = call)
  if (df <= 0) {
    cli::cli_abort("{.arg df} must be positive: there is no information about tau.", call = call)
  }
  Q_fun <- function(tau2) {
    weighted_rss(design, y, w2(tau2))
  }
  limit <- function(p) {
    cutoff <- stats::qchisq(p, df)
    if (Q_fun(0) <= cutoff) {
      return(0)
    }
    # Start with tau^2 up to mean(y^2); uniroot extends the bracket if needed.
    upper <- mean(y^2)
    stats::uniroot(
      function(tau2) Q_fun(tau2) - cutoff,
      c(0, upper),
      extendInt = "downX",
      tol = 1e-10 * upper
    )$root
  }
  alpha <- (1 - level) / 2
  # Q decreases in tau^2, so the upper chi-square quantile gives the lower limit.
  sqrt(c(lower = limit(1 - alpha), upper = limit(alpha)))
}

# Weighted residual sum of squares; W is a weight vector or precision matrix.
weighted_rss <- function(X, y, W) {
  if (is.matrix(W)) {
    # R'R = W, so R whitens X and y.
    R <- chol(W)
    X <- R %*% X
    y <- R %*% y
  } else {
    sw <- sqrt(W)
    X <- sw * X
    y <- sw * y
  }
  sum(stats::lm.fit(X, y)$residuals^2)
}
