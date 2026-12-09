check_netmeta <- function(x, call = parent.frame()) {
  if (inherits(x, c("netcomb", "discomb", "netmetabin"))) {
    cli::cli_abort(
      c(
        "Can't calculate weights for this {.pkg netmeta} fit.",
        x = "Only standard inverse-variance {.fn netmeta::netmeta} fits are supported, not {.cls {class(x)[1]}}."
      ),
      call = call
    )
  }
}

#' @export
nma_weights.netmeta <- function(x, ...) {
  rlang::check_dots_empty()
  d <- netmeta_data(x)
  draws <- if (isFALSE(x$random) && isTRUE(x$common)) {
    no_interval_draws(c(
      "Intervals require a random-effects fit.",
      x = "This fit has {.code random = FALSE} and {.code common = TRUE}.",
      i = "Refit with {.code random = TRUE} or use {.code interval = FALSE}."
    ))
  } else if (!is.null(x$tau.preset)) {
    no_interval_draws(c(
      "Intervals require a fit that estimates tau.",
      x = cli::format_inline("This fit fixed {.code tau.preset = {x$tau.preset}}.")
    ))
  } else {
    function(level) q_profile(x, level = level)
  }
  gaussian_weights(d, netmeta_tau(x), draws = draws)
}

netmeta_data <- function(x) {
  check_netmeta(x)
  X <- x$B.matrix
  rownames(X) <- NULL
  list(X = X, v = x$seTE^2, study = as.character(x$studlab), add_tau = rep(TRUE, nrow(X)))
}

# Respect common-only fits; netmeta also reports NA when df.Q == 0.
netmeta_tau <- function(x) {
  if ((isFALSE(x$random) && isTRUE(x$common)) || is.na(x$tau)) 0 else x$tau
}

#' @rdname q_profile
#' @order 3
#' @export
q_profile.netmeta <- function(x, level = 0.95, ...) {
  call <- environment()
  check_netmeta(x, call = call)
  q_profile_calc(
    x$TE,
    design = x$B.matrix,
    w2 = function(tau2) adjust_pair_weights(tau2, x$seTE^2, x$B.matrix, x$studlab),
    df = x$df.Q,
    level = level,
    ...,
    call = call
  )
}
