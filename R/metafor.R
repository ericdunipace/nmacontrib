#' @export
nma_weights.rma.mv <- function(x, ...) {
  rlang::check_dots_empty()
  d <- rma_mv_data(x)
  base <- pairwise_weights(d$X, d$V, d$study, tau = sqrt(x$tau2))
  draws <- if (!x$withG || isTRUE(x$vc.fix$tau2)) {
    no_interval_draws("Intervals require a fit that estimates tau.")
  } else {
    w_fn <- function(tau) pairwise_weights(d$X, d$V, d$study, tau = tau)$weights
    weight_grid(w_fn, function(level) {
      need_package("metafor")
      limits <- stats::confint(x, tau2 = 1, level = level)$random["tau", -1]
      if (anyNA(limits)) {
        cli::cli_abort("{.pkg metafor} could not find confidence limits for tau.")
      }
      limits
    })
  }
  c(base, list(interval_weights = draws))
}

rma_mv_data <- function(x) {
  check_rma_mv(x)
  # Treatment dummies omit the reference treatment (coded +1 against it, or
  # -1/+1 for non-reference pairs), so -rowSums recovers its column.
  X <- cbind(reference = -rowSums(x$X), x$X)
  check_contrasts(X) |> check_arg("model matrix")
  V <- as.matrix(x$V)
  study <- if (x$withG) {
    as.character(x$mf.g$outer)
  } else {
    fe_study_labels(x$slab[x$not.na], components(V != 0))
  }
  nz <- which(V != 0, arr.ind = TRUE)
  if (any(study[nz[, 1]] != study[nz[, 2]])) {
    cli::cli_abort("{.arg V} must not have covariances between studies.")
  }

  # struct = "CS" with rho = 1/2 matches NMA random effects only when each
  # study's contrasts share one baseline arm (same sign on the shared column).
  rows <- split(seq_len(nrow(X)), factor(study, unique(study)))
  has_common_base <- vapply(rows, function(s) {
    Xs <- X[s, , drop = FALSE]
    base <- which(colSums(Xs == -1) == nrow(Xs))
    length(base) == 1 && !anyDuplicated(c(base, contrast_ends(Xs)$to))
  }, logical(1))
  if (!all(has_common_base)) {
    bad <- names(rows)[!has_common_base]
    cli::cli_abort(c(
      "Each study's contrasts must share one baseline treatment.",
      x = "Check {cli::qty(bad)}stud{?y/ies} {.val {bad}}."
    ))
  }

  list(X = X, V = V, study = study)
}

# Study labels for fixed-effect fits: one per block of V, taken from slab with
# metafor's .1, .2, ... suffix for duplicate labels removed.
fe_study_labels <- function(slab, blocks) {
  slab <- as.character(slab)
  out <- slab[match(blocks, blocks)]
  for (s in split(seq_along(blocks), blocks)) {
    if (length(s) < 2) next
    labs <- slab[s]
    if (!all(grepl("\\.[0-9]+$", labs))) next
    stems <- sub("\\.[0-9]+$", "", labs)
    if (length(unique(stems)) == 1 && nzchar(stems[1]) && !(stems[1] %in% out[-s])) {
      out[s] <- stems[1]
    }
  }
  out
}

check_rma_mv <- function(x, call = parent.frame()) {
  problems <- c(
    if (x$int.incl) "Remove the intercept: use {.code mods = ~ B + C - 1}.",
    if (x$withS || x$withH) "Use a single random term {.code ~ comp | study}.",
    if (x$withG && x$struct[1] != "CS") {
      "The random term must use {.code struct = \"CS\"}, not {.val {x$struct[1]}}."
    },
    if (x$withG && x$struct[1] == "CS" && !(isTRUE(x$vc.fix$rho) && abs(x$rho - 0.5) < 1e-8)) {
      "Fix {.code rho = 1/2} in the random term."
    },
    if (x$withG && anyDuplicated(x$mf.g)) {
      "Each row of a study needs its own level of the inner factor."
    },
    if (isTRUE(x$withR)) "Known correlation matrices {.arg R} are not supported.",
    if (!is.null(x$W)) "Custom weights {.arg W} are not supported."
  )
  if (length(problems) > 0) {
    cli::cli_abort(
      c(
        "Can't calculate weights for this {.pkg metafor} fit.",
        stats::setNames(problems, rep("x", length(problems)))
      ),
      call = call
    )
  }
}
