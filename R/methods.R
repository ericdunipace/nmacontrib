#' Print, format, and convert contribution results
#'
#' `print()` shows an `nma_contrib` matrix with zeros as dots. For an
#' `nma_contrib_interval` data frame, `print()` and `format()` give a table of
#' `"estimate (lower, upper)"` entries, with one row per comparison and one
#' column per source, and `as.matrix()` gives the same layout as numbers.
#'
#' @details
#' `as.matrix()` gives the point estimates by default, so
#' `as.matrix(contrib(fit, interval = TRUE))` has the same values as
#' `contrib(fit)`. Use `format()` to show a few columns or to pass the table to
#' [knitr::kable()], and [as.data.frame()] for the long form.
#'
#' @param x Result from [contrib()].
#' @param digits Decimal places.
#' @param zero.print What to show for zeros.
#' @param ... Passed to [base::print()] for `print()`, otherwise must be empty.
#' @returns `print()` returns `x` invisibly, `format()` a character matrix, and
#'   `as.matrix()` a numeric matrix.
#' @seealso [contrib()], [plot.nma_contrib()]
#' @examples
#' x <- rbind(c(-1, 1, 0), c(0, -1, 1), c(-1, 0, 1))
#' colnames(x) <- c("A", "B", "C")
#' cm <- contrib(x, weights = c(2, 3, 1))
#' print(cm, digits = 2, zero.print = "0")
#'
#' @examplesIf requireNamespace("netmeta", quietly = TRUE) && requireNamespace("meta", quietly = TRUE)
#' contrasts <- meta::pairwise(
#'   treat = treatment, mean = mean, sd = sd, n = n,
#'   studlab = study, data = parkinsons_nma, sm = "MD"
#' )
#' fit <- netmeta::netmeta(contrasts)
#' iv <- contrib(fit, interval = TRUE, n_draws = 20)
#' iv
#' format(iv, digits = 3)[, 1:2]
#' as.matrix(iv)[, 1:2]
#' as.matrix(iv, "upper")[, 1:2]
#' @export
print.nma_contrib <- function(x, digits = 3, zero.print = ".", ...) {
  mat <- unclass(x)
  formatted <- formatC(mat, digits = digits, format = "f")
  formatted[mat == 0] <- zero.print
  print(formatted, quote = FALSE, right = TRUE, ...)
  invisible(x)
}

# Keep the class (and its printing) while the result is still a matrix.
#' @export
`[.nma_contrib` <- function(x, ...) {
  out <- NextMethod()
  if (is.matrix(out)) new_nma_contrib(out) else out
}

#' @rdname print.nma_contrib
#' @export
print.nma_contrib_interval <- function(x, digits = 2, zero.print = ".", ...) {
  # e.g. after selecting columns: print as a plain data frame
  if (!all(c("comparison", "source", "estimate", "lower", "upper") %in% names(x))) {
    return(NextMethod())
  }
  lvl <- format_level(x)
  cat(if (is.null(lvl)) "# Contribution intervals\n" else paste("#", lvl, "contribution intervals\n"))
  print(format(x, digits = digits, zero.print = zero.print), ...)
  invisible(x)
}

#' @rdname print.nma_contrib
#' @export
format.nma_contrib_interval <- function(x, digits = 2, zero.print = ".", ...) {
  rlang::check_dots_empty()
  layout <- interval_layout(x)
  mat <- matrix(NA_character_, length(layout$rows), length(layout$cols),
    dimnames = list(layout$rows, layout$cols)
  )
  if (nrow(x) > 0) {
    fmt <- function(v) formatC(v, digits = digits, format = "f")
    formatted <- paste0(fmt(x$estimate), " (", fmt(x$lower), ", ", fmt(x$upper), ")")
    formatted[x$estimate == 0 & x$lower == 0 & x$upper == 0] <- zero.print
    mat[layout$idx] <- formatted
  }
  noquote(mat, right = TRUE)
}

#' @rdname print.nma_contrib
#' @param value `"estimate"`, `"lower"`, or `"upper"`.
#' @export
as.matrix.nma_contrib_interval <- function(x, value = c("estimate", "lower", "upper"), ...) {
  rlang::check_dots_empty()
  value <- match.arg(value)
  layout <- interval_layout(x)
  mat <- matrix(NA_real_, length(layout$rows), length(layout$cols),
    dimnames = list(layout$rows, layout$cols)
  )
  if (nrow(x) > 0) {
    mat[layout$idx] <- x[[value]]
  }
  mat
}

new_nma_contrib <- function(x) {
  structure(x, class = c("nma_contrib", "matrix", "array"))
}

new_nma_contrib_interval <- function(x, level = NULL) {
  structure(x, level = level, class = c("nma_contrib_interval", "data.frame"))
}

# Comparison x source layout of the long interval data frame, with the matrix
# index of each row.
interval_layout <- function(x) {
  comparison <- as.character(x$comparison)
  source <- as.character(x$source)
  rows <- unique(comparison)
  cols <- unique(source)
  list(rows = rows, cols = cols, idx = cbind(match(comparison, rows), match(source, cols)))
}

format_level <- function(x) {
  level <- attr(x, "level")
  if (is.null(level)) NULL else sprintf("%g%%", 100 * level)
}
