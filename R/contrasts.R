#' Build a contrast matrix
#'
#' Each row has `-1` for the `from` treatment and `+1` for the `to`
#' treatment, so it is the contrast `to - from`. Use it for `X` in an
#' [nma_weights()] method, or for `comparisons` in [contrib()] and
#' [hat_matrix()].
#'
#' @details
#' `netmeta`'s `TE` is `treat1` relative to `treat2`, so pairwise data from
#' `netmeta` corresponds to `contrast_matrix(from = treat2, to = treat1)`.
#' A `from` or `to` of length 1 is recycled.
#'
#' @param from Baseline treatments.
#' @param to Comparator treatments.
#' @param treatments Treatment names for the columns, in order. Defaults to
#'   `sort(unique(c(from, to)))`. Names can't contain `":"`.
#'
#' @returns A matrix with one row per comparison, named `"from:to"`, and one
#'   column per treatment.
#'
#' @seealso [contrib()], [hat_matrix()], [nma_weights()]
#' @export
#' @examples
#' contrast_matrix("Placebo", c("B", "C"))
#' contrast_matrix(c("A", "A", "B"), c("B", "C", "C"))
contrast_matrix <- function(from, to, treatments = NULL) {
  checkmate::check_atomic_vector(from, any.missing = FALSE) |> check_arg("from")
  checkmate::check_atomic_vector(to, any.missing = FALSE) |> check_arg("to")
  from <- as.character(from)
  to <- as.character(to)

  n_from <- length(from)
  n_to <- length(to)
  if (n_from == 1 && n_to >= 1) {
    from <- rep(from, n_to)
  } else if (n_to == 1 && n_from >= 1) {
    to <- rep(to, n_from)
  } else if (n_from != n_to) {
    cli::cli_abort(
      "{.arg from} (length {n_from}) and {.arg to} (length {n_to}) must have the same length, or one must have length 1."
    )
  }

  if (any(from == to)) {
    cli::cli_abort("Cannot compare a treatment to itself: {.val {unique(from[from == to])}}.")
  }

  if (is.null(treatments)) {
    if (length(from) == 0) {
      cli::cli_abort("{.arg treatments} must be supplied when {.arg from} and {.arg to} are empty.")
    }
    treatments <- c(from, to) |> unique() |> sort()
    check_treatments(treatments) |> check_arg("treatments")
  } else {
    checkmate::check_atomic_vector(treatments, any.missing = FALSE, min.len = 1) |>
      check_arg("treatments")
    treatments <- as.character(treatments)
    check_treatments(treatments) |> check_arg("treatments")
    checkmate::check_subset(from, treatments) |> check_arg("from")
    checkmate::check_subset(to, treatments) |> check_arg("to")
  }

  n <- length(from)
  if (n == 0) {
    return(matrix(numeric(0), 0, length(treatments), dimnames = list(NULL, treatments)))
  }

  X <- matrix(
    0,
    nrow = n,
    ncol = length(treatments),
    dimnames = list(paste(from, to, sep = ":"), treatments)
  )
  X[cbind(seq_len(n), match(from, treatments))] <- -1
  X[cbind(seq_len(n), match(to, treatments))] <- 1
  X
}

# Contrast matrix with one row per pair of k treatments.
all_pairs <- function(k) {
  I <- diag(k)
  pairs <- utils::combn(k, 2)
  I[pairs[2, ], , drop = FALSE] - I[pairs[1, ], , drop = FALSE]
}

# Column indices of the -1 (`from`) and +1 (`to`) entries in each row of a
# contrast matrix.
contrast_ends <- function(X) {
  list(from = max.col(-X, "first"), to = max.col(X, "first"))
}

# "A:B" labels for the rows of X, with treatments in column order.
edge_labels <- function(X) {
  ends <- contrast_ends(X)
  paste(
    colnames(X)[pmin(ends$from, ends$to)],
    colnames(X)[pmax(ends$from, ends$to)],
    sep = ":"
  )
}

# Validate target comparisons and align them to the columns of `x`.
# Character vectors of "from:to" labels are parsed against `colnames(x)`.
# Named matrices are aligned by column name (filling 0 for omitted treatments);
# unnamed matrices are matched positionally.
check_targets <- function(comparisons, x, arg = "comparisons", call = parent.frame()) {
  if (is.character(comparisons)) {
    if (!is.null(dim(comparisons))) {
      cli::cli_abort(
        "{.arg {arg}} must be a contrast matrix or a character vector of {.code \"from:to\"} labels.",
        call = call
      )
    }
    checkmate::check_character(comparisons, min.len = 1, any.missing = FALSE) |>
      check_arg(arg, call = call)
    x_cols <- colnames(x)
    if (is.null(x_cols)) {
      cli::cli_abort(
        "Character {.arg {arg}} need named treatment columns; use a contrast matrix.",
        call = call
      )
    }
    check_treatments(x_cols) |> check_arg("colnames(x)", call = call)
    return(parse_comparison_labels(comparisons, x_cols, arg = arg, call = call))
  }

  check_contrasts(comparisons, min.rows = 1) |> check_arg(arg, call = call)

  target_cols <- colnames(comparisons)
  if (!is.null(target_cols)) {
    check_treatments(target_cols) |>
      check_arg(paste0("colnames(", arg, ")"), call = call)
    x_cols <- colnames(x)
    if (is.null(x_cols)) {
      cli::cli_abort(
        "Cannot match named columns of {.arg {arg}} against unnamed {.arg x}.",
        call = call
      )
    }
    check_treatments(x_cols) |> check_arg("colnames(x)", call = call)
    checkmate::check_subset(target_cols, x_cols) |>
      check_arg(paste0("colnames(", arg, ")"), call = call)
    out <- matrix(0, nrow(comparisons), ncol(x), dimnames = list(rownames(comparisons), x_cols))
    out[, target_cols] <- comparisons
    return(out)
  }

  if (ncol(comparisons) != ncol(x)) {
    cli::cli_abort("{.arg {arg}} must have one column per treatment ({ncol(x)}).", call = call)
  }
  comparisons
}

# Parse "from:to" labels against the treatment names `trts`.
parse_comparison_labels <- function(labels, trts, arg = "comparisons", call = parent.frame()) {
  pairs <- expand.grid(from = trts, to = trts, stringsAsFactors = FALSE)
  idx <- match(labels, paste(pairs$from, pairs$to, sep = ":"))
  if (anyNA(idx)) {
    cli::cli_abort(
      "Unknown comparison label in {.arg {arg}}: {.val {unique(labels[is.na(idx)])}}.",
      call = call
    )
  }
  out <- contrast_matrix(pairs$from[idx], pairs$to[idx], treatments = trts)
  rownames(out) <- labels
  out
}
