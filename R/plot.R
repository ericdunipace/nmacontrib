utils::globalVariables(".data")

#' Plot contributions
#'
#' Plot an `nma_contrib` matrix as a heatmap, or an `nma_contrib_interval` data
#' frame as intervals with one panel per comparison. Needs `ggplot2`.
#'
#' @name plot.nma_contrib
#' @param x Result from [contrib()].
#' @param ... Not used.
#' @param labels Show the values in the heatmap cells?
#' @param digits Decimal places for the cell labels.
#' @param drop_zeros Leave out sources with zero contribution?
#' @param sort Sort sources by their mean contribution? Otherwise they keep
#'   their original order.
#' @param ncol Number of columns of panels.
#' @returns A [ggplot2::ggplot] object.
#' @seealso [contrib()]
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' X <- rbind(c(-1, 1, 0), c(-1, 0, 1), c(0, -1, 1))
#' colnames(X) <- c("A", "B", "C")
#' cm <- contrib(X, weights = c(2, 3, 6))
#' plot(cm)
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("netmeta", quietly = TRUE) && requireNamespace("meta", quietly = TRUE)
#' contrasts <- meta::pairwise(
#'   treat = treatment, mean = mean, sd = sd, n = n,
#'   studlab = study, data = parkinsons_nma, sm = "MD"
#' )
#' fit <- netmeta::netmeta(contrasts)
#' iv <- contrib(fit, interval = TRUE)
#' plot(iv)
#' @export
plot.nma_contrib <- function(x, ..., labels = TRUE, digits = 2) {
  need_package("ggplot2", reason = "to plot contributions")
  rlang::check_dots_empty()
  mat <- unclass(x)

  row_names <- rownames(mat) %||% as.character(seq_len(nrow(mat)))
  col_names <- colnames(mat) %||% as.character(seq_len(ncol(mat)))
  vals <- as.vector(mat)

  df <- data.frame(
    comparison = factor(rep(row_names, times = ncol(mat)), levels = rev(row_names)),
    source = factor(rep(col_names, each = nrow(mat)), levels = col_names),
    contribution = vals,
    fill_val = ifelse(vals == 0, NA_real_, pmin(pmax(vals, 0), 1)),
    label = ifelse(vals == 0, "", formatC(vals, digits = digits, format = "f")),
    label_col = ifelse(vals > 0.5, "white", "grey15")
  )

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$source, y = .data$comparison, fill = .data$fill_val)
  ) +
    ggplot2::geom_tile(color = "grey85", linewidth = 0.3) +
    ggplot2::scale_fill_gradient(
      low = "#deebf7",
      high = "#08519c",
      limits = c(0, 1),
      na.value = "white",
      name = "Contribution"
    ) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(x = "Source", y = "Comparison") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1)
    )

  if (labels) {
    p <- p +
      ggplot2::geom_text(
        ggplot2::aes(label = .data$label, color = .data$label_col),
        size = 3
      ) +
      ggplot2::scale_color_identity()
  }

  p
}

#' @rdname plot.nma_contrib
#' @export
plot.nma_contrib_interval <- function(x, ..., drop_zeros = TRUE, sort = FALSE, ncol = NULL) {
  need_package("ggplot2", reason = "to plot contributions")
  rlang::check_dots_empty()

  df <- as.data.frame(x)
  df$comparison <- as.character(df$comparison)
  df$source <- as.character(df$source)

  comp_levels <- unique(df$comparison)
  src_levels <- unique(df$source)
  # Means before dropping zeros, so sorting reflects the overall contribution.
  means <- if (sort) tapply(df$estimate, df$source, mean)

  if (drop_zeros) {
    df <- df[!(df$estimate == 0 & df$lower == 0 & df$upper == 0), , drop = FALSE]
    comp_levels <- comp_levels[comp_levels %in% df$comparison]
    src_levels <- src_levels[src_levels %in% df$source]
  }

  src_levels <- if (sort) {
    means[src_levels] |> sort(decreasing = FALSE) |> names()
  } else {
    rev(src_levels)
  }

  df$comparison <- factor(df$comparison, levels = comp_levels)
  df$source <- factor(df$source, levels = src_levels)

  lvl <- format_level(x)
  xlab <- if (is.null(lvl)) "Contribution" else sprintf("Contribution (%s interval)", lvl)

  ggplot2::ggplot(df, ggplot2::aes(x = .data$estimate, y = .data$source)) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
      linewidth = 0.6
    ) +
    ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(
      ggplot2::vars(.data$comparison),
      scales = "fixed",
      ncol = ncol %||% min(3L, length(comp_levels))
    ) +
    ggplot2::scale_x_continuous(
      breaks = c(0, 0.5, 1),
      labels = c("0", "0.5", "1")
    ) +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::labs(x = xlab, y = "Source") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.spacing = ggplot2::unit(0.8, "lines"),
      strip.text = ggplot2::element_text(size = ggplot2::rel(0.8))
    )
}
