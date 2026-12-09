test_that("plot.nma_contrib heatmap", {
  skip_if_not_installed("ggplot2")

  # 3-treatment chain: A:C has 0.5/0.5, A:B has 1/0, B:C has 0/1
  X <- rbind(c(-1, 1, 0), c(0, -1, 1))
  colnames(X) <- c("A", "B", "C")
  cm <- contrib(X, weights = c(2, 7))

  p <- plot(cm)
  expect_s3_class(p, "ggplot")
  expect_no_warning(expect_no_error(b <- ggplot2::ggplot_build(p)))
  expect_length(p$layers, 2L)

  # Row 1 of contrib() sits at the top of the y-axis (last level)
  expect_equal(levels(p$data$comparison), rev(rownames(cm)))
  expect_equal(levels(p$data$source), colnames(cm))

  # Exact zeros have NA fill and "" label; non-zeros are formatted
  zeros <- p$data$contribution == 0
  expect_true(all(is.na(p$data$fill_val[zeros])))
  expect_equal(p$data$label[zeros], rep("", sum(zeros)))
  expect_equal(
    p$data$label[!zeros],
    formatC(p$data$contribution[!zeros], digits = 2L, format = "f")
  )

  p_nolab <- plot(cm, labels = FALSE)
  expect_length(p_nolab$layers, 1L)
  expect_no_warning(expect_no_error(ggplot2::ggplot_build(p_nolab)))

  p_dig3 <- plot(cm, digits = 3)
  expect_equal(
    p_dig3$data$label[!zeros],
    formatC(p_dig3$data$contribution[!zeros], digits = 3L, format = "f")
  )

  unnamed_cm <- cm
  dimnames(unnamed_cm) <- NULL
  p_unnamed <- plot(unnamed_cm)
  expect_no_warning(expect_no_error(ggplot2::ggplot_build(p_unnamed)))
  expect_equal(levels(p_unnamed$data$comparison), rev(as.character(seq_len(nrow(cm)))))
  expect_equal(levels(p_unnamed$data$source), as.character(seq_len(ncol(cm))))
})

test_that("plot.nma_contrib_interval", {
  skip_if_not_installed("ggplot2")

  iv <- structure(
    data.frame(
      comparison = c("A:B", "A:B", "A:B", "A:C", "A:C", "A:C"),
      source = c("A:B", "A:C", "B:C", "A:B", "A:C", "B:C"),
      estimate = c(0.80, 0.20, 0.00, 0.10, 0.70, 0.00),
      lower = c(0.70, 0.10, 0.00, 0.05, 0.60, 0.00),
      upper = c(0.90, 0.30, 0.00, 0.15, 0.80, 0.04),
      stringsAsFactors = FALSE
    ),
    level = 0.90,
    class = c("nma_contrib_interval", "data.frame")
  )

  p <- plot(iv)
  expect_s3_class(p, "ggplot")
  expect_no_warning(expect_no_error(b <- ggplot2::ggplot_build(p)))
  expect_length(p$layers, 2L)

  expect_equal(nrow(b$layout$layout), 2L)
  expect_equal(p$labels$x, "Contribution (90% interval)")

  iv_nolevel <- iv
  attr(iv_nolevel, "level") <- NULL
  p_nolevel <- plot(iv_nolevel)
  expect_equal(p_nolevel$labels$x, "Contribution")

  # drop_zeros drops exact-zero (A:B, B:C) but keeps partial-zero (A:C, B:C)
  expect_equal(nrow(p$data), 5L)
  expect_false(any(p$data$comparison == "A:B" & p$data$source == "B:C"))
  expect_true(any(p$data$comparison == "A:C" & p$data$source == "B:C"))

  p_keep <- plot(iv, drop_zeros = FALSE)
  expect_equal(nrow(p_keep$data), 6L)

  expect_equal(levels(p$data$source), rev(unique(iv$source)))

  p_sorted <- plot(iv, sort = TRUE)
  means <- tapply(iv$estimate, iv$source, mean)
  expect_equal(levels(p_sorted$data$source), names(sort(means, decreasing = FALSE)))

  # Sparse high-value source ranks below a source with higher overall mean
  iv_sparse <- structure(
    data.frame(
      comparison = c("A:B", "A:B", "A:C", "A:C"),
      source = c("sparse", "broad", "sparse", "broad"),
      estimate = c(0.90, 0.60, 0.00, 0.60),
      lower = c(0.85, 0.50, 0.00, 0.50),
      upper = c(0.95, 0.70, 0.00, 0.70),
      stringsAsFactors = FALSE
    ),
    level = 0.95,
    class = c("nma_contrib_interval", "data.frame")
  )
  p_sparse <- plot(iv_sparse, drop_zeros = TRUE, sort = TRUE)
  expect_equal(levels(p_sparse$data$source), c("sparse", "broad"))

  # Floating-point rounding slightly outside [0, 1] is not censored
  iv_edge <- iv
  iv_edge$upper[1] <- 1 + 1e-12
  expect_no_warning(expect_no_error(ggplot2::ggplot_build(plot(iv_edge))))

  p_ncol <- plot(iv, ncol = 1)
  expect_equal(p_ncol$facet$params$ncol, 1L)
  expect_no_warning(expect_no_error(ggplot2::ggplot_build(p_ncol)))

  iv_sub <- subset(iv, comparison == "A:B")
  p_sub <- plot(iv_sub)
  expect_no_warning(expect_no_error(b_sub <- ggplot2::ggplot_build(p_sub)))
  expect_equal(nrow(b_sub$layout$layout), 1L)
})

test_that("plot methods reject extra arguments", {
  skip_if_not_installed("ggplot2")

  X <- rbind(c(-1, 1, 0), c(0, -1, 1))
  colnames(X) <- c("A", "B", "C")
  cm <- contrib(X, weights = c(2, 7))

  expect_error(plot(cm, foo = 1), "must be empty")

  iv <- structure(
    data.frame(
      comparison = c("A:B", "A:B"),
      source = c("A:B", "B:C"),
      estimate = c(1, 0),
      lower = c(1, 0),
      upper = c(1, 0),
      stringsAsFactors = FALSE
    ),
    level = 0.95,
    class = c("nma_contrib_interval", "data.frame")
  )

  expect_error(plot(iv, foo = 1), "must be empty")
})
