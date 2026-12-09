# Extracted from test-contrib.R:464

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- rbind(
    c(-1, 1, 0, 0),
    c(-1, 0, 1, 0),
    c(0, -1, 1, 0),
    c(0, 0, -1, 1)
  )
colnames(X) <- c("A", "B", "C", "D")
fit <- make_custom_fit(
    X = X,
    v = c(0.04, 0.16, 0.09, 0.05),
    study = c("s1", "s2", "s3", "s4"),
    tau = 0.2
  )
iv <- contrib(fit, interval = TRUE, level = 0.90)
expect_s3_class(iv, c("nma_contrib_interval", "data.frame"))
expect_equal(attr(iv, "level"), 0.90)
m <- format(iv)
expect_true(is.matrix(m))
expect_s3_class(m, "noquote")
expect_equal(names(class(m)), "right")
expect_equal(rownames(m), unique(iv$comparison))
expect_equal(colnames(m), unique(iv$source))
expect_equal(unclass(m)["A:B", "C:D"], ".")
expect_equal(unclass(m)["C:D", "C:D"], "1.00 (1.00, 1.00)")
row_ab <- iv[iv$comparison == "A:B" & iv$source == "A:B", ]
expect_equal(
    unclass(m)["A:B", "A:B"],
    sprintf("%.2f (%.2f, %.2f)", row_ab$estimate, row_ab$lower, row_ab$upper)
  )
m3 <- format(iv, digits = 3, zero.print = "")
expect_equal(unclass(m3)["A:B", "C:D"], "")
expect_equal(
    unclass(m3)["A:B", "A:B"],
    sprintf("%.3f (%.3f, %.3f)", row_ab$estimate, row_ab$lower, row_ab$upper)
  )
out <- capture.output(print(m[, 1:2]))
expect_false(any(grepl('"', out)))
expect_true(any(grepl("\\(", out)))
sub_iv <- subset(iv, comparison %in% c("C:D", "A:B"))
expect_s3_class(sub_iv, c("nma_contrib_interval", "data.frame"))
m_sub <- format(sub_iv)
expect_equal(rownames(m_sub), c("A:B", "C:D"))
expect_equal(unclass(m_sub), unclass(m)[c("A:B", "C:D"), ])
sparse_iv <- iv[c(1L, nrow(iv)), ]
m_sparse <- format(sparse_iv)
expect_equal(dim(m_sparse), c(2L, 2L))
expect_true(is.na(m_sparse[1L, 2L]))
expect_true(is.na(m_sparse[2L, 1L]))
partial_zero <- new_nma_contrib_interval(
    data.frame(
      comparison = "A:B",
      source = "A:B",
      estimate = 0,
      lower = 0,
      upper = 0.04
    )
  )
expect_equal(unclass(format(partial_zero))["A:B", "A:B"], "0.00 (0.00, 0.04)")
m_empty <- format(iv[0L, ])
expect_equal(dim(m_empty), c(0L, 0L))
expect_s3_class(m_empty, "noquote")
expect_error(format(iv, foo = 3), "Unused argument")
