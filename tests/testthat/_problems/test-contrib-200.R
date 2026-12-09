# Extracted from test-contrib.R:200

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "nmacontrib", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
X <- rbind(
    c(-1, 1, 0),
    c(-1, 1, 0),
    c(-1, 0, 1),
    c(0, -1, 1)
  )
colnames(X) <- c("A", "B", "C")
fit <- make_custom_fit(
    X = X,
    v = c(0.04, 0.16, 0.09, 0.09),
    study = c("s1", "s2", "s3", "s4"),
    tau = 0.1
  )
edge_c <- contrib(fit, by = "edge")
study_c <- contrib(fit, by = "study")
expect_equal(colnames(edge_c), c("A:B", "A:C", "B:C"))
expect_equal(sort(colnames(study_c)), c("s1", "s2", "s3", "s4"))
expect_equal(unname(rowSums(study_c)), rep(1, nrow(study_c)))
expect_equal(study_c[, "s1"] + study_c[, "s2"], edge_c[, "A:B"])
w_s1 <- 1 / (0.04 + 0.1^2)
w_s2 <- 1 / (0.16 + 0.1^2)
expect_equal(study_c[, "s1"] / (study_c[, "s1"] + study_c[, "s2"]),
               setNames(rep(w_s1 / (w_s1 + w_s2), 3), rownames(study_c)))
b_sub <- rbind("A:C" = c(-1, 0, 1))
sub_c <- contrib(fit, comparisons = b_sub)
expect_equal(nrow(sub_c), 1L)
expect_equal(sub_c["A:C", ], edge_c["A:C", ])
iv_edge <- contrib(fit, by = "edge", interval = TRUE)
expect_s3_class(iv_edge, "data.frame")
expect_named(iv_edge, c("comparison", "source", "estimate", "lower", "upper"))
expect_equal(iv_edge$comparison, rep(rownames(edge_c), each = ncol(edge_c)))
expect_equal(iv_edge$source, rep(colnames(edge_c), times = nrow(edge_c)))
expect_equal(iv_edge$estimate, as.vector(t(edge_c)))
expect_true(all(iv_edge$lower <= iv_edge$estimate + 1e-10))
expect_true(all(iv_edge$estimate <= iv_edge$upper + 1e-10))
iv_study <- contrib(fit, by = "study", interval = TRUE)
expect_equal(iv_study$comparison, rep(rownames(study_c), each = ncol(study_c)))
expect_equal(iv_study$source, rep(colnames(study_c), times = nrow(study_c)))
expect_equal(iv_study$estimate, as.vector(t(study_c)))
expect_true(all(iv_study$lower <= iv_study$upper + 1e-10))
iv_sub <- contrib(fit, comparisons = b_sub, interval = TRUE)
expect_equal(iv_sub$comparison, rep("A:C", ncol(edge_c)))
expect_equal(iv_sub$source, colnames(edge_c))
expect_equal(iv_sub$estimate, unname(as.numeric(sub_c)))
iv_small <- contrib(fit, interval = TRUE, n_draws = 5)
expect_equal(nrow(iv_small), nrow(iv_edge))
expect_error(contrib(fit, interval = TRUE, n_draws = 1), "n_draws")
expect_error(contrib(fit, by = "invalid"))
expect_error(contrib(fit, interval = "yes"))
for (level in c(-0.1, 0, 1, 1.5)) {
    expect_error(contrib(fit, interval = TRUE, level = level))
  }
no_grid <- structure(unclass(fit), class = "test_no_grid_fit")
expect_no_error(contrib(no_grid))
expect_error(contrib(no_grid, interval = TRUE), "no `interval_weights`")
