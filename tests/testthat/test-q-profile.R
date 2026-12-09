test_that("weighted_rss", {
  X <- cbind(1, c(1, 2, 3, 4))
  y <- c(1.2, 1.9, 3.3, 3.8)
  w <- c(1, 2, 4, 3)

  rss_vec <- weighted_rss(X, y, w)
  rss_diag <- weighted_rss(X, y, diag(w))
  expect_equal(rss_vec, rss_diag)

  # Full positive-definite precision matrix
  Sigma <- matrix(c(
    0.5, 0.1, 0.0, 0.0,
    0.1, 0.4, 0.0, 0.0,
    0.0, 0.0, 0.3, 0.05,
    0.0, 0.0, 0.05, 0.6
  ), 4, 4)
  W <- solve(Sigma)
  bhat <- solve(t(X) %*% W %*% X, t(X) %*% W %*% y)
  resid <- y - X %*% bhat
  expected <- as.numeric(t(resid) %*% W %*% resid)
  expect_equal(weighted_rss(X, y, W), expected)
})

test_that("q_profile cutoffs and boundary cases", {
  # Heterogeneous pairwise meta-analysis
  y <- c(-1.2, -0.3, 0.4, 1.1, 1.8, 2.5)
  v <- c(0.05, 0.08, 0.06, 0.07, 0.09, 0.04)
  design <- matrix(1, nrow = length(y), ncol = 1)
  w_fun <- function(tau) 1 / (v + tau^2)

  ci95 <- q_profile(y, design = design, weights = w_fun, level = 0.95)
  expect_named(ci95, c("lower", "upper"))
  expect_true(ci95["lower"] > 0 && ci95["upper"] > ci95["lower"])

  df <- length(y) - 1
  expect_equal(
    weighted_rss(design, y, w_fun(ci95["lower"])),
    stats::qchisq(0.975, df),
    tolerance = 1e-6
  )
  expect_equal(
    weighted_rss(design, y, w_fun(ci95["upper"])),
    stats::qchisq(0.025, df),
    tolerance = 1e-6
  )

  # Same limits as internal tau^2 engine (not bit-for-bit due to sqrt() round-trip)
  ci95_calc <- q_profile_calc(
    y,
    design = design,
    w2 = function(tau2) 1 / (v + tau2),
    df = df,
    level = 0.95
  )
  expect_equal(ci95, ci95_calc)

  # Narrower confidence level produces nested interval
  ci80 <- q_profile(y, design = design, weights = w_fun, level = 0.80)
  expect_true(ci80["lower"] >= ci95["lower"])
  expect_true(ci80["upper"] <= ci95["upper"])

  # Very homogeneous data gives c(lower = 0, upper = 0)
  y_hom <- c(0.0, 0.01, -0.01, 0.02, -0.02)
  v_hom <- rep(1, 5)
  ci_hom <- q_profile(
    y_hom,
    design = matrix(1, 5, 1),
    weights = function(tau) 1 / (v_hom + tau^2)
  )
  expect_equal(ci_hom, c(lower = 0, upper = 0))
})

test_that("q_profile with weight_grid()", {
  X <- make_triangle_contrasts()
  y <- c(0.8, 0.2, 0.5)
  v <- c(0.04, 0.09, 0.0625)
  w_fn <- function(tau) 1 / (v + tau^2)
  ci <- q_profile(y, design = X, weights = w_fn)
  expect_named(ci, c("lower", "upper"))
  expect_true(ci["lower"] > 0 && ci["lower"] <= 0.4 && 0.4 <= ci["upper"])

  res <- list(
    X = X,
    weights = w_fn(0.4),
    study = c("s1", "s2", "s3"),
    interval_weights = weight_grid(
      w_fn,
      function(level) q_profile(y, design = X, weights = w_fn, level = level)
    )
  )
  iv <- contrib(res, interval = TRUE)
  expect_true(all(iv$lower <= iv$estimate + 1e-10))
  expect_true(all(iv$estimate <= iv$upper + 1e-10))
})

test_that("q_profile checks its arguments", {
  expect_error(
    q_profile(c(1, 2), design = diag(2), weights = function(tau) c(1, 1)),
    "positive"
  )
  for (level in c(-0.1, 0, 1, 1.2)) {
    expect_error(
      q_profile(c(1, 2, 3), design = matrix(1, 3, 1), weights = function(tau) rep(1, 3), level = level)
    )
  }
  expect_error(
    q_profile(c(1, 2, 3), design = matrix(1, 3, 1), weights = function(tau) rep(1, 3), typo = 1),
    "must be empty"
  )

  expect_error(
    q_profile(c(1, 2, 3), design = matrix(1, 3, 1), weights = c(1, 1, 1)),
    "function"
  )
})
