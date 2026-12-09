test_that("parkinsons_nma data", {
  expect_s3_class(parkinsons_nma, "data.frame")
  expect_equal(nrow(parkinsons_nma), 15L)
  expect_named(parkinsons_nma, c("study", "treatment", "mean", "sd", "n", "se"))
  expect_equal(parkinsons_nma$se, parkinsons_nma$sd / sqrt(parkinsons_nma$n), tolerance = 1e-6)
})

test_that("contrib, hat_matrix and q_profile on netmeta fits", {
  skip_if_not_installed("netmeta")
  skip_if_not_installed("meta")

  pw <- meta::pairwise(
    treat = treatment,
    n = n,
    mean = mean,
    sd = sd,
    studlab = study,
    data = parkinsons_nma,
    sm = "MD"
  )
  nma <- netmeta::netmeta(pw, reference.group = "Placebo")

  # Matches netmeta::netcontrib random-walk implementation
  cm <- contrib(nma)
  reference <- netmeta::netcontrib(nma, method = "randomwalk")$random
  expect_equal(
    cm[rownames(reference), colnames(reference)],
    reference,
    ignore_attr = TRUE
  )

  # Study-level contributions sum to 1 per row
  cm_study <- contrib(nma, by = "study")
  expect_equal(unname(rowSums(cm_study)), rep(1, nrow(cm_study)))
  expect_true(all(cm_study >= 0))

  # Intervals for both edge and study
  for (by in c("edge", "study")) {
    intervals <- contrib(nma, by = by, interval = TRUE)
    expect_s3_class(intervals, "data.frame")
    expect_named(intervals, c("comparison", "source", "estimate", "lower", "upper"))
    expect_equal(intervals$estimate, as.vector(t(contrib(nma, by = by))))
    expect_true(all(intervals$lower <= intervals$estimate + 1e-10))
    expect_true(all(intervals$estimate <= intervals$upper + 1e-10))
  }

  # Hat matrix reproduces random-effects network estimates
  expect_equal(
    as.vector(hat_matrix(nma) %*% nma$TE),
    as.vector(nma$TE.nma.random)
  )

  # Q-profile interval brackets point estimate of tau
  limits <- q_profile(nma)
  expect_named(limits, c("lower", "upper"))
  expect_true(limits["lower"] <= nma$tau && nma$tau <= limits["upper"])

  e <- nma_weights(nma)
  expect_s3_class(e$interval_weights, "nma_weight_grid")
  expect_identical(e$interval_weights$region(0.95), limits)
  expect_identical(e$weights, weights_at(netmeta_data(nma), nma$tau)$w)

  # Common-only fit uses tau = 0 and rejects intervals
  nma_common <- netmeta::netmeta(pw, reference.group = "Placebo", common = TRUE, random = FALSE)
  expect_equal(netmeta_tau(nma_common), 0)
  cm_common <- contrib(nma_common)
  ref_common <- netmeta::netcontrib(nma_common, method = "randomwalk")$common
  expect_equal(
    cm_common[rownames(ref_common), colnames(ref_common)],
    ref_common,
    ignore_attr = TRUE
  )
  expect_error(contrib(nma_common, interval = TRUE), "random-effects")
})

test_that("netmeta star network with NA tau", {
  skip_if_not_installed("netmeta")

  star <- netmeta::netmeta(
    TE = c(1, 2, 0.5),
    seTE = c(0.2, 0.3, 0.25),
    treat1 = c("A", "A", "A"),
    treat2 = c("B", "C", "D"),
    studlab = 1:3,
    sm = "MD"
  )

  expect_true(is.na(star$tau))
  expect_equal(netmeta_tau(star), 0)
  expect_equal(
    diag(contrib(star)[1:3, ]),
    rep(1, 3),
    ignore_attr = TRUE
  )
  expect_error(q_profile(star), "positive")
})

test_that("netmeta subsets and unsupported fits", {
  skip_if_not_installed("netmeta")
  skip_if_not_installed("meta")

  pw <- meta::pairwise(
    treat = treatment,
    n = n,
    mean = mean,
    sd = sd,
    studlab = study,
    data = parkinsons_nma,
    sm = "MD"
  )
  nma <- netmeta::netmeta(pw, reference.group = "Placebo")

  # Subclasses such as netcomb / netmetabin are rejected
  for (sub_cls in c("netcomb", "discomb", "netmetabin")) {
    sub_fit <- structure(nma, class = c(sub_cls, "netmeta"))
    expect_error(netmeta_data(sub_fit), sub_cls)
    expect_error(q_profile(sub_fit), sub_cls)
  }

  # Subset fits drop the excluded study cleanly across contrib and hat_matrix
  nma_sub <- netmeta::netmeta(
    pw,
    reference.group = "Placebo",
    subset = pw$studlab != "Brunt 2002, Group A"
  )
  expect_false("Brunt 2002, Group A" %in% colnames(contrib(nma_sub, by = "study")))
  expect_equal(
    as.vector(hat_matrix(nma_sub) %*% nma_sub$TE),
    as.vector(nma_sub$TE.nma.random)
  )

  # Preset tau rejects intervals
  nma_preset <- netmeta::netmeta(pw, reference.group = "Placebo", tau.preset = 0.2)
  expect_equal(netmeta_tau(nma_preset), 0.2)
  expect_error(contrib(nma_preset, interval = TRUE), "tau.preset")
})
