make_parkinsons_contrasts <- function() {
  trts <- unique(parkinsons_nma$treatment)
  studies <- split(parkinsons_nma, parkinsons_nma$study)

  blocks <- lapply(studies, function(s) {
    base <- s[1, ]
    rest <- s[-1, ]
    dummies <- matrix(0, nrow(rest), length(trts), dimnames = list(NULL, trts))
    dummies[, base$treatment] <- -1
    dummies[cbind(seq_len(nrow(rest)), match(rest$treatment, trts))] <- 1

    V_s <- matrix(base$se^2, nrow(rest), nrow(rest))
    diag(V_s) <- base$se^2 + rest$se^2

    df <- data.frame(
      study = rest$study,
      comp = paste(base$treatment, rest$treatment, sep = "-"),
      yi = rest$mean - base$mean,
      dummies,
      check.names = FALSE
    )
    list(data = df, V = V_s)
  })

  dat <- do.call(rbind, lapply(blocks, `[[`, "data"))
  rownames(dat) <- NULL
  V <- metafor::bldiag(lapply(blocks, `[[`, "V"))
  non_ref <- setdiff(trts, "Placebo")
  mods <- stats::reformulate(c(non_ref, "-1"))
  list(data = dat, V = V, mods = mods)
}

laplacian <- function(fit) {
  e <- nma_weights(fit)
  L <- crossprod(e$X, e$X * e$weights)
  dimnames(L) <- lapply(dimnames(L), sub, pattern = "^reference$", replacement = "Placebo")
  L[sort(rownames(L)), sort(colnames(L))]
}

test_that("rma.mv weights match netmeta", {
  skip_if_not_installed("metafor")
  skip_if_not_installed("netmeta")
  skip_if_not_installed("meta")

  inp <- make_parkinsons_contrasts()
  pw <- meta::pairwise(
    treat = treatment,
    n = n,
    mean = mean,
    sd = sd,
    studlab = study,
    data = parkinsons_nma,
    sm = "MD"
  )

  fit_re <- metafor::rma.mv(
    yi, inp$V,
    mods = inp$mods,
    random = ~ comp | study,
    rho = 1 / 2,
    tau2 = 0.16,
    data = inp$data
  )
  nm_re <- netmeta::netmeta(pw, reference.group = "Placebo", tau.preset = 0.4)
  expect_equal(laplacian(fit_re), laplacian(nm_re))

  fit_fe <- metafor::rma.mv(
    yi, inp$V,
    mods = inp$mods,
    slab = study,
    data = inp$data
  )
  nm_fe <- netmeta::netmeta(pw, reference.group = "Placebo", tau.preset = 0)
  expect_equal(laplacian(fit_fe), laplacian(nm_fe))
})

test_that("contrib and hat_matrix work on rma.mv fits", {
  skip_if_not_installed("metafor")

  inp <- make_parkinsons_contrasts()
  fit <- metafor::rma.mv(
    yi, inp$V,
    mods = inp$mods,
    random = ~ comp | study,
    rho = 1 / 2,
    data = inp$data
  )

  cm <- contrib(fit)
  expect_equal(unname(rowSums(cm)), rep(1, nrow(cm)))

  cm_study <- contrib(fit, by = "study")
  expect_equal(ncol(cm_study), 7L)

  intervals <- contrib(fit, interval = TRUE)
  expect_s3_class(intervals, "data.frame")
  expect_named(intervals, c("comparison", "source", "estimate", "lower", "upper"))
  expect_true(all(intervals$lower <= intervals$estimate + 1e-10))
  expect_true(all(intervals$estimate <= intervals$upper + 1e-10))

  e <- nma_weights(fit)
  expect_s3_class(e$interval_weights, "nma_weight_grid")
  expect_length(e$interval_weights$region(0.95), 2L)
  d <- rma_mv_data(fit)
  expect_identical(e$weights, pairwise_weights(d$X, d$V, d$study, sqrt(fit$tau2))$weights)
  expect_error(contrib(fit, interval = TRUE, level = 1), "strictly between")

  H <- hat_matrix(fit)
  expect_equal(dim(H), c(9L, 9L))
})

test_that("fixed effect rma.mv with dropped rows", {
  skip_if_not_installed("metafor")

  inp <- make_parkinsons_contrasts()
  dat_na <- inp$data
  dat_na$yi[1] <- NA

  fit_na <- suppressWarnings(metafor::rma.mv(
    yi, inp$V,
    mods = inp$mods,
    slab = study,
    data = dat_na
  ))

  studies <- colnames(contrib(fit_na, by = "study"))
  expect_false("Brunt 2002, Group A" %in% studies)
  expect_true("Guttman 1997" %in% studies)
})

test_that("fe_study_labels on multi-arm studies", {
  # Multi-arm block with common stem + .1/.2 -> stripped to stem
  expect_identical(
    fe_study_labels(c("Guttman 1997.1", "Guttman 1997.2", "Solo 2000"), c(1L, 1L, 3L)),
    c("Guttman 1997", "Guttman 1997", "Solo 2000")
  )
  # Single-row block with a genuine .1 in its name is left untouched
  expect_identical(
    fe_study_labels(c("Trial 1.1", "Trial 2"), c(1L, 2L)),
    c("Trial 1.1", "Trial 2")
  )
  # Distinct labels within a block are not stripped
  expect_identical(
    fe_study_labels(c("A.1", "B.2"), c(1L, 1L)),
    c("A.1", "A.1")
  )
  # Default integer slabs are left untouched
  expect_identical(
    fe_study_labels(1:3, c(1L, 1L, 3L)),
    c("1", "1", "3")
  )
})

test_that("unsupported rma.mv models", {
  skip_if_not_installed("metafor")

  inp <- make_parkinsons_contrasts()

  fit_un <- suppressWarnings(metafor::rma.mv(
    yi, inp$V,
    mods = inp$mods,
    random = ~ comp | study,
    struct = "UN",
    data = inp$data
  ))
  err_un <- expect_error(nma_weights(fit_un), "CS")
  expect_false(grepl("rho = 1/2", conditionMessage(err_un)))

  fit_hcs <- suppressWarnings(metafor::rma.mv(
    yi, inp$V,
    mods = inp$mods,
    random = ~ comp | study,
    struct = "HCS",
    rho = 1 / 2,
    data = inp$data
  ))
  expect_error(nma_weights(fit_hcs), "CS")

  fit_1 <- metafor::rma.mv(
    yi, inp$V,
    mods = inp$mods,
    random = ~ 1 | study,
    data = inp$data
  )
  expect_error(nma_weights(fit_1), "comp \\| study")

  fit_int <- metafor::rma.mv(
    yi, inp$V,
    mods = ~ Pramipexole + Ropinirole,
    random = ~ comp | study,
    rho = 1 / 2,
    data = inp$data
  )
  expect_error(nma_weights(fit_int), "intercept")

  fit_rho <- suppressWarnings(metafor::rma.mv(
    yi, inp$V,
    mods = inp$mods,
    random = ~ comp | study,
    data = inp$data
  ))
  expect_error(nma_weights(fit_rho), "rho = 1/2")

  dat_mod <- inp$data
  dat_mod$year <- seq_len(nrow(dat_mod))
  fit_mod <- metafor::rma.mv(
    yi, inp$V,
    mods = stats::update(inp$mods, ~ . + year),
    random = ~ comp | study,
    rho = 1 / 2,
    data = dat_mod
  )
  expect_error(nma_weights(fit_mod), "model matrix")

  dat_flip <- inp$data
  three_arm <- which(duplicated(dat_flip$study) | duplicated(dat_flip$study, fromLast = TRUE))
  flip_row <- three_arm[1]
  dat_flip$yi[flip_row] <- -dat_flip$yi[flip_row]
  trts <- unique(parkinsons_nma$treatment)
  dat_flip[flip_row, trts] <- -dat_flip[flip_row, trts]
  fit_flip <- metafor::rma.mv(
    yi, inp$V,
    mods = inp$mods,
    random = ~ comp | study,
    rho = 1 / 2,
    data = dat_flip
  )
  expect_error(nma_weights(fit_flip), "share one baseline")

  fit_fe <- metafor::rma.mv(
    yi, inp$V,
    mods = inp$mods,
    slab = study,
    data = inp$data
  )
  expect_error(contrib(fit_fe, interval = TRUE), "estimates tau")

  fit_r <- fit_fe
  fit_r$withR <- TRUE
  expect_error(nma_weights(fit_r), "correlation matrices")
})
