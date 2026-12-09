## Parkinson's disease network: 7 trials, 5 treatments.
## Outcome is mean change in off-time; more negative means a larger reduction.
## Source: Franchini et al. (2012), as distributed in the netmeta package.

require("netmeta")
data("Franchini2012", package = "netmeta")

# One row per trial -> one row per trial arm
arms <- lapply(1:3, function(i) {
  data.frame(
    study = as.character(Franchini2012$Study),
    treatment = as.character(Franchini2012[[paste0("Treatment", i)]]),
    mean = Franchini2012[[paste0("y", i)]],
    sd = Franchini2012[[paste0("sd", i)]],
    n = Franchini2012[[paste0("n", i)]]
  )
})

parkinsons_nma <- do.call(rbind, arms)

# Only one trial has a third arm
parkinsons_nma <- parkinsons_nma[!is.na(parkinsons_nma$treatment), ]
parkinsons_nma$se <- parkinsons_nma$sd / sqrt(parkinsons_nma$n)

# Keep arms from the same trial together
parkinsons_nma <- parkinsons_nma[
  order(match(parkinsons_nma$study, Franchini2012$Study)),
]
rownames(parkinsons_nma) <- NULL

usethis::use_data(parkinsons_nma, overwrite = TRUE)
