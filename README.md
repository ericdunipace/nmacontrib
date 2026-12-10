
<!-- README.md is generated from README.Rmd. Please edit that file -->

# nmacontrib

<!-- badges: start -->

[![R-CMD-check](https://github.com/ericdunipace/nmacontrib/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ericdunipace/nmacontrib/actions/workflows/R-CMD-check.yaml)
[![CRAN
status](https://www.r-pkg.org/badges/version/nmacontrib)](https://CRAN.R-project.org/package=nmacontrib)
<!-- badges: end -->

`nmacontrib` calculates random-walk evidence contributions (Davies et
al., 2022) and hat matrices for network meta-analysis models, along with
uncertainty intervals that come from uncertainty in the heterogeneity
parameter $\tau$.

It works with fits from `netmeta`, `metafor::rma.mv()`, `multinma`, and
`gemtc`, and other models can be added by writing an `nma_weights()`
method.

## Installation

You can install the development version of `nmacontrib` with:

``` r
pak::pak("ericdunipace/nmacontrib")
```

## Example

``` r
library(nmacontrib)

contrasts <- meta::pairwise(
  treat = treatment, mean = mean, sd = sd, n = n,
  studlab = study, data = parkinsons_nma, sm = "MD"
)
fit <- netmeta::netmeta(contrasts, reference.group = "Placebo")

# Direct-comparison and study-level contributions
contrib(fit)
#>                           Bromocriptine:Cabergoline Bromocriptine:Placebo
#> Bromocriptine:Cabergoline                     1.000                     .
#> Bromocriptine:Placebo                             .                 0.324
#> Bromocriptine:Pramipexole                         .                 0.138
#> Bromocriptine:Ropinirole                          .                 0.034
#> Cabergoline:Placebo                           0.387                 0.162
#> Cabergoline:Pramipexole                       0.367                 0.092
#> Cabergoline:Ropinirole                        0.474                 0.023
#> Placebo:Pramipexole                               .                 0.024
#> Placebo:Ropinirole                                .                 0.128
#> Pramipexole:Ropinirole                            .                 0.069
#>                           Bromocriptine:Pramipexole Placebo:Pramipexole
#> Bromocriptine:Cabergoline                         .                   .
#> Bromocriptine:Placebo                         0.135               0.135
#> Bromocriptine:Pramipexole                     0.378               0.254
#> Bromocriptine:Ropinirole                      0.019               0.019
#> Cabergoline:Placebo                           0.090               0.090
#> Cabergoline:Pramipexole                       0.189               0.179
#> Cabergoline:Ropinirole                        0.014               0.014
#> Placebo:Pramipexole                           0.044               0.893
#> Placebo:Ropinirole                            0.071               0.071
#> Pramipexole:Ropinirole                        0.160               0.305
#>                           Bromocriptine:Ropinirole Placebo:Ropinirole
#> Bromocriptine:Cabergoline                        .                  .
#> Bromocriptine:Placebo                        0.202              0.202
#> Bromocriptine:Pramipexole                    0.115              0.115
#> Bromocriptine:Ropinirole                     0.874              0.053
#> Cabergoline:Placebo                          0.135              0.135
#> Cabergoline:Pramipexole                      0.086              0.086
#> Cabergoline:Ropinirole                       0.437              0.037
#> Placebo:Pramipexole                          0.020              0.020
#> Placebo:Ropinirole                           0.199              0.531
#> Pramipexole:Ropinirole                       0.230              0.236
contrib(fit, by = "study")
#>                           Brunt 2002, Group A Brunt 2002, Group B
#> Bromocriptine:Cabergoline                   .                   .
#> Bromocriptine:Placebo                   0.124               0.079
#> Bromocriptine:Pramipexole               0.070               0.045
#> Bromocriptine:Ropinirole                0.535               0.339
#> Cabergoline:Placebo                     0.083               0.052
#> Cabergoline:Pramipexole                 0.053               0.034
#> Cabergoline:Ropinirole                  0.268               0.170
#> Placebo:Pramipexole                     0.012               0.008
#> Placebo:Ropinirole                      0.122               0.077
#> Pramipexole:Ropinirole                  0.141               0.089
#>                           Gershanik 1994a Gershanik 1994b Guttman 1997
#> Bromocriptine:Cabergoline           0.423           0.577            .
#> Bromocriptine:Placebo                   .               .        0.481
#> Bromocriptine:Pramipexole               .               .        0.555
#> Bromocriptine:Ropinirole                .               .        0.056
#> Cabergoline:Placebo                 0.164           0.223        0.266
#> Cabergoline:Pramipexole             0.156           0.212        0.309
#> Cabergoline:Ropinirole              0.201           0.273        0.039
#> Placebo:Pramipexole                     .               .        0.205
#> Placebo:Ropinirole                      .               .        0.210
#> Pramipexole:Ropinirole                  .               .        0.277
#>                           Lieberman 1997 Lieberman 1998
#> Bromocriptine:Cabergoline              .              .
#> Bromocriptine:Placebo              0.115          0.202
#> Bromocriptine:Pramipexole          0.215          0.115
#> Bromocriptine:Ropinirole           0.016          0.053
#> Cabergoline:Placebo                0.076          0.135
#> Cabergoline:Pramipexole            0.151          0.086
#> Cabergoline:Ropinirole             0.012          0.037
#> Placebo:Pramipexole                0.756          0.020
#> Placebo:Ropinirole                 0.060          0.531
#> Pramipexole:Ropinirole             0.258          0.236

# Uncertainty intervals over the Q-profile confidence interval for tau
contrib(fit, interval = TRUE)
#> # 95% contribution intervals
#>                           Bromocriptine:Cabergoline Bromocriptine:Placebo
#> Bromocriptine:Cabergoline         1.00 (1.00, 1.00)                     .
#> Bromocriptine:Placebo                             .     0.32 (0.32, 0.36)
#> Bromocriptine:Pramipexole                         .     0.14 (0.13, 0.14)
#> Bromocriptine:Ropinirole                          .     0.03 (0.03, 0.05)
#> Cabergoline:Placebo               0.39 (0.39, 0.39)     0.16 (0.16, 0.18)
#> Cabergoline:Pramipexole           0.37 (0.37, 0.39)     0.09 (0.09, 0.09)
#> Cabergoline:Ropinirole            0.47 (0.46, 0.47)     0.02 (0.02, 0.04)
#> Placebo:Pramipexole                               .     0.02 (0.02, 0.05)
#> Placebo:Ropinirole                                .     0.13 (0.12, 0.13)
#> Pramipexole:Ropinirole                            .     0.07 (0.05, 0.07)
#>                           Bromocriptine:Pramipexole Placebo:Pramipexole
#> Bromocriptine:Cabergoline                         .                   .
#> Bromocriptine:Placebo             0.14 (0.13, 0.14)   0.14 (0.13, 0.14)
#> Bromocriptine:Pramipexole         0.38 (0.38, 0.45)   0.25 (0.23, 0.25)
#> Bromocriptine:Ropinirole          0.02 (0.02, 0.03)   0.02 (0.02, 0.03)
#> Cabergoline:Placebo               0.09 (0.09, 0.09)   0.09 (0.09, 0.09)
#> Cabergoline:Pramipexole           0.19 (0.19, 0.23)   0.18 (0.16, 0.18)
#> Cabergoline:Ropinirole            0.01 (0.01, 0.02)   0.01 (0.01, 0.02)
#> Placebo:Pramipexole               0.04 (0.04, 0.08)   0.89 (0.81, 0.89)
#> Placebo:Ropinirole                0.07 (0.06, 0.07)   0.07 (0.06, 0.07)
#> Pramipexole:Ropinirole            0.16 (0.16, 0.19)   0.31 (0.29, 0.31)
#>                           Bromocriptine:Ropinirole Placebo:Ropinirole
#> Bromocriptine:Cabergoline                        .                  .
#> Bromocriptine:Placebo            0.20 (0.19, 0.20)  0.20 (0.19, 0.20)
#> Bromocriptine:Pramipexole        0.12 (0.09, 0.12)  0.12 (0.09, 0.12)
#> Bromocriptine:Ropinirole         0.87 (0.81, 0.87)  0.05 (0.05, 0.08)
#> Cabergoline:Placebo              0.13 (0.13, 0.13)  0.13 (0.13, 0.13)
#> Cabergoline:Pramipexole          0.09 (0.07, 0.09)  0.09 (0.07, 0.09)
#> Cabergoline:Ropinirole           0.44 (0.41, 0.44)  0.04 (0.04, 0.06)
#> Placebo:Pramipexole              0.02 (0.02, 0.03)  0.02 (0.02, 0.03)
#> Placebo:Ropinirole               0.20 (0.19, 0.20)  0.53 (0.53, 0.57)
#> Pramipexole:Ropinirole           0.23 (0.23, 0.24)  0.24 (0.23, 0.24)
```
