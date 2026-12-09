#' Dopamine agonists for Parkinson's disease
#'
#' Arm-level results from 7 trials comparing placebo and four dopamine agonists
#' as adjunct therapy in Parkinson's disease. The outcome is the mean change in
#' off-time, where more negative values mean a larger reduction.
#'
#' The network has closed loops and one three-arm trial (Guttman 1997).
#' Cabergoline is compared only with bromocriptine, so the estimate for that
#' comparison comes entirely from direct evidence.
#'
#' @format A data frame with 15 rows, one per trial arm, and 6 columns:
#' \describe{
#'   \item{study}{Trial name.}
#'   \item{treatment}{Treatment given in the arm.}
#'   \item{mean}{Mean change in off-time.}
#'   \item{sd}{Standard deviation of the change.}
#'   \item{n}{Number of patients.}
#'   \item{se}{Standard error of the mean, `sd / sqrt(n)`.}
#' }
#'
#' @source Adapted from the `Franchini2012` dataset in the `netmeta` package.
#'
#' @references
#' Franchini AJ, Dias S, Ades AE, Jansen JP, Welton NJ (2012). Accounting for
#' correlation in network meta-analysis with multi-arm trials. *Research
#' Synthesis Methods*, 3, 142-160.
#'
#' @examplesIf requireNamespace("netmeta", quietly = TRUE) && requireNamespace("meta", quietly = TRUE)
#' contrasts <- meta::pairwise(
#'   treat = treatment, mean = mean, sd = sd, n = n,
#'   studlab = study, data = parkinsons_nma, sm = "MD"
#' )
#' netmeta::netmeta(contrasts)
"parkinsons_nma"
