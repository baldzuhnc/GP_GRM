#' gpgrm: Gaussian Process Graded Response Model for Ordinal Panel Data
#'
#' The GP-GRM is a Bayesian longitudinal item response theory (IRT) model for ordinal
#' survey items measured repeatedly over time. Each respondent's latent trait
#' \eqn{\theta_i(t)} is a Gaussian process in continuous time; items enter through a
#' graded response model with item-specific discriminations and thresholds.
#'
#' A typical workflow:
#' 1. [gpgrm_data()] turns a long data frame (person, item, time, response) into model data.
#' 2. [fit_gp_grm()] fits the model with the 'stanli' Stan interpreter.
#' 3. [check_fit()] checks convergence.
#' 4. [item_parameters()], [latent_scores()] and [length_scales()] summarise the posterior.
#' 5. [interpolate_trajectories()] evaluates every trajectory on any time grid, and
#'    [plot_trajectories()] draws them.
#'
#' The Stan code of the GP-GRM and of the shared-threshold alternative (GP-RSM) is
#' available via [gpgrm_stan_file()].
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom rlang .data
## usethis namespace: end
NULL
