# ==================== Model fitting ==================== ####

#' Fit the GP-GRM
#'
#' Fits the Gaussian process graded response model with the 'stanli' Stan interpreter
#' (<https://github.com/seantalts/stanli>), which needs no C++ toolchain. For this model,
#' stanli sampled about 2 to 2.5 times faster than 'cmdstanr' in our benchmarks, with
#' the same posterior.
#'
#' Run time grows with the number of persons times the number of occasions. As a rough
#' guide, 4 chains with 1,000 warm-up and 1,000 sampling iterations take a few minutes
#' for 100 persons with 8 waves, and several hours for a few thousand persons with 12
#' waves. Always check convergence with [check_fit()] before using the results.
#'
#' @param data A [gpgrm_data()] object, or a long data frame with the columns
#'   `person`, `item`, `time` and `response` (passed to [gpgrm_data()]).
#' @param chains Number of Markov chains.
#' @param warmup,samples Warm-up and sampling iterations per chain.
#' @param delta Target acceptance rate of NUTS. The GP posterior has curved geometry;
#'   0.95 avoids most divergent transitions.
#' @param parallel_chains Number of chains run in parallel.
#' @param seed Random seed.
#' @param log_lik If `TRUE`, also stores the pointwise log-likelihood (`log_lik`, e.g.
#'   for `loo`) and posterior predictive draws (`y_rep`). This makes the output much
#'   larger.
#' @param refresh Print progress every `refresh` iterations (0 = silent).
#' @param ... Further arguments for [stanli::sample_model()], e.g. `max_depth`, `init`
#'   or `threads_per_chain`.
#'
#' @return An object of class `gpgrm_fit`: a list with `fit` (the stanli fit), `data`
#'   (the [gpgrm_data()] object) and `settings`.
#' @export
#' @examples
#' \dontrun{
#' prepared <- gpgrm_data(example_panel, time = "date")
#' fit <- fit_gp_grm(prepared)
#' check_fit(fit)
#' }
fit_gp_grm <- function(
  data,
  chains = 4,
  warmup = 1000,
  samples = 1000,
  delta = 0.95,
  parallel_chains = chains,
  seed = 1,
  log_lik = FALSE,
  refresh = 100,
  ...
) {
  if (!inherits(data, "gpgrm_data")) {
    data <- gpgrm_data(data)
  }
  if (!stanli::stanli_available()) {
    stop("The stanli runtime is not installed. Run stanli::stanli_install() once, then try again.")
  }

  stan_data <- data$stan_data
  stan_data$compute_gq <- as.integer(log_lik)

  model <- stanli::stanli_model(
    file = gpgrm_stan_file("gp_grm"),
    data = stan_data,
    seed = seed
  )
  started <- Sys.time()
  fit <- stanli::sample_model(
    model,
    chains = chains,
    parallel_chains = parallel_chains,
    warmup = warmup,
    samples = samples,
    delta = delta,
    seed = seed,
    refresh = refresh,
    ...
  )
  run_time <- as.numeric(difftime(Sys.time(), started, units = "secs"))

  structure(
    list(
      fit = fit,
      data = data,
      settings = list(
        chains = chains,
        warmup = warmup,
        samples = samples,
        delta = delta,
        seed = seed,
        log_lik = log_lik,
        run_time_s = run_time
      )
    ),
    class = "gpgrm_fit"
  )
}

#' @export
print.gpgrm_fit <- function(x, ...) {
  s <- x$settings
  sd <- x$data$stan_data
  cat("GP-GRM fit (stanli)\n")
  cat(sprintf("  %d persons, %d items, %d categories, %d occasions, %d responses\n",
              sd$I, sd$J, sd$C, sd$T, sd$N))
  cat(sprintf("  %d chains x (%d warm-up + %d sampling), delta = %.2f, %.1f min\n",
              s$chains, s$warmup, s$samples, s$delta, s$run_time_s / 60))
  divergent <- sum(x$fit$report$n_divergent)
  cat(sprintf("  divergent transitions: %d\n", divergent))
  cat("Use check_fit() for convergence, item_parameters(), latent_scores(), length_scales()\n")
  cat("and interpolate_trajectories() for results.\n")
  invisible(x)
}

# ==================== Draws and diagnostics ==================== ####

#' Posterior draws of a GP-GRM fit
#'
#' @param x A `gpgrm_fit` object.
#' @param variables Variable names (e.g. `"alpha"`, `"tau"`, `"theta"`, `"ell"`, `"z"`),
#'   or `NULL` for all.
#' @return A [posterior::draws_array()].
#' @export
gpgrm_draws <- function(x, variables = NULL) {
  check_gpgrm_fit(x)
  draws <- stanli::as_draws_array(x$fit)
  if (is.null(variables)) {
    return(draws)
  }
  posterior::subset_draws(draws, variable = variables)
}

#' Check convergence of a GP-GRM fit
#'
#' Summarises R-hat and effective sample sizes for each parameter group and counts
#' sampler problems. Rules of thumb: R-hat below 1.01 and bulk / tail ESS above 400
#' for the quantities you report. The person length scales `ell` are weakly
#' identified with few waves and often mix slower than the rest; this matters only if
#' you interpret them.
#'
#' @param x A `gpgrm_fit` object.
#' @return A tibble with one row per parameter group (`alpha`, `tau`, `theta`, `ell`):
#'   number of parameters, maximum R-hat, minimum bulk and tail ESS. Sampler problems
#'   (divergences, maximum tree depth) are printed as a message.
#' @export
check_fit <- function(x) {
  check_gpgrm_fit(x)
  groups <- c("alpha", "tau", "theta", "ell")
  convergence <- gpgrm_draws(x, groups) |>
    posterior::summarise_draws("rhat", "ess_bulk", "ess_tail") |>
    dplyr::mutate(group = stringr::str_remove(.data$variable, "\\[.*$")) |>
    dplyr::group_by(.data$group) |>
    dplyr::summarise(
      n = dplyr::n(),
      max_rhat = max(.data$rhat, na.rm = TRUE),
      min_ess_bulk = min(.data$ess_bulk, na.rm = TRUE),
      min_ess_tail = min(.data$ess_tail, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(match(.data$group, groups))

  report <- x$fit$report
  message(sprintf(
    "Divergent transitions: %d; iterations at maximum tree depth: %d.",
    sum(report$n_divergent), sum(report$n_max_treedepth)
  ))
  if (any(convergence$max_rhat > 1.01)) {
    message("Some R-hat values exceed 1.01: run more warm-up / sampling iterations before using these results.")
  }
  convergence
}

check_gpgrm_fit <- function(x) {
  if (!inherits(x, "gpgrm_fit")) {
    stop("`x` must be a fit returned by fit_gp_grm().")
  }
  invisible(TRUE)
}

# ==================== Posterior summaries ==================== ####

# Shared summary: mean, median, interval at `probs`, R-hat, bulk ESS
summarise_variables <- function(x, variables, probs) {
  interval <- function(v) stats::quantile(v, probs = probs, names = FALSE)
  gpgrm_draws(x, variables) |>
    posterior::summarise_draws(
      mean = mean,
      median = stats::median,
      interval = interval,
      rhat = posterior::rhat,
      ess_bulk = posterior::ess_bulk
    ) |>
    dplyr::rename(lower = "interval.1", upper = "interval.2")
}

# Parse "name[a,b]" into integer indices
index_of <- function(variable, position) {
  indices <- stringr::str_match(variable, "\\[(.*)\\]")[, 2]
  as.integer(purrr::map_chr(stringr::str_split(indices, ","), \(parts) parts[position]))
}

#' Item parameters
#'
#' Posterior summaries of the item discriminations \eqn{\alpha_j} (scaled so that their
#' product is 1) and the item-specific thresholds \eqn{\tau_{jc}} on the latent scale.
#' The probability of responding in category `c` or lower is
#' \eqn{\mathrm{logit}^{-1}(\tau_{jc} - \alpha_j \theta_i(t))}.
#'
#' @param x A `gpgrm_fit` object.
#' @param probs Lower and upper probability of the credible interval.
#' @return A tibble with `item`, `parameter` (`"alpha"` or `"tau"`), `threshold`
#'   (`c` for thresholds, `NA` for discriminations), `mean`, `median`, `lower`,
#'   `upper`, `rhat`, `ess_bulk`.
#' @export
item_parameters <- function(x, probs = c(0.025, 0.975)) {
  check_gpgrm_fit(x)
  summarise_variables(x, c("alpha", "tau"), probs) |>
    dplyr::mutate(
      parameter = stringr::str_remove(.data$variable, "\\[.*$"),
      j = index_of(.data$variable, 1),
      threshold = dplyr::if_else(.data$parameter == "tau", index_of(.data$variable, 2), NA_integer_)
    ) |>
    dplyr::left_join(x$data$items, by = "j", relationship = "many-to-one") |>
    dplyr::arrange(.data$j, .data$parameter, .data$threshold) |>
    dplyr::select("item", "parameter", "threshold", "mean", "median", "lower", "upper", "rhat", "ess_bulk")
}

#' Latent scores at the measurement occasions
#'
#' Posterior summaries of \eqn{\theta_i(t)} for every person at every occasion,
#' including occasions at which the person gave no response (`observed = FALSE`); there
#' the estimate comes from the Gaussian process, informed by the person's other
#' occasions. For other time points use [interpolate_trajectories()].
#'
#' @inheritParams item_parameters
#' @return A tibble with `person`, `time` (and `date` if the data had dates),
#'   `observed`, `mean`, `median`, `lower`, `upper`, `rhat`, `ess_bulk`.
#' @export
latent_scores <- function(x, probs = c(0.025, 0.975)) {
  check_gpgrm_fit(x)
  observed <- x$data$responses |>
    dplyr::distinct(.data$i, .data$t) |>
    dplyr::mutate(observed = TRUE)
  summarise_variables(x, "theta", probs) |>
    dplyr::mutate(i = index_of(.data$variable, 1), t = index_of(.data$variable, 2)) |>
    dplyr::left_join(x$data$persons, by = "i", relationship = "many-to-one") |>
    dplyr::left_join(x$data$occasions, by = "t", relationship = "many-to-one") |>
    dplyr::left_join(observed, by = c("i", "t"), relationship = "one-to-one") |>
    dplyr::mutate(observed = dplyr::coalesce(.data$observed, FALSE)) |>
    dplyr::arrange(.data$i, .data$t) |>
    dplyr::select(
      "person", "time", dplyr::any_of("date"), "observed",
      "mean", "median", "lower", "upper", "rhat", "ess_bulk"
    )
}

#' Person-specific length scales
#'
#' Posterior summaries of the length scales \eqn{\ell_i}: how quickly a person's latent
#' trait can change. Small values mean fast, wiggly change, large values slow, smooth
#' change (in the time unit of the data, by default years). With few waves the data
#' say little about \eqn{\ell_i}, and the posterior stays close to the prior
#' (\eqn{\mathrm{InvGamma}(3, 8)} on \eqn{[0.5, 12]}, median about 2.9).
#'
#' @inheritParams item_parameters
#' @return A tibble with `person`, `mean`, `median`, `lower`, `upper`, `rhat`, `ess_bulk`.
#' @export
length_scales <- function(x, probs = c(0.025, 0.975)) {
  check_gpgrm_fit(x)
  summarise_variables(x, "ell", probs) |>
    dplyr::mutate(i = index_of(.data$variable, 1)) |>
    dplyr::left_join(x$data$persons, by = "i", relationship = "one-to-one") |>
    dplyr::arrange(.data$i) |>
    dplyr::select("person", "mean", "median", "lower", "upper", "rhat", "ess_bulk")
}
