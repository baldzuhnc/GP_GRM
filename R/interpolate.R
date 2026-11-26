# ==================== Trajectory interpolation ==================== ####

#' Interpolate latent trajectories on any time grid
#'
#' Evaluates each person's latent trajectory \eqn{\theta_i(t)} at arbitrary time
#' points: between waves, in skipped waves, and (with growing uncertainty) beyond the
#' first or last wave. For every posterior draw of \eqn{\theta_i} at the occasions and of
#' the length scale \eqn{\ell_i}, it draws \eqn{\theta_i(t^*)} from the Gaussian process
#' conditional on the occasions, so the summaries carry the full posterior uncertainty.
#'
#' Cost grows with persons x draws x grid points cubed; with the defaults (500 draws,
#' a grid of about 100 points) expect roughly a second per person. Use `persons`,
#' `ndraws` or a coarser `step` for large data.
#'
#' @param x A `gpgrm_fit` object.
#' @param times Time points, in the time unit of the data (years since the first date
#'   if the data had dates), or a `Date` vector if the data had dates. Default: a grid
#'   from the first to the last occasion with spacing `step`.
#' @param step Grid spacing used when `times` is `NULL`.
#' @param persons Person identifiers to interpolate; default all.
#' @param ndraws Number of posterior draws used (a random subset); `NULL` = all.
#' @param probs Lower and upper probability of the credible interval.
#' @param summary If `TRUE`, one row per person and time point with posterior
#'   summaries; if `FALSE`, the draws (`.draw`, `theta`) in long format.
#' @param seed Random seed.
#'
#' @return A tibble with `person`, `time` (and `date` if the data had dates) and either
#'   `mean`, `median`, `lower`, `upper` or `.draw`, `theta`.
#' @export
#' @examples
#' \dontrun{
#' trajectories <- interpolate_trajectories(fit, persons = c("R001", "R002"))
#' plot_trajectories(trajectories)
#' }
interpolate_trajectories <- function(
  x,
  times = NULL,
  step = 0.1,
  persons = NULL,
  ndraws = 500,
  probs = c(0.025, 0.975),
  summary = TRUE,
  seed = 1
) {
  check_gpgrm_fit(x)
  time_points <- x$data$stan_data$time_points
  n_occasions <- length(time_points)
  time_origin <- x$data$time_origin

  # ===== Time grid ===== ####
  if (is.null(times)) {
    times <- seq(min(time_points), max(time_points), by = step)
  } else if (inherits(times, c("Date", "POSIXt"))) {
    if (is.null(time_origin)) {
      stop("`times` are dates, but the model was fitted with numeric times.")
    }
    times <- as.numeric(difftime(times, time_origin, units = "days")) / 365.25
  }
  times <- sort(unique(times))

  # ===== Persons and draws ===== ####
  person_table <- x$data$persons
  if (!is.null(persons)) {
    unknown <- setdiff(persons, person_table$person)
    if (length(unknown) > 0) {
      stop(sprintf("Unknown person(s): %s", paste(utils::head(unknown, 5), collapse = ", ")))
    }
    person_table <- person_table |>
      dplyr::filter(.data$person %in% persons)
  }

  draws <- posterior::as_draws_matrix(posterior::merge_chains(gpgrm_draws(x, c("theta", "ell"))))
  set.seed(seed)
  if (!is.null(ndraws) && ndraws < posterior::ndraws(draws)) {
    draws <- posterior::subset_draws(draws, draw = sort(sample(posterior::ndraws(draws), ndraws)))
  }
  draw_ids <- seq_len(posterior::ndraws(draws))

  # ===== GP conditional, person by person ===== ####
  interpolated <- purrr::map(person_table$i, \(i) {
    theta_i <- unclass(draws[, sprintf("theta[%d,%d]", i, seq_len(n_occasions)), drop = FALSE])
    ell_i <- as.vector(unclass(draws[, sprintf("ell[%d]", i)]))
    values <- vapply(
      draw_ids,
      \(s) gp_conditional_draw(theta_i[s, ], time_points, times, ell_i[s]),
      numeric(length(times))
    )
    # values: grid points x draws
    tibble::tibble(
      i = i,
      time = rep(times, times = length(draw_ids)),
      .draw = rep(draw_ids, each = length(times)),
      theta = as.vector(values)
    )
  }) |>
    dplyr::bind_rows() |>
    dplyr::left_join(person_table, by = "i", relationship = "many-to-one")

  if (summary) {
    interpolated <- interpolated |>
      dplyr::group_by(.data$person, .data$time) |>
      dplyr::summarise(
        mean = mean(.data$theta),
        median = stats::median(.data$theta),
        lower = stats::quantile(.data$theta, probs[1], names = FALSE),
        upper = stats::quantile(.data$theta, probs[2], names = FALSE),
        .groups = "drop"
      )
  } else {
    interpolated <- interpolated |>
      dplyr::select("person", "time", ".draw", "theta")
  }
  if (!is.null(time_origin)) {
    interpolated <- interpolated |>
      dplyr::mutate(date = years_to_date(.data$time, time_origin), .after = "time")
  }
  interpolated
}

# Years since `origin` back to dates (Date: whole days; POSIXct: seconds)
years_to_date <- function(years, origin) {
  days <- years * 365.25
  if (inherits(origin, "Date")) {
    origin + round(days)
  } else {
    origin + days * 86400
  }
}

# One draw of theta(times_new) given theta at the occasions, from the GP conditional
# with the squared-exponential kernel (amplitude 1) and the jitter of the Stan model
gp_conditional_draw <- function(theta_obs, times_obs, times_new, ell, jitter = 1e-5) {
  kernel <- function(a, b) exp(-outer(a, b, "-")^2 / (2 * ell^2))
  K <- kernel(times_obs, times_obs) + diag(jitter, length(times_obs))
  U <- chol(K) # K = U'U
  K_cross <- kernel(times_obs, times_new)
  # mean: K_cross' K^-1 theta; covariance: K_new - K_cross' K^-1 K_cross
  w <- backsolve(U, backsolve(U, theta_obs, transpose = TRUE))
  mu <- as.vector(crossprod(K_cross, w))
  V <- backsolve(U, K_cross, transpose = TRUE)
  cov_new <- kernel(times_new, times_new) - crossprod(V)
  # Grid points at an occasion have (near-)zero variance: jitter keeps the Cholesky
  # factor defined, and is raised if rounding makes the matrix indefinite
  for (extra in c(jitter, 1e-4, 1e-3)) {
    L_new <- tryCatch(chol(cov_new + diag(extra, length(times_new))), error = function(e) NULL)
    if (!is.null(L_new)) {
      return(mu + as.vector(crossprod(L_new, stats::rnorm(length(times_new)))))
    }
  }
  stop("Could not factor the conditional GP covariance; try a coarser time grid.")
}
