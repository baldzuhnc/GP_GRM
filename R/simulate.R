# ==================== Simulation ==================== ####

#' Simulate ordinal panel data from the GP-GRM
#'
#' Draws item parameters, length scales and latent trajectories from the model's priors
#' and simulates ordinal responses. Useful to try the package, to check parameter
#' recovery for a planned design, or to compare against known true trajectories.
#'
#' @param n_persons,n_items Number of persons and items.
#' @param n_categories Number of response categories `C` (responses coded `1..C`).
#' @param times Measurement occasions (years since the first wave). Default: 8 waves at
#'   irregular intervals over 6 years.
#' @param p_skip Probability that a person skips a whole wave (missing responses).
#' @param grid_step Spacing of the fine time grid on which the true trajectories are
#'   returned.
#' @param seed Random seed, or `NULL`.
#'
#' @return A list with
#'   * `data`: long tibble with `person`, `item`, `time`, `response` (`NA` = skipped),
#'     ready for [gpgrm_data()];
#'   * `truth`: list with `alpha` (vector), `tau` (items x thresholds matrix), `ell`
#'     (tibble `person`, `ell`) and `theta` (tibble `person`, `time`, `theta` on the
#'     occasions and the fine grid).
#' @export
#' @examples
#' sim <- simulate_gp_grm(n_persons = 20, seed = 1)
#' head(sim$data)
#' sim$truth$alpha
simulate_gp_grm <- function(
  n_persons = 50,
  n_items = 4,
  n_categories = 5,
  times = NULL,
  p_skip = 0.2,
  grid_step = 0.1,
  seed = NULL
) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  if (is.null(times)) {
    gaps <- stats::runif(7, min = 0.3, max = 1.5)
    times <- c(0, cumsum(gaps) / sum(gaps) * 6)
  }
  times <- sort(times)
  time_all <- sort(unique(c(times, seq(min(times), max(times), by = grid_step))))

  # ===== Item parameters (priors of gp_grm.stan) ===== ####
  # log discriminations ~ N(0, 0.5^2), centred so that prod(alpha) = 1
  alpha_tilde <- stats::rnorm(n_items, 0, 0.5)
  alpha <- exp(alpha_tilde - mean(alpha_tilde))
  # thresholds ~ N(0, 4^2), sorted per item
  tau <- t(vapply(seq_len(n_items), \(j) sort(stats::rnorm(n_categories - 1, 0, 4)), numeric(n_categories - 1)))
  if (n_categories == 2) {
    tau <- matrix(tau, ncol = 1)
  }

  # ===== Length scales: inv_gamma(3, 8) truncated to [0.5, 12], by rejection ===== ####
  ell <- numeric(0)
  while (length(ell) < n_persons) {
    proposal <- 1 / stats::rgamma(n_persons, shape = 3, rate = 8)
    ell <- c(ell, proposal[proposal >= 0.5 & proposal <= 12])
  }
  ell <- ell[seq_len(n_persons)]

  # ===== Latent trajectories: GP with squared-exponential kernel, amplitude 1 ===== ####
  theta <- purrr::map(seq_len(n_persons), \(i) {
    K <- exp(-outer(time_all, time_all, "-")^2 / (2 * ell[i]^2)) + diag(1e-6, length(time_all))
    L <- t(chol(K))
    tibble::tibble(person = i, time = time_all, theta = as.vector(L %*% stats::rnorm(length(time_all))))
  }) |>
    dplyr::bind_rows()

  # ===== Responses: P(y <= c) = logistic(tau_jc - alpha_j theta) ===== ####
  data <- theta |>
    dplyr::filter(.data$time %in% times) |>
    dplyr::mutate(skipped = stats::runif(dplyr::n()) < p_skip) |>
    tidyr::expand_grid(item = seq_len(n_items)) |>
    dplyr::mutate(response = purrr::map2_int(.data$item, .data$theta, \(j, th) {
      cumulative <- c(stats::plogis(tau[j, ] - alpha[j] * th), 1)
      sample.int(n_categories, 1, prob = diff(c(0, cumulative)))
    })) |>
    dplyr::mutate(response = dplyr::if_else(.data$skipped, NA_integer_, .data$response)) |>
    dplyr::select("person", "item", "time", "response")

  list(
    data = data,
    truth = list(
      alpha = alpha,
      tau = tau,
      ell = tibble::tibble(person = seq_len(n_persons), ell = ell),
      theta = theta
    )
  )
}
