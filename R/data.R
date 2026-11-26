# ==================== Data preparation ==================== ####

#' Prepare panel data for the GP-GRM
#'
#' Turns a long data frame with one row per person, item and measurement occasion into
#' the data list of the Stan model, and keeps the mapping between your identifiers and
#' the model's indices.
#'
#' **Time.** `time` can be numeric (any unit, but the length-scale prior assumes
#' *years*, see Details) or a `Date` / `POSIXct`, which is converted to years since the
#' earliest date. All persons share one set of measurement occasions: every distinct
#' time value becomes an occasion, and the model estimates \eqn{\theta} for every
#' person at every occasion, including occasions a person skipped. Use one date per
#' wave (e.g. the wave's median interview date) rather than individual interview dates,
#' otherwise the number of occasions, and the run time, grows quickly.
#'
#' **Responses.** Integers `1, ..., C` (or an ordered factor, which is converted with
#' `as.integer()`). Rows with a missing response are dropped; the person's latent trait
#' at that occasion is still estimated from the Gaussian process.
#'
#' @details The length-scale prior is \eqn{\ell_i \sim \mathrm{InvGamma}(3, 8)},
#'   truncated to \eqn{[0.5, 12]}, chosen for panels with waves several months apart and
#'   time measured in years. If you measure time in other units, rescale it to years or
#'   adapt the prior in your own copy of the Stan file ([gpgrm_stan_file()]).
#'
#' @param data A data frame in long format.
#' @param person,item,time,response Names of the columns holding the person
#'   identifier, the item identifier, the time of the measurement occasion and the
#'   ordinal response.
#' @param n_categories Number of response categories `C`. Default: the highest
#'   observed response. Set it if the top category happens to be unused in your data.
#'
#' @return An object of class `gpgrm_data`: a list with `stan_data` (the Stan data
#'   list), the lookup tables `persons`, `items` and `occasions`, the prepared
#'   `responses`, `time_origin` (the date that corresponds to time 0, or `NULL` for
#'   numeric times) and `n_dropped` (rows dropped because of a missing response).
#' @export
#' @examples
#' prepared <- gpgrm_data(example_panel, time = "date")
#' prepared
gpgrm_data <- function(
  data,
  person = "person",
  item = "item",
  time = "time",
  response = "response",
  n_categories = NULL
) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame in long format (one row per person x item x occasion).")
  }
  columns <- c(person = person, item = item, time = time, response = response)
  missing_columns <- setdiff(columns, names(data))
  if (length(missing_columns) > 0) {
    stop(sprintf(
      "Column(s) not found in `data`: %s. Set the arguments person, item, time and response to your column names.",
      paste(missing_columns, collapse = ", ")
    ))
  }

  long <- tibble::tibble(
    person = data[[person]],
    item = data[[item]],
    time_raw = data[[time]],
    response = data[[response]]
  )

  # ===== Time: numeric, or dates converted to years since the first date ===== ####
  time_origin <- NULL
  if (inherits(long$time_raw, c("Date", "POSIXt"))) {
    time_origin <- min(long$time_raw, na.rm = TRUE)
    # 365.25 days per year, so that leap years don't shift the scale
    long$time <- as.numeric(difftime(long$time_raw, time_origin, units = "days")) / 365.25
  } else if (is.numeric(long$time_raw)) {
    long$time <- long$time_raw
  } else {
    stop("`time` must be numeric (e.g. years since the first wave) or a Date / POSIXct column.")
  }
  if (anyNA(long$time)) {
    stop("`time` contains missing values; every row needs the time of its measurement occasion.")
  }

  # ===== Responses ===== ####
  if (is.factor(long$response)) {
    if (!is.ordered(long$response)) {
      warning("`response` is an unordered factor; its level order is used as the category order.")
    }
    long$response <- as.integer(long$response)
  }
  if (!is.numeric(long$response)) {
    stop("`response` must hold integer categories 1, ..., C (or an ordered factor).")
  }
  n_dropped <- sum(is.na(long$response))
  long <- long |>
    dplyr::filter(!is.na(.data$response))
  if (nrow(long) == 0) {
    stop("No observed responses left after removing missing values.")
  }
  if (any(long$response != round(long$response)) || min(long$response) < 1) {
    stop("Responses must be integers coded 1, ..., C (lowest category = 1).")
  }
  C <- if (is.null(n_categories)) max(long$response) else as.integer(n_categories)
  if (C < 2) {
    stop("At least two response categories are needed.")
  }
  if (max(long$response) > C) {
    stop(sprintf("Responses go up to %d, but `n_categories` is %d.", max(long$response), C))
  }

  duplicated_rows <- long |>
    dplyr::count(.data$person, .data$item, .data$time) |>
    dplyr::filter(.data$n > 1)
  if (nrow(duplicated_rows) > 0) {
    stop(sprintf(
      "%d person x item x time combinations occur more than once; each must be unique.",
      nrow(duplicated_rows)
    ))
  }

  # ===== Indices 1..n for persons, items and occasions ===== ####
  persons <- tibble::tibble(person = sort(unique(long$person))) |>
    dplyr::mutate(i = dplyr::row_number())
  items <- tibble::tibble(item = sort(unique(long$item))) |>
    dplyr::mutate(j = dplyr::row_number())
  occasions <- tibble::tibble(time = sort(unique(long$time))) |>
    dplyr::mutate(t = dplyr::row_number())
  if (!is.null(time_origin)) {
    occasions <- occasions |>
      dplyr::left_join(
        long |> dplyr::distinct(.data$time, date = .data$time_raw),
        by = "time",
        relationship = "one-to-one"
      )
  }
  if (nrow(occasions) < 2) {
    stop("At least two distinct measurement occasions are needed.")
  }
  if (nrow(occasions) > 40) {
    warning(sprintf(
      paste(
        "%d distinct time values = %d occasions per person. Every distinct time is an occasion;",
        "use one date per wave to keep the model small."
      ),
      nrow(occasions), nrow(occasions)
    ))
  }

  responses <- long |>
    dplyr::left_join(persons, by = "person", relationship = "many-to-one") |>
    dplyr::left_join(items, by = "item", relationship = "many-to-one") |>
    dplyr::left_join(occasions |> dplyr::select("time", "t"), by = "time", relationship = "many-to-one") |>
    dplyr::select("person", "item", "time", "response", "i", "j", "t")

  stan_data <- list(
    C = C,
    N = nrow(responses),
    J = nrow(items),
    T = nrow(occasions),
    I = nrow(persons),
    person = responses$i,
    item = responses$j,
    occasion = responses$t,
    time_points = occasions$time,
    y = as.integer(responses$response),
    compute_gq = 0L
  )

  structure(
    list(
      stan_data = stan_data,
      persons = persons,
      items = items,
      occasions = occasions,
      responses = responses,
      time_origin = time_origin,
      n_dropped = n_dropped
    ),
    class = "gpgrm_data"
  )
}

#' @export
print.gpgrm_data <- function(x, ...) {
  sd <- x$stan_data
  cat("GP-GRM data\n")
  cat(sprintf(
    "  %d responses of %d persons to %d items with %d categories at %d occasions\n",
    sd$N, sd$I, sd$J, sd$C, sd$T
  ))
  time_text <- if (is.null(x$time_origin)) {
    sprintf("  time: %.2f to %.2f\n", min(sd$time_points), max(sd$time_points))
  } else {
    sprintf(
      "  time: %.2f to %.2f years since %s\n",
      min(sd$time_points), max(sd$time_points), format(x$time_origin)
    )
  }
  cat(time_text)
  n_cells <- sd$I * sd$J * sd$T
  cat(sprintf(
    "  %.0f%% of person x item x occasion cells observed (%d rows with missing response dropped)\n",
    100 * sd$N / n_cells, x$n_dropped
  ))
  invisible(x)
}

# ==================== Stan files ==================== ####

#' Path to the Stan code of the GP-GRM and GP-RSM
#'
#' The package fits `gp_grm.stan`. `gp_rsm.stan` is the shared-threshold alternative
#' (Gaussian process rating scale model, GP-RSM): one set of thresholds for all items
#' plus item locations. It takes the same data list
#' (`gpgrm_data(...)$stan_data`) and can be fitted directly with
#' [stanli::stanli_model()] and [stanli::sample_model()], see the example. Copy a file
#' if you want to change priors.
#'
#' @param model `"gp_grm"` (default) or `"gp_rsm"`.
#' @return The path to the `.stan` file.
#' @export
#' @examples
#' cat(readLines(gpgrm_stan_file("gp_grm")), sep = "\n")
#'
#' \dontrun{
#' # Fit the shared-threshold GP-RSM to the same data
#' prepared <- gpgrm_data(example_panel, time = "date")
#' model <- stanli::stanli_model(file = gpgrm_stan_file("gp_rsm"), data = prepared$stan_data)
#' fit_rsm <- stanli::sample_model(model, chains = 4, parallel_chains = 4, delta = 0.95)
#' }
gpgrm_stan_file <- function(model = c("gp_grm", "gp_rsm")) {
  model <- match.arg(model)
  path <- system.file("stan", paste0(model, ".stan"), package = "gpgrm")
  if (path == "") {
    stop(sprintf("Stan file %s.stan not found in the installed package.", model))
  }
  path
}
