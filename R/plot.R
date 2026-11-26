# ==================== Plotting ==================== ####

#' Plot interpolated trajectories
#'
#' One panel per person: posterior mean and credible band of \eqn{\theta_i(t)}, with
#' the measurement occasions as vertical lines. Returns a ggplot object that you can
#' modify further.
#'
#' @param trajectories Output of [interpolate_trajectories()] with `summary = TRUE`.
#' @param scores Optional output of [latent_scores()], to mark the occasions a person
#'   answered (filled points) or skipped (open points).
#' @param truth Optional tibble with `person`, `time` and `theta` (e.g.
#'   `simulate_gp_grm()$truth$theta`), drawn as a dashed line.
#' @param ncol Number of facet columns.
#' @return A ggplot object.
#' @export
plot_trajectories <- function(trajectories, scores = NULL, truth = NULL, ncol = 3) {
  needed <- c("person", "time", "mean", "lower", "upper")
  if (!all(needed %in% names(trajectories))) {
    stop("`trajectories` must come from interpolate_trajectories(summary = TRUE).")
  }
  shown <- unique(trajectories$person)
  # Calendar dates on the x-axis if the data had dates (truth is on the numeric time scale)
  x_var <- if ("date" %in% names(trajectories) && is.null(truth)) "date" else "time"

  p <- ggplot2::ggplot(trajectories, ggplot2::aes(x = .data[[x_var]])) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), fill = "#E8702A", alpha = 0.25) +
    ggplot2::geom_line(ggplot2::aes(y = .data$mean), colour = "#B24E14", linewidth = 0.8)
  if (!is.null(truth)) {
    p <- p +
      ggplot2::geom_line(
        data = truth |> dplyr::filter(.data$person %in% shown),
        ggplot2::aes(y = .data$theta),
        linetype = "dashed",
        colour = "grey20"
      )
  }
  if (!is.null(scores)) {
    p <- p +
      ggplot2::geom_point(
        data = scores |> dplyr::filter(.data$person %in% shown),
        ggplot2::aes(y = .data$mean, shape = .data$observed),
        colour = "#B24E14",
        fill = "white",
        size = 1.8
      ) +
      ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), labels = c(`TRUE` = "answered", `FALSE` = "skipped"), name = "Occasion")
  }
  p +
    ggplot2::facet_wrap(~ person, ncol = ncol, labeller = ggplot2::label_both) +
    ggplot2::labs(x = if (x_var == "date") "Date" else "Time", y = expression("Latent trait " * theta[i](t))) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.spacing.x = ggplot2::unit(1.5, "lines"), # keeps tick labels of neighbouring panels apart
      legend.position = "bottom"
    )
}
