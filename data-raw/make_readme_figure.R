# ==================== make_readme_figure.R ==================== ####
# Illustration for the README: one person's latent trajectory in continuous time (GP prior),
# the ordinal answers it produces through item-specific thresholds (graded response model).
# Simulated data only; the posterior is a Gaussian approximation for illustration, not a model fit.
# Input:  none
# Output: man/figures/readme_figure.png
# Run:    Rscript data-raw/make_readme_figure.R   (from the repo root; needs tidyverse + patchwork)

library(tidyverse)
library(patchwork)

# ==================== Settings ==================== ####
seed <- 11 # fixed so the README figure is stable
length_scale <- 1.2 # GP length scale ell (years)
latent_noise <- 0.45 # sd of the latent response around theta(t), used for the illustration
wave_times <- c(0.5, 1.5, 2.6, 5.6, 6.6, 7.9, 9.4) # irregular interview dates (years), gap between W3 and W4
n_draws <- 12
base_size <- 15

col_main <- "#E8702A" # orange of the GP-IRT explainer
col_band <- "#F7D9C6"
col_prior <- "#C9CED6"
col_ink <- "#222B36"
col_grid <- "#B8C0CC"
col_cats <- c("#FBE3D3", "#F4B994", "#E8702A", "#B24E14", "#6E2C08") # categories 1-5

# Item-specific thresholds b_jc on the latent scale (GRM: location, spread and spacing differ by item)
thresholds <- tribble(
  ~item, ~b1, ~b2, ~b3, ~b4,
  "Item 1", -1.7, -0.8, 0.1, 1.2,
  "Item 2", -0.8, -0.35, 0.1, 0.55,
  "Item 3", -0.3, 0.4, 1.0, 1.9,
  "Item 4", -2.3, -1.2, 0.3, 1.7
)
items <- thresholds$item

set.seed(seed)

# ==================== Simulated trajectory and answers ==================== ####
sq_exp <- function(a, b, ell) exp(-outer(a, b, "-")^2 / (2 * ell^2))

grid <- seq(0, 10, by = 0.05)
theta_true <- function(t) 0.9 * sin(0.55 * t + 0.4) + 0.35 * cos(1.3 * t) - 0.1

# Ordinal answers: latent response theta + noise, cut at the item's thresholds
answers <- expand_grid(t = wave_times, item = items) |>
  left_join(thresholds, by = "item", relationship = "many-to-one") |>
  mutate(
    latent = theta_true(t) + rnorm(n(), sd = latent_noise),
    category = 1 + (latent > b1) + (latent > b2) + (latent > b3) + (latent > b4)
  ) |>
  select(t, item, category)

# Gaussian approximation of the posterior: the latent responses at a wave inform theta(t) with
# variance latent_noise^2 / n_items; GP regression on top gives mean, band and draws.
obs <- tibble(t = wave_times, y = theta_true(wave_times) + rnorm(length(wave_times), sd = latent_noise / 3))
noise_var <- (latent_noise / 3)^2

K_oo <- sq_exp(obs$t, obs$t, length_scale) + diag(noise_var, nrow(obs))
K_go <- sq_exp(grid, obs$t, length_scale)
K_gg <- sq_exp(grid, grid, length_scale)
post_mean <- as.vector(K_go %*% solve(K_oo, obs$y))
post_cov <- K_gg - K_go %*% solve(K_oo, t(K_go))
post_sd <- sqrt(pmax(diag(post_cov), 0))

chol_post <- chol(post_cov + diag(1e-8, length(grid)))
post_draws <- t(chol_post) %*% matrix(rnorm(length(grid) * n_draws), ncol = n_draws) + post_mean
chol_prior <- chol(K_gg + diag(1e-8, length(grid)))
prior_draws <- t(chol_prior) %*% matrix(rnorm(length(grid) * 6), ncol = 6)

trajectory <- tibble(t = grid, mean = post_mean, lower = post_mean - 1.645 * post_sd, upper = post_mean + 1.645 * post_sd)

draws_long <- bind_rows(
  as_tibble(post_draws, .name_repair = ~ paste0("d", seq_along(.x))) |> mutate(t = grid, type = "posterior"),
  as_tibble(prior_draws, .name_repair = ~ paste0("d", seq_along(.x))) |> mutate(t = grid, type = "prior")
) |>
  pivot_longer(starts_with("d"), names_to = "draw", values_to = "theta")

y_limits <- c(-2.7, 2.5)

# ==================== Panel A: latent trajectory ==================== ####
p_traj <- ggplot() +
  geom_vline(xintercept = wave_times, colour = col_grid, linewidth = 0.4) +
  geom_line(
    data = filter(draws_long, type == "prior"),
    aes(t, theta, group = draw), colour = col_prior, linewidth = 0.4, alpha = 0.8
  ) +
  geom_ribbon(data = trajectory, aes(t, ymin = lower, ymax = upper), fill = col_band, alpha = 0.85) +
  geom_line(
    data = filter(draws_long, type == "posterior"),
    aes(t, theta, group = draw), colour = col_main, linewidth = 0.35, alpha = 0.55
  ) +
  geom_line(data = trajectory, aes(t, mean), colour = col_main, linewidth = 1.6) +
  annotate("text", x = 4.1, y = 2.25, label = "wide between interviews", colour = col_ink,
           size = base_size / 3.4, hjust = 0.5) +
  annotate("segment", x = 4.1, xend = 4.1, y = 2.05, yend = 1.45, colour = col_ink, linewidth = 0.3,
           arrow = arrow(length = unit(0.12, "cm"))) +
  annotate("text", x = 0.05, y = -2.55, label = "posterior mean, draws and 90% band of θ(t);  grey: GP prior",
           colour = "#6B7480", size = base_size / 3.8, hjust = 0) +
  scale_x_continuous(limits = c(0, 10), expand = c(0, 0)) +
  scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
  labs(x = NULL, y = expression("Latent attitude  " * theta[i](t))) +
  theme_minimal(base_size = base_size) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.line.y = element_line(colour = col_ink, linewidth = 0.6),
    axis.title.y = element_text(colour = col_ink, margin = margin(r = 6)),
    plot.margin = margin(10, 4, 0, 10)
  )

# ==================== Panel B: ordinal answers ==================== ####
p_answers <- answers |>
  mutate(item = factor(item, levels = rev(items))) |>
  ggplot(aes(t, item)) +
  geom_vline(xintercept = wave_times, colour = col_grid, linewidth = 0.4) +
  geom_point(aes(fill = factor(category)), shape = 21, size = 7.2, colour = "white", stroke = 0.8) +
  geom_text(aes(label = category, colour = category >= 3), size = base_size / 3.6, fontface = "bold") +
  scale_fill_manual(values = col_cats, guide = "none") +
  scale_colour_manual(values = c(`FALSE` = col_ink, `TRUE` = "white"), guide = "none") +
  scale_x_continuous(
    limits = c(0, 10), expand = c(0, 0),
    breaks = wave_times, labels = paste0("W", seq_along(wave_times))
  ) +
  labs(x = "interview dates in continuous time", y = NULL) +
  theme_minimal(base_size = base_size) +
  theme(
    panel.grid = element_blank(),
    axis.line.x = element_line(colour = col_ink, linewidth = 0.6, arrow = arrow(length = unit(0.18, "cm"))),
    axis.text.y = element_text(colour = col_ink),
    axis.text.x = element_text(colour = col_ink),
    axis.title.x = element_text(colour = "#6B7480", hjust = 1, size = base_size * 0.8),
    plot.margin = margin(0, 4, 6, 10)
  )

# ==================== Panel C: item-specific thresholds ==================== ####
category_bands <- thresholds |>
  mutate(b0 = y_limits[1], b5 = y_limits[2]) |>
  pivot_longer(starts_with("b"), names_to = "k", values_to = "b") |>
  mutate(k = as.integer(str_remove(k, "b"))) |>
  arrange(item, k) |>
  group_by(item) |>
  mutate(ymin = b, ymax = lead(b), category = k + 1) |>
  ungroup() |>
  filter(!is.na(ymax)) |>
  mutate(x = match(item, items))

threshold_ticks <- thresholds |>
  pivot_longer(starts_with("b"), names_to = "k", values_to = "b") |>
  mutate(x = match(item, items))

p_thresholds <- ggplot(category_bands) +
  geom_rect(aes(xmin = x - 0.32, xmax = x + 0.32, ymin = ymin, ymax = ymax, fill = factor(category)),
            colour = "white", linewidth = 0.6) +
  geom_text(aes(x = x, y = (pmax(ymin, -2.4) + pmin(ymax, 2.2)) / 2, label = category,
                colour = category >= 3), size = base_size / 3.8, fontface = "bold") +
  geom_segment(data = threshold_ticks, aes(x = x - 0.42, xend = x + 0.42, y = b, yend = b),
               colour = col_ink, linewidth = 0.5) +
  scale_fill_manual(values = col_cats, guide = "none") +
  scale_colour_manual(values = c(`FALSE` = col_ink, `TRUE` = "white"), guide = "none") +
  scale_x_continuous(breaks = seq_along(items), labels = items, expand = expansion(add = 0.4)) +
  scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "Item-specific thresholds") +
  theme_minimal(base_size = base_size) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(colour = col_ink, size = base_size * 0.8),
    plot.title = element_text(colour = col_ink, size = base_size * 0.95, hjust = 0.5),
    plot.margin = margin(10, 10, 0, 14)
  )

# ==================== Combine and save ==================== ####
p_readme <- p_traj + p_answers + p_thresholds + plot_spacer() +
  plot_layout(design = "AC\nBD", widths = c(3.2, 1), heights = c(3, 1.25)) &
  theme(plot.background = element_rect(fill = "white", colour = NA))

dir.create("docs", showWarnings = FALSE)
ggsave("man/figures/readme_figure.png", p_readme, width = 13, height = 6, dpi = 200, bg = "white")
