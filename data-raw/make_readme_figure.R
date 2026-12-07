# ==================== make_readme_figure.R ==================== ####
# Title illustration: one person's latent trajectory in continuous time (GP prior) and the ordinal
# answers it produces through item-specific thresholds (graded response model). The threshold
# ladders share the theta axis with the trajectory; one interview is traced through
# (theta(W) -> thresholds -> answers).
# Simulated data only; the posterior is a Gaussian approximation for illustration, not a model fit.
# Input:  none
# Output: man/figures/readme_figure.png        (README)
#         website/assets/gp_grm_overview.png   (website home page figure)
#         website/assets/gp_grm_social.png     (Open Graph / Bluesky link card, 1.91:1, with title)
#         .github/social_preview.png           (GitHub repo social preview, 2:1; uploaded by hand in Settings)
# Run:    Rscript data-raw/make_readme_figure.R   (from the repo root; needs tidyverse + patchwork)

library(tidyverse)
library(patchwork)

# ==================== Settings ==================== ####
seed <- 11 # fixed so the README figure is stable
length_scale <- 1.2 # GP length scale ell (years)
latent_noise <- 0.45 # sd of the latent response around theta(t), used for the illustration
wave_times <- c(0.5, 1.5, 2.6, 5.6, 6.6, 7.9, 9.4) # irregular interview dates (years), gap between W3 and W4
n_draws <- 6 # few, thick draws read better at thumbnail size than many thin ones
n_prior <- 5
highlight_wave <- 6 # interview traced through theta(W) -> thresholds -> answers
base_size <- 18

col_main <- "#E8702A" # orange of the GP-IRT explainer
col_band <- "#F7D9C6"
col_prior <- "#D5D9E0"
col_ink <- "#222B36"
col_grid <- "#C9CED6"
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
prior_draws <- t(chol_prior) %*% matrix(rnorm(length(grid) * n_prior), ncol = n_prior)

trajectory <- tibble(t = grid, mean = post_mean, lower = post_mean - 1.645 * post_sd, upper = post_mean + 1.645 * post_sd)

draws_long <- bind_rows(
  as_tibble(post_draws, .name_repair = ~ paste0("d", seq_along(.x))) |> mutate(t = grid, type = "posterior"),
  as_tibble(prior_draws, .name_repair = ~ paste0("d", seq_along(.x))) |> mutate(t = grid, type = "prior")
) |>
  pivot_longer(starts_with("d"), names_to = "draw", values_to = "theta", values_drop_na = TRUE) # n_prior < n_draws -> NA columns

# Latent range shown: 0.45 beyond the outermost thresholds, so the open-ended categories 1 and 5 of
# every item get a band tall enough for their digit
y_limits <- c(min(thresholds$b1) - 0.45, max(thresholds$b4) + 0.45)

# ==================== Threshold ladders and traced interview ==================== ####
# Ladders sit right of the trajectory (x > 10 in data units), so they share the theta axis with it
ladder_x <- 10.55 + 0.5 * (seq_along(items) - 1)
ladder_half <- 0.19
x_max <- max(ladder_x) + 0.35

ladder_bands <- thresholds |>
  mutate(b0 = y_limits[1], b5 = y_limits[2]) |>
  pivot_longer(starts_with("b"), names_to = "k", values_to = "b") |>
  mutate(k = as.integer(str_remove(k, "b"))) |>
  arrange(item, k) |>
  group_by(item) |>
  mutate(ymin = b, ymax = lead(b), category = k + 1) |>
  ungroup() |>
  filter(!is.na(ymax)) |>
  mutate(x = ladder_x[match(item, items)])

ladder_labels <- tibble(item = items, x = ladder_x, label = str_remove(item, "Item "))

# Traced interview: the answers there are the categories of the posterior mean (no noise), so the
# dashed line, the outlined ladder bands and the circled answers agree
t_highlight <- wave_times[highlight_wave]
theta_highlight <- post_mean[which.min(abs(grid - t_highlight))]

trace_categories <- thresholds |>
  mutate(category = 1 + (theta_highlight > b1) + (theta_highlight > b2) + (theta_highlight > b3) + (theta_highlight > b4)) |>
  select(item, category)

answers <- answers |>
  left_join(trace_categories, by = "item", relationship = "many-to-one", suffix = c("", "_trace")) |>
  mutate(category = if_else(t == t_highlight, category_trace, category)) |>
  select(t, item, category)

trace_hits <- ladder_bands |>
  inner_join(trace_categories, by = c("item", "category"), relationship = "one-to-one")

# ==================== Panel A: latent trajectory and threshold ladders ==================== ####
p_traj <- ggplot() +
  geom_segment(aes(x = wave_times, xend = wave_times, y = y_limits[1], yend = y_limits[2]),
               colour = col_grid, linewidth = 0.7) +
  geom_line(data = filter(draws_long, type == "prior"), aes(t, theta, group = draw),
            colour = col_prior, linewidth = 1) +
  geom_ribbon(data = trajectory, aes(t, ymin = lower, ymax = upper), fill = col_band, alpha = 0.9) +
  geom_line(data = filter(draws_long, type == "posterior"), aes(t, theta, group = draw),
            colour = col_main, linewidth = 0.8, alpha = 0.6) +
  geom_line(data = trajectory, aes(t, mean), colour = col_main, linewidth = 3, lineend = "round") +
  # traced interview: vertical line, dashed line from theta(W) to the ladders (hidden behind them)
  geom_segment(aes(x = t_highlight, xend = t_highlight, y = y_limits[1], yend = y_limits[2]),
               colour = col_ink, linewidth = 1) +
  geom_segment(aes(x = t_highlight, xend = max(ladder_x) + ladder_half + 0.08,
                   y = theta_highlight, yend = theta_highlight),
               colour = col_ink, linewidth = 1, linetype = "22") +
  geom_point(aes(x = t_highlight, y = theta_highlight), shape = 21, size = 5, fill = "white",
             colour = col_ink, stroke = 1.5) +
  geom_rect(data = ladder_bands, aes(xmin = x - ladder_half, xmax = x + ladder_half, ymin = ymin, ymax = ymax,
                                     fill = factor(category)), colour = "white", linewidth = 0.8) +
  geom_rect(data = trace_hits, aes(xmin = x - ladder_half, xmax = x + ladder_half, ymin = ymin, ymax = ymax),
            fill = NA, colour = col_ink, linewidth = 1.3) +
  geom_text(data = ladder_bands, aes(x = x, y = (ymin + ymax) / 2, label = category, colour = category >= 3),
            size = base_size / 4.8, fontface = "bold") + # small enough for item 2's narrow bands
  geom_text(data = ladder_labels, aes(x = x, y = y_limits[2] + 0.2, label = label),
            colour = col_ink, size = base_size / 3.4) +
  annotate("text", x = mean(ladder_x), y = y_limits[2] + 0.65, label = "item", colour = col_ink,
           size = base_size / 3.4) +
  scale_fill_manual(values = col_cats, guide = "none") +
  scale_colour_manual(values = c(`FALSE` = col_ink, `TRUE` = "white"), guide = "none") +
  scale_x_continuous(limits = c(0, x_max), expand = c(0, 0)) +
  # oob_keep: prior draws leaving the range are clipped at the panel edge, not dropped
  scale_y_continuous(limits = c(y_limits[1], y_limits[2] + 0.85), expand = c(0, 0), oob = scales::oob_keep) +
  labs(x = NULL, y = expression(theta(t))) +
  theme_void(base_size = base_size) +
  theme(
    axis.title.y = element_text(colour = col_ink, angle = 0, vjust = 0.5, size = base_size * 1.3,
                                margin = margin(r = 8)),
    plot.margin = margin(10, 10, 0, 10)
  )

# ==================== Panel B: ordinal answers ==================== ####
answers_plot <- answers |>
  mutate(item = factor(item, levels = rev(items)))

p_answers <- ggplot(answers_plot, aes(t, item)) +
  geom_vline(xintercept = wave_times, colour = col_grid, linewidth = 0.7) +
  geom_vline(xintercept = t_highlight, colour = col_ink, linewidth = 1) +
  geom_point(aes(fill = factor(category)), shape = 21, size = 9, colour = "white", stroke = 1) +
  geom_point(data = filter(answers_plot, t == t_highlight),
             shape = 21, size = 10.5, fill = NA, colour = col_ink, stroke = 1.5) +
  geom_text(aes(label = category, colour = category >= 3), size = base_size / 3.6, fontface = "bold") +
  annotate("segment", x = 0, xend = 10.15, y = 0.4, yend = 0.4, colour = col_ink, linewidth = 1,
           arrow = arrow(length = unit(0.25, "cm"), type = "closed")) +
  scale_fill_manual(values = col_cats, guide = "none") +
  scale_colour_manual(values = c(`FALSE` = col_ink, `TRUE` = "white"), guide = "none") +
  scale_x_continuous(limits = c(0, x_max), expand = c(0, 0),
                     breaks = wave_times, labels = paste0("W", seq_along(wave_times))) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_void(base_size = base_size) +
  theme(
    axis.text.y = element_text(colour = col_ink, hjust = 1, margin = margin(r = 6)),
    axis.text.x = element_text(colour = col_ink, size = base_size * 1.05, margin = margin(t = 8)),
    plot.margin = margin(4, 10, 10, 10)
  )

# ==================== Combine and save ==================== ####
white_background <- theme(plot.background = element_rect(fill = "white", colour = NA))

p_readme <- p_traj + p_answers +
  plot_layout(ncol = 1, heights = c(3, 1.35)) &
  white_background

ggsave("man/figures/readme_figure.png", p_readme, width = 13, height = 6, dpi = 200, bg = "white")
ggsave("website/assets/gp_grm_overview.png", p_readme, width = 13, height = 6, dpi = 200, bg = "white")

# Social card: 2400x1260 px = 1.905:1, the Open Graph / Bluesky card ratio, so nothing is cropped.
# Title kept small and outer margins tight so both the ladders (digits) and the answer rows
# (circles) keep enough height.
p_social <- p_traj + p_answers +
  plot_layout(ncol = 1, heights = c(3, 1.75)) +
  plot_annotation(
    title = "GP-GRM",
    subtitle = "Gaussian Process Graded Response Model",
    theme = theme(
      plot.title = element_text(colour = col_ink, size = base_size * 1.6, face = "bold", margin = margin(b = 0)),
      plot.subtitle = element_text(colour = "#6B7480", size = base_size * 1, margin = margin(b = 0)),
      plot.margin = margin(18, 40, 12, 40)
    )
  ) &
  white_background

ggsave("website/assets/gp_grm_social.png", p_social, width = 12, height = 6.3, dpi = 200, bg = "white")

# GitHub repo social preview: 2:1 (GitHub crops other ratios), 2560x1280 px, must stay below 1 MB.
# Not settable via git or the API: upload in GitHub -> Settings -> General -> Social preview.
ggsave(".github/social_preview.png", p_social, width = 12.8, height = 6.4, dpi = 200, bg = "white")
