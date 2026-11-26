# ==================== example_panel.R ==================== ####
# Builds the example data set `example_panel` (data/example_panel.rda): a simulated panel of
# 60 respondents answering 4 five-point items in 8 waves at irregular dates between 2018 and
# 2024, with about 20% skipped waves. Simulated from the GP-GRM priors (simulate_gp_grm()).
# Run: Rscript data-raw/example_panel.R   (from the repo root, with the package loaded via
#      devtools::load_all() or installed)

library(dplyr)
devtools::load_all(quiet = TRUE)

# Wave dates: irregular intervals, one fieldwork date per wave
wave_dates <- as.Date(c(
  "2018-03-15", "2018-11-02", "2019-06-20", "2020-05-08",
  "2021-02-11", "2022-04-27", "2023-01-19", "2024-03-07"
))
wave_years <- as.numeric(wave_dates - wave_dates[1]) / 365.25

sim <- simulate_gp_grm(
  n_persons = 60,
  n_items = 4,
  n_categories = 5,
  times = wave_years,
  p_skip = 0.2,
  seed = 2026
)

example_panel <- sim$data |>
  mutate(
    wave = match(time, wave_years),
    date = wave_dates[wave],
    person = sprintf("R%03d", person),
    item = paste0("item_", item)
  ) |>
  select(person, item, wave, date, response) |>
  arrange(person, wave, item)

usethis::use_data(example_panel, overwrite = TRUE)
