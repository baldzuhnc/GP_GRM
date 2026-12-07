# gpgrm: Gaussian Process Graded Response Model in R

<!-- badges: start -->
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![Website](https://img.shields.io/badge/website-GP--GRM-E8702A.svg)](https://baldzuhnc.github.io/GP_GRM/)
<!-- badges: end -->

**gpgrm** fits the **Gaussian Process – Graded Response Model (GP-GRM)**, a Bayesian
longitudinal item response theory (IRT) model for ordinal survey items that are measured
repeatedly over time. Every respondent gets a latent trajectory θᵢ(t) in **continuous time**,
modelled as a Gaussian process, and every item gets its **own discrimination and its own
response thresholds** (graded response model). The result is a person-specific trajectory
with full posterior uncertainty that can be evaluated at any date: between waves, in waves a
person skipped, and at irregularly spaced waves.

![The GP-GRM: a latent attitude θ(t) evolves in continuous time as a Gaussian process (orange: posterior mean, draws and 90% band, wide between interviews; grey: prior draws). Each item has its own thresholds on the same latent scale (right); at interview W6, θ(t) falls into the circled answer categories of the four items (bottom).](man/figures/readme_figure.png)

Website with interactive explanations, simulation results and a tutorial:
**<https://baldzuhnc.github.io/GP_GRM/>**

## When to use it

- You have **panel or longitudinal survey data** with several **ordinal items** (Likert-type
  scales) measuring one latent attitude or trait, answered at **two or more waves**.
- Waves are **irregularly spaced**, or respondents **skip waves**, and you want
  trajectories rather than wave-by-wave scores.
- Items use their **response categories differently** (different locations, spreads or
  spacing of thresholds). If all items share one category structure, the shared-threshold
  GP-RSM (shipped as a Stan file, see below) is the simpler alternative.
- You want to **link** attitudes to events or data observed between waves (e.g. digital
  trace data), or compute **group trajectories after estimation** with person-level
  uncertainty.

## Installation

```r
# 1. stanli, the Stan interpreter used for fitting (no C++ compiler needed)
install.packages("stanli", repos = "https://seantalts.r-universe.dev")
stanli::stanli_install() # downloads the stanli runtime once per machine

# 2. gpgrm
# install.packages("remotes")
remotes::install_github("baldzuhnc/GP_GRM")
```

Fitting uses [**stanli**](https://github.com/seantalts/stanli) instead of cmdstanr. For the
GP-GRM, stanli promises efficiency gains of up to 2.5× over cmdstanr: in our benchmarks
(100–1,000 respondents, 12 waves, the same Stan model) it sampled 2.0–2.5× faster in wall
time, with the same step sizes and the same posterior.

## Quick start

```r
library(gpgrm)

# Long data: one row per person x item x wave
prepared <- gpgrm_data(example_panel, person = "person", item = "item",
                       time = "date", response = "response")

fit <- fit_gp_grm(prepared)          # 4 chains x (1000 + 1000), ~1-2 min for this example
check_fit(fit)                       # R-hat, ESS, divergences

item_parameters(fit)                 # discriminations alpha_j, thresholds tau_jc
latent_scores(fit)                   # theta_i(t) at every wave, incl. skipped waves
length_scales(fit)                   # how fast each person's trait can change

trajectories <- interpolate_trajectories(fit, persons = c("R001", "R002", "R003"))
plot_trajectories(trajectories, scores = latent_scores(fit))
```

The full walkthrough with output is in the vignette (`vignette("gpgrm")`) and on the
[Get started](https://baldzuhnc.github.io/GP_GRM/get-started.html) page.

## Your data

| Column | Content |
|---|---|
| person | respondent identifier (any type) |
| item | item identifier (any type) |
| time | date of the wave (`Date` / `POSIXct`) or a number in **years** since the first wave |
| response | ordinal response coded 1, …, C (`NA` or missing row = not answered) |

All respondents share one set of measurement occasions: every distinct time value is an
occasion, and θᵢ(t) is estimated for every person at every occasion. Use one date per wave
(e.g. the median interview date), not individual interview dates. Items must share the
number of categories C; reverse-code items so that higher categories mean more of the trait.

## Functions

| Function | Purpose |
|---|---|
| `gpgrm_data()` | long data frame → model data (checks, indices, date handling) |
| `fit_gp_grm()` | fit the GP-GRM with stanli |
| `check_fit()` | convergence summary per parameter group |
| `item_parameters()` | discriminations and item-specific thresholds |
| `latent_scores()` | θᵢ(t) at the measurement occasions |
| `length_scales()` | person-specific length scales ℓᵢ |
| `interpolate_trajectories()` | θᵢ(t) on any time grid or at any dates, with uncertainty |
| `plot_trajectories()` | one panel per person (ggplot2) |
| `simulate_gp_grm()` | simulate panels with known truth (planning, recovery checks) |
| `gpgrm_draws()` | all posterior draws (`posterior::draws_array`) |
| `gpgrm_stan_file()` | path to the Stan code of the GP-GRM and the GP-RSM |

## The model

For person *i*, item *j*, category *c* and time *t*:

- **Measurement (graded response model):**
  P(Yᵢⱼₜ ≤ c) = logit⁻¹(τⱼ꜀ − αⱼ θᵢ(t)), with item-specific ordered thresholds τⱼ₁ < … < τⱼ,C−1
  and discriminations αⱼ > 0, ∏ αⱼ = 1.
- **Latent dynamics (Gaussian process):** θᵢ(t) ~ GP(0, k), with squared-exponential kernel
  k(t, t′) = exp(−(t − t′)² / (2ℓᵢ²)) and a person-specific length scale ℓᵢ.
- **Priors:** τⱼ꜀ ~ N(0, 4²); log αⱼ ~ N(0, 0.5²) (centred); ℓᵢ ~ InvGamma(3, 8) truncated to
  [0.5, 12] years.
- **Identification:** location and scale of θ through the GP prior (mean 0, variance 1)
  and ∏ αⱼ = 1.

The Stan code is in [`inst/stan/gp_grm.stan`](inst/stan/gp_grm.stan). The shared-threshold
alternative **GP-RSM** (one set of thresholds τ꜀ for all items plus item locations δⱼ) is in
[`inst/stan/gp_rsm.stan`](inst/stan/gp_rsm.stan); it takes the same data:

```r
model_rsm <- stanli::stanli_model(file = gpgrm_stan_file("gp_rsm"), data = prepared$stan_data)
fit_rsm <- stanli::sample_model(model_rsm, chains = 4, parallel_chains = 4, delta = 0.95)
```

## Practical notes

- **Run time** grows with persons × waves. The example (60 persons, 8 waves) takes about a
  minute; a few thousand respondents with 12 waves take hours, so test on a subset first.
- **Time unit:** the length-scale prior assumes years. Rescale other units to years.
- **Convergence:** R-hat < 1.01 and large ESS for everything you report. The length scales
  ℓᵢ are weakly identified with few waves; their posteriors stay close to the prior.
- **Model comparison:** `fit_gp_grm(..., log_lik = TRUE)` stores the pointwise
  log-likelihood (e.g. for `loo`) and posterior predictive draws `y_rep`.

## Citation

If you use gpgrm, please cite the paper:

> Baldzuhn, C., Mangold, F., & Klein, N. (2026). *The Gaussian Process–Graded Response Model
> for continuous estimation of attitudinal dynamics with item-specific thresholds*. arXiv preprint
> [arXiv:2611.36232](https://arxiv.org/abs/2611.36232).

`citation("gpgrm")` gives the BibTeX entry; see also [`CITATION.cff`](CITATION.cff).

## License

Code and Stan models: [MIT](LICENSE.md). Figures and website text:
[CC BY 4.0](LICENSE-CC-BY.md).
