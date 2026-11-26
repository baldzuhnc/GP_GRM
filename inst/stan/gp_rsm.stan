// GP-RSM: shared thresholds + item locations
// Identification: prod(alpha) = 1 (scale), sum(delta) = 0; location via the GP prior
// (mean 0) on theta. Kept parallel to gp_grm.stan (same priors, same GP part) for parameter
// comparability.

data {
  // Number of response categories
  int<lower=2> C;
  // Total number of observed responses
  int<lower=1> N;
  // Number of items
  int<lower=1> J;
  // Number of measurement occasions
  int<lower=1> T;
  // Number of respondents
  int<lower=1> I;
  // Respondent index i of each response
  array[N] int<lower=1, upper=I> person;
  // Item index j of each response
  array[N] int<lower=1, upper=J> item;
  // Occasion index t of each response
  array[N] int<lower=1, upper=T> occasion;
  // Time points t_1, ..., t_T
  array[T] real time_points;
  // Observed responses
  array[N] int<lower=1, upper=C> y;
  // 1 = fill log_lik and y_rep (0 while sampling,
  // 1 in generate_quantities on a subset of draws)
  int<lower=0, upper=1> compute_gq;
}

transformed data {
  // Small jitter added to the main diagonal of the kernel for numerical stability
  real eps = 1e-5;

  // Hard bounds on the length scale: min / max time difference between waves
  real ell_min = 0.5;
  real ell_max = 12;
}

parameters {
  // --- Item parameters ---
  // Raw log-discriminations before centering
  vector[J] alpha_tilde;
  // Raw item locations before centering
  vector[J] delta_tilde;
  // Thresholds shared by all items
  ordered[C - 1] tau;

  // --- GP parameters ---
  // Standard-normal variables (non-centered GP)
  matrix[I, T] z;
  // Length scale per respondent
  vector<lower=ell_min, upper=ell_max>[I] ell;
}

transformed parameters {
  // Centered discriminations: product of alpha = 1 (sum of log-discriminations = 0)
  vector<lower=0>[J] alpha = exp(alpha_tilde - mean(alpha_tilde));

  // Centered item locations: sum of delta = 0
  vector[J] delta = delta_tilde - mean(delta_tilde);

  // Latent trajectories: rows = respondents (I), columns = occasions (T)
  matrix[I, T] theta;

  for (i in 1:I) {
    // Exponentiated quadratic kernel with unit marginal variance
    matrix[T, T] K = add_diag(gp_exp_quad_cov(time_points, 1, ell[i]), eps);

    // Cholesky decomposition for the non-centered parameterization: L * z ~ N(0, K)
    matrix[T, T] L = cholesky_decompose(K);
    theta[i] = (L * z[i]')';
  }
}

model {
  // --- Item priors ---
  // Thresholds: Fox (2010)
  tau ~ normal(0, 4);
  // Item locations: McBride & Wang (2026); centered to sum zero in transformed parameters
  delta_tilde ~ std_normal();
  // Discriminations: McBride & Wang (2026); = lognormal(0, 0.5) on exp(alpha_tilde)
  alpha_tilde ~ normal(0, 0.5);

  // --- GP priors ---
  // Length scale: Betancourt (2020)
  // Truncated to [0.5, 12] by the bounds (constant normalization, no T[] needed)
  // -> p(ell<1) ~ 0.014, p(ell<2) ~ 0.25, median ~ 2.9
  ell ~ inv_gamma(3, 8);

  // Non-centered GP parameterization
  to_vector(z) ~ std_normal();

  // --- Likelihood ---
  for (n in 1:N) {
    real eta = alpha[item[n]] * (theta[person[n], occasion[n]] - delta[item[n]]);
    y[n] ~ ordered_logistic(eta, tau);
  }
}

generated quantities {
  // Size zero unless compute_gq = 1 (keeps the sampling output small)
  // Pointwise log-likelihood
  vector[compute_gq ? N : 0] log_lik;
  // Posterior predictive draws
  array[compute_gq ? I : 0, J, T] int<lower=1, upper=C> y_rep;

  if (compute_gq) {
    // Pointwise log-likelihood
    for (n in 1:N) {
      real eta = alpha[item[n]] * (theta[person[n], occasion[n]] - delta[item[n]]);
      log_lik[n] = ordered_logistic_lpmf(y[n] | eta, tau);
    }

    // Posterior predictive simulation
    for (i in 1:I) {
      for (j in 1:J) {
        for (t in 1:T) {
          real eta = alpha[j] * (theta[i, t] - delta[j]);
          y_rep[i, j, t] = ordered_logistic_rng(eta, tau);
        }
      }
    }
  }
}
