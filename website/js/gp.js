// ==================== Model maths for the browser widgets ==================== //
// Graded response model, exponentiated-quadratic GP prior and GP conditioning,
// written to match Section 2 of the paper (models/gp_grm.stan).

// ==================== Helpers ==================== //

export const logistic = (x) => 1 / (1 + Math.exp(-x));

export const range = (from, to, step) => {
  const n = Math.round((to - from) / step);
  return Array.from({length: n + 1}, (_, k) => +(from + k * step).toFixed(10));
};

// Seeded uniform RNG (mulberry32) + standard normal draws (Box-Muller)
export function rng(seed) {
  let a = seed >>> 0;
  const unif = () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  const normal = () => {
    const u = Math.max(unif(), 1e-12);
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * unif());
  };
  return {unif, normal};
}

// ==================== Graded response model ==================== //

// Category probabilities P(Y = c | theta) for one item, thresholds b on the latent scale.
// tau_c = alpha * b_c, so P(Y <= c) = F(tau_c - alpha * theta) = F(alpha * (b_c - theta)).
export function grmProbs(theta, alpha, b) {
  const cum = [0, ...b.map((bc) => logistic(alpha * (bc - theta))), 1];
  return b.concat([null]).map((_, c) => cum[c + 1] - cum[c]);
}

// Threshold positions b_{j,c} = shift + configuration_c / alpha  (paper: b = delta + tau / alpha)
export const thresholdPositions = (shift, alpha, config) => config.map((s) => shift + s / alpha);

// ==================== Gaussian process ==================== //

export const kernel = (t1, t2, ell) => Math.exp(-((t1 - t2) ** 2) / (2 * ell * ell));

export function covMatrix(ts1, ts2, ell) {
  return ts1.map((a) => ts2.map((b) => kernel(a, b, ell)));
}

// Lower Cholesky factor of a symmetric positive-definite matrix
export function cholesky(A) {
  const n = A.length;
  const L = Array.from({length: n}, () => new Array(n).fill(0));
  for (let i = 0; i < n; i++) {
    for (let j = 0; j <= i; j++) {
      let s = A[i][j];
      for (let k = 0; k < j; k++) s -= L[i][k] * L[j][k];
      L[i][j] = i === j ? Math.sqrt(Math.max(s, 1e-12)) : s / L[j][j];
    }
  }
  return L;
}

// Solve L x = b (forward) and L^T x = b (backward)
function forwardSolve(L, b) {
  const x = new Array(b.length).fill(0);
  for (let i = 0; i < b.length; i++) {
    let s = b[i];
    for (let k = 0; k < i; k++) s -= L[i][k] * x[k];
    x[i] = s / L[i][i];
  }
  return x;
}

function backSolve(L, b) {
  const n = b.length;
  const x = new Array(n).fill(0);
  for (let i = n - 1; i >= 0; i--) {
    let s = b[i];
    for (let k = i + 1; k < n; k++) s -= L[k][i] * x[k];
    x[i] = s / L[i][i];
  }
  return x;
}

// Prior draws theta = L z (non-centred, as in the Stan model) on a time grid
export function gpPriorDraws(grid, ell, nDraws, seed, jitter = 1e-6) {
  const K = covMatrix(grid, grid, ell).map((row, i) => row.map((v, j) => (i === j ? v + jitter : v)));
  const L = cholesky(K);
  const r = rng(seed);
  return Array.from({length: nDraws}, () => {
    const z = grid.map(() => r.normal());
    return L.map((row) => row.reduce((s, l, k) => s + l * z[k], 0));
  });
}

// GP posterior mean and sd on a grid, given noisy observations y at times tObs
export function gpPosterior(tObs, y, grid, ell, noiseSd) {
  if (tObs.length === 0) return grid.map((t) => ({t, mean: 0, sd: 1}));
  const K = covMatrix(tObs, tObs, ell).map((row, i) =>
    row.map((v, j) => (i === j ? v + noiseSd * noiseSd : v))
  );
  const L = cholesky(K);
  const alphaVec = backSolve(L, forwardSolve(L, y));
  return grid.map((t) => {
    const kStar = tObs.map((s) => kernel(t, s, ell));
    const mean = kStar.reduce((s, k, i) => s + k * alphaVec[i], 0);
    const v = forwardSolve(L, kStar);
    const variance = 1 - v.reduce((s, x) => s + x * x, 0);
    return {t, mean, sd: Math.sqrt(Math.max(variance, 0))};
  });
}

// ==================== Length-scale prior ==================== //

// Inverse-gamma IG(a, b) density, truncated to [lo, hi] (normalised numerically)
export function invGammaTruncated(a, b, lo, hi, step = 0.02) {
  const lgamma = (z) => {
    // Lanczos approximation
    const g = 7;
    const c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
      -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6,
      1.5056327351493116e-7];
    z -= 1;
    let x = c[0];
    for (let i = 1; i < g + 2; i++) x += c[i] / (z + i);
    const t = z + g + 0.5;
    return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
  };
  const dens = (x) => Math.exp(a * Math.log(b) - lgamma(a) - (a + 1) * Math.log(x) - b / x);
  const xs = range(lo, hi, step);
  const raw = xs.map(dens);
  const area = raw.reduce((s, d) => s + d * step, 0);
  return xs.map((x, i) => ({ell: x, density: raw[i] / area}));
}
