// Joint fit for one LR group. Each distinct gene supplies one count vector.
// For cell c of type t in batch h:
//   Z[c,g] ~ Gamma(kappa, kappa / lambda[t,g])      (shape, rate)
//   log mu[c,g] = log size_factor[c] + delta[h,g] + alpha[g] + log Z[c,g]
//   y[c,g] | Z[c,g] ~ NegBinomial2(mu[c,g], phi[g])
// The change of variables Z = lambda * u gives u ~ Gamma(kappa, kappa).
// The Jacobian cancels the scale in the Gamma density. Use one rule for u
// and shift the log nodes by log_lambda exactly once. R recovers both u and Z.
functions {
  // Density of log u under u ~ Gamma(k,k), evaluated relative to its mode.
  real log_state_density(real x, real k, real log_k, real log_peak) {
    if (abs(x) < 1e-4) {
      real remainder = 0.5 + x * (1.0 / 6 + x * (1.0 / 24 + x / 120));
      return log_peak - (k * x) * x * remainder;
    }
    if (x > 50) {
      if (log_k + x > 700) return negative_infinity();
      return log_peak + k * x + k - exp(log_k + x);
    }
    return log_peak + k * (x - expm1(x));
  }

  // Positive Gauss-Legendre rule on (0,1), mapped to both tails and the centre.
  // Columns contain log u and its log quadrature weight including the Gamma density.
  matrix state_rule(real log_k, vector nodes, vector log_weights) {
    int Q = num_elements(nodes);
    matrix[3 * Q, 2] rule;
    real k = exp(log_k);
    real inv_k = exp(-log_k);
    real inv_sqrt_k = exp(-0.5 * log_k);
    real v = inv_sqrt(1 + k);
    real left_width = 8 * v;
    // The transformed left tail vanishes at least cubically at t=0.
    real left_scale = 4 * inv_k + inv_sqrt_k;
    real right_end = log1p(8 * inv_sqrt_k + 8 * inv_k);
    real width = left_width + right_end;
    real log_peak;
    if (log_k > log(1e4)) {
      log_peak = 0.5 * (log_k - log(2 * pi())) - inv_k / 12
                 + (inv_k * inv_k * inv_k) / 360;
    } else {
      log_peak = k * log_k - lgamma(k) - k;
    }
    for (q in 1:Q) {
      real log_t = log(nodes[q]);
      rule[q, 1] = -left_width + left_scale * log_t;
      rule[Q + q, 1] = -left_width + width * nodes[q];
      rule[2 * Q + q, 1] = right_end - v * log_t;
      rule[q, 2] = log_weights[q] + log(left_scale) - log_t;
      rule[Q + q, 2] = log_weights[q] + log(width);
      rule[2 * Q + q, 2] = log_weights[q] + log(v) - log_t;
    }
    for (j in 1:(3 * Q)) {
      rule[j, 2] += log_state_density(rule[j, 1], k, log_k, log_peak);
    }
    return rule;
  }

  // Integrate the NB2 likelihood over the type-specific Gamma prior on Z.
  real cell_log_likelihood(array[] int counts, int start, int end,
                           data vector log_size_factor, data array[] int type_id,
                           data array[] int batch_id, vector batch_effect,
                           data vector log_rule_weight, data vector log_u,
                           vector log_mean_z, real alpha, real log_phi) {
    real lp = 0;
    real phi = exp(log_phi);
    real intercept = alpha - log_phi;
    for (c in start:end) {
      int y_cell = counts[c - start + 1];
      real log_odds_at_mean = log_size_factor[c] + batch_effect[batch_id[c]]
                              + intercept + log_mean_z[type_id[c]];
      vector[num_elements(log_rule_weight)] x = log_odds_at_mean + log_u;
      // NB2 in log odds. Its combinatorial term is constant across all nodes.
      vector[num_elements(log_rule_weight)] terms = log_rule_weight - phi * log1p_exp(x);
      if (y_cell > 0) {
        lp -= lbeta(phi, y_cell) + log(y_cell);
        terms -= y_cell * log1p_exp(-x);
      }
      lp += log_sum_exp(terms);
    }
    return lp;
  }
}

data {
  int<lower=1> N;
  int<lower=1> G;
  int<lower=1> K;
  int<lower=1> H;
  array[N, G] int<lower=0> y;
  vector<lower=0>[N] size_factor;
  array[N] int<lower=1, upper=K> type_id;
  matrix[K, K - 1] type_basis;
  array[N] int<lower=1, upper=H> batch_id;
  int<lower=1> Q;
  int<lower=1> grainsize;
  vector<lower=0, upper=1>[Q] nodes;
  vector<lower=0>[Q] weights;
  vector[G] alpha_loc;
  vector<lower=0>[G] alpha_sd;
  real<lower=0> kappa;
  real mu_phi_loc;
  real<lower=0> mu_phi_sd;
  real<lower=0> log_phi_sd;
  real<lower=0> mu_delta_sd;
  real<lower=0> delta_sd;
  real<lower=0> s_tau_sd;
}

transformed data {
  vector[N] log_size_factor = log(size_factor);
  matrix[3 * Q, 2] rule;
  array[G, N] int counts_by_gene;
  for (g in 1:G) counts_by_gene[g] = y[, g];
  if (min(size_factor) <= 0) reject("size_factor must be positive");
  if (min(nodes) <= 0 || max(nodes) >= 1 || min(weights) <= 0
      || abs(sum(weights) - 1) > 1e-8)
    reject("Supply positive Gauss-Legendre weights and interior nodes on (0, 1)");
  if (kappa <= 0 || is_inf(kappa) || is_inf(8 / kappa)) reject("Invalid fixed kappa");
  rule = state_rule(log(kappa), nodes, log(weights));
  if (min(alpha_sd) <= 0 || mu_phi_sd <= 0 || log_phi_sd <= 0 || s_tau_sd <= 0
      || mu_delta_sd <= 0 || delta_sd <= 0)
    reject("Prior scales must be strictly positive");
}

parameters {
  real<lower=0> s_tau;
  vector<lower=0>[G] tau_std;
  matrix[K - 1, G] xi;
  vector[G] alpha;
  // Distinct genes share a prior mean but retain their own NB2 precision.
  real mu_phi;
  vector[G] log_phi;
  // One shared mean per non-reference batch. Gene deviations apply to all types.
  vector[H - 1] mu_delta;
  matrix[H - 1, G] z_delta;
}

transformed parameters {
  // Non-centred HalfNormal(s_tau) scales. The orthonormal columns of T
  // sum to zero, so each gene's lambda has geometric mean one across types.
  vector[G] tau = s_tau * tau_std;
  matrix[K, G] log_lambda = rep_matrix(0.0, K, G);
  matrix[H, G] delta = rep_matrix(0.0, H, G);
  if (K > 1) log_lambda = diag_post_multiply(type_basis * xi, tau);
  // Batch 1 is the reference. Row b of the non-centred terms maps to batch b + 1.
  if (H > 1) {
    delta[2:H, ] = rep_matrix(mu_delta, G) + delta_sd * z_delta;
  }
}

model {
  s_tau ~ normal(0, s_tau_sd);
  tau_std ~ std_normal();
  to_vector(xi) ~ std_normal();
  alpha ~ normal(alpha_loc, alpha_sd);
  mu_phi ~ normal(mu_phi_loc, mu_phi_sd);
  log_phi ~ normal(mu_phi, log_phi_sd);
  if (H > 1) {
    mu_delta ~ normal(0, mu_delta_sd);
    to_vector(z_delta) ~ std_normal();
  }

  // Each unique gene contributes its counts once, including every zero.
  for (g in 1:G) {
    if (abs(log_phi[g]) > 700) {
      target += negative_infinity();
    } else {
      target += reduce_sum(cell_log_likelihood, counts_by_gene[g], grainsize,
                           log_size_factor, type_id, batch_id, delta[, g],
                           rule[, 2], rule[, 1], log_lambda[, g], alpha[g], log_phi[g]);
    }
  }
}
