// Joint fit for an LR network. y[, g] is the raw count vector of one unique
// gene. Pairs supply each gene's role and connected component via the R input.
// For cell c of type t and batch h:
//   u[c,g] ~ Gamma(kappa[g], kappa[g])                 (shape, rate)
//   mu[c,g] = size_factor[c] * exp(delta[h,g])
//             * (B[g] + eta[g] * exp(a[t,g]) * u[c,g])
//   y[c,g] | u[c,g] ~ NegBinomial2(mu[c,g], phi[g])
// The likelihood integrates u separately for each observed cell/gene count.
// For pair (ligand m, receptor n), Theta[i,j] = exp(a[i,m] + a[j,n]).
// The same fitted gene effects are used in every pair containing that gene.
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

  // A slice contains consecutive cell counts for one gene. The quadrature
  // weights and cell-type expression have already been computed for that gene.
  real cell_log_likelihood(array[] int counts, int start, int end,
                           data vector log_size_factor, data array[] int type_id,
                           data array[] int batch_id, vector batch_effect,
                           vector log_rule_weight, matrix log_expression, real phi) {
    real lp = 0;
    for (c in start:end) {
      int y_cell = counts[c - start + 1];
      real log_depth = log_size_factor[c] + batch_effect[batch_id[c]];
      vector[num_elements(log_rule_weight)] log_terms;
      for (j in 1:num_elements(log_rule_weight)) {
        log_terms[j] = log_rule_weight[j]
                       + neg_binomial_2_log_lpmf(y_cell |
                           log_depth + log_expression[type_id[c], j], phi);
      }
      lp += log_sum_exp(log_terms);
    }
    return lp;
  }
}

data {
  int<lower=1> N;
  int<lower=1> G;
  int<lower=1> K;
  int<lower=1> H;
  int<lower=1> C;
  array[N, G] int<lower=0> y;
  vector<lower=0>[N] size_factor;
  array[N] int<lower=1, upper=K> type_id;
  array[N] int<lower=1, upper=H> batch_id;
  array[G] int<lower=1, upper=C> component;
  array[G] int<lower=1, upper=2> role;
  matrix[K, K - 1] T_L;
  matrix[K, K - 1] T_R;
  int<lower=1> Q;
  int<lower=1> grainsize;
  vector<lower=0, upper=1>[Q] nodes;
  vector<lower=0>[Q] weights;
  vector[G] log_B_loc;
  vector<lower=0>[G] log_B_sd;
  vector[G] log_eta_loc;
  vector<lower=0>[G] log_eta_sd;
  vector[G] log_phi_loc;
  vector<lower=0>[G] log_phi_sd;
  vector<lower=0>[G] delta_sd;
  real mu_nu_loc;
  real<lower=0> mu_nu_sd;
  real<lower=0> s_omega_sd;
  real<lower=0> s_tau_sd;
  real<lower=0> nu_sd;
}

transformed data {
  vector[N] log_size_factor = log(size_factor);
  vector[Q] log_weights = log(weights);
  array[G, N] int counts_by_gene;
  for (g in 1:G) counts_by_gene[g] = y[, g];
  if (min(size_factor) <= 0) reject("size_factor must be positive");
  if (min(nodes) <= 0 || max(nodes) >= 1 || min(weights) <= 0
      || abs(sum(weights) - 1) > 1e-8)
    reject("Supply positive Gauss-Legendre weights and interior nodes on (0, 1)");
  if (mu_nu_sd <= 0 || s_omega_sd <= 0 || s_tau_sd <= 0)
    reject("Global normal prior scales must be strictly positive");
  if (min(log_B_sd) <= 0 || min(log_eta_sd) <= 0 || min(log_phi_sd) <= 0
      || min(delta_sd) <= 0) reject("Prior scales must be strictly positive");
}

parameters {
  // Shared across all genes.
  real mu_nu;
  real<lower=0> s_omega;
  real<lower=0> s_tau;
  // One standardized heterogeneity scale per connected component.
  vector<lower=0>[C] omega_std;
  // Gene-level parameters. xi defines K-1 independent cell-type contrasts.
  vector<lower=0>[G] tau_std;
  vector[G] rho_std;
  matrix[K - 1, G] xi;
  vector[G] log_B;
  vector[G] log_eta;
  vector[G] log_phi;
  matrix[H - 1, G] delta_free;
}

transformed parameters {
  vector[C] omega = s_omega * omega_std;
  vector[G] tau = s_tau * tau_std;
  vector[G] rho;
  matrix[K, G] a;
  matrix[H, G] delta;
  for (g in 1:G) {
    // Integrating nu_g analytically gives SD sqrt(nu_sd^2 + omega^2).
    rho[g] = mu_nu + hypot(nu_sd, omega[component[g]]) * rho_std[g];
    if (K == 1) a[1, g] = 0;
    else if (role[g] == 1) a[, g] = tau[g] * (T_L * xi[, g]);
    else a[, g] = tau[g] * (T_R * xi[, g]);
    delta[1, g] = 0;
    if (H > 1) delta[2:H, g] = delta_free[, g];
  }
}

model {
  mu_nu ~ normal(mu_nu_loc, mu_nu_sd);
  s_omega ~ normal(0, s_omega_sd);
  s_tau ~ normal(0, s_tau_sd);
  omega_std ~ std_normal();
  tau_std ~ std_normal();
  rho_std ~ std_normal();
  to_vector(xi) ~ std_normal();
  log_B ~ normal(log_B_loc, log_B_sd);
  log_eta ~ normal(log_eta_loc, log_eta_sd);
  log_phi ~ normal(log_phi_loc, log_phi_sd);

  // Each unique gene contributes its counts once, including every zero.
  for (g in 1:G) {
    real log_k = -2 * rho[g];
    if (H > 1) delta_free[, g] ~ normal(0, delta_sd[g]);
    if (abs(log_k) > 700 || abs(log_phi[g]) > 700) {
      target += negative_infinity();
    } else {
      real phi = exp(log_phi[g]);
      matrix[3 * Q, 2] rule = state_rule(log_k, nodes, log_weights);
      matrix[K, 3 * Q] log_expression;
      for (t in 1:K) {
        real log_signal = log_eta[g] + a[t, g];
        for (j in 1:(3 * Q)) {
          log_expression[t, j] = log_sum_exp(log_B[g], log_signal + rule[j, 1]);
        }
      }
      target += reduce_sum(cell_log_likelihood, counts_by_gene[g], grainsize,
                           log_size_factor, type_id, batch_id, delta[, g],
                           rule[, 2], log_expression, phi);
    }
  }
}
