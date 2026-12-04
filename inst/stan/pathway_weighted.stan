// One-pathway generalized Bayes model with gene-weighted NB2 log likelihood.
// PageRank affects evidence only, never the loading-prior variances.
// NB2 uses Var(y) = mu + mu^2 / phi.
data {
  int<lower=2> C;
  int<lower=2> G;
  int<lower=1> B;
  array[G, C] int<lower=0> y;
  array[C] int<lower=1, upper=B> batch_id;
  vector[C] log_size_factor;
  vector[G] alpha_prior_mean;
  real<lower=0> alpha_prior_sd;
  real<lower=0> beta_scale_prior;
  real<lower=0> batch_prior_sd;
  real log_phi_prior_mean;
  real<lower=0> log_phi_prior_sd;
  int<lower=1, upper=G> anchor_gene;
  // R supplies mean-one weights: (1 - lambda) + lambda * G * r[g].
  vector<lower=0>[G] gene_weights;
  real<lower=0> evidence_temperature;
}
transformed data {
  if (alpha_prior_sd <= 0 || beta_scale_prior <= 0
      || batch_prior_sd <= 0 || log_phi_prior_sd <= 0) {
    reject("All prior standard deviations must be strictly positive.");
  }
  if (sum(gene_weights) <= 0) {
    reject("At least one gene weight must be strictly positive.");
  }
  if (evidence_temperature <= 0) {
    reject("evidence_temperature must be strictly positive.");
  }
}
parameters {
  // This fixed reference distribution sets the activity's location and scale.
  vector[C] u;
  vector[G] alpha;
  real<lower=0> beta_scale;
  // A positive anchor fixes the orientation; other loadings remain signed.
  real<lower=0> beta_anchor_raw;
  vector[G - 1] beta_free_raw;
  matrix[B - 1, G] batch_free;
  vector[G] log_phi;
}
transformed parameters {
  vector[G] beta;
  vector<lower=0>[G] phi;
  matrix[B, G] batch;

  {
    int next_free = 1;
    for (g in 1:G) {
      if (g == anchor_gene) {
        beta[g] = beta_scale * beta_anchor_raw;
      } else {
        beta[g] = beta_scale * beta_free_raw[next_free];
        next_free += 1;
      }
    }
  }
  phi = exp(log_phi);
  // Batch 1 is the reference, including when there is only one batch.
  batch = rep_matrix(0, B, G);
  if (B > 1) {
    for (b in 2:B) {
      batch[b] = batch_free[b - 1];
    }
  }
}
model {
  // Priors are counted once and are identical to the unweighted model.
  u ~ std_normal();
  alpha ~ normal(alpha_prior_mean, alpha_prior_sd);
  beta_scale ~ normal(0, beta_scale_prior);
  beta_anchor_raw ~ std_normal();
  beta_free_raw ~ std_normal();
  to_vector(batch_free) ~ normal(0, batch_prior_sd);
  log_phi ~ normal(log_phi_prior_mean, log_phi_prior_sd);

  for (g in 1:G) {
    // Skipping zero weights also avoids the indeterminate product 0 * -Inf.
    if (gene_weights[g] > 0) {
      vector[C] log_mu = log_size_factor + rep_vector(alpha[g], C)
                         + beta[g] * u;
      for (c in 1:C) {
        log_mu[c] += batch[batch_id[c], g];
      }
      target += evidence_temperature * gene_weights[g]
                * neg_binomial_2_log_lpmf(y[g] | log_mu, phi[g]);
    }
  }
}
generated quantities {
  vector[C] Z = exp(u);
  // In-sample working likelihood, not a leave-one-cell-out validation score.
  vector[C] working_log_lik = rep_vector(0, C);
  // The corresponding contribution to the generalized update, excluding priors.
  vector[C] weighted_log_lik = rep_vector(0, C);
  for (g in 1:G) {
    for (c in 1:C) {
      real log_mu = log_size_factor[c] + alpha[g]
                    + batch[batch_id[c], g] + beta[g] * u[c];
      real gene_log_lik = neg_binomial_2_log_lpmf(y[g, c] | log_mu, phi[g]);
      working_log_lik[c] += gene_log_lik;
      if (gene_weights[g] > 0) {
        weighted_log_lik[c] += evidence_temperature * gene_weights[g] * gene_log_lik;
      }
    }
  }
}
