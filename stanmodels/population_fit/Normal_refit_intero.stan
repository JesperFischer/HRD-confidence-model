// Single-condition version of Normal_refit.stan (hierarchical-interoception repo, Courtin, Fischer Ehmsen et al., Behav
// Res Methods 2026), without the correlation of c and sigma_log: the subject parameters are independent and set up as in
// disc_conf_linear.stan (c centred, sigma_log and lapse_logit non-centred)
data {
  int<lower=1> T;                          // n trials
  int<lower=1> S;                          // n participants
  array[T] int<lower=1, upper=S> S_id;
  vector[T] X;                             // ΔBPM
  array[T] int<lower=0, upper=1> Y;        // 1 = "More"

  // priors, one row each for c, sigma_log, lapse_logit (rows 1-3 of disc_conf_linear.stan's prior_subject); columns:
  // population mean ~ N(col 1, col 2), population SD ~ N+(col 3, col 4)
  matrix[3, 4] prior_subject;
}

transformed data {
  int P = 3;                               // subject parameters
}

parameters {
  vector[P] gm;                            // population means: c, sigma_log, lapse_logit
  vector<lower=0>[P] tau_u;                // between-participant SDs
  // subject level, independent: the bias centred, the other P - 1 non-centred (standard normal)
  vector[S] c;
  matrix[P - 1, S] z_expo;
}

transformed parameters {
  matrix[S, P] param = append_col(c, rep_matrix(gm[2:P]', S) + (diag_pre_multiply(tau_u[2:P], z_expo))');

  vector[S] sigma = exp(param[, 2]);       // sensory noise of one stimulus
  vector[S] lapse = inv_logit(param[, 3]);
}

model {
  gm ~ normal(prior_subject[, 1], prior_subject[, 2]);
  tau_u ~ normal(prior_subject[, 3], prior_subject[, 4]);

  c ~ normal(gm[1], tau_u[1]);
  to_vector(z_expo) ~ std_normal();

  // Phi(z) = 0.5 + 0.5 erf(z / sqrt(2)), z = (x - c) / (sqrt(2) sigma)
  Y ~ bernoulli(0.5 * lapse[S_id] + (1 - lapse[S_id]) .* (0.5 + 0.5 * erf((X - c[S_id]) ./ (2 * sigma[S_id]))));
}

generated quantities {
  real mu_c           = gm[1];
  real sd_c           = tau_u[1];
  real mu_sigma_log   = gm[2];
  real sd_sigma_log   = tau_u[2];
  real mu_lapse_logit = gm[3];
  real sd_lapse_logit = tau_u[3];

  // pointwise log likelihood of the choice, trial by trial (as the model block)
  vector[T] loglik;
  for (t in 1:T) {
    int s = S_id[t];
    loglik[t] = bernoulli_lpmf(Y[t] | 0.5 * lapse[s] + (1 - lapse[s]) * (0.5 + 0.5 * erf((X[t] - c[s]) / (2 * sigma[s]))));
  }
}
