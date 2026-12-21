// Single-condition version of Normal_refit.stan (hierarchical-interoception repo, Courtin, Fischer Ehmsen et al., Behav
// Res Methods 2026),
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

parameters {
  vector[3] gm;                            // population means: c, sigma_log, lapse_logit
  vector<lower=0>[3] tau_u;                // between-participant SDs
  cholesky_factor_corr[2] L_u;             // correlation of c and sigma_log
  array[S] vector[2] param;                // centred: c, sigma_log
  vector[S] z_lapse;                       // non-centred lapse_logit
}

transformed parameters {
  vector[S] lapse_logit = gm[3] + z_lapse * tau_u[3];
}

model {
  gm ~ normal(prior_subject[, 1], prior_subject[, 2]);
  tau_u ~ normal(prior_subject[, 3], prior_subject[, 4]);

  z_lapse ~ std_normal();
  param ~ multi_normal_cholesky(gm[1:2], diag_pre_multiply(tau_u[1:2], L_u));
  L_u ~ lkj_corr_cholesky(2);

  {
    vector[S] c;
    vector[S] sigma;
    vector[S] lapse = inv_logit(lapse_logit);
    for (s in 1:S) {
      c[s]     = param[s][1];
      sigma[s] = exp(param[s][2]);
    }
    // Phi(z) = 0.5 + 0.5 erf(z / sqrt(2)), z = (x - c) / (sqrt(2) sigma)
    Y ~ bernoulli(0.5 * lapse[S_id] + (1 - lapse[S_id]) .* (0.5 + 0.5 * erf((X - c[S_id]) ./ (2 * sigma[S_id]))));
  }
}

generated quantities {
  real mu_c           = gm[1];
  real sd_c           = tau_u[1];
  real mu_sigma_log   = gm[2];
  real sd_sigma_log   = tau_u[2];
  real mu_lapse_logit = gm[3];
  real sd_lapse_logit = tau_u[3];
  real cor_c_sigma_log = L_u[2, 1];        // 2 x 2 Cholesky factor of a correlation matrix: [1, 0; r, sqrt(1 - r^2)]

  // pointwise log likelihood of the choice, trial by trial (as the model block)
  vector[T] loglik;
  {
    vector[S] lapse = inv_logit(lapse_logit);
    for (t in 1:T) {
      int s = S_id[t];
      loglik[t] = bernoulli_lpmf(Y[t] | 0.5 * lapse[s] + (1 - lapse[s]) * (0.5 + 0.5 * erf((X[t] - param[s][1])
                                                                                            / (2 * exp(param[s][2])))));
    }
  }
}
