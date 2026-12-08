// Hierarchical discrimination with confidence, linear transducer, constant noise (2026-12-08, Jesper). The simplest
// version of the ladder's rung 2 (Thermo-action Hierarchical/ladder/rung2/stanmodels/rung2_ab_c.stan): no detection, no
// decision noise, one bias per subject, half-scale ratings. Model and priors: ../settings.R; simulator: ../simulate.R.
// 2026-12-08 (Jesper): meta bias added, half scale (was full scale, no meta bias).
// In stimulus units, tone speed (with a linear mean the internal unit is a stimulus unit, any slope is absorbed into
// sigma):
//   choice:      P(second faster) = lapse / 2 + (1 - lapse) * Phi((dT - c) / (sqrt(2) * sigma))
//   confidence:  the readout = the sensory difference + N(0, sigma_m^2); conf = P(readout on the chosen side | choice),
//                with the readout's criterion moved towards the unchosen side by the meta bias metab (> 0: more
//                confident than the readout warrants; positive only, so that conf >= 0.5 on the half scale)
//   half scale:  expected rating = P(no lapse | choice) * (2 conf - 1)   (0 guess, 1 sure; a lapse is a guess, 0)
//   ratings:     ordered beta around the expected rating (precision confprec, cutpoints cut_lo < cut_hi), induced
//                Dirichlet prior on the cutpoints
// Six subject parameters, non-centred, independent (no correlation matrix): c, log sigma, logit lapse, log sigma_m,
// log precision, log meta bias. Their priors come in as data (prior_subject), the same as the simulation's.

functions {

  // Prior on the cutpoints through the probabilities of 0, (0, 1) and 1 they imply (as in the single-subject models)
  real induced_dirichlet_lpdf(vector c, vector alpha, real phi) {
    int K = num_elements(c) + 1;
    vector[K - 1] sigma = inv_logit(phi - c);
    vector[K] p;
    matrix[K, K] J = rep_matrix(0, K, K);

    p[1] = 1 - sigma[1];
    for (k in 2:(K - 1))
      p[k] = sigma[k - 1] - sigma[k];
    p[K] = sigma[K - 1];

    for (k in 1:K) J[k, 1] = 1;
    for (k in 2:K) {
      real rho = sigma[k - 1] * (1 - sigma[k - 1]);
      J[k, k] = - rho;
      J[k - 1, k] = rho;
    }
    return dirichlet_lpdf(p | alpha) + log_determinant(J);
  }

  // Standard bivariate normal CDF P(X <= h, Y <= k) with correlation rho, via Owen's T
  real std_binormal_lower(real h, real k, real rho) {
    real sq = sqrt(1 - square(rho));
    real a_h = (k - rho * h) / (h * sq);
    real a_k = (h - rho * k) / (k * sq);
    real delta = (h * k > 0) ? 0 : 0.5;
    return 0.5 * (Phi(h) + Phi(k)) - owens_t(h, a_h) - owens_t(k, a_k) - delta;
  }

  // P(readout on the chosen side | choice). Relative to the bias the sensory difference is N(mus, sds^2); the choice
  // reads it, the readout reads it + N(0, sigma_m^2), so corr = sds / sd_readout. metab moves the readout's criterion
  // towards the unchosen side:
  //   chosen = 1: P(choice > 0, readout > -metab) / P(choice > 0);  chosen = 0: P(choice < 0, readout < metab) / P(choice < 0)
  real exact_confidence(int chosen, real mus, real sds, real sigma_m, real metab) {
    real sd_r = sqrt(square(sds) + square(sigma_m));
    real rho  = sds / sd_r;
    real conf;
    if (chosen == 1) {
      conf = std_binormal_lower(mus / sds, (mus + metab) / sd_r, rho) / Phi(mus / sds);
    } else {
      conf = std_binormal_lower(-mus / sds, (-mus + metab) / sd_r, rho) / Phi(-mus / sds);
    }
    return conf;
  }

  // The expected rating on the half scale for response y,
  //   theta = P(no lapse | choice) * (2 * P(readout on the chosen side | choice) - 1)   (a lapse is a guess, 0)
  // with cp = Phi(mus / sds) the choice probability without lapses; guards as rung 2
  real expected_confidence(int y, real mus, real sds, real cp, real sigma_m, real metab, real lapse) {
    real theta_conf;
    if ((y == 1 ? mus : -mus) / sds < -8) {
      // the chosen side is all but impossible without a lapse (P < 1e-15), so the trial was a lapse: a guess, 0.
      // Owen's T loses all precision here, so use the limit
      theta_conf = 0;
    } else {
      real p_nolapse = y == 1 ? ((1 - lapse) * cp) / ((1 - lapse) * cp + lapse / 2)
                              : ((1 - lapse) * (1 - cp)) / ((1 - lapse) * (1 - cp) + lapse / 2);
      theta_conf = p_nolapse * (2 * exact_confidence(y, mus, sds, sigma_m, metab) - 1);
    }
    // guard: at extreme parameter values (rho rounds to 1 or 0) Owen's T returns NaN or values outside (0, 1); keep
    // theta_conf just inside (0, 1) so that logit() stays finite
    if (is_nan(theta_conf) || theta_conf < 1e-15) theta_conf = 1e-15;
    if (theta_conf > 1 - 1e-15) theta_conf = 1 - 1e-15;
    return theta_conf;
  }

  // Ordered-beta log likelihood of one rating y: eta = logit(expected confidence), phi = precision, cut_lo / cut_hi =
  // cutpoints. Exactly 0 and exactly 1 have their own probability, a rating in between the rest times a beta density
  real ordered_beta_lpdf(real y, real eta, real phi, real cut_lo, real cut_hi) {
    if (y == 0) {
      return log1m_inv_logit(eta - cut_lo);
    } else if (y == 1) {
      return log_inv_logit(eta - cut_hi);
    } else {
      return log_diff_exp(log_inv_logit(eta - cut_lo), log_inv_logit(eta - cut_hi))
           + beta_lpdf(y | exp(log_inv_logit(eta) + log(phi)), exp(log1m_inv_logit(eta) + log(phi)));
    }
  }
}

data {
  int<lower=1> S;                                      // number of subjects
  int<lower=1> N;                                      // number of trials
  array[N] int<lower=1, upper=S> subj;
  vector[N] delta;                                     // second - first tone speed
  array[N] int<lower=0, upper=1> y;                    // 1 = "second was faster"
  vector<lower=0, upper=1>[N] conf;                    // confidence rating

  // priors of the subject parameters, one row each in the order c, sigma_log, lapse_logit, sigmam_log, confprec_log,
  // metab_log; columns: population mean ~ N(col 1, col 2), population SD ~ N+(col 3, col 4) (settings.R)
  matrix[6, 4] prior_subject;
  vector<lower=0>[3] prior_cutpoints;                  // induced Dirichlet on the shares of 0 / (0, 1) / 1
}

transformed data {
  int P = 6;                                           // subject parameters
}

parameters {
  // Group means
  vector[P] gm;
  // Between participant scales
  vector<lower = 0>[P] tau_u;
  // subject level, non-centred (standard normal), independent
  matrix[P, S] z_expo;

  // rating cutpoints per subject: the upper one free, the lower one below it (as rung 2)
  vector[S] cut_hi;
  vector<upper=cut_hi>[S] cut_lo;
}

transformed parameters {
  matrix[S, P] param = rep_matrix(gm', S) + (diag_pre_multiply(tau_u, z_expo))';

  vector[S] c        = param[, 1];                     // bias
  vector[S] sigma    = exp(param[, 2]);                // sensory noise of one stimulus
  vector[S] lapse    = inv_logit(param[, 3]);
  vector[S] sigma_m  = exp(param[, 4]);                // confidence readout noise
  vector[S] confprec = exp(param[, 5]);                // rating precision
  vector[S] metab    = exp(param[, 6]);                // meta bias (> 0)
}

model {
  // group level
  gm ~ normal(prior_subject[, 1], prior_subject[, 2]);
  tau_u ~ normal(prior_subject[, 3], prior_subject[, 4]);

  // subject level
  to_vector(z_expo) ~ std_normal();

  // cutpoints
  for (s in 1:S) {
    target += induced_dirichlet_lpdf([cut_lo[s], cut_hi[s]]' | prior_cutpoints, 0);
  }

  // choice and confidence, trial by trial. e2 - e1 - c ~ N(dT - c, 2 sigma^2); the readout adds N(0, sigma_m^2), its
  // criterion moved by metab
  for (n in 1:N) {
    int s = subj[n];
    real mus = delta[n] - c[s];
    real sds = sqrt(2) * sigma[s];                     // sensory SD of the difference
    real cp = Phi(mus / sds);                          // P("second faster") without lapses
    real eta = logit(expected_confidence(y[n], mus, sds, cp, sigma_m[s], metab[s], lapse[s]));
    y[n] ~ bernoulli(lapse[s] / 2 + (1 - lapse[s]) * cp);
    conf[n] ~ ordered_beta(eta, confprec[s], cut_lo[s], cut_hi[s]);
  }
}

generated quantities {
  // group level, named as in settings.R
  real mu_c = gm[1];
  real sd_c = tau_u[1];

  real mu_sigma_log = gm[2];
  real sd_sigma_log = tau_u[2];

  real mu_lapse_logit = gm[3];
  real sd_lapse_logit = tau_u[3];

  real mu_sigmam_log = gm[4];
  real sd_sigmam_log = tau_u[4];

  real mu_confprec_log = gm[5];
  real sd_confprec_log = tau_u[5];

  real mu_metab_log = gm[6];
  real sd_metab_log = tau_u[6];
}
