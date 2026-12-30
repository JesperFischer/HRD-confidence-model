# Hierarchical discrimination with confidence

# Model, per subject (in stimulus units, tone speed: with a linear mean the internal unit is a stimulus unit, sigma constant):

#   each tone at speed T:  e ~ N(T, sigma^2)                 mean linear in T, noise constant
#   the difference:        e2 - e1 ~ N(dT, 2 sigma^2)         dT = second - first
#   choice:                P(second faster) = lapse / 2 + (1 - lapse) Phi((dT - c) / (sqrt(2) sigma))
#                          (a standard probit in dT: threshold c, slope 1 / (sqrt(2) sigma))
#   confidence readout:    the difference + N(0, sigma_m^2); conf = P(readout on the chosen side | choice), computed
#                          exactly as a bivariate normal ratio (Owen's T in Stan)
#   meta bias:             metab (stimulus units, > 0) moves the readout's criterion towards the unchosen side: more
#                          confident in the choice than the readout warrants. Positive only, because on the half scale conf must
#                          stay >= 0.5 (a negative meta bias could put it below a guess); as the earlier half-scale
#                          models (Thermo-action Discrimination/stanmodels, metabias_log)
#   half scale:            rating 0 = guess, 1 = sure: expected rating = P(no lapse | choice) * (2 conf - 1) (a lapse is
#                          a guess, 0); errors can't be rated "sure wrong"
#   rating:                ordered beta around that expected rating, precision confprec, cutpoints cut_lo < cut_hi

# Not in this model: decision noise sigma_c, a bias per reference (one c per subject).


# Priors. Each subject-level parameter: population mean ~ N(mean, mean_sd), population SD ~ N+(sd, sd_sd), 
# subject value ~ N(population mean, population SD) (as settings.R of the simulations). The simulation and the fit use the same
# priors.

prior <- function(mean, mean_sd, sd, sd_sd) c(mean = mean, mean_sd = mean_sd, sd = sd, sd_sd = sd_sd)

# Informed priors: from the joint model's fit to the interoceptive HRD data of 513 participants
# (data/hierarchical-interoception/compare_models.Rmd)
priors <- list(
  c            = prior(-8.96, 12.2,  12.2,  4.04),    # bias (> 0: the second must be faster to be called faster)
  sigma_log    = prior(2.01,  0.422, 0.422, 0.177),   # sensory noise of one tone (log units); probit SD of dT = sqrt(2) sigma
  lapse_logit  = prior(-4.17, 1.14,  1.14,  0.967),
  sigmam_log   = prior(3.54,  0.317, 0.317, 0.154),   # confidence readout noise (log stimulus units)
  confprec_log = prior(1.49,  0.525, 0.525, 0.186),   # rating precision (log), half scale (as rung 2a)
  metab_log    = prior(2.51,  0.43,  0.43,  0.356)    # meta bias (log stimulus units)
)

# rating cutpoints: induced Dirichlet on the shares of ratings 0 / (0, 1) / 1 at an expected rating of 0.5
cutpoint_alpha_sim <- c(1.21, 21.83, 1.21)           # half scale: mean shares 5 / 90 / 5 %
cutpoint_alpha_fit <- cutpoint_alpha_sim


# Design: every subject gets n_trials trials, each a difference in tone speed (second - first) picked by Psi (psi.R) from
# stim_grid: trial by trial, from that subject's earlier choices

design <- list(
  n_subj     = 30,
  n_trials   = 60,
  stim_grid  = seq(-50.5, 50.5, by = 1)               # the possible differences (second - first)
)


# Psi: the HRD task's settings (Cardioception, HRD/parameters.py, PsiHandler: intensRange / alphaRange -50.5 to 50.5 in
# steps of 1, betaRange 0.1 to 25 in steps of 0.1, delta 0.02, no prior given = uniform over the grid).
# alpha is the threshold c, beta the probit SD of dT, sqrt(2) sigma

psi_settings <- list(
  delta      = 0.02,                                  # lapse rate (half of it on each side)
  stim_grid  = design$stim_grid,
  alpha_grid = seq(-50.5, 50.5, by = 1),
  beta_grid  = seq(0.1, 25, by = 0.1)
)
