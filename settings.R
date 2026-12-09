# Hierarchical discrimination with confidence, the simplest version (2026-12-08, Jesper): linear transducer, constant
# noise, standard probit. Settings shared by the simulation (simulate.R), the prior check (check_priors.R) and the fit
# (fit.R, stanmodels/disc_conf_linear.stan).
#
# Model, per subject (in stimulus units, tone speed: with a linear mean the internal unit is a stimulus unit, any slope
# is absorbed into sigma):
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
# Not in this model: decision noise sigma_c, a bias per reference (one c per subject), anything that depends on the
# speed itself (with a linear mean and constant noise only dT matters).
# 2026-12-08 (Jesper): meta bias added, half-scale confidence (was full scale, no meta bias).

library(tidyverse)


# Priors. Each subject-level parameter: population mean ~ N(mean, mean_sd), population SD ~ |N(sd, sd_sd)|, subject
# value ~ N(population mean, population SD) (as settings.R of the simulations). The simulation and the fit use the same
# priors, except the cutpoints (below).
prior <- function(mean, mean_sd, sd, sd_sd) c(mean = mean, mean_sd = mean_sd, sd = sd, sd_sd = sd_sd)

priors <- list(
  c            = prior(-10, 3, 7, 1),          # bias (> 0: the second must be faster to be called faster)
  sigma_log    = prior(log(8), 0.2, 0.5, 0.2),    # sensory noise of one tone (log units); probit SD of dT = sqrt(2) sigma
  lapse_logit  = prior(-4, 0.25, 1, 0.5),
  sigmam_log   = prior(log(16), 0.2, 0.5, 0.2),     # confidence readout noise (log stimulus units)

  confprec_log = prior(2, 0.25, 0.5, 0.5),          # rating precision (log), half scale (as rung 2a)
  metab_log    = prior(log(5), 0.2, 0.5, 0.2)     # meta bias (log stimulus units)
)

# rating cutpoints: induced Dirichlet on the shares of ratings 0 / (0, 1) / 1 at an expected rating of 0.5
# cutpoint_alpha_sim <- c(5, 93, 2)                  # full scale (as the simulations' settings.R)
# cutpoint_alpha_fit <- c(1.21, 22.55, 0.49)         # full scale, fit: the same mean shares, SD doubled (as the ladder)
cutpoint_alpha_sim <- c(5, 90, 5)                    # half scale (as rung 2a)
cutpoint_alpha_fit <- c(1.21, 21.83, 1.21)           # half scale, fit: the same mean shares, SD of the shares doubled


# Design: every subject gets n_trials trials, each a difference in tone speed (second - first) drawn around that
# subject's threshold: dT ~ N(c, (stim_width * sqrt(2) sigma)^2), i.e. stim_width psychometric SDs (1 / slope) wide (a
# stand-in for the experiment's QUEST+, which places the stimuli around threshold and slope), then moved to the nearest
# value of stim_grid (draws beyond its ends go to the end values)
design <- list(
  n_subj     = 30,
  n_trials   = 60,
  stim_width = 1,                                   # SD of the stimuli, in units of the subject's psychometric SD
  stim_grid  = seq(-50.5, 50.5, by = 1)               # the possible differences (second - first)
)
