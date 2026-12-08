# Simulated studies for the linear discrimination + confidence model (model and priors: settings.R).
#   draw_population(n_subj)            one population from the priors and n_subj subjects from it
#   expected_choice_confidence(...)    P(second faster) and the expected confidence for given dT, subject and choice
#   simulate_study(n_subj, n_trials)   a population and every subject's trials (choice, confidence, rating)
# The confidence and rating helpers are copies of the simulations' utility.R (confidence_chosen() without sigma_c;
# expected_confidence() on the half scale), so the folder runs on its own.

source(here::here("settings.R"))


# ---- population and subjects ----------------------------------------------------------------------------------------

draw_population <- function(n_subj = design$n_subj) {
  population <- imap_dfr(priors, function(p, name)
    tibble(parameter = name,
           mean      = rnorm(1, p[["mean"]], p[["mean_sd"]]),
           sd        = abs(rnorm(1, p[["sd"]], p[["sd_sd"]]))))
  subjects <- population %>%
    mutate(value = map2(mean, sd, ~ rnorm(n_subj, .x, .y))) %>%
    select(parameter, value) %>%
    pivot_wider(names_from = parameter, values_from = value) %>%
    unnest(everything()) %>%
    mutate(subj = row_number(), .before = 1) %>%
    bind_cols(induced_dirichlet_rng(n_subj, cutpoint_alpha_sim))
  list(population = population, subjects = subjects)
}


# ---- choice and confidence ------------------------------------------------------------------------------------------

# P(readout on the chosen side | choice): the choice reads the difference d ~ N(m, sds^2) (relative to the bias), the
# readout d + N(0, sigma_m^2); the two share d. metab (> 0) moves the readout's criterion towards the unchosen side.
confidence_chosen <- function(chosen, m, sds, sigma_m, metab) {
  sd_r <- sqrt(sds^2 + sigma_m^2)
  rho  <- sds / sd_r
  if_else(chosen == 1,
          as.numeric(Phi2rho::Phi2xy( m / sds, ( m + metab) / sd_r, rho)) / pnorm( m / sds),
          as.numeric(Phi2rho::Phi2xy(-m / sds, (-m + metab) / sd_r, rho)) / pnorm(-m / sds))
}

# Expected rating on the half scale (0 guess, 1 sure): P(no lapse | choice) * (2 conf - 1); a lapse is a guess (0).
# Kept inside (0, 1).
expected_confidence <- function(chosen, p_choice_nolapse, lapse, conf_chosen) {
  p_chosen  <- if_else(chosen == 1, p_choice_nolapse, 1 - p_choice_nolapse)
  p_nolapse <- (1 - lapse) * p_chosen / ((1 - lapse) * p_chosen + lapse / 2)
  conf      <- if_else(is.finite(conf_chosen), p_nolapse * (2 * conf_chosen - 1), 0)
  pmin(pmax(conf, 1e-9), 1 - 1e-9)
}

# P(second faster) and the expected rating (half scale) after choice `chosen` (1 = second), for differences dT and
# subject parameters on the scales of settings.R (vectorised)
expected_choice_confidence <- function(dT, chosen, c, sigma_log, lapse_logit, sigmam_log, metab_log) {
  chosen    <- rep_len(chosen, length(dT))
  m         <- dT - c
  sds       <- sqrt(2) * exp(sigma_log)
  lapse     <- plogis(lapse_logit)
  p_nolapse <- pnorm(m / sds)
  tibble(p_second   = lapse / 2 + (1 - lapse) * p_nolapse,
         confidence = expected_confidence(chosen, p_nolapse, lapse,
                                          confidence_chosen(chosen, m, sds, exp(sigmam_log), exp(metab_log))))
}


# ---- ratings --------------------------------------------------------------------------------------------------------

# Ordered beta ratings (as ordered_beta_lpdf() in the Stan model), vectorised
rordbeta <- function(mu, phi, c0, c1) {
  eta  <- qlogis(mu)
  u    <- runif(length(mu))
  beta <- pmin(pmax(rbeta(length(mu), mu * phi, (1 - mu) * phi), .Machine$double.eps), 1 - .Machine$double.eps)
  case_when(u < 1 - plogis(eta - c0) ~ 0,
            u > 1 - plogis(eta - c1) ~ 1,
            TRUE ~ beta)
}

# Rating cutpoints from the induced Dirichlet (one row per subject): cut_lo, cut_hi
induced_dirichlet_rng <- function(n, alpha, phi = 0) {
  map_dfr(seq_len(n), function(i) {
    p      <- as.numeric(gtools::rdirichlet(1, alpha))
    cut_lo <- phi - qlogis(1 - p[1])
    tibble(cut_lo = cut_lo, cut_hi = phi - qlogis(plogis(phi - cut_lo) - p[2]))
  })
}


# ---- a study --------------------------------------------------------------------------------------------------------

# The nearest value of grid for each x (beyond the ends: the end values)
nearest <- function(x, grid) grid[apply(abs(outer(x, grid, "-")), 1, which.min)]

simulate_study <- function(n_subj = design$n_subj, n_trials = design$n_trials) {
  population <- draw_population(n_subj)
  trials <- population$subjects %>%
    expand_grid(trial = seq_len(n_trials)) %>%
    mutate(delta      = nearest(rnorm(n(), c, design$stim_width * sqrt(2) * exp(sigma_log)), design$stim_grid),
           p_second   = expected_choice_confidence(delta, 1, c, sigma_log, lapse_logit, sigmam_log,
                                                   metab_log)$p_second,
           y          = rbinom(n(), 1, p_second),
           confidence = expected_choice_confidence(delta, y, c, sigma_log, lapse_logit, sigmam_log,
                                                   metab_log)$confidence,
           rating     = rordbeta(confidence, exp(confprec_log), cut_lo, cut_hi)) %>%
    select(subj, trial, delta, y, confidence, rating)
  list(population = population$population, subjects = population$subjects, trials = trials)
}
