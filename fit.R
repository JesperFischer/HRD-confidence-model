# Simulate one study (simulate.R) and fit it with stanmodels/disc_conf_linear.stan:

source(here::here("simulate.R"))
source(here::here("plot_study.R"))
library(cmdstanr)
library(posterior)

seed     <- sample(1:1000,1)
n_subj   <- design$n_subj
n_trials <- design$n_trials
cores    <- 4

set.seed(seed)
study <- simulate_study(n_subj, n_trials)
plot_study(study)


parameter_names <- names(priors)                     # the order of prior_subject's rows and of gm / tau_u
stan_data <- list(S               = n_subj,
                  N               = nrow(study$trials),
                  subj            = study$trials$subj,
                  delta           = study$trials$delta,
                  y               = study$trials$y,
                  conf            = study$trials$rating,
                  prior_subject   = do.call(rbind, priors[parameter_names]),
                  prior_cutpoints = cutpoint_alpha_fit)

# starts near the prior centre, a little jitter per chain
P     <- length(parameter_names)
inits <- function() list(gm     = map_dbl(priors[parameter_names], "mean") + rnorm(P, 0, 0.1),
                         tau_u  = map_dbl(priors[parameter_names], "sd"),
                         z_expo = matrix(rnorm(P * n_subj, 0, 0.3), P, n_subj),
                         cut_hi = rep(3, n_subj),          # half scale: shares 5 / 90 / 5 % at a rating of 0.5
                         cut_lo = rep(-3, n_subj))

# fit model
model <- cmdstan_model(here::here("stanmodels", "disc_conf_linear.stan"))
fit   <- model$sample(data = stan_data, init = inits, seed = seed, chains = 4, parallel_chains = cores,
                      iter_warmup = 1000, iter_sampling = 1000, adapt_delta = 0.95, refresh = 200)

# save results
results_dir <- here::here("results")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
fit$save_object(file.path(results_dir, sprintf("fit_seed%d.rds", seed)))
saveRDS(study, file.path(results_dir, sprintf("study_seed%d.rds", seed)))


# see model results diagnositics
fit$diagnostic_summary()


# ---- population: estimates vs the truth -----------------------------------------------------------------------------
population_estimates <- fit$summary(c(paste0("mu_", parameter_names), paste0("sd_", parameter_names)),
                                    "mean", ~ quantile(.x, c(0.05, 0.95)), "rhat", "ess_bulk", "ess_tail") %>%
  mutate(parameter = str_remove(variable, "^(mu|sd)_"),
         level     = if_else(str_starts(variable, "mu_"), "mean", "sd")) %>%
  left_join(study$population %>% pivot_longer(c(mean, sd), names_to = "level", values_to = "true"),
            by = c("parameter", "level"))
print(population_estimates, width = Inf)


# ---- subjects: estimates vs the truth -------------------------------------------------------------------------------
subject_estimates <- fit$summary(c("c", "sigma", "lapse", "sigma_m", "confprec", "metab"), "mean",
                                 ~ quantile(.x, c(0.05, 0.95))) %>%
  separate_wider_regex(variable, c(parameter = "[a-z_]+", "\\[", subj = "\\d+", "\\]")) %>%
  mutate(subj = as.integer(subj)) %>%
  left_join(study$subjects %>%
              transmute(subj, c, sigma = exp(sigma_log), lapse = plogis(lapse_logit), sigma_m = exp(sigmam_log),
                        confprec = exp(confprec_log), metab = exp(metab_log)) %>%
              pivot_longer(-subj, names_to = "parameter", values_to = "true"),
            by = c("parameter", "subj"))

ggplot(subject_estimates, aes(true, mean)) +
  geom_abline(linetype = "dashed") +
  geom_pointrange(aes(ymin = `5%`, ymax = `95%`), size = 0.2) +
  facet_wrap(~ parameter, scales = "free", nrow = 1) +
  labs(x = "True", y = "Posterior mean (90 % interval)", title = "Subject parameters: recovery",
       subtitle = sprintf("%d subjects x %d trials, seed %d", n_subj, n_trials, seed)) +
  theme_bw(base_size = 10)
