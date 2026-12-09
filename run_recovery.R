# Parameter recovery: n_sims simulated studies (simulate.R), each fitted with stanmodels/disc_conf_linear.stan, run
# over n_workers R sessions in parallel. Per study it keeps the diagnostics and the true vs estimated values at the group
# and the subject level, not the fit (cmdstan's CSVs are deleted). Each study is saved on its own as it finishes
# (results/recovery/sim_<seed>.rds), so a rerun skips the done ones; at the end the three tables are combined:
#   results/recovery/diagnostics.csv   one row per study: divergences, treedepth hits, E-BFMI, worst Rhat / ESS, time
#   results/recovery/population.csv    one row per study x group parameter (mu_ / sd_): true, mean, median, 5 %, 95 %
#   results/recovery/subjects.csv      one row per study x subject x parameter: true, mean, median, 5 %, 95 %
# Cores used: n_workers * parallel_chains.

library(tidyverse)
library(furrr)


# ---- choose here ----------------------------------------------------------------------------------------------------
n_sims          <- 80
n_workers       <- 16
first_seed      <- 20                                 # studies use seeds first_seed, ..., first_seed + n_sims - 1
iter_warmup     <- 1000
iter_sampling   <- 1000
adapt_delta     <- 0.95
results_dir     <- here::here("results", "recovery")
# n_subj and n_trials: design in settings.R
# ---------------------------------------------------------------------------------------------------------------------


root <- here::here()
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# compile once here, so that the workers don't all compile at the same time
invisible(cmdstanr::cmdstan_model(file.path(root, "stanmodels", "disc_conf_linear.stan")))


# ---- one study ------------------------------------------------------------------------------------------------------
run_one <- function(seed) {
  out_file <- file.path(results_dir, sprintf("sim_%04d.rds", seed))
  if (file.exists(out_file)) return(out_file)

  setwd(root)                                        # here::here() in the worker finds the project from here
  suppressMessages(source(file.path(root, "simulate.R")))
  library(cmdstanr)

  set.seed(seed)
  study  <- simulate_study(design$n_subj, design$n_trials)
  n_subj <- design$n_subj

  parameter_names <- names(priors)                   # the order of prior_subject's rows and of gm / tau_u
  P <- length(parameter_names)
  stan_data <- list(S               = n_subj,
                    N               = nrow(study$trials),
                    subj            = study$trials$subj,
                    delta           = study$trials$delta,
                    y               = study$trials$y,
                    conf            = study$trials$rating,
                    prior_subject   = do.call(rbind, priors[parameter_names]),
                    prior_cutpoints = cutpoint_alpha_fit)
  inits <- function() list(gm     = map_dbl(priors[parameter_names], "mean") + rnorm(P, 0, 0.1),
                           tau_u  = map_dbl(priors[parameter_names], "sd"),
                           z_expo = matrix(rnorm(P * n_subj, 0, 0.3), P, n_subj),
                           cut_hi = rep(3, n_subj),
                           cut_lo = rep(-3, n_subj))

  csv_dir <- tempfile("cmdstan_")
  dir.create(csv_dir)
  on.exit(unlink(csv_dir, recursive = TRUE), add = TRUE)

  result <- tryCatch({
    model <- cmdstan_model(file.path(root, "stanmodels", "disc_conf_linear.stan"))
    fit <- model$sample(data = stan_data, init = inits, seed = seed, chains = 4,
                        parallel_chains = 4, iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                        adapt_delta = adapt_delta, output_dir = csv_dir, refresh = 0, show_messages = FALSE)

    # diagnostics: sampler, and the worst Rhat / ESS over all parameters
    sampler <- fit$diagnostic_summary(quiet = TRUE)
    conv    <- fit$summary(NULL, "rhat", "ess_bulk", "ess_tail") %>% filter(variable != "lp__")
    diagnostics <- tibble(seed          = seed,
                          error         = NA_character_,
                          n_divergent   = sum(sampler$num_divergent),
                          n_max_tree    = sum(sampler$num_max_treedepth),
                          min_ebfmi     = min(sampler$ebfmi),
                          max_rhat      = max(conv$rhat, na.rm = TRUE),
                          min_ess_bulk  = min(conv$ess_bulk, na.rm = TRUE),
                          min_ess_tail  = min(conv$ess_tail, na.rm = TRUE),
                          time_s        = fit$time()$total)

    estimate <- function(variables) fit$summary(variables, "mean", "median", ~ quantile(.x, c(0.05, 0.95)),
                                                "rhat", "ess_bulk", "ess_tail")

    # group level: population means (mu_) and SDs (sd_) on the scales of settings.R
    population <- estimate(c(paste0("mu_", parameter_names), paste0("sd_", parameter_names))) %>%
      mutate(parameter = str_remove(variable, "^(mu|sd)_"),
             level     = if_else(str_starts(variable, "mu_"), "mean", "sd")) %>%
      left_join(study$population %>% pivot_longer(c(mean, sd), names_to = "level", values_to = "true"),
                by = c("parameter", "level")) %>%
      mutate(seed = seed, .before = 1)

    # subject level, on the natural scales (as fit.R), and the rating cutpoints
    subjects <- estimate(c("c", "sigma", "lapse", "sigma_m", "confprec", "metab", "cut_lo", "cut_hi")) %>%
      separate_wider_regex(variable, c(parameter = "[a-z_]+", "\\[", subj = "\\d+", "\\]")) %>%
      mutate(subj = as.integer(subj)) %>%
      left_join(study$subjects %>%
                  transmute(subj, c, sigma = exp(sigma_log), lapse = plogis(lapse_logit), sigma_m = exp(sigmam_log),
                            confprec = exp(confprec_log), metab = exp(metab_log), cut_lo, cut_hi) %>%
                  pivot_longer(-subj, names_to = "parameter", values_to = "true"),
                by = c("parameter", "subj")) %>%
      mutate(seed = seed, .before = 1)

    list(diagnostics = diagnostics, population = population, subjects = subjects)
  }, error = function(e) {
    list(diagnostics = tibble(seed = seed, error = conditionMessage(e)), population = NULL, subjects = NULL)
  })

  saveRDS(result, out_file)
  out_file
}


# ---- run ------------------------------------------------------------------------------------------------------------
seeds <- first_seed + seq_len(n_sims) - 1
plan(multisession, workers = n_workers / 4)
files <- future_map_chr(seeds, run_one, .options = furrr_options(seed = TRUE))
plan(sequential)


# ---- combine --------------------------------------------------------------------------------------------------------
results <- map(files, readRDS)
diagnostics <- map_dfr(results, "diagnostics")
population  <- map_dfr(results, "population") %>%
  mutate(covered = true >= `5%` & true <= `95%`)
subjects    <- map_dfr(results, "subjects") %>%
  mutate(covered = true >= `5%` & true <= `95%`)

write_csv(diagnostics, file.path(results_dir, "diagnostics.csv"))
write_csv(population,  file.path(results_dir, "population.csv"))
write_csv(subjects,    file.path(results_dir, "subjects.csv"))

print(diagnostics, n = Inf, width = Inf)
cat("\nStudies with an error:", sum(!is.na(diagnostics$error)),
    " with divergences:", sum(diagnostics$n_divergent > 0, na.rm = TRUE),
    " with max Rhat > 1.01:", sum(diagnostics$max_rhat > 1.01, na.rm = TRUE), "\n\n")

# 90 % interval coverage (should be about 0.9) and the correlation of true and posterior mean, per parameter
population %>%
  group_by(variable) %>%
  summarise(coverage = mean(covered), cor = cor(true, mean), .groups = "drop") %>%
  print(n = Inf)
subjects %>%
  group_by(parameter) %>%
  summarise(coverage = mean(covered), cor = cor(true, mean), .groups = "drop") %>%
  print(n = Inf)


population %>% ggplot(aes(x = mean, y = true))+geom_point()+facet_wrap(~variable, scales = "free")
subjects %>% ggplot(aes(x = mean, y = true))+geom_point()+facet_wrap(~parameter, scales = "free")
