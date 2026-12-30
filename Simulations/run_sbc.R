# Simulation-based calibration (SBC) of stanmodels/disc_conf_linear.stan with the SBC package.
# Every simulation draws a population, its subjects and their trials from the priors in settings.R and fits them with the
# same priors. If the model and the sampler are right, the ranks of the true values in the posterior are uniform.
# Saves to results/sbc/: datasets.rds, results.rds (ranks and diagnostics, not the fits), ecdf_diff.png and rank_hist.png.
# Cores used: n_workers * n_chains.
# install: remotes::install_github("hyunjimoon/SBC")

source(here::here("Simulations", "simulate.R"))
library(cmdstanr)
library(SBC)
library(future)


# ---- choose here ----------------------------------------------------------------------------------------------------
n_sims        <- 1000
n_subj        <- 20
n_trials      <- 60
n_workers     <- 40                                    # datasets fitted at the same time
n_chains      <- 4
iter_warmup   <- 2000
iter_sampling <- 2000
thin_ranks    <- 10                                    # every 10th draw is used for the ranks
adapt_delta   <- 0.99
max_treedepth <- 12
results_dir   <- here::here("results", "sbc")
# ---------------------------------------------------------------------------------------------------------------------


dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(1)
plan(multisession, workers = n_workers)


# ---- simulate -------------------------------------------------------------------------------------------------------
# The true values are named as in the Stan model: all population means and SDs, and the parameters of subject 1 (the
# subjects are exchangeable, so one is enough)
simulate_sbc <- function(n_subj, n_trials) {
  suppressMessages(source(here::here("Simulations", "simulate.R")))

  # The stimuli are Psi's, as in the experiment: they depend on the true values only through the subject's earlier choices,
  # which the model fits, so they do not affect the calibration.
  # Ratings too close to 0 or 1 to be stored are moved to rating_limits (simulate.R), which the model can't know. Such
  # studies are drawn again; this only depends on the data, so it does not affect the calibration either
  repeat {
    study <- simulate_study(n_subj, n_trials)
    if (!any(study$trials$rating %in% rating_limits)) break
  }

  subject_1 <- study$subjects[1, ]
  list(variables = c(set_names(as.list(study$population$mean), paste0("mu_", study$population$parameter)),
                     set_names(as.list(study$population$sd),   paste0("sd_", study$population$parameter)),
                     list(`c[1]`        = subject_1$c,
                          `sigma[1]`    = exp(subject_1$sigma_log),
                          `lapse[1]`    = plogis(subject_1$lapse_logit),
                          `sigma_m[1]`  = exp(subject_1$sigmam_log),
                          `confprec[1]` = exp(subject_1$confprec_log),
                          `metab[1]`    = exp(subject_1$metab_log),
                          `cut_lo[1]`   = subject_1$cut_lo,
                          `cut_hi[1]`   = subject_1$cut_hi)),
       generated = list(S               = n_subj,
                        N               = nrow(study$trials),
                        subj            = study$trials$subj,
                        delta           = study$trials$delta,
                        y               = study$trials$y,
                        conf            = study$trials$rating,
                        prior_subject   = do.call(rbind, priors),
                        prior_cutpoints = cutpoint_alpha_fit))
}

# every worker simulates its share (n_sims must be a multiple of n_workers)
generator <- SBC_generator_function(simulate_sbc, n_subj = n_subj, n_trials = n_trials)
datasets  <- future.apply::future_lapply(1:n_workers, \(worker) generate_datasets(generator, n_sims / n_workers),
                                         future.seed = TRUE)
datasets  <- do.call(bind_datasets, datasets)
saveRDS(datasets, file.path(results_dir, "datasets.rds"))


# ---- fit ------------------------------------------------------------------------------------------------------------
# starts near the prior centre, a little jitter per chain (as fit.R)
P      <- length(priors)
inits  <- map(1:n_chains, ~ list(gm     = map_dbl(priors, "mean") + rnorm(P, 0, 0.1),
                                 tau_u  = map_dbl(priors, "sd"),
                                 c      = priors$c[["mean"]] + priors$c[["sd"]] * rnorm(n_subj, 0, 0.3),
                                 z_expo = matrix(rnorm((P - 1) * n_subj, 0, 0.3), P - 1, n_subj),
                                 cut_hi = rep(3, n_subj),
                                 cut_lo = rep(-3, n_subj)))

model   <- cmdstan_model(here::here("stanmodels", "disc_conf_linear.stan"), force_recompile = TRUE)
backend <- SBC_backend_cmdstan_sample(model, init = inits, chains = n_chains, iter_warmup = iter_warmup,
                                      iter_sampling = iter_sampling, adapt_delta = adapt_delta, max_treedepth = max_treedepth,
                                      refresh = 0)

# the ranks assume independent draws, so they use every thin_ranks-th draw only, to reduce the autocorrelation
# chunk_size 1: a worker takes the next dataset as soon as it has finished one, so no cores wait for the slowest datasets
results <- compute_SBC(datasets, backend, cores_per_fit = n_chains, keep_fits = FALSE, thin_ranks = thin_ranks, chunk_size = 1)
saveRDS(results, file.path(results_dir, "results.rds"))
plan(sequential)


# ---- check ----------------------------------------------------------------------------------------------------------
# calibrated: the line stays inside the band / the bars stay inside the band
ggsave(file.path(results_dir, "ecdf_diff.png"), plot_ecdf_diff(results), width = 12, height = 9)
ggsave(file.path(results_dir, "rank_hist.png"), plot_rank_hist(results), width = 12, height = 9)

# convergence of the fits: divergences, treedepth, worst Rhat and ESS
summary(results$backend_diagnostics)
summary(results$default_diagnostics)
