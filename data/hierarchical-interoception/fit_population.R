
source(here::here("data", "hierarchical-interoception", "prep_data.R"))
library(cmdstanr)
library(posterior)

# ---- settings ---------------------------------------------------------------------------------------------------------
ses    <- 1                 # the paper fits session 1
n_subj <- NA                # NA = all (513); a number (e.g. 20) takes the first n participants for a quick check
seed   <- 1234


#  priors 

# The list order is the order of the subject parameters in disc_conf_linear.stan.
#   c             mean within about ±50 ΔBPM (the stimulus range); spread of participants up to ~50
#   sigma_log     the paper's slope prior: psychometric spread (2.5 % to 97.5 %) between ~1 and ~200 BPM
#   lapse_logit   the paper's lapse prior (lapse rate 0.03 % to 50 %)
#   sigmam_log    readout noise ~0.4 to ~140 BPM
#   confprec_log  rating precision ~0.4 to ~140
#   metab_log     meta bias ~0.1 to ~50 BPM


prior <- function(mean, mean_sd, sd, sd_sd) c(mean = mean, mean_sd = mean_sd, sd = sd, sd_sd = sd_sd)
priors_population <- list(
  c            = prior(0,   25,  0, 25),
  sigma_log    = prior(1,   1.3, 0, 1.3),
  lapse_logit  = prior(-4,  2,   0, 2),
  sigmam_log   = prior(2,   1.5, 0, 1.5),
  confprec_log = prior(2,   1.5, 0, 1.5),
  metab_log    = prior(1,   1.5, 0, 1.5)
)

cutpoints_population <- c(1, 1, 1)                          # flat Dirichlet on the shares of ratings 0 / (0, 1) / 1

results_dir <- here::here("data", "hierarchical-interoception", "results")
dir.create(results_dir)


# ---- data: interoceptive trials ---------------------------------------------------------------------------------------
hrd_data <- prep_data(read.csv(here::here("data", "hierarchical-interoception", "raw_hrd.csv")), ses = ses)
if (!is.na(n_subj)) hrd_data <- hrd_data %>% filter(s <= n_subj)

intero <- hrd_data %>%
  filter(Modality == "Intero", !is.na(confidence)) %>%       # rated trials only: both models fit the same trials
  mutate(subj = as.integer(factor(participant_id)))           # 1..S within the interoceptive data
tag <- sprintf("intero_ses%d_%dsubj", ses, n_distinct(intero$subj))
saveRDS(intero, file.path(results_dir, paste0("data_", tag, ".rds")))


# choice-probit model (Intero)
probit_data <- list(T             = nrow(intero),
                    S             = n_distinct(intero$subj),
                    S_id          = intero$subj,
                    X             = intero$x,
                    Y             = intero$y,
                    prior_subject = do.call(rbind, priors_population[c("c", "sigma_log", "lapse_logit")]))

# sampler settings of their script (the paper reports 1000 warm-up + 1000 sampling per chain)
probit_model <- cmdstan_model(here::here("stanmodels", "population_fit", "Normal_refit_intero.stan"),
                              stanc_options = list("O1"))

probit_fit <- probit_model$sample(data = probit_data, 
                                  init = 0, 
                                  seed = seed, 
                                  chains = 4, 
                                  parallel_chains = 4,
                                  iter_warmup = 2000, 
                                  iter_sampling = 2000, 
                                  adapt_delta = 0.99, 
                                  max_treedepth = 12,
                                  refresh = 100)
probit_fit$save_object(file.path(results_dir, paste0("fit_probit_", tag, ".rds")))

probit_fit$diagnostic_summary()
print(probit_fit$summary(c("mu_c", "mu_sigma_log", "mu_lapse_logit", "sd_c", "sd_sigma_log", "sd_lapse_logit",
                           "cor_c_sigma_log"),
                         "mean", ~ quantile(.x, c(0.025, 0.975)), "rhat", "ess_bulk", "ess_tail"), width = Inf)


# metacognition model (Intero) 
metacog_trials <- intero %>%
  filter(!is.na(confidence)) %>%
  mutate(subj = as.integer(factor(participant_id)))

parameter_names <- names(priors_population)            # the order of prior_subject's rows and of gm / tau_u
n_meta_subj     <- n_distinct(metacog_trials$subj)
metacog_data <- list(S               = n_meta_subj,
                     N               = nrow(metacog_trials),
                     subj            = metacog_trials$subj,
                     delta           = metacog_trials$x,
                     y               = metacog_trials$y,
                     conf            = metacog_trials$confidence,
                     prior_subject   = do.call(rbind, priors_population),
                     prior_cutpoints = cutpoints_population)

# starts near the prior centre, a little jitter per chain (as fit.R); the population SDs at half their prior scale
# (their half-normal priors are centred on 0, which is not a valid start)

P <- length(parameter_names)
metacog_inits <- function() list(gm     = map_dbl(priors_population, "mean") + rnorm(P, 0, 0.1),
                                 tau_u  = map_dbl(priors_population, "sd_sd") / 2,
                                 c      = priors_population$c[["mean"]] +
                                          priors_population$c[["sd_sd"]] / 2 * rnorm(n_meta_subj, 0, 0.3),
                                 z_expo = matrix(rnorm((P - 1) * n_meta_subj, 0, 0.3), P - 1, n_meta_subj),
                                 cut_hi = rep(3, n_meta_subj),
                                 cut_lo = rep(-3, n_meta_subj))

metacog_model <- cmdstan_model(here::here("stanmodels", "disc_conf_linear.stan"),
                               stanc_options = list("O1"))

metacog_fit <- metacog_model$sample(data = metacog_data, 
                                    init = metacog_inits, 
                                    seed = seed, 
                                    chains = 4,
                                    parallel_chains = 4, 
                                    iter_warmup = 1000, 
                                    iter_sampling = 1000,
                                    adapt_delta = 0.95, refresh = 100)

metacog_fit$save_object(file.path(results_dir, paste0("fit_metacog_", tag, ".rds")))

metacog_fit$diagnostic_summary()
metacog_population <- metacog_fit$summary(c(paste0("mu_", parameter_names), paste0("sd_", parameter_names)),
                                          "mean", ~ quantile(.x, c(0.025, 0.975)), "rhat", "ess_bulk", "ess_tail")
print(metacog_population, width = Inf)
