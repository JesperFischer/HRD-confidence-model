# One simulated study (simulate.R): each subject's true curves with their simulated trials, one panel per subject (the
# curves as check_priors.R). Each panel's x-axis spans that subject's stimuli (and threshold c), the y-axis is shared.
#   plots <- plot_study(simulate_study())     plots[[1]]: P(second faster), plots[[2]]: confidence
# With save = TRUE also figures/study_psychometric.png and figures/study_confidence.png.

source(here::here("simulate.R"))


plot_study <- function(study, seed = 1, save = FALSE) {
  n_subj   <- nrow(study$subjects)
  n_trials <- max(study$trials$trial)

  # per subject: the curves over the range of their stimuli and threshold, 5 % padding on each side
  ranges <- study$trials %>%
    left_join(study$subjects %>% select(subj, c), by = "subj") %>%
    group_by(subj) %>%
    summarise(lo = min(delta, c[1]), hi = max(delta, c[1])) %>%
    mutate(pad = pmax(0.05 * (hi - lo), 1))

  curves <- study$subjects %>%
    left_join(ranges, by = "subj") %>%
    mutate(diff = map2(lo - pad, hi + pad, ~ seq(.x, .y, length.out = 200))) %>%
    unnest(diff) %>%
    expand_grid(chosen = c(0, 1)) %>%
    mutate(expected_choice_confidence(diff, chosen, c, sigma_log, lapse_logit, sigmam_log, metab_log),
           choice = if_else(chosen == 1, "second", "first"))

  trials <- study$trials %>%
    mutate(choice = if_else(y == 1, "second", "first"))

  # per subject: the true threshold and width, in the panel titles
  labels <- study$subjects %>%
    transmute(subj, label = sprintf("subject %d: c = %.1f, width = %.1f", subj, c, sqrt(2) * exp(sigma_log)))
  label_subj <- as_labeller(setNames(labels$label, labels$subj))

  # confidence plot: the width, the readout noise sigma_m and the meta bias (c is the dashed line)
  labels_conf <- study$subjects %>%
    transmute(subj, label = sprintf("subject %d\nwidth = %.1f, sigma_m = %.1f, metab = %.1f",
                                    subj, sqrt(2) * exp(sigma_log), exp(sigmam_log), exp(metab_log)))
  label_subj_conf <- as_labeller(setNames(labels_conf$label, labels_conf$subj))

  subtitle <- sprintf("one simulated study, %d subjects x %d trials; lines: true curves, points: trials",
                      n_subj, n_trials)


  # ---- P(second faster) ---------------------------------------------------------------------------------------------
  # points: the responses (0 / 1, jittered a little vertically); dashed: the threshold c
  p <- ggplot(curves %>% filter(chosen == 1), aes(diff, p_second)) +
    geom_vline(data = study$subjects, aes(xintercept = c), linetype = "dashed", colour = "grey60") +
    geom_line(linewidth = 0.8) +
    geom_point(data = trials, aes(delta, y), position = position_jitter(width = 0, height = 0.03, seed = seed),
               alpha = 0.4, size = 1) +
    facet_wrap(~ subj, labeller = label_subj, scales = "free_x") +
    labs(x = "Second - first (tone speed)", y = "P(second faster)", title = "Simulated study: P(second faster)",
         subtitle = subtitle) +
    theme_bw(base_size = 10)


  # ---- confidence ---------------------------------------------------------------------------------------------------
  # lines: the expected rating given the choice (half scale: 0 guess, 1 sure); points: the simulated ratings
  p1 <- ggplot(curves, aes(diff, confidence, colour = choice)) +
    geom_vline(data = study$subjects, aes(xintercept = c), linetype = "dashed", colour = "grey60") +
    geom_line(linewidth = 0.8) +
    geom_point(data = trials, aes(delta, rating), alpha = 0.5, size = 1) +
    facet_wrap(~ subj, labeller = label_subj_conf, scales = "free_x") +
    labs(x = "Second - first (tone speed)", y = "Rating (0 guess, 1 sure)", colour = "Chosen as faster",
         title = "Simulated study: confidence given the choice", subtitle = subtitle) +
    theme_bw(base_size = 10)

  if (save) {
    ggsave(here::here("figures", "study_psychometric.png"), p, width = 9, height = 5.5, dpi = 150, bg = "white")
    ggsave(here::here("figures", "study_confidence.png"), p1, width = 9, height = 5.5, dpi = 150, bg = "white")
  }
  list(p, p1)
}
