# Prior check: what the priors of settings.R imply for P(second faster) and confidence. Every run draws one population
# from the hierarchical priors (population mean ~ N(mean, mean_sd), SD ~ |N(sd, sd_sd)|) and n_subj subjects from it,
# thin lines: each subject, bold: their median (as
# ../check_priors/discrimination.R). Two figures in figures/: psychometric.png, confidence.png.

source(here::here("simulate.R"))


# ---- choose here ----------------------------------------------------------------------------------------------------
# The priors in settings.R; overwrite any of them, e.g.
#   priors$sigmam_log <- prior(log(0.5), 0.3, 0.4, 0.2)
n_subj <- 100
diffs  <- seq(-50, 50, by = 0.5)                     # second - first (tone speed)
# ---------------------------------------------------------------------------------------------------------------------


population <- draw_population(n_subj)
print(population$population)

curves <- population$subjects %>%
  expand_grid(diff = diffs, chosen = c(0, 1)) %>%
  mutate(expected_choice_confidence(diff, chosen, c, sigma_log, lapse_logit, sigmam_log, metab_log),
         choice = if_else(chosen == 1, "second", "first"))

subtitle <- sprintf("one population from the hierarchical priors, %d subjects; thin: each subject, bold: their median",
                    n_subj)


# ---- P(second faster) -----------------------------------------------------------------------------------------------
psychometric <- curves %>% filter(chosen == 1)

ggplot(psychometric, aes(diff, p_second)) +
  geom_line(aes(group = subj), alpha = 0.15, linewidth = 0.3) +
  geom_line(data = psychometric %>% group_by(diff) %>% summarise(p_second = median(p_second)), linewidth = 1) +
  labs(x = "Second - first (tone speed)", y = "P(second faster)", title = "Discrimination: P(second faster)",
       subtitle = subtitle) +
  theme_bw(base_size = 10)

ggsave(here::here("figures", "psychometric.png"), width = 7.5, height = 4.5, dpi = 150,
       bg = "white")


# ---- confidence -----------------------------------------------------------------------------------------------------
# expected rating given the choice (half scale: 0 guess, 1 sure); the rating noise (ordered beta) is not shown
ggplot(curves, aes(diff, confidence, colour = choice)) +
  geom_line(aes(group = interaction(subj, choice)), alpha = 0.1, linewidth = 0.3) +
  geom_line(data = curves %>% group_by(choice, diff) %>% summarise(confidence = median(confidence), .groups = "drop"),
            linewidth = 1) +
  labs(x = "Second - first (tone speed)", y = "Expected rating (0 guess, 1 sure)", colour = "Chosen as faster",
       title = "Discrimination: confidence given the choice", subtitle = subtitle) +
  theme_bw(base_size = 10)

ggsave(here::here("figures", "confidence.png"), width = 7, height = 4.5, dpi = 150,
       bg = "white")
