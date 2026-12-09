
# data/hierarchical-interoception/raw_hrd.csv (VMP cohorts, 544 participants in session 1).
#
# Trials without a decision (DecisionProvided False, Decision NA) are dropped: they carry no response. No RT cut-off and
# no other trial filter.
#
# Also kept: confidence (0-1, NA if not rated) and the RTs.



# Missing values in the raw csv are the string "n/a" (no response; no psi estimate on catch trials), and
# ResponseCorrect is stored as "True"/"False", "1"/"0" and "1.0"/"0.0" depending on the cohort.
as_flag <- function(v) {         # "True"/"False", "1"/"0", "1.0"/"0.0" and logicals -> logical
  v <- tolower(trimws(as.character(v)))
  case_when(v %in% c("true", "1", "1.0") ~ TRUE,
            v %in% c("false", "0", "0.0") ~ FALSE,
            .default = NA)
}

prep_data <- function(raw, ses = 1) {
  tech_error_ids <- 263:295        # the faulty-tone block, see above
  
  raw %>%
    mutate(across(c(Decision, Modality, StaircaseType, Condition, participant_id, cohort, task), as.character),
           across(c(ResponseCorrect, DecisionProvided, RatingProvided), as_flag),
           across(c(Alpha, listenBPM, responseBPM, DecisionRT, Confidence, ConfidenceRT, EstimatedThreshold,
                    EstimatedSlope, nTrials, session, id), ~ as.numeric(na_if(as.character(.x), "n/a")))) %>%
    filter(session == ses,
           !id %in% tech_error_ids,
           DecisionProvided, Decision %in% c("More", "Less")) %>%
    mutate(x          = Alpha,
           y          = as.integer(Decision == "More"),
           confidence = if_else(RatingProvided, Confidence / 100, NA_real_),
           s          = as.integer(factor(participant_id))) %>%
    select(s, participant_id, id, cohort, session, Modality, nTrials, StaircaseType, x, y, ResponseCorrect,
           confidence, DecisionRT, ConfidenceRT, listenBPM, responseBPM, EstimatedThreshold, EstimatedSlope) %>%
    arrange(s, nTrials)
}

# hrd_data <- prep_data(read.csv(here::here("data", "hierarchical-interoception", "raw_hrd.csv")), ses = 1)
