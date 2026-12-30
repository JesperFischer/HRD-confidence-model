# Psi (Kontsevich & Tyler, 1999) as the HRD task runs it: an R copy of PsychoPy's PsiHandler (psychopy/contrib/psi.py), for
# all subjects at once. Settings: psi_settings in settings.R.
#   p(second faster | x) = delta / 2 + (1 - delta) Phi((x - alpha) / beta)
# Each subject's posterior lives on an (alpha, beta) grid (threshold, slope) with a uniform prior; the next stimulus is the
# one with the lowest expected posterior entropy. With L = p(second | alpha, beta, x) and w the posterior, the expected
# entropy of stimulus x is, up to a constant, EH(x) = -sum_i w_i M_i(x) + p(x) log p(x) + (1 - p(x)) log(1 - p(x)),
# p(x) = sum_i w_i L_i(x), M = L log L + (1 - L) log(1 - L).

psi_setup <- function(settings, n_subj) {
  params <- expand_grid(alpha = settings$alpha_grid, beta = settings$beta_grid)
  p_one  <- settings$delta / 2 + (1 - settings$delta) *
    pnorm(outer(params$alpha, settings$stim_grid, function(alpha, x) x - alpha) / params$beta)

  list(stim_grid = settings$stim_grid,
       p_one     = p_one,                                              # (alpha, beta) x stimuli
       m_entropy = p_one * log(p_one) + (1 - p_one) * log(1 - p_one),
       posterior = matrix(1 / nrow(params), nrow(params), n_subj))     # (alpha, beta) x subjects
}

# every subject's next stimulus
psi_next <- function(psi) {
  p_one <- crossprod(psi$p_one, psi$posterior)                         # stimuli x subjects
  expected_entropy <- -crossprod(psi$m_entropy, psi$posterior) + p_one * log(p_one) + (1 - p_one) * log(1 - p_one)
  psi$stim_grid[apply(expected_entropy, 2, which.min)]
}

# Bayesian update after every subject's stimulus x (a value of stim_grid) and response (1 = second faster, 0)
psi_update <- function(psi, x, response) {
  p_one      <- psi$p_one[, match(x, psi$stim_grid), drop = FALSE]
  likelihood <- sweep(sweep(p_one, 2, 2 * response - 1, "*"), 2, 1 - response, "+")    # p_one after 1, 1 - p_one after 0
  posterior  <- psi$posterior * likelihood
  psi$posterior <- sweep(posterior, 2, colSums(posterior), "/")
  psi
}
