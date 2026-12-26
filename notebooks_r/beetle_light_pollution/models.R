# Beetle light pollution: the Stan code, checks and initial values of the two
# brms models.
#
# Sourced by notebooks_r/beetle_light_pollution/beetle_light_pollution.ipynb,
# which writes the formulas and priors.

# The Stan pieces the direction priors need: a positive concentration
# parameter for each direction-offset vector (`kmu`, e.g. "kmu_intercept")
# and the vectorised von Mises log density those priors use.
beetle_direction_stanvars <- function(kmu) {
  stanvar(scode = paste0(paste0("  real<lower=0> ", kmu, ";", collapse = "\n"), "\n"),
          block = "parameters") + stanvar(scode = "
  real unwrap_von_mises_vect_lpdf(vector y, real mu, real kappa) {
    real lp = 0;
    for (i in 1:num_elements(y)) {
      lp += unwrap_von_mises_lpdf(y[i] | mu, kappa);
    }
    return lp;
  }
", block = "functions")
}

# Checks the generated Stan of the treatment model before sampling: every
# direction coefficient is an unconstrained real (the identity-link geometry
# of the Python twin: periodic von Mises priors, no +-pi bounds), no uniform
# box prior is used, and the direction priors appear as target terms.
beetle_check_stancode <- function(formula, data, prior, stanvars) {
  code <- make_stancode(formula, data = data, prior = prior, stanvars = stanvars)
  stopifnot(grepl("vector[K_thetaoff] b_thetaoff;", code, fixed = TRUE),
            grepl("vector[K_betaon] b_betaon;", code, fixed = TRUE),
            grepl("vector[K_bon] b_bon;", code, fixed = TRUE),
            !grepl("uniform_lpdf", code, fixed = TRUE),
            grepl("real<lower=0> kmu_on;", code, fixed = TRUE),
            grepl("unwrap_von_mises_vect_lpdf(b_thetaoff | 0, 1e-6)", code, fixed = TRUE),
            grepl("unwrap_von_mises_vect_lpdf(b_bon | 0, kmu_on)", code, fixed = TRUE))
  invisible(code)
}

# Initial values that start every chain in one 2*pi class of the direction
# coefficients. The priors and the likelihood depend on them only modulo
# 2*pi, so the posterior is a countable family of equivalent classes
# separated by high barriers, and chains in different classes fail sine
# R-hat/ESS although each is converged. The anchors come from the data:
# each beetle's light-off direction = its light-off circular mean, the
# light-on population direction = the light-on circular mean, and each
# beetle's light-on offset = its wrapped light-on mean minus that, with
# jitter too small to cross a seam. `light = FALSE` gives the baseline
# model's (no light terms). Initial values change only the sampler's path,
# never the posterior.
beetle_inits <- function(data, chains, seed, light = TRUE) {
  if (!light) {
    mu_ind <- as.numeric(tapply(data$HeadingRadians, data$Individual, circular_mean))
    anchor <- as.numeric(circular_mean(data$HeadingRadians))
    return(lapply(seq_len(chains), function(k) {
      set.seed(seed + k)
      j <- function(n) runif(n, -0.08, 0.08)
      list(b_beta0 = as.numeric(anchor + j(1)),
        b_bias0 = as.numeric(wrap_pi(mu_ind - anchor) + j(length(mu_ind))),
        kmu_intercept = 30)
    }))
  }
  off <- data$Light == 0
  on <- data$Light == 1
  g_off_ind <- as.numeric(tapply(data$HeadingRadians[off], data$Individual[off], circular_mean))
  g_on_ind <- as.numeric(tapply(data$HeadingRadians[on], data$Individual[on], circular_mean))
  on_anchor <- as.numeric(circular_mean(data$HeadingRadians[on]))
  stopifnot(length(g_off_ind) == length(levels(data$Individual)),
    length(g_on_ind) == length(levels(data$Individual)),
    abs(on_anchor) < pi - 0.2)
  lapply(seq_len(chains), function(k) {
    set.seed(seed + k)
    j <- function(n) runif(n, -0.08, 0.08)
    list(b_thetaoff = as.numeric(g_off_ind + j(length(g_off_ind))),
      b_betaon = as.numeric(on_anchor + j(1)),
      b_bon = as.numeric(wrap_pi(g_on_ind - on_anchor) + j(length(g_on_ind))),
      kmu_on = 30)
  })
}
