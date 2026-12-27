# Beetle light pollution: the Stan code, checks and initial values of the four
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
# R-hat/ESS although each is converged. The anchors are circular means of the
# data (of all beetles, and of each beetle), with jitter too small to cross a
# seam. `model` is "none" (no light terms), "turn" (a turn per beetle),
# "per_treatment" (directions pooled in each condition) or "light_on" (pooled
# with the light on only). Initial values change only the sampler's path, never
# the posterior.
beetle_inits <- function(data, chains, seed,
                         model = c("light_on", "none", "turn", "per_treatment")) {
  model <- match.arg(model)
  individual_means <- function(rows)
    as.numeric(tapply(data$HeadingRadians[rows], data$Individual[rows], circular_mean))
  group_mean <- function(rows) as.numeric(circular_mean(data$HeadingRadians[rows]))
  every <- rep(TRUE, nrow(data))
  off <- data$Light == 0
  on <- data$Light == 1
  anchors <- switch(model,
    none = list(b_beta0 = group_mean(every),
                b_bias0 = wrap_pi(individual_means(every) - group_mean(every))),
    turn = {
      beta1 <- wrap_pi(group_mean(on) - group_mean(off))
      list(b_beta0 = group_mean(off), b_beta1 = beta1,
           b_bias0 = wrap_pi(individual_means(off) - group_mean(off)),
           b_turn = wrap_pi(individual_means(on) - individual_means(off) - beta1))
    },
    per_treatment = list(b_beta0 = group_mean(off),
                         b_beta1 = wrap_pi(group_mean(on) - group_mean(off)),
                         b_boff = wrap_pi(individual_means(off) - group_mean(off)),
                         b_bon = wrap_pi(individual_means(on) - group_mean(on))),
    light_on = {
      stopifnot(abs(group_mean(on)) < pi - 0.2)
      list(b_thetaoff = individual_means(off), b_betaon = group_mean(on),
           b_bon = wrap_pi(individual_means(on) - group_mean(on)))
    })
  concentrations <- switch(model, none = "kmu_intercept",
    turn = c("kmu_intercept", "kmu_turn"), per_treatment = c("kmu_off", "kmu_on"),
    light_on = "kmu_on")
  stopifnot(all(is.finite(unlist(anchors))))
  lapply(seq_len(chains), function(k) {
    set.seed(seed + k)
    c(lapply(anchors, function(v) as.array(v + runif(length(v), -0.08, 0.08))),
      setNames(as.list(rep(30, length(concentrations))), concentrations))
  })
}
