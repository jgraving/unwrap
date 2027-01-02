# Correlated steps: the models refitted on thinned steps.
#
# Sourced by notebooks_r/correlated_steps/correlated_steps.ipynb.
# R twin of notebooks/correlated_steps/models.py. Each refit uses the
# model, priors, sampler settings and seed of the study's R notebook, applied
# to a thinned step table (hac_thin):
#
#   locust density-order  the full model of
#                         notebooks_r/locust_marching/direction_agreement.stan, with
#                         the settings DIRECTION_AGREEMENT of direction_agreement.R: seed
#                         123, iter 6000, warmup 2000, adapt_delta 0.95;
#   locust mixture        locust_decision.ipynb cells 17-20; seed 42,
#                         iter 8000, warmup 4000, adapt_delta 0.9,
#                         max_treedepth 12;
#   bat vMU               bat_homing.ipynb cells 39 and 44; seed 123,
#                         iter 4000, warmup 2000, adapt_delta 0.97, the
#                         notebook's data-derived inits;
#   zebra                 the full model of notebooks_r/zebra_group_escape/consensus.R
#                         (ZEBRA_FULL: zebra_formula, zebra_priors); seed 42,
#                         iter 4000, warmup 2000, adapt_delta 0.95. A kept step keeps
#                         the heading of the step just before it, also when that step
#                         is left out.
#
# The mixture and bat model definitions live inside their notebooks, so they
# are repeated here; the locust density-order and zebra models are sourced.

HAC_CANDIDATES <- c("Intercept-only" = "1", "Density" = "t_density",
  "Order" = "t_order", "Density + Order" = "t_density + t_order",
  "Density x Order" = "t_density * t_order")

hac_candidate_tag <- function(rhs) {
  if (rhs == "1") return("intercept")
  gsub("+", "p", gsub("*", "x", gsub(" ", "", rhs), fixed = TRUE), fixed = TRUE)
}

# name -> study, model, every, offset (the Python twin's REFITS, with an
# `hac_r_` prefix on the fit-cache names).
HAC_REFITS <- c(
  list(
    hac_r_locust_density_own_direction_every2 = list(study = "locust_marching",
      model = "t_density * t_order", every = 2L, offset = 0L),
    hac_r_locust_density_own_direction_every2_other = list(study = "locust_marching",
      model = "t_density * t_order", every = 2L, offset = 1L)),
  # The five candidates on every third step (leave-one-individual-out ranking).
  setNames(lapply(HAC_CANDIDATES, function(rhs) list(study = "locust_marching",
      model = rhs, every = 3L, offset = 0L)),
    paste0("hac_r_locust_density_own_direction_", vapply(HAC_CANDIDATES, hac_candidate_tag,
                                                         character(1)), "_every3")),
  list(
    hac_r_locust_direction_bimodal_every2 = list(study = "locust_decision",
      model = "bimodal", every = 2L, offset = 0L),
    # On the bat table that keeps the lake steps whose field ray misses the
    # lake (13,573 steps, bat_homing #376).
    hac_r_bats_vmu_h2_every2 = list(study = "bat_homing", model = "vmu", every = 2L,
      offset = 0L),
    hac_r_zebra_full_model_every2 = list(study = "zebra_group_escape",
      model = ZEBRA_FULL, every = 2L, offset = 0L)))

HAC_SAMPLERS <- list(
  locust_marching = list(seed = 123, iter = 6000L, warmup = 2000L),
  locust_decision = list(seed = 42L, iter = 8000L, warmup = 4000L,
                         control = list(adapt_delta = 0.9, max_treedepth = 12)),
  bat_homing = list(seed = 123, iter = 4000L, warmup = 2000L,
                    control = list(adapt_delta = 0.97)),
  zebra_group_escape = list(seed = 42, iter = 4000L, warmup = 2000L,
                            control = list(adapt_delta = 0.95)))

# --- locust direction-choice mixture (locust_decision.ipynb cells 17-20) ---
hac_locust_mix <- custom_family("locust_mix",
  dpars = c("mu", "mutwo", "kappa", "kappatwo", "eta"),
  links = c("identity", "identity", "softplus", "softplus", "identity"),
  lb = c(NA, NA, 0, 0, NA), vars = "first_component", type = "real")
hac_vm_functions <- modulo_circular_fun + stan_unwrap_fun + stanvar(scode = "
  real locust_vm_lpdf(real y, real mu, real kappa) {
    return unwrap_von_mises_lpdf(y | mu, kappa);
  }
  real unwrap_von_mises_vect_lpdf(vector y, real mu, real kappa) {
    real lp = 0;
    for (i in 1:num_elements(y)) lp += unwrap_von_mises_lpdf(y[i] | mu, kappa);
    return lp;
  }
", block = "functions")
hac_mix_stanvars <- hac_vm_functions + stanvar(scode = "
  real locust_mix_lpdf(real y, real mu, real mutwo, real kappa,
                       real kappatwo, real eta, real first_component) {
    array[2] real means = {mu, mutwo};
    array[2] real concentrations = {kappa, kappatwo};
    int first = first_component == 1 ? 1 : 2;
    int second = 3 - first;
    real sorted_eta = first == 1 ? eta : -eta;
    return log_sum_exp(
      log_inv_logit(sorted_eta) +
        unwrap_von_mises_lpdf(y | means[first], concentrations[first]),
      log_inv_logit(-sorted_eta) +
        unwrap_von_mises_lpdf(y | means[second], concentrations[second]));
  }
", block = "functions") +
  stanvar(scode = "real<lower=0> kmu_one; real<lower=0> kmu_two;", block = "parameters") +
  stanvar(scode = "
  real first_component = modulo_circular(b_popone[1]) <= modulo_circular(b_poptwo[1]) ? 1 : 2;
", block = "tparameters")
hac_mix_form <- bf(direction ~ mu,
  nlf(mu ~ popone + devone), nlf(mutwo ~ poptwo + devtwo),
  popone ~ 1, poptwo ~ 1, devone ~ 0 + animal, devtwo ~ 0 + animal,
  kappa ~ 0 + Intercept + (1 | animal), kappatwo ~ 0 + Intercept + (1 | animal),
  eta ~ 0 + Intercept + (1 | animal), family = hac_locust_mix)
hac_mix_priors <- (
  set_prior("target += unwrap_von_mises_lpdf(b_popone[1] | 0, 1e-6)", check = FALSE) +
  set_prior("target += unwrap_von_mises_lpdf(b_poptwo[1] | 0, 1e-6)", check = FALSE) +
  set_prior("target += unwrap_von_mises_vect_lpdf(b_devone | 0, kmu_one)", check = FALSE) +
  set_prior("target += unwrap_von_mises_vect_lpdf(b_devtwo | 0, kmu_two)", check = FALSE) +
  set_prior("target += lognormal_lpdf(kmu_one | log(30), 0.3)", check = FALSE) +
  set_prior("target += lognormal_lpdf(kmu_two | log(30), 0.3)", check = FALSE) +
  prior("normal(log(exp(2) - 1), 0.5)", class = "b", coef = "Intercept", dpar = "kappa") +
  prior("normal(log(exp(2) - 1), 0.5)", class = "b", coef = "Intercept", dpar = "kappatwo") +
  prior("normal(0, 1.5)", class = "sd", dpar = "kappa") +
  prior("normal(0, 1.5)", class = "sd", dpar = "kappatwo") +
  prior("normal(0, 0.5)", class = "b", coef = "Intercept", dpar = "eta") +
  prior("normal(0, 3)", class = "sd", dpar = "eta"))

# --- bat von Mises-uniform mixture (bat_homing.ipynb cells 39 and 44) ---
hac_unwrap_vmu <- custom_family("unwrap_vmu", dpars = c("mu", "kappa", "pgoal"),
  links = c("identity", "softplus", "logit"),
  lb = c(NA, 0, 0), ub = c(NA, NA, 1), type = "real")
hac_vmu_stanvars <- stan_unwrap_fun + modulo_circular_fun + stanvar(scode = "
  real unwrap_von_mises_vect_lpdf(vector y, real mu, real kappa) {
    real lp = 0;
    for (i in 1:num_elements(y)) lp += unwrap_von_mises_lpdf(y[i] | mu, kappa);
    return lp;
  }
", block = "functions") + stanvar(scode = "
  real unwrap_vmu_lpdf(real y, real mu, real kappa, real pgoal) {
    return log_mix(pgoal, unwrap_von_mises_lpdf(y | mu, kappa), -log(2*pi()));
  }
  real unwrap_vmu_rng(real mu, real kappa, real pgoal) {
    if (bernoulli_rng(pgoal)) return unwrap_von_mises_rng(mu, kappa);
    return uniform_rng(-pi(), pi());
  }
", block = "functions") + stanvar(scode = "real<lower=0> kmu_tag;", block = "parameters")
hac_vmu_form <- bf(HeadingRadians ~ mu,
  nlf(mu ~ mu0 + mutreat + mutag), mu0 ~ 1, mutreat ~ 0 + treat2 + treat3 + treat4,
  mutag ~ 0 + tag,
  kappa ~ 0 + Intercept + treat2 + treat3 + treat4 + (1 | tag),
  pgoal ~ 0 + Intercept + treat2 + treat3 + treat4 + (1 | tag),
  family = hac_unwrap_vmu)
hac_vmu_priors <- (
  set_prior("target += unwrap_von_mises_lpdf(b_mu0[1] | 0, 1)", check = FALSE) +
  set_prior("target += unwrap_von_mises_vect_lpdf(b_mutreat | 0, 2)", check = FALSE) +
  set_prior("target += unwrap_von_mises_vect_lpdf(b_mutag | 0, kmu_tag)", check = FALSE) +
  set_prior("target += lognormal_lpdf(kmu_tag | log(30), 0.5)", check = FALSE) +
  prior("normal(log(exp(5) - 1), 1)", class = "b", coef = "Intercept", dpar = "kappa") +
  prior("normal(0, 1)", class = "b", coef = "treat2", dpar = "kappa") +
  prior("normal(0, 1)", class = "b", coef = "treat3", dpar = "kappa") +
  prior("normal(0, 1)", class = "b", coef = "treat4", dpar = "kappa") +
  prior("normal(0, 1)", class = "sd", dpar = "kappa") +
  prior("normal(log(0.8 / 0.2), 1)", class = "b", coef = "Intercept", dpar = "pgoal") +
  prior("normal(0, 1)", class = "b", coef = "treat2", dpar = "pgoal") +
  prior("normal(0, 1)", class = "b", coef = "treat3", dpar = "pgoal") +
  prior("normal(0, 1)", class = "b", coef = "treat4", dpar = "pgoal") +
  prior("normal(0, 1)", class = "sd", dpar = "pgoal"))

# The notebook's inits (cell 44): every chain starts in one 2*pi class, at
# the circular means of the data, with jitter too small to cross the seam.
hac_vmu_init <- function(df, chains, seed) {
  tm <- tapply(df$HeadingRadians, df$treatment, circular_mean)
  mu0 <- as.numeric(tm[levels(df$treatment)[1]])
  mutreat <- as.numeric(wrap_pi(tm[levels(df$treatment)[-1]] - mu0))
  tag_mean <- tapply(df$HeadingRadians, df$tag, circular_mean)
  tag_treatment <- vapply(levels(df$tag), function(t)
    unique(as.character(df$treatment[df$tag == t])), character(1))
  mutag <- as.numeric(wrap_pi(tag_mean[levels(df$tag)] - mu0 -
    c(0, mutreat)[match(tag_treatment, levels(df$treatment))]))
  lapply(seq_len(chains), function(k) {
    set.seed(seed + k)
    j <- function(n) runif(n, -0.08, 0.08)
    list(b_mu0 = mu0 + j(1), b_mutreat = mutreat + j(3),
         b_mutag = mutag + j(length(mutag)), kmu_tag = 30)
  })
}

# The brm() arguments of refit `name` on the thinned table `df` (not the locust
# density-order model, which is a Stan program: hac_load_or_fit).
hac_model_args <- function(name, df, chains = 4L) {
  r <- HAC_REFITS[[name]]
  s <- HAC_SAMPLERS[[r$study]]
  common <- list(data = df, backend = "cmdstanr", chains = chains, cores = chains,
                 iter = s$iter, warmup = s$warmup, seed = s$seed, control = s$control,
                 refresh = 0)
  spec <- switch(r$study,
    locust_decision = list(formula = hac_mix_form, prior = hac_mix_priors,
                           stanvars = hac_mix_stanvars),
    bat_homing = list(formula = hac_vmu_form, prior = hac_vmu_priors,
                      stanvars = hac_vmu_stanvars,
                      init = hac_vmu_init(df, chains, s$seed)),
    zebra_group_escape = {
      zname <- r$model
      stopifnot(zname %in% names(ZEBRA_MODELS))
      list(formula = zebra_formula(zname), prior = zebra_priors(zname),
           stanvars = zebra_stanvars(zname),
           init = 0.5)
    })
  if (!is.null(r$init)) spec$init <- r$init
  c(spec, common)
}

# The columns of the thinned table each model reads (hashed into the fit
# cache, so a change in the thinning or in the data is a cache miss).
hac_model_columns <- function(name, df) {
  study <- HAC_REFITS[[name]]$study
  cols <- switch(study,
    locust_marching = c("animal_id", "y", "t_density", "t_order"),
    locust_decision = c("animal", "direction"),
    bat_homing = c("tag", "treatment", "treat2", "treat3", "treat4", "HeadingRadians"),
    zebra_group_escape = setdiff(names(df), c("animal", "run", "pos")))
  df[cols]
}

# The model names of HAC_REFITS and HAC_CANDIDATES in words.
HAC_MODEL_LABELS <- c("1" = "No predictors", "t_density" = "Density", "t_order" = "Order",
  "t_density + t_order" = "Density + Order", "t_density * t_order" = "Density × Order",
  "bimodal" = "Two directions per individual", "vmu" = "von Mises–uniform mixture",
  "+ neighbor distance" = "Full model",
  "Intercept-only" = "No predictors", "Density" = "Density", "Order" = "Order",
  "Density + Order" = "Density + Order", "Density x Order" = "Density × Order")

# The refits, one row each: the study, the model, the steps it was fitted to and
# the name of the saved fit.
hac_refit_table <- function(refits = names(HAC_REFITS)) {
  every <- c("all", "every 2nd", "every 3rd")
  do.call(rbind, lapply(refits, function(n) {
    r <- HAC_REFITS[[n]]
    data.frame(study = HAC_STUDIES[r$study, "title"], model = HAC_MODEL_LABELS[[r$model]],
               steps = paste0(every[r$every], if (r$offset) ", the other half" else ""),
               "saved fit" = n, check.names = FALSE)
  }))
}

# The refits on every second step, by study.
HAC_EVERY2 <- c(locust_marching = "hac_r_locust_density_own_direction_every2",
                locust_decision = "hac_r_locust_direction_bimodal_every2",
                bat_homing = "hac_r_bats_vmu_h2_every2",
                zebra_group_escape = "hac_r_zebra_full_model_every2")
