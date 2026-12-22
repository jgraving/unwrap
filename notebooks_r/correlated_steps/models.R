# Correlated steps: the models refitted on thinned steps.
#
# Sourced by notebooks_r/correlated_steps/correlated_steps.ipynb.
# R twin of notebooks/correlated_steps/models.py. Each refit uses the
# model, priors, sampler settings and seed of the study's R notebook, applied
# to a thinned step table (hac_thin):
#
#   locust density-order  hier_formula / hier_priors of
#                         notebooks_r/locust_marching/posthoc.R; seed 123,
#                         iter 9000, warmup 2000, adapt_delta 0.97;
#   locust mixture        locust_decision.ipynb cells 17-20; seed 42,
#                         iter 8000, warmup 4000, adapt_delta 0.9,
#                         max_treedepth 12;
#   bat vMU               bat_homing.ipynb cells 39 and 44; seed 123,
#                         iter 4000, warmup 2000, adapt_delta 0.97, the
#                         notebook's data-derived inits;
#   zebra                 zebra_formula / zebra_priors / zebra_init of
#                         notebooks_r/zebra_group_escape/posthoc.R; seed 42,
#                         iter 4000, warmup 2000, adapt_delta 0.95.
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
    # init = 0: at the study's default random inits (seed 123), chain 3 of
    # this refit stayed in a mode with the mean-direction coefficients near
    # 5 pi (b_Intercept 15.7, b_t_density 18.7, b_t_order 15.7 against
    # -0.004, -0.18, -0.02 in chains 1, 2 and 4; lp__ -17303 against -17176):
    # R-hat 1.5283 (b_t_order), bulk ESS 7.1 (b_t_density), 0 divergences.
    # Starting every chain at zero on the unconstrained scale is the one
    # change tested; see the PR for its gates.
    hac_r_locust_density_hier_every2 = list(study = "locust_marching",
      model = "t_density * t_order", every = 2L, offset = 0L, init = 0),
    hac_r_locust_density_hier_every2_other = list(study = "locust_marching",
      model = "t_density * t_order", every = 2L, offset = 1L)),
  # init = 0 for "Density + Order" on every third step, for the same reason:
  # at the default inits chain 1 stayed in a mode with b_Intercept -17.3,
  # b_t_density -9.5, b_t_order -7.9 and b_kappa_Intercept -1.6 (0.01,
  # -0.07, -0.007 and 0.47 in chains 2-4; lp__ -13523 against -11904):
  # R-hat 1.5286 (b_kappa_t_order), bulk ESS 7, 0 divergences.
  setNames(lapply(HAC_CANDIDATES, function(rhs) c(list(study = "locust_marching",
      model = rhs, every = 3L, offset = 0L),
      if (rhs == "t_density + t_order") list(init = 0))),
    paste0("hac_r_locust_density_hier_", vapply(HAC_CANDIDATES, hac_candidate_tag,
                                                character(1)), "_every3")),
  list(
    hac_r_locust_direction_bimodal_every2 = list(study = "locust_decision",
      model = "bimodal", every = 2L, offset = 0L),
    # On the bat table that keeps the lake steps whose field ray misses the
    # lake (13,573 steps, bat_homing #376).
    hac_r_bats_vmu_h2_every2 = list(study = "bat_homing", model = "vmu", every = 2L,
      offset = 0L),
    hac_r_zebra_masked5m_k3_log_lin_align01_M2_every2 = list(study = "zebra_group_escape",
      model = "+ neighbor alignment", every = 2L, offset = 0L)))

HAC_SAMPLERS <- list(
  locust_marching = list(seed = 123, iter = 9000L, warmup = 2000L,
                          control = list(adapt_delta = 0.97)),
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
  set_prior("target += lognormal_lpdf(kmu_one | log(30), 0.1)", check = FALSE) +
  set_prior("target += lognormal_lpdf(kmu_two | log(30), 0.1)", check = FALSE) +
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
  set_prior("target += lognormal_lpdf(kmu_tag | log(30), 0.1)", check = FALSE) +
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
  tm <- tapply(df$HeadingRadians, df$treatment, circ_mean)
  mu0 <- as.numeric(tm[levels(df$treatment)[1]])
  mutreat <- as.numeric(mod_circular(tm[levels(df$treatment)[-1]] - mu0))
  tag_mean <- tapply(df$HeadingRadians, df$tag, circ_mean)
  tag_treatment <- vapply(levels(df$tag), function(t)
    unique(as.character(df$treatment[df$tag == t])), character(1))
  mutag <- as.numeric(mod_circular(tag_mean[levels(df$tag)] - mu0 -
    c(0, mutreat)[match(tag_treatment, levels(df$treatment))]))
  lapply(seq_len(chains), function(k) {
    set.seed(seed + k)
    j <- function(n) runif(n, -0.08, 0.08)
    list(b_mu0 = mu0 + j(1), b_mutreat = mutreat + j(3),
         b_mutag = mutag + j(length(mutag)), kmu_tag = 30)
  })
}

# The brm() arguments of refit `name` on the thinned table `df`.
hac_model_args <- function(name, df, chains = 4L) {
  r <- HAC_REFITS[[name]]
  s <- HAC_SAMPLERS[[r$study]]
  common <- list(data = df, backend = "cmdstanr", chains = chains, cores = chains,
                 iter = s$iter, warmup = s$warmup, seed = s$seed, control = s$control,
                 refresh = 0)
  spec <- switch(r$study,
    locust_marching = list(formula = hier_formula(r$model), prior = hier_priors(r$model),
                            stanvars = stan_unwrap_fun + modulo_circular_fun),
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
           init = lapply(seq_len(chains), function(k)
             zebra_init(zname, nlevels(df$Track), s$seed + k)))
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

# What varies between the refits: each is its study's own model, priors,
# sampler settings and seed on a thinned step table (every `every`-th step
# from `offset`); `init = 0` marks the refits that start every chain at zero.
hac_refit_table <- function(refits = names(HAC_REFITS)) {
  do.call(rbind, lapply(refits, function(n) {
    r <- HAC_REFITS[[n]]
    data.frame(refit = n, study = r$study, model = r$model,
               steps_kept = paste0("every ", r$every, if (r$offset) paste(" from", r$offset) else ""),
               change = if (!is.null(r$init)) "init = 0" else "-")
  }))
}

# The refits on every second step, by study.
HAC_EVERY2 <- c(locust_marching = "hac_r_locust_density_hier_every2",
                locust_decision = "hac_r_locust_direction_bimodal_every2",
                bat_homing = "hac_r_bats_vmu_h2_every2",
                zebra_group_escape = "hac_r_zebra_masked5m_k3_log_lin_align01_M2_every2")
