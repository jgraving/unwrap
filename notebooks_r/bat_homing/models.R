# Bats (Goldshtein): the von Mises GLMM and the von Mises-uniform mixture,
# as the cached fits were sampled.
#
# Sourced by notebooks_r/bat_homing/bat_homing.ipynb, which writes the
# models out. The loaders check that a written model generates the Stan program
# of its saved fit: for the first two models against the references here, and for
# the mixtures with fewer effects of the treatments against the saved program.
# Also the Stan pieces, the structural checks of the generated programs, the
# initial values and the fit-data check.

# --- Stan pieces --------------------------------------------------------
vector_vm <- stanvar(scode = "
  real unwrap_von_mises_vect_lpdf(vector y, real mu, real kappa) {
    real lp = 0;
    for (i in 1:num_elements(y)) lp += unwrap_von_mises_lpdf(y[i] | mu, kappa);
    return lp;
  }
", block = "functions")
base_stanvars <- stan_unwrap_fun + modulo_circular_fun + vector_vm

# The mixture family: the directed von Mises and the EXACT uniform circle
# (-log(2*pi)), no near-uniform approximation.
unwrap_vmu <- custom_family("unwrap_vmu", dpars = c("mu", "kappa", "pgoal"),
  links = c("identity", "softplus", "logit"),
  lb = c(NA, 0, 0), ub = c(NA, NA, 1), type = "real")
mixture_functions <- stanvar(scode = "
  real unwrap_vmu_lpdf(real y, real mu, real kappa, real pgoal) {
    return log_mix(pgoal, unwrap_von_mises_lpdf(y | mu, kappa), -log(2*pi()));
  }
  real unwrap_vmu_rng(real mu, real kappa, real pgoal) {
    if (bernoulli_rng(pgoal)) return unwrap_von_mises_rng(mu, kappa);
    return uniform_rng(-pi(), pi());
  }
", block = "functions")
mixture_hyper <- stanvar(scode = "real<lower=0> kmu_tag;", block = "parameters")
mix_stanvars <- base_stanvars + mixture_functions + mixture_hyper

# --- reference models ---------------------------------------------------
bat_vm_formula <- function() {
  bf(HeadingRadians ~ mu,
    nlf(mu ~ beta0 + tagshift),
    beta0 ~ 0 + Intercept + treat2 + treat3 + treat4,
    tagshift ~ 0 + (1 | tag),
    kappa ~ 0 + Intercept + treat2 + treat3 + treat4 + (1 | tag),
    family = unwrap_von_mises)
}
bat_vm_priors <- function() {
  (
    # The direction coefficients are unconstrained reals, matching the
    # Python twin's identity-link parameterization: its von Mises coefficient
    # priors are periodic over the real line and carry no +-pi bounds; a
    # uniform prior is NOT used (bounded uniform boxes pin NUTS chains
    # against the +-pi walls). Each coefficient's prior is its von Mises
    # log density, added as an explicit target term.
    set_prior("target += unwrap_von_mises_lpdf(b_beta0[1] | 0, 1)", check = FALSE) +
    set_prior("target += unwrap_von_mises_vect_lpdf(b_beta0[2:4] | 0, 2)", check = FALSE) +
    prior("normal(0, 0.18257418583505536)", class = "sd", nlpar = "tagshift") +
    prior("normal(log(exp(3) - 1), 1)", class = "b", coef = "Intercept", dpar = "kappa") +
    prior("normal(0, 1)", class = "b", coef = "treat2", dpar = "kappa") +
    prior("normal(0, 1)", class = "b", coef = "treat3", dpar = "kappa") +
    prior("normal(0, 1)", class = "b", coef = "treat4", dpar = "kappa") +
    prior("normal(0, 1)", class = "sd", dpar = "kappa")
  )
}
bat_mix_formula <- function() {
  bf(HeadingRadians ~ mu,
    nlf(mu ~ mu0 + mutreat + mutag),
    mu0 ~ 1,
    mutreat ~ 0 + treat2 + treat3 + treat4,
    mutag ~ 0 + tag,
    kappa ~ 0 + Intercept + treat2 + treat3 + treat4 + (1 | tag),
    pgoal ~ 0 + Intercept + treat2 + treat3 + treat4 + (1 | tag),
    family = unwrap_vmu)
}
bat_mix_priors <- function() {
  (
    # The direction coefficients are unconstrained reals, matching the
    # Python twin's identity-link parameterization: its von Mises coefficient
    # priors are periodic over the real line and carry no +-pi bounds; a
    # uniform prior is NOT used (bounded uniform boxes pin NUTS chains
    # against the +-pi walls). Each coefficient's prior is its von Mises
    # log density, added as an explicit target term.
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
    prior("normal(0, 1)", class = "sd", dpar = "pgoal")
  )
}

# --- checks of the generated Stan programs ------------------------------
# The vM program: unbounded circular coefficients (no +-pi bounds or
# uniform factors), the von Mises coefficient-vector prior, and b_beta0 in
# the order Intercept, treat2, treat3, treat4. Stops unless form and prior
# generate the reference program; returns the Stan data.
bat_check_vm_stancode <- function(form, prior, df_track, stanvars = base_stanvars) {
  base_stan <- make_stancode(form, data = df_track, prior = prior, stanvars = stanvars)
  reference <- make_stancode(bat_vm_formula(), data = df_track, prior = bat_vm_priors(),
                             stanvars = base_stanvars)
  if (!identical(base_stan, reference))
    stop("the notebook's von Mises model does not generate bat_vm_formula()'s Stan program")
  stopifnot(grepl("vector[K_beta0] b_beta0;", base_stan, fixed = TRUE),
            !grepl("uniform_lpdf", base_stan, fixed = TRUE),
            grepl("unwrap_von_mises_vect_lpdf", base_stan, fixed = TRUE))
  base_standata <- make_standata(form, data = df_track, prior = prior, stanvars = stanvars)
  base_parameter_block <- regmatches(base_stan,
    regexpr("(?m)^parameters\\s*\\{[^}]*\\}", base_stan, perl = TRUE))
  base_parameter_block <- gsub("[[:space:]]", "", base_parameter_block)
  stopifnot(length(base_parameter_block) == 1L,
    # Unbounded circular coefficient vector: plain real vector (the
    # Python identity-link geometry), no +-pi bounds or uniform factors.
    grepl("vector[K_beta0]b_beta0;", base_parameter_block, fixed = TRUE),
    base_standata$K_beta0 == 4L,
    identical(colnames(base_standata$X_beta0),
      c("Intercept", "treat2", "treat3", "treat4")))
  base_standata
}

# The mixture program: log_mix of the directed von Mises and the uniform
# circle, unbounded circular coefficient vectors, kmu_tag, and the
# coefficient order b_mu0 (Intercept), b_mutreat (treat2..4), b_mutag (one
# per tag, in levels(df_track$tag) order).
bat_check_mix_stancode <- function(form, prior, df_track, stanvars = mix_stanvars) {
  mix_stan <- make_stancode(form, data = df_track, prior = prior, stanvars = stanvars)
  reference <- make_stancode(bat_mix_formula(), data = df_track, prior = bat_mix_priors(),
                             stanvars = mix_stanvars)
  if (!identical(mix_stan, reference))
    stop("the notebook's mixture does not generate bat_mix_formula()'s Stan program")
  stopifnot(grepl("log_mix(pgoal", mix_stan, fixed = TRUE),
            grepl("kmu_tag", mix_stan, fixed = TRUE),
            grepl("target += unwrap_vmu_lpdf", mix_stan, fixed = TRUE))
  mix_standata <- make_standata(form, data = df_track, prior = prior, stanvars = stanvars)
  mix_parameter_block <- regmatches(mix_stan,
    regexpr("(?m)^parameters\\s*\\{[^}]*\\}", mix_stan, perl = TRUE))
  mix_parameter_block <- gsub("[[:space:]]", "", mix_parameter_block)
  stopifnot(length(mix_parameter_block) == 1L,
    # Unbounded circular coefficient vectors: plain real vectors (the
    # Python identity-link geometry), no +-pi bounds or uniform factors.
    all(vapply(c("mu0", "mutreat", "mutag"), function(p) {
      grepl(paste0("vector[K_", p, "]b_", p, ";"), mix_parameter_block, fixed = TRUE)
    }, logical(1))),
    !grepl("uniform_lpdf", mix_stan, fixed = TRUE),
    grepl("real<lower=0>kmu_tag;", mix_parameter_block, fixed = TRUE),
    mix_standata$K_mu0 == 1L, mix_standata$K_mutreat == 3L,
    mix_standata$K_mutag == nlevels(df_track$tag),
    identical(colnames(mix_standata$X_mu0), "Intercept"),
    identical(colnames(mix_standata$X_mutreat), c("treat2", "treat3", "treat4")),
    isTRUE(all.equal(mix_standata$X_mutag,
      model.matrix(~ 0 + tag, data = df_track), check.attributes = FALSE)))
  mix_standata
}

# --- initial values -----------------------------------------------------
# Unbounded angular coefficients carry 2*pi-equivalent posterior wrap
# classes when heading sums straddle the seam. Seed all chains in one
# class with data-derived anchors and jitter too small to cross a seam.
# Jitter is added AFTER wrapping; initialization changes only the sampler
# path, never the posterior.

# vM: b_beta0 only; Gaussian tagshift effects and all kappa parameters
# keep CmdStan defaults.
bat_vm_inits <- function(df_track, base_standata, chains, seed) {
  base_treat_mean <- tapply(df_track$HeadingRadians, df_track$treatment, circular_mean)
  mu_anchor <- as.numeric(base_treat_mean[levels(df_track$treatment)[1]])
  treat_anchor <- as.numeric(wrap_pi(
    base_treat_mean[levels(df_track$treatment)[-1]] - mu_anchor))
  stopifnot(length(base_treat_mean) == nlevels(df_track$treatment),
    length(treat_anchor) == 3L,
    length(c(mu_anchor, treat_anchor)) == base_standata$K_beta0,
    abs(mu_anchor) < pi - 0.2, all(abs(treat_anchor) < pi - 0.5))
  mk_init <- function(anchor_seed) {
    set.seed(anchor_seed)
    j <- function(n) runif(n, -0.08, 0.08)
    list(b_beta0 = as.numeric(c(mu_anchor, treat_anchor) + j(base_standata$K_beta0)))
  }
  lapply(seq_len(chains), function(k) mk_init(seed + k))
}

# vMU: b_mu0, b_mutreat, b_mutag, and kmu_tag (30, the middle of its
# LogNormal(log(30), 0.5) hyperprior); Gaussian individual-level effects and all
# kappa/pgoal parameters keep CmdStan defaults.
bat_mix_inits <- function(df_track, mix_standata, chains, seed) {
  mix_treat_mean <- tapply(df_track$HeadingRadians, df_track$treatment, circular_mean)
  mu0_anchor <- as.numeric(mix_treat_mean[levels(df_track$treatment)[1]])
  mutreat_anchor <- as.numeric(wrap_pi(
    mix_treat_mean[levels(df_track$treatment)[-1]] - mu0_anchor))
  tag_mean <- tapply(df_track$HeadingRadians, df_track$tag, circular_mean)
  tag_treatment <- vapply(levels(df_track$tag), function(tag_id) {
    treatment <- unique(as.character(df_track$treatment[df_track$tag == tag_id]))
    stopifnot(length(treatment) == 1L)
    treatment
  }, character(1))
  mutag_anchor <- as.numeric(wrap_pi(tag_mean[levels(df_track$tag)] -
    mu0_anchor - c(0, mutreat_anchor)[match(tag_treatment, levels(df_track$treatment))]))
  stopifnot(length(mix_treat_mean) == nlevels(df_track$treatment),
    length(mu0_anchor) == mix_standata$K_mu0,
    length(mutreat_anchor) == mix_standata$K_mutreat,
    length(tag_mean) == nlevels(df_track$tag),
    length(mutag_anchor) == mix_standata$K_mutag,
    abs(mu0_anchor) < pi - 0.2,
    all(abs(mutreat_anchor) < pi - 0.5), all(abs(mutag_anchor) < pi - 0.5))
  mk_init <- function(anchor_seed) {
    set.seed(anchor_seed)
    j <- function(n) runif(n, -0.08, 0.08)
    list(b_mu0 = as.numeric(mu0_anchor + j(1)),
      b_mutreat = as.numeric(mutreat_anchor + j(length(mutreat_anchor))),
      b_mutag = as.numeric(mutag_anchor + j(length(mutag_anchor))),
      kmu_tag = 30)
  }
  lapply(seq_len(chains), function(k) mk_init(seed + k))
}

# --- fit data -----------------------------------------------------------
# The columns that a model sees. The fit cache records their hash, so a
# snapshot fitted to another step table (an older discretization, filter or
# lake field, say) is not reused against these steps; bat_check_fit_data
# also compares the data stored in the fit itself.
bat_fit_data <- function(df_track, columns = paste0("treat", 2:4))
  df_track[c("HeadingRadians", "tag", columns)]
bat_check_fit_data <- function(fit, fit_data) {
  stopifnot(nrow(fit$data) == nrow(fit_data),
    identical(as.character(fit$data$tag), as.character(fit_data$tag)),
    isTRUE(all.equal(fit$data$HeadingRadians, fit_data$HeadingRadians, tolerance = 1e-8)))
  invisible(fit)
}

# Stops unless the model written in the notebook generates the Stan program that
# the saved fit was sampled from. Comments and spaces do not count.
bat_check_saved_program <- function(fit, form, prior, stanvars, df_track) {
  plain <- function(code) gsub("[[:space:]]", "", gsub("//[^\n]*", "", as.character(code)))
  written <- make_stancode(form, data = df_track, prior = prior, stanvars = stanvars)
  if (!identical(plain(stancode(fit)), plain(written)))
    stop("the notebook's model does not generate the Stan program of the saved fit")
  invisible(fit)
}

# --- loaders ------------------------------------------------------------
# Load the cached fit of a checked model, or sample it on a cache miss
# (adapt_delta 0.97, the initial values above), then check its data and
# run the hard diagnostic gates (bat_diagnose_fit).
bat_load_fit <- function(name, form, prior, stanvars, df_track, inits, seed, iter, warmup,
                         chains, angular_pattern, columns = paste0("treat", 2:4)) {
  fit_data <- bat_fit_data(df_track, columns)
  set.seed(123)
  fit <- unwrap_load_fit_cache(name, seed, iter, warmup, data = fit_data)
  if (is.null(fit)) {
    fit <- brm(form, data = df_track, prior = prior,
      stanvars = stanvars, backend = "cmdstanr",
      chains = chains, iter = iter, warmup = warmup, cores = chains,
      seed = seed, init = inits, control = list(adapt_delta = 0.97))
    unwrap_save_fit_cache(name, fit, seed, iter, warmup, data = fit_data)
  }
  bat_check_fit_data(fit, fit_data)
  parameters <- posterior::variables(posterior::as_draws_array(fit))
  angular <- parameters[grepl(angular_pattern, parameters)]
  # The notebook shows these checks for all models in one table.
  capture.output(checks <- bat_diagnose_fit(fit, angular = angular))
  attr(fit, "checks") <- checks
  fit
}

bat_load_vm_fit <- function(form, prior, df_track, seed, iter, warmup, chains,
                            stanvars = base_stanvars) {
  standata <- bat_check_vm_stancode(form, prior, df_track, stanvars)
  bat_load_fit("bats_fit_vm_h2_d4000", form, prior, stanvars, df_track,
    bat_vm_inits(df_track, standata, chains, seed), seed, iter, warmup, chains,
    "^b_beta0_")
}

bat_load_mix_fit <- function(form, prior, df_track, seed, iter, warmup, chains,
                             stanvars = mix_stanvars) {
  standata <- bat_check_mix_stancode(form, prior, df_track, stanvars)
  bat_load_fit("bats_fit_mix_h2", form, prior, stanvars, df_track,
    bat_mix_inits(df_track, standata, chains, seed), seed, iter, warmup, chains,
    "^b_(mu0|mutreat|mutag)_")
}

# The mixture with one effect of covered eyes, with the sampler settings and checks
# of the mixture with all treatments. The initial values follow bat_mix_inits: the
# circular means of the bearings, with a small jitter.
bat_load_eyes_fit <- function(form, prior, df_track, seed, iter, warmup, chains) {
  y <- df_track$HeadingRadians
  covered <- df_track$covered
  center <- circular_mean(y[covered == 0])
  change <- wrap_pi(circular_mean(y[covered == 1]) - center)
  tag_covered <- covered[match(levels(df_track$tag), df_track$tag)]
  tag_offset <- wrap_pi(as.numeric(tapply(y, df_track$tag, circular_mean)) - center -
                          change * tag_covered)
  stopifnot(abs(center) < pi - 0.2, abs(change) < pi - 0.5, all(abs(tag_offset) < pi - 0.5))
  inits <- lapply(seq_len(chains), function(k) {
    set.seed(seed + k)
    jitter <- function(x) as.array(x + runif(length(x), -0.08, 0.08))
    list(b_mu0 = jitter(center), b_mutag = jitter(tag_offset), kmu_tag = 30,
         b_mueffect = jitter(change))
  })
  fit <- bat_load_fit("bats_fit_mix_eyes", form, prior, mix_stanvars, df_track, inits, seed,
                      iter, warmup, chains, "^b_(mu0|mueffect|mutag)_", columns = "covered")
  bat_check_saved_program(fit, form, prior, mix_stanvars, df_track)
}

# The mixture without effects of the treatments samples the direction of each bat
# directly (b_individualdirection), around the direction of a typical bat (mu_pop).
# With mu_pop and an offset for every bat, as in the mixtures above, this model
# failed the convergence checks (R-hat 1.021, bulk ESS 266). The model and its
# priors are the same.
centered_stanvars <- mix_stanvars + stanvar(scode = "real mu_pop;", block = "parameters")

bat_load_none_fit <- function(form, prior, df_track, seed, iter, warmup, chains) {
  y <- df_track$HeadingRadians
  center <- circular_mean(y)
  direction <- as.numeric(tapply(y, df_track$tag, circular_mean)[levels(df_track$tag)])
  # Every bat starts within half a turn of the direction of a typical bat.
  direction <- center + wrap_pi(direction - center)
  inits <- lapply(seq_len(chains), function(k) {
    set.seed(seed + k)
    jitter <- function(x) x + runif(length(x), -0.08, 0.08)
    list(mu_pop = jitter(center), b_individualdirection = jitter(direction), kmu_tag = 30)
  })
  fit <- bat_load_fit("bats_fit_mix_none", form, prior, centered_stanvars, df_track, inits, seed,
                      iter, warmup, chains, "^(mu_pop|b_individualdirection_.*)$", columns = NULL)
  bat_check_saved_program(fit, form, prior, centered_stanvars, df_track)
}
