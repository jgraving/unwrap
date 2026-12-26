# Periwinkle rotation: the three brms models, their priors and their saved
# fits. R version of notebooks/periwinkle_rotation/models.py. Sourced by
# periwinkle_rotation.ipynb after data.R.

PERIWINKLE_MODELS <- c("vm_identity", "vm_tan2", "gaussian")
PERIWINKLE_LABELS <- c(vm_identity = "von Mises\n(identity)",
                       vm_tan2 = "von Mises\n(2·arctan)",
                       gaussian = "Normal\n(identity)")

# The three regressions of heading on log1p(distance), as brms formulas,
# families and priors. Priors are the Python twin's (Bambi's defaults,
# printed by the Python notebook), except the identity-link intercept,
# which is circular uniform (von Mises with machine-epsilon concentration).
# Bambi and brms both put the intercept prior on the centred predictor.
GAUSSIAN_PRIORS <- list(
  # intercept mean and SD, slope SD, sigma scale
  direction_unshifted = c(1.2944, 12.3842, 3.336, 1.2159),
  direction_shifted = c(0.433, 26.7332, 7.2012, 2.6248))

periwinkle_spec <- function(name, data, response) {
  form <- as.formula(paste(response, "~ log_distance"))
  kappa_prior <- prior(student_t(4, 0, 1), class = "kappa")
  if (name == "vm_identity") {
    list(formula = bf(form, family = unwrap_von_mises),
         prior = prior("unwrap_von_mises(0, 2.220446049250313e-16)", class = "Intercept") +
           prior(normal(0, 2.7435), class = "b") + kappa_prior,
         stanvars = stan_unwrap_fun + modulo_circular_fun)
  } else if (name == "vm_tan2") {
    # brms's own von Mises family: mu = 2 * atan(eta) (link "tan_half").
    list(formula = bf(form, family = von_mises(link = "tan_half")),
         prior = prior(normal(0, 10.1849), class = "Intercept") +
           prior(normal(0, 2.7435), class = "b") + kappa_prior,
         stanvars = NULL)
  } else if (name == "gaussian") {
    # Bambi's default priors for the Normal model scale with the response,
    # so they differ between the frames (values printed by the Python twin).
    p <- GAUSSIAN_PRIORS[[response]]
    list(formula = bf(form, family = gaussian()),
         prior = c(set_prior(sprintf("normal(%s, %s)", p[1], p[2]), class = "Intercept"),
                   set_prior(sprintf("normal(0, %s)", p[3]), class = "b"),
                   set_prior(sprintf("student_t(4, 0, %s)", p[4]), class = "sigma")),
         stanvars = NULL)
  } else stop("unknown model ", name)
}

# What varies between the three models: family, mean link and priors. Each
# regresses the heading on log_distance and is fitted in both frames.
periwinkle_model_table <- function() {
  data.frame(model = PERIWINKLE_MODELS,
    family = c("von Mises (unwrap_von_mises)", "von Mises (brms)", "Normal"),
    mean_link = c("identity", "2 arctan (tan_half, bounded)", "identity"),
    priors = c("circular-uniform intercept; Bambi's defaults otherwise",
               "Bambi's defaults", "Bambi's defaults (scaled to each frame's response)"))
}

# The saved fit of the model `name` in `frame` (fit cache
# "periwinkles_<frame>_<name>"), for a formula and priors written out in the
# notebook: their Stan code must equal that of periwinkle_spec(), or this
# stops. `fit_call` samples it when no valid snapshot is saved.
periwinkle_load_fit <- function(frame, name, formula, prior, stanvars, data, seed,
                                iter, warmup, fit_call) {
  response <- PERIWINKLE_FRAMES[[frame]]
  model_data <- data[, c(response, "log_distance")]
  spec <- periwinkle_spec(name, data, response)
  code <- make_stancode(formula, data = model_data, prior = prior, stanvars = stanvars)
  expected <- make_stancode(spec$formula, data = model_data, prior = spec$prior,
                            stanvars = spec$stanvars)
  if (!identical(code, expected))
    stop("The formula and priors differ from periwinkle_spec('", name, "'), which the ",
         "saved fit periwinkles_", frame, "_", name, " was sampled from.")
  unwrap_brms_fit(paste0("periwinkles_", frame, "_", name), seed, iter, warmup,
                  fit_call, data = model_data)
}

# All six fits, {frame: {model: fit}}, from the fit cache (or sampled with
# each model's periwinkle_spec). brms's own messages and its divergence
# warning are silenced: convergence_gate() reports R-hat, ESS and
# divergences for every fit. `fitted` (list(frame = list(model = fit)))
# holds fits already loaded, which are reused.
periwinkle_fit_all <- function(data, seed, chains, iter, warmup, fitted = list()) {
  fits <- list()
  for (frame in names(PERIWINKLE_FRAMES)) for (name in PERIWINKLE_MODELS) {
    if (!is.null(fitted[[frame]][[name]])) {
      fits[[frame]][[name]] <- fitted[[frame]][[name]]
      next
    }
    response <- PERIWINKLE_FRAMES[[frame]]
    spec <- periwinkle_spec(name, data, response)
    model_data <- data[, c(response, "log_distance")]
    fits[[frame]][[name]] <- periwinkle_load_fit(frame, name, spec$formula, spec$prior,
      spec$stanvars, data, seed, iter, warmup,
      function() suppressWarnings(suppressMessages(brm(spec$formula,
        data = model_data, prior = spec$prior, stanvars = spec$stanvars,
        chains = chains, cores = chains, iter = iter, warmup = warmup, seed = seed,
        backend = "cmdstanr", refresh = 0, silent = 2))))
  }
  fits
}
