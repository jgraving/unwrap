# Zebra escape: brms models of the headings relative to the neighbors (approach
# only; + focal speed; + neighbor speed; + neighbor distance; + neighbor
# alignment), their priors and initial values. The notebook uses "Approach
# only", and notebooks_r/correlated_steps the one with all predictors. The other
# models of the notebook are in consensus.R.
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb. R version
# of notebooks/zebra_group_escape/models.py.
#
# The models are the Python twin's Bambi models written as a brms custom
# family, zebra_von_mises (the unwrap_von_mises density with a log link for
# the concentration). Every model takes the neighbor direction
# as an offset in the mean direction (coefficient fixed at 1, inside the
# nonlinear formula), a fitted shift (beta0: intercept and approach) and a
# von Mises offset per zebra (bias0, with a shared LogNormal(log 30, 0.5)
# concentration through explicit target priors, as in the other R twins).
# The concentration has the approach and, from the second model on, one more
# predictor per model, each with its approach interaction: the focal speed
# (SpeedZ, a straight line), the neighbors' speed (NeighborSpeedZ),
# the neighbor distance (DistanceZ) and the neighbor alignment (AlignmentZ).
# Per zebra it has an intercept and slopes on the approach and on every
# predictor. The zebra terms are independent (|| in
# brms), as in Bambi, which has no correlated group-level terms; brms could
# correlate them, but then the twins would fit different models. Flights are
# pooled with no flight terms: every model measures direction from the
# group, so directions are comparable across flights.

# The von Mises likelihood with kappa = exp(eta), as in the Python twin
# (KAPPA_LINK = "log"). Same density as unwrap_von_mises, but with the
# normalizing constant computed stably: Stan's von_mises_lpdf evaluates
# I0(kappa) directly, which overflows (a fatal error, not a rejected
# proposal) when exp(eta) passes about 700 during warmup.
zebra_von_mises <- custom_family(
  name = "zebra_von_mises", dpars = c("mu", "kappa"),
  links = c("identity", "log"), lb = c(NA, 0), ub = c(NA, NA), type = "real")

stan_zebra_von_mises <- stanvar(scode = "
  // log I0(kappa): direct below 500, else the asymptotic series
  // kappa - log(2 pi kappa) / 2 + log(1 + 1/(8k) + 9/(128k^2) + 225/(3072k^3)),
  // whose next term is below 1e-12 there. Stan's
  // log_modified_bessel_first_kind also overflows for large kappa.
  real zebra_log_i0(real kappa) {
    if (kappa < 500) return log(modified_bessel_first_kind(0, kappa));
    return kappa - 0.5 * log(2 * pi() * kappa)
      + log1p(1 / (8 * kappa) + 9 / (128 * square(kappa))
              + 225 / (3072 * kappa^3));
  }
  real zebra_von_mises_lpdf(real y, real mu, real kappa) {
    return kappa * cos(y - mu) - log(2 * pi()) - zebra_log_i0(kappa);
  }
  real zebra_von_mises_vect_lpdf(vector y, real mu, real kappa) {
    return kappa * sum(cos(y - mu))
      - num_elements(y) * (log(2 * pi()) + zebra_log_i0(kappa));
  }
", block = "functions")

# Von Mises target priors with the stable density (the shared
# vm_target_prior / vm_vector_target_prior use von_mises_lpdf, which
# overflows when the zebra offsets' concentration kmu_intercept passes
# about 700 during warmup).
zebra_vm_prior <- function(coef, center, kappa, vector = FALSE) {
  set_prior(paste0("target += zebra_von_mises", if (vector) "_vect", "_lpdf(",
                   coef, " | ", center, ", ", kappa, ")"), check = FALSE)
}

# Every standardized concentration predictor a model can have
# (zebra_group_escape/models.py, KAPPA_TERMS).
ZEBRA_KAPPA_TERMS <- c("SpeedZ", "SpeedSq", "NeighborSpeedZ", "DistanceZ", "AlignmentZ")

# The concentration formula of a model with predictors `terms` (each with its
# approach interaction, and a per-zebra slope on each), twin of Python's
# concentration_terms. Own speed is a straight line in SpeedZ (the standardized log
# of m/s); curved_speed = TRUE adds its square SpeedSq, population-level
# only, the "(quadratic speed)" sensitivity form of models.py (on the log
# scale it changes LOIO by -1.0 +/- 2.4 ELPD for the full model).
zebra_kappa_rhs <- function(terms, curved_speed = FALSE) {
  if (!length(terms)) return("0 + Intercept + Approach + (1 + Approach || Track)")
  fixed <- c(if (curved_speed && "SpeedZ" %in% terms) "SpeedSq", terms)
  paste0("0 + Intercept + Approach * (", paste(fixed, collapse = " + "),
         ") + (1 + Approach + ", paste(terms, collapse = " + "), " || Track)")
}

# The ladder, in order (names and cache codes of MODELS and CACHE_CODES in
# zebra_group_escape/models.py; labels of plots.MODEL_LABELS).
ZEBRA_MODELS <- list(
  "Approach only" = list(code = "M4", label = "Approach only", terms = character(0),
    question = "How closely does a zebra follow the neighbor direction, before and after the approach?"),
  "Self" = list(code = "M0", label = "+ Focal speed", terms = "SpeedZ",
    question = "Does a zebra's own speed set how closely it follows the neighbor direction?"),
  "+ neighbor speed" = list(code = "M3", label = "+ Neighbor speed",
    terms = c("SpeedZ", "NeighborSpeedZ"),
    question = "Does the neighbors' speed add to the zebra's own speed?"),
  "+ others' motion" = list(code = "M1", label = "+ Neighbor distance",
    terms = c("SpeedZ", "NeighborSpeedZ", "DistanceZ"),
    question = "Does the neighbor distance add to the zebra's and its neighbors' speed?"),
  "+ neighbor alignment" = list(code = "M2", label = "+ Neighbor alignment",
    terms = c("SpeedZ", "NeighborSpeedZ", "DistanceZ", "AlignmentZ"),
    question = "Does the alignment of the neighbors add to their motion and distance?")
)
for (name in names(ZEBRA_MODELS))
  ZEBRA_MODELS[[name]]$kappa <- zebra_kappa_rhs(ZEBRA_MODELS[[name]]$terms)
rm(name)

zebra_formula <- function(name) {
  spec <- ZEBRA_MODELS[[name]]
  bf(Heading ~ mu, nlf(mu ~ GroupHeading + beta0 + bias0),
     beta0 ~ 1 + Approach, bias0 ~ 0 + Track,
     as.formula(paste("kappa ~", spec$kappa)), family = zebra_von_mises)
}

zebra_stanvars <- function(name) {
  stan_zebra_von_mises + modulo_circular_fun +
    stanvar(scode = "  real<lower=0> kmu_intercept;\n", block = "parameters")
}

# Priors of the Python twin (zebra_group_escape/models.py, model_priors). Direction
# coefficients are unconstrained reals with von Mises target priors (the
# 1e-6 intercept term is effectively flat over any 2*pi window).
# Concentration (log scale): Normal(log 2, 1) intercept, Normal(0, 2) for
# the approach, Normal(0, 1) for every standardized slope and its approach
# interaction, HalfNormal(2) for the SD of the zebra intercepts and
# HalfNormal(1) for the SDs of the zebra slopes (brms's sd are bounded at
# zero, so a normal prior is half-normal).
zebra_priors <- function(name) {
  spec <- ZEBRA_MODELS[[name]]
  fixed <- c(if (grepl("SpeedSq", spec$kappa, fixed = TRUE)) "SpeedSq", spec$terms)
  p <- zebra_vm_prior("b_beta0[1]", "0", "1e-6") +
    zebra_vm_prior("b_beta0[2]", "0", "2") +
    zebra_vm_prior("b_bias0", "0", "kmu_intercept", vector = TRUE) +
    lognormal_target_prior("kmu_intercept", "log(30)", "0.5") +
    prior("normal(log(2), 1)", class = "b", dpar = "kappa", coef = "Intercept") +
    prior("normal(0, 2)", class = "b", dpar = "kappa", coef = "Approach") +
    prior("normal(0, 2)", class = "sd", dpar = "kappa", group = "Track",
          coef = "Intercept") +
    prior("normal(0, 1)", class = "sd", dpar = "kappa", group = "Track",
          coef = "Approach")
  for (term in fixed) {
    p <- p + prior_string("normal(0, 1)", class = "b", dpar = "kappa", coef = term) +
      prior_string("normal(0, 1)", class = "b", dpar = "kappa",
                   coef = paste0("Approach:", term))
  }
  for (term in spec$terms)
    p <- p + prior_string("normal(0, 1)", class = "sd", dpar = "kappa",
                          group = "Track", coef = term)
  p
}

# All chains start in one 2*pi class of the direction coefficients (the
# posterior repeats every 2*pi), near the origin; this changes only the
# sampler's path, never the posterior.
zebra_init <- function(name, n_track, anchor_seed) {
  set.seed(anchor_seed)
  j <- function(n) runif(n, -0.25, 0.25)
  list(b_beta0 = j(2), b_bias0 = j(n_track), kmu_intercept = 30)
}

# Initial values for every chain (zebra_init), seeded per chain.
zebra_inits <- function(name, chains, n_track, seed) {
  lapply(seq_len(chains), function(k) zebra_init(name, n_track, seed + k))
}

# What varies between the models: their concentration predictors (each with
# its approach interaction and a per-zebra slope) and the one each adds. The
# mean direction is the same in every model.
ZEBRA_TERM_LABELS <- c(SpeedZ = "focal speed", SpeedSq = "focal speed squared",
                       NeighborSpeedZ = "neighbors' speed",
                       DistanceZ = "neighbor distance",
                       AlignmentZ = "neighbor alignment")
