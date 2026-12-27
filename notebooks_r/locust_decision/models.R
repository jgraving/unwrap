# Locust decision: the brms custom families, Stan pieces and Stan code
# checks of the two models. The notebook writes the formulas and priors out.
#
# Sourced by notebooks_r/locust_decision/locust_decision.ipynb. R twin of
# notebooks/locust_decision/models.py.

# The two-component mixture: two mean directions (identity links), two
# concentrations (softplus links) and the logit weight eta of the first
# component; first_component, computed in Stan, says which component is
# first on the circle.
locust_mix <- custom_family("locust_mix",
  dpars = c("mu", "mutwo", "kappa", "kappatwo", "eta"),
  links = c("identity", "identity", "softplus", "softplus", "identity"),
  lb = c(NA, NA, 0, 0, NA), vars = "first_component", type = "real")
# The one-component baseline.
locust_vm <- custom_family("locust_vm", dpars = c("mu", "kappa"),
  links = c("identity", "softplus"), lb = c(NA, 0), type = "real")

# The von Mises densities both models use, the vectorised one for the
# direction priors.
vm_functions <- modulo_circular_fun + stan_unwrap_fun + stanvar(scode = "
  real locust_vm_lpdf(real y, real mu, real kappa) {
    return unwrap_von_mises_lpdf(y | mu, kappa);
  }
  real unwrap_von_mises_vect_lpdf(vector y, real mu, real kappa) {
    real lp = 0;
    for (i in 1:num_elements(y)) lp += unwrap_von_mises_lpdf(y[i] | mu, kappa);
    return lp;
  }
", block = "functions")

# The mixture density with its components sorted by first_component.
mix_functions <- stanvar(scode = "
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
", block = "functions")

# The component order depends on the parameters, so it is a transformed
# parameter. Stan stores the first index as a real; the likelihood rebuilds
# the two integer indices. This is Python's argsort of the two population
# means, compared after the modulo_circular wrap (the same wrap as Python's
# circular_modulo), so the order is canonical on the circle whatever 2*pi
# class a chain sits in.
mix_order <- stanvar(scode = "
  real first_component = modulo_circular(b_popone[1]) <= modulo_circular(b_poptwo[1]) ? 1 : 2;
", block = "tparameters")

# The concentrations of the animals' directions around each population mean
# direction (`n` = 2 for the mixture, 1 for the baseline). The baseline's
# population mean direction mu_pop is declared here too; the mixture's two are
# brms coefficients.
direction_hyper <- function(n = 2L) {
  stanvar(scode = if (n == 2L) "real<lower=0> kmu_one; real<lower=0> kmu_two;"
          else "real mu_pop; real<lower=0> kmu_one;", block = "parameters")
}

# Every Stan piece of the mixture and of the baseline.
mix_stanvars <- vm_functions + mix_functions + direction_hyper(2L) + mix_order
uni_stanvars <- vm_functions + direction_hyper(1L)

# Checks that the angular coefficient vectors are declared as unconstrained
# vectors whose design columns are the expected ones.
check_angle_design <- function(stan, design, coefficients) {
  parameter_block <- regmatches(stan,
    regexpr("(?m)^parameters\\s*\\{[^}]*\\}", stan, perl = TRUE))
  parameter_block <- gsub("[[:space:]]", "", parameter_block)
  stopifnot(length(parameter_block) == 1L)
  for (name in names(coefficients)) {
    expected <- coefficients[[name]]
    declaration <- paste0("vector[K_", name, "]b_", name, ";")
    stopifnot(grepl(declaration, parameter_block, fixed = TRUE),
      identical(colnames(design[[paste0("X_", name)]]), expected),
      design[[paste0("K_", name)]] == length(expected))
  }
}

# Checks the generated Stan program of a model before sampling: the direction
# coefficients are unconstrained reals (the Python twin's identity-link
# geometry) with one column per animal, they carry only their von Mises target
# priors (no uniform box, no default normal), and the likelihood and the
# component order are the ones above. `bimodal = FALSE` checks the
# one-component baseline, whose coefficients are the animals' directions
# themselves: their prior is centered on mu_pop, and the terms that keep mu_pop
# and the directions within about seven turns must be there. Returns the Stan
# code invisibly.
check_direction_stancode <- function(formula, prior, stanvars, df, bimodal = TRUE) {
  stan <- make_stancode(formula, data = df, prior = prior, stanvars = stanvars)
  design <- make_standata(formula, data = df, prior = prior, stanvars = stanvars)
  animal_design <- model.matrix(~ 0 + animal, data = df)
  vectors <- if (bimodal) c("popone", "poptwo", "devone", "devtwo") else "animaldirection"
  check_angle_design(stan, design, setNames(lapply(vectors, function(v)
    if (startsWith(v, "pop")) "Intercept" else colnames(animal_design)), vectors))
  for (v in grep("^pop", vectors, value = TRUE, invert = TRUE))
    stopifnot(isTRUE(all.equal(design[[paste0("X_", v)]], animal_design,
                               check.attributes = FALSE)))
  compact <- gsub("[[:space:]]", "", stan)
  stopifnot(!grepl("uniform_lpdf", stan, fixed = TRUE),
            !any(vapply(vectors, function(v)
              grepl(paste0("normal_lpdf(b_", v), compact, fixed = TRUE), logical(1))))
  if (bimodal) {
    stopifnot(
      grepl("first_component=modulo_circular(b_popone[1])<=modulo_circular(b_poptwo[1])?1:2;",
            compact, fixed = TRUE),
      grepl("target\\+=locust_mix_lpdf\\([^;]+,first_component\\);", compact),
      grepl("unwrap_von_mises_vect_lpdf(b_devone|0,kmu_one)", compact, fixed = TRUE),
      grepl("unwrap_von_mises_vect_lpdf(b_devtwo|0,kmu_two)", compact, fixed = TRUE))
  } else {
    expected <- c("realmu_pop;", "target+=locust_vm_lpdf",
      "unwrap_von_mises_lpdf(mu_pop|0,1e-6)",
      "unwrap_von_mises_vect_lpdf(b_animaldirection|mu_pop,kmu_one)",
      "lognormal_lpdf(kmu_one|log(30),0.3)",
      "target+=log_inv_logit(mu_pop+7*pi())+log_inv_logit(7*pi()-mu_pop);",
      paste0("target+=sum(log_inv_logit(b_animaldirection+7*pi()))",
             "+sum(log_inv_logit(7*pi()-b_animaldirection));"))
    stopifnot(all(vapply(expected, grepl, logical(1), x = compact, fixed = TRUE)))
  }
  invisible(stan)
}
