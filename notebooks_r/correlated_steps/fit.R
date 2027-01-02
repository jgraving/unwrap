# Correlated steps: fitting and loading the refits.
#
# Sourced by notebooks_r/correlated_steps/correlated_steps.ipynb.
# R twin of notebooks/correlated_steps/fit.py. The refits go through
# the shared fit cache (unwrap_brms_fit), keyed on name, seed, iter, warmup
# and a hash of the columns each model reads, so a run with
# UNWRAP_R_FIT_CACHE=1 and UNWRAP_R_FIT_CACHE_DIR pointing at an unwrap-fits
# checkout's fit_cache reads the pinned snapshots instead of refitting.
#
# Run as a script to refit (one process per refit; each uses four cores):
#
#   UNWRAP_R_FIT_CACHE=1 UNWRAP_R_FIT_CACHE_DIR=<dir> \
#     Rscript notebooks_r/correlated_steps/fit.R <name> [<name> ...]

# The angular parameters of a refit, summarised on the circle by the gates.
hac_angular_parameters <- function(fit, study) {
  vars <- posterior::variables(posterior::as_draws_array(fit))
  pattern <- switch(study,
    locust_decision = "^b_(popone|poptwo|devone|devtwo)_",
    bat_homing = "^b_(mu0|mutreat|mutag)_",
    zebra_group_escape = return(character()))  # no parameter is an angle
  vars[grepl(pattern, vars)]
}

# Divergences, max R-hat, and min bulk and tail ESS over every b_, sd_, r_ and
# kmu_ parameter (the studies' gates: R-hat <= 1.01, bulk and tail ESS >= 400, no
# divergences), with the worst parameters named.
hac_gates <- function(fit, study, df = NULL) {
  if (study == "locust_marching") {
    # also checks every locust's mean direction
    g <- direction_agreement_gates(fit)
    return(g[c("divergences", "max_rhat", "max_rhat_param", "min_ess_bulk",
               "min_ess_bulk_param", "min_ess_tail", "min_ess_tail_param", "passed")])
  }
  s <- if (study == "locust_decision") hac_mixture_gate_table(fit, df) else
    diagnose_fit(fit, hac_angular_parameters(fit, study))
  data.frame(divergences = attr(s, "divergences"),
             max_rhat = max(s$rhat), max_rhat_param = s$parameter[which.max(s$rhat)],
             min_ess_bulk = min(s$ess_bulk),
             min_ess_bulk_param = s$parameter[which.min(s$ess_bulk)],
             min_ess_tail = min(s$ess_tail),
             min_ess_tail_param = s$parameter[which.min(s$ess_tail)],
             passed = attr(s, "divergences") == 0 && max(s$rhat) <= 1.01 &&
               min(s$ess_bulk, s$ess_tail) >= 400)
}

# The mixture's own gate (locust_decision/posthoc.R diagnose_fit): its raw
# per-animal parameters follow each draw's component labels, so it gates the
# label-ordered quantities of extract_state() instead (population modes,
# concentrations and weights, and every animal's modes, concentrations and
# weight).
hac_mixture_gate_table <- function(fit, df) {
  env <- hac_study_env(file.path(repo_root, "notebooks_r", "locust_decision", "posthoc.R"))
  env$animal_grid <- data.frame(animal = factor(levels(df$animal), levels = levels(df$animal)))
  env$num_individuals <- nlevels(df$animal)
  state <- env$extract_state(fit)
  env$check_sorted_names(state)
  angular <- env$is_direction
  out <- do.call(rbind, lapply(names(state$quantities), function(p) {
    x <- env$chain_matrix(state$quantities[[p]], state$draws)
    z <- if (angular(p)) wrap_pi(x - circular_mean(x)) else x
    data.frame(parameter = p,
               rhat = if (angular(p)) circular_rhat(x) else posterior::rhat(x),
               ess_bulk = posterior::ess_bulk(z), ess_tail = posterior::ess_tail(z))
  }))
  out$rhat <- round(out$rhat, 4)
  out$ess_bulk <- round(out$ess_bulk, 1)
  out$ess_tail <- round(out$ess_tail, 1)
  attr(out, "divergences") <- count_divergences(fit)
  out
}

hac_direction_agreement_stan <- function()
  file.path(repo_root, "notebooks_r", "locust_marching", "direction_agreement.stan")

# The refit `name` on its thinned table, from the fit cache or sampled.
hac_load_or_fit <- function(name, full) {
  r <- HAC_REFITS[[name]]
  s <- HAC_SAMPLERS[[r$study]]
  df <- hac_thin(full, r$every, r$offset)
  if (r$study == "locust_marching") {
    stopifnot(s$iter == DIRECTION_AGREEMENT$warmup + DIRECTION_AGREEMENT$sampling,
              s$warmup == DIRECTION_AGREEMENT$warmup, s$seed == DIRECTION_AGREEMENT$seed)
    return(unwrap_brms_fit(name, s$seed, s$iter, s$warmup, data = hac_model_columns(name, df),
      function() fit_direction_agreement(direction_agreement_data(df, r$model), hac_direction_agreement_stan())))
  }
  args <- hac_model_args(name, df)
  unwrap_brms_fit(name, s$seed, s$iter, s$warmup, data = hac_model_columns(name, df),
                  function() do.call(brms::brm, args))
}

# The pinned full fits (each study's own R fit, read from the fit cache:
# UNWRAP_R_FIT_CACHE=1 with UNWRAP_R_FIT_CACHE_DIR at unwrap-fits's
# fit_cache): the full density-order model, the direction-choice mixtures,
# the bat vMU and von Mises models, the full zebra model
# and the beetle treatment model. A function, because the script sources the files
# with the names of the zebra fits after this one.
hac_full_fits <- function() list(
  locust_marching = list(name = "locust_d_own_direction_log_kappa_Density_x_Order", seed = 123,
                         iter = 6000L, warmup = 2000L),
  locust_decision = list(name = "locust_mix_bimodal", seed = 42L, iter = 8000L, warmup = 4000L),
  locust_decision_unimodal = list(name = "locust_mix_unimodal", seed = 42L, iter = 8000L,
                                  warmup = 4000L),
  bat_homing = list(name = "bats_fit_mix_h2", seed = 123, iter = 4000L, warmup = 2000L),
  bat_homing_vm = list(name = "bats_fit_vm_h2_d4000", seed = 123, iter = 6000L, warmup = 2000L),
  zebra_group_escape = list(name = zebra_cache_name(ZEBRA_FULL), seed = 42, iter = 4000L,
                            warmup = 2000L),
  beetle_light_pollution = list(name = "beetles_light_fit_r", seed = 42, iter = 4000L,
                                warmup = 2000L))

hac_load_pinned <- function(name, seed, iter, warmup) {
  fit <- suppressMessages(unwrap_load_fit_cache(name, seed, iter, warmup))
  if (is.null(fit))
    stop("pinned fit '", name, "' not found; set UNWRAP_R_FIT_CACHE=1 and ",
         "UNWRAP_R_FIT_CACHE_DIR to unwrap-fits's fit_cache")
  fit
}

hac_load_full <- function(key) {
  f <- hac_full_fits()[[key]]
  hac_load_pinned(f$name, f$seed, f$iter, f$warmup)
}

# The full density-order model with each of the five predictor sets, on all steps.
hac_load_density_order_candidates <- function() {
  s <- HAC_SAMPLERS$locust_marching
  fits <- lapply(names(HAC_CANDIDATES), function(name) {
    hac_load_pinned(direction_agreement_cache_name(name), s$seed, s$iter, s$warmup)
  })
  setNames(fits, names(HAC_CANDIDATES))
}

# The five candidates refitted to every third step.
hac_thinned_candidates <- function(full) {
  names3 <- paste0("hac_r_locust_density_own_direction_",
                   vapply(HAC_CANDIDATES, hac_candidate_tag, character(1)), "_every3")
  setNames(lapply(names3, hac_load_or_fit, full = full), names(HAC_CANDIDATES))
}

hac_main <- function(names) {
  stopifnot(all(names %in% names(HAC_REFITS)), unwrap_fit_cache_enabled())
  tables <- list()
  for (name in names) {
    study <- HAC_REFITS[[name]]$study
    if (is.null(tables[[study]])) {
      cached <- Sys.getenv("HAC_TABLE_DIR")
      path <- file.path(cached, paste0(study, ".rds"))
      tables[[study]] <- if (nzchar(cached) && file.exists(path)) readRDS(path) else
        hac_load_steps(study)
    }
    t0 <- Sys.time()
    fit <- hac_load_or_fit(name, tables[[study]])
    g <- hac_gates(fit, study, hac_thin(tables[[study]], HAC_REFITS[[name]]$every,
                                        HAC_REFITS[[name]]$offset))
    cat(name, ": ", format(Sys.time() - t0), "\n", sep = "")
    print(g)
  }
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  here <- dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE))))
  repo_root <- normalizePath(file.path(here, "..", ".."))
  suppressPackageStartupMessages(library(brms))
  for (f in list.files(file.path(repo_root, "R"), "[.]R$", full.names = TRUE)) source(f)
  for (f in c("notebooks_r/locust_marching/posthoc.R",
              "notebooks_r/locust_marching/direction_agreement.R",
              "notebooks_r/bat_homing/data.R",
              "notebooks_r/zebra_group_escape/data.R",
              "notebooks_r/zebra_group_escape/posthoc.R",
              "notebooks_r/zebra_group_escape/before_after.R",
              "notebooks_r/zebra_group_escape/consensus.R",
              "notebooks_r/correlated_steps/data.R",
              "notebooks_r/correlated_steps/models.R",
              "notebooks_r/correlated_steps/posthoc.R"))
    source(file.path(repo_root, f))
  data_root <- Sys.getenv("UNWRAP_DATA_ROOT", unset = file.path(repo_root, "unwrap-data"))
  hac_main(args)
}

# The refits on every second step of each study's table (HAC_EVERY2) and the
# locust density-order model on the other half, with the sampling gates
# of each: list(thinned = {study: fit}, other_half = fit, gates = table).
hac_load_every_second <- function(tables) {
  thinned <- lapply(setNames(nm = names(HAC_EVERY2)), function(k)
    hac_load_or_fit(HAC_EVERY2[[k]], tables[[k]]))
  other_half <- hac_load_or_fit("hac_r_locust_density_own_direction_every2_other",
                                tables$locust_marching)
  gates <- do.call(rbind, c(lapply(names(thinned), function(k)
    cbind(fit = HAC_STUDIES[k, "title"], hac_gates(thinned[[k]], k, hac_thin(tables[[k]], 2L)))),
    list(cbind(fit = "Locust density–order, the other half",
               hac_gates(other_half, "locust_marching")))))
  list(thinned = thinned, other_half = other_half, gates = gates)
}
