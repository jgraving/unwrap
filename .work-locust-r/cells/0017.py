diagnose_fit <- function(fit, circular_parameters = character()) {
  # NUTS divergences. Not every brms/cmdstanr combination keeps the
  # per-iteration divergence flag in the fit object, so probe for it and
  # report what the fit object actually carries (the R-hat and ESS values
  # below are the primary convergence checks either way).
  divergences <- tryCatch({
    div_flags <- lapply(fit$fit@sim$samples, function(ch) ch[["divergent"]])
    if (any(vapply(div_flags, is.null, logical(1)))) NA_real_
    else sum(unlist(div_flags))
  }, error = function(e) NA_real_)
  if (is.na(divergences)) {
      cat("Divergences: not retained in this fit object (see R-hat/ESS below).\n")
  } else {
      cat("Divergences:", divergences, "\n")
  }
  available <- posterior::variables(posterior::as_draws_array(fit))
  parameters <- available[grepl("^(b_|sd_|r_|kmu_)", available)]
  draws_array <- posterior::subset_draws(posterior::as_draws_array(fit),
                                         variable = parameters)
  out <- do.call(rbind, lapply(parameters, function(p) {
    # Preserve iteration x chain shape: flattening loses between-chain
    # information and would make the R-hat/ESS checks misleading.
    x <- posterior::extract_variable_matrix(draws_array, p)
    angular <- p %in% circular_parameters
    z <- if (angular) mod_circular(x - circ_mean(x)) else x
    stopifnot(all(is.finite(x)))
    data.frame(parameter = p,
      mean = if (angular) circ_mean(x) else mean(x),
      sd = if (angular) circ_sd(x) else sd(as.numeric(x)),
      rhat = if (angular) circular_rhat(x) else posterior::rhat(x),
      ess_bulk = posterior::ess_bulk(z),
      row.names = NULL, check.names = FALSE)
  }))
  out$rhat <- round(out$rhat, 4)
  out$ess_bulk <- round(out$ess_bulk, 1)
  out
}

screen_priors <- function(rhs, centered = TRUE, uniform = FALSE) {
  cls <- if (centered) "Intercept" else "b"
  co <- if (centered) "" else "Intercept"
  p <- set_prior(if (uniform) "unwrap_von_mises(0, 2.220446049250313e-16)" else
    "unwrap_von_mises(0, 1e-6)", class = cls, coef = co) +
    set_prior("normal(log(exp(2) - 1), 1)", class = cls, coef = co, dpar = "kappa")
  if (rhs != "1") {
    terms <- c(if (grepl("t_density", rhs, fixed = TRUE)) "t_density",
               if (grepl("t_order", rhs, fixed = TRUE)) "t_order",
               if (grepl("*", rhs, fixed = TRUE)) "t_density:t_order")
    for (term in terms) {
      p <- p + set_prior("normal(0, pi()/2)", class = "b", coef = term) +
        set_prior("normal(0, 1)", class = "b", coef = term, dpar = "kappa")
    }
  }
  p
}
screen_formula <- function(rhs, centered = TRUE) {
  prefix <- if (centered) "" else "0 + Intercept + "
  bf(as.formula(paste("y ~", prefix, rhs)),
     as.formula(paste("kappa ~", prefix, rhs)), family = unwrap_von_mises)
}
SCREEN_ITER <- if (quick_run) 1500L else 2000L
SCREEN_WARMUP <- if (quick_run) 750L else 1000L
screen_fit <- unwrap_load_fit_cache("locust_d_screen_td_to", SEED, SCREEN_ITER, SCREEN_WARMUP)
if (is.null(screen_fit)) {
  screen_fit <- brm(screen_formula("t_density * t_order", centered = FALSE),
    data = screen_df,
    prior = screen_priors("t_density * t_order", centered = FALSE),
    stanvars = stan_unwrap_fun + modulo_circular_fun, backend = "cmdstanr",
    chains = CHAINS, iter = SCREEN_ITER, warmup = SCREEN_WARMUP, cores = CHAINS,
    seed = SEED, control = list(adapt_delta = 0.95))
  unwrap_save_fit_cache("locust_d_screen_td_to", screen_fit, SEED, SCREEN_ITER, SCREEN_WARMUP)
}
diagnose_fit(screen_fit, "b_Intercept")