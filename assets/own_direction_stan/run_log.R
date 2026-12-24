suppressPackageStartupMessages({library(cmdstanr); library(brms)}); for (f in c(list.files("R", "[.]R$", full.names = TRUE),"notebooks_r/locust_marching/posthoc.R","notebooks_r/locust_marching/own_direction.R")) source(f)
df <- readRDS("../df.rds")
for (name in commandArgs(TRUE)) {
  rhs <- candidate_rhs[[name]]; d <- own_direction_data(df, rhs); t0 <- Sys.time()
  dir.create(tmp <- file.path("..", paste0("lk_", gsub("[^A-Za-z]+", "_", name))), showWarnings = FALSE)
  fit <- fit_own_direction(d, "notebooks_r/locust_marching/own_direction.stan", dir = tmp, priors = own_direction_priors("log", "softplus", "medium"))
  cache <- paste0("locust_d_own_direction_log_kappa_", gsub("[^A-Za-z]+", "_", name))
  s <- fit$settings; unwrap_save_fit_cache(cache, fit, s$seed, s$warmup + s$sampling, s$warmup)
  cat("DONE", name, format(Sys.time() - t0), "\n"); print(t(own_direction_gates(fit)))
}
