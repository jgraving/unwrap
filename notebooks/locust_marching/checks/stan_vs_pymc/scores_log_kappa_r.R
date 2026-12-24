suppressPackageStartupMessages({library(brms)}); for (f in c(list.files("R", "[.]R$", full.names = TRUE),"notebooks_r/locust_marching/posthoc.R","notebooks_r/locust_marching/direction_agreement.R")) source(f)
for (nm in commandArgs(TRUE)) {
  p <- file.path("../fit_cache", paste0("locust_d_own_direction_log_kappa_", nm, ".rds")); fit <- readRDS(p)
  if (is.null(fit$draws)) fit <- fit$fit
  if (is.null(fit$priors)) fit$priors <- direction_agreement_priors()
  g <- direction_agreement_gates(fit); m <- posterior::as_draws_matrix(fit$draws)
  v <- grep("^(mu$|kappa_|kmu_|sigma)", colnames(m), value = TRUE)
  s <- t(apply(m[, v, drop = FALSE], 2, function(x) { h <- { y <- sort(x); k <- floor(.9 * length(y)); w <- y[(k + 1):length(y)] - y[seq_len(length(y) - k)]; i <- which.min(w); c(y[i], y[i + k]) }; c(mean = mean(x), lo = h[[1]], hi = h[[2]], sd = sd(x)) }))
  if ("mu" %in% v) { x <- as.numeric(m[,"mu"]); s["mu","mean"] <- circular_mean(x) }
  t0 <- Sys.time(); l <- direction_agreement_group_loo(fit, cores = 4)
  dcols <- grep("^direction", colnames(m)); l$direction <- apply(m[, dcols], 2, circular_mean)
  write.csv(s, paste0("../cmp_log/", nm, "_est.csv")); write.csv(l, paste0("../cmp_log/", nm, "_loio.csv"), row.names = FALSE); write.csv(g, paste0("../cmp_log/", nm, "_gate.csv"))
  cat(nm, "elpd", sum(l$elpd), "k>0.7:", sum(l$pareto_k > .7), "max k", max(l$pareto_k), format(Sys.time() - t0), "\n"); print(round(s, 3)); print(t(g))
}
