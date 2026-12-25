suppressPackageStartupMessages(library(brms)); for (f in c(list.files("R", "[.]R$", full.names = TRUE),"notebooks_r/locust_marching/posthoc.R","notebooks_r/locust_marching/direction_agreement.R")) source(f)
for (nm in commandArgs(TRUE)) {
  fit <- readRDS(file.path("../fit_cache", paste0("hac_r_locust_density_own_direction_", nm, ".rds"))); if (is.null(fit$draws)) fit <- fit$fit
  m <- posterior::as_draws_matrix(fit$draws); v <- grep("^(mu$|kappa_|kmu_|sigma)", colnames(m), value = TRUE)
  s <- t(apply(m[, v], 2, function(x) { y <- sort(x); k <- floor(.9 * length(y)); w <- y[(k + 1):length(y)] - y[seq_len(length(y) - k)]; i <- which.min(w); c(mean = mean(x), lo = y[[i]], hi = y[[i + k]], sd = sd(x)) }))
  s["mu", "mean"] <- circular_mean(as.numeric(m[, "mu"])); write.csv(s, paste0("../cmp_log/thin_", nm, "_est.csv"))
}
