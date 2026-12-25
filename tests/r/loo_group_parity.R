# Writes R's leave-one-group-out results for the inputs in a directory, for
# tests/test_loo_group_r.py to compare with Python.
# Usage: Rscript tests/r/loo_group_parity.R DIR
if (!requireNamespace("brms", quietly = TRUE)) {
  stanvar <- function(...) list(...)   # helpers build a stanvar at source time
} else {
  suppressPackageStartupMessages(library(brms))
}
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)
dir <- commandArgs(trailingOnly = TRUE)[1]
rd <- function(f) as.matrix(read.csv(file.path(dir, f), header = FALSE))
y <- rd("y.csv")[, 1]
group <- rd("group.csv")[, 1]
mu <- rd("mu.csv")
eta <- rd("eta.csv")
sc <- read.csv(file.path(dir, "scales.csv"))
xs <- rd("x.csv")
slopes <- list(list(sigma = sc$sd_c1, x = xs[, 1]), list(sigma = sc$sd_c2, x = xs[, 2]))
chain <- sc$chain
cases <- list(none = list(), conc = list(concentration_sigma = sc$sd_a),
              vm = list(direction_kappa = sc$kb),
              normal = list(direction_sigma = sc$sd_b),
              vm_conc = list(direction_kappa = sc$kb, concentration_sigma = sc$sd_a),
              normal_conc = list(direction_sigma = sc$sd_b, concentration_sigma = sc$sd_a),
              conc_gh = list(concentration_sigma = sc$sd_a, method = "gauss_hermite"),
              vm_conc_gh = list(direction_kappa = sc$kb, concentration_sigma = sc$sd_a,
                                method = "gauss_hermite"),
              vm_conc_exp = list(direction_kappa = sc$kb, concentration_sigma = sc$sd_a,
                                 kappa_link = exp),
              slope = list(concentration_sigma = sc$sd_a, concentration_slopes = slopes[1],
                           n_nodes = 6),
              vm_slopes_exp = list(direction_kappa = sc$kb, concentration_sigma = sc$sd_a,
                                   concentration_slopes = slopes, kappa_link = exp,
                                   n_nodes = 5),
              vm_slopes_gh = list(direction_kappa = sc$kb, concentration_sigma = sc$sd_a,
                                  concentration_slopes = slopes, method = "gauss_hermite",
                                  n_nodes = 8),
              slope_only = list(direction_kappa = sc$kb, concentration_slopes = slopes[2]))
for (nm in names(cases)) {
  ll <- do.call(group_marginal_log_likelihood,
                modifyList(list(y = y, group = group, mu = mu, eta = eta, n_nodes = 30),
                           cases[[nm]]))
  write.table(ll, file.path(dir, paste0("ll_", nm, ".csv")), sep = ",",
              row.names = FALSE, col.names = FALSE)
}
res <- loo_group_marginal(y, group, mu, eta = eta, chain_id = chain,
                          concentration_sigma = sc$sd_a, n_nodes = 30)
res2 <- res
res2$elpd_i[["2"]] <- -1
res2$elpd <- sum(res2$elpd_i)
cmp <- compare_group_loo(list(a = res, b = res2))
write.csv(data.frame(group = res$groups, elpd_i = res$elpd_i, k = res$pareto_k),
          file.path(dir, "loo.csv"), row.names = FALSE)
stopifnot(cmp$model[1] %in% c("a", "b"), cmp$delta_elpd[1] == 0,
          identical(res$needs_refit, res$groups[res$pareto_k > 0.7]))
cat("loo-group parity written\n")
