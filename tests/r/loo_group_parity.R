# Writes R's leave-one-group-out results for the inputs in a directory, for
# tests/test_loo_group_r.py to compare with Python.
# Usage: Rscript tests/r/loo_group_parity.R DIR
if (!requireNamespace("brms", quietly = TRUE)) {
  stanvar <- function(...) list(...)   # helpers build a stanvar at source time
} else {
  suppressPackageStartupMessages(library(brms))
}
source("R/unwrap_helpers.R")
dir <- commandArgs(trailingOnly = TRUE)[1]
rd <- function(f) as.matrix(read.csv(file.path(dir, f), header = FALSE))
y <- rd("y.csv")[, 1]
group <- rd("group.csv")[, 1]
mu <- rd("mu.csv")
eta <- rd("eta.csv")
sc <- read.csv(file.path(dir, "scales.csv"))
chain <- sc$chain
cases <- list(none = list(), conc = list(concentration_sigma = sc$sd_a),
              vm = list(direction_kappa = sc$kb),
              normal = list(direction_sigma = sc$sd_b),
              vm_conc = list(direction_kappa = sc$kb, concentration_sigma = sc$sd_a),
              normal_conc = list(direction_sigma = sc$sd_b, concentration_sigma = sc$sd_a))
xs <- rd("x.csv")
slopes <- list(list(sigma = sc$sd_c1, x = xs[, 1]), list(sigma = sc$sd_c2, x = xs[, 2]))
cases$vm_conc_slopes_exp <- list(direction_kappa = sc$kb, concentration_sigma = sc$sd_a,
                                 concentration_slopes = slopes, kappa_link = exp,
                                 n_nodes = 6, chunk = 64L)
cases$slope_only <- list(concentration_slopes = slopes[1], n_nodes = 6)
for (nm in names(cases)) {
  args <- modifyList(list(y = y, group = group, mu = mu, eta = eta, n_nodes = 30), cases[[nm]])
  ll <- do.call(group_marginal_log_lik, args)
  write.table(ll, file.path(dir, paste0("ll_", nm, ".csv")), sep = ",",
              row.names = FALSE, col.names = FALSE)
}
res <- loo_group_marginal(y, group, mu, eta = eta, chain_id = chain,
                          concentration_sigma = sc$sd_a, n_nodes = 30)
res2 <- loo_group_with_exact(res, c("2" = -1))
cmp <- compare_group_loo(list(a = res, b = res2))
write.csv(data.frame(group = res$groups, elpd_i = res$elpd_i, k = res$pareto_k),
          file.path(dir, "loo.csv"), row.names = FALSE)
stopifnot(res2$elpd_i[["2"]] == -1, res2$exact[3], !("2" %in% res2$needs_refit),
          cmp$model[1] %in% c("a", "b"), cmp$delta_elpd[1] == 0,
          abs(heldout_elpd(log(c(0.1, 0.3, 0.2, 0.4))) - log(0.25)) < 1e-12)
cat("loo-group parity written\n")
