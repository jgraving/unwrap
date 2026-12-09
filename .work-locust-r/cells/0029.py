# PSIS leave-one-individual-out of the final model (not per-step LOO):
# ELPD, its SE and the Pareto k summary over the 444 individuals.
final_loio <- loio_cmp$results[["Density x Order"]]
c(elpd = final_loio$elpd, se = final_loio$se,
  max_pareto_k = max(final_loio$pareto_k),
  n_pareto_k_above_0.7 = sum(final_loio$pareto_k > 0.7))