# PSIS leave-one-individual-out of every candidate: each held-out
# individual's concentration offset is integrated over N(0, sd^2) with
# 60-node Gauss-Hermite quadrature (loo_group_marginal), on 1000 evenly
# spaced draws per chain; the candidates are ranked by ELPD with
# differences paired across individuals (best model at 0).
# n_k_over_threshold counts individuals with Pareto k > 0.7.
loio_cmp <- loio_comparison(candidates$fits, data)
sweep_df <- loio_cmp$table
print(sweep_df)
p_selection <- selection_forest_plot(sweep_df)
save_figure(p_selection, "order_density_model_selection", 1.8,
  0.33 * nrow(sweep_df))