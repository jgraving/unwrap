# Combined figure: model comparison (delta ELPD, left) next to the
# coefficient posteriors (mu vs kappa, right).
plots.plot_selection_and_coefficients(sweep_df, idata_hierarchical,
                                      save_path="figures/locust/order_density_model_selection_and_coefficients.pdf")
plt.show()