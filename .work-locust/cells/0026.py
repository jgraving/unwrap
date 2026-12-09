# PSIS leave-one-individual-out of every candidate: each held-out
# individual's concentration offset is integrated over N(0, sigma^2) with
# 60-node Gauss-Hermite quadrature (unwrap.inference.loo_group_marginal),
# and the candidates are ranked by ELPD, with differences paired across
# individuals (best model at 0). n_k_over_threshold counts individuals
# with Pareto k > 0.7, whose scores are unreliable.
sweep_df, loio_results = posthoc.loio_comparison(fits, df)
print(sweep_df[["pretty_name", "elpd", "se", "delta_elpd", "se_delta_elpd",
                "pareto_k_max", "n_k_over_threshold", "best_model"]]
      .to_string(index=False, float_format="{:.4f}".format))