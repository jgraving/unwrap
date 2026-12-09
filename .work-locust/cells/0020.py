# Screening-fit posterior predictive alignment A(kappa)*cos(mu) on the
# order/density grids (uncentered predictors, 68% HDI, grid of 50),
# computed in locust_density_posthoc.
plots.plot_alignment_screening(idata, merged_df,
                               save_path="figures/locust/order_density_alignment_screening.pdf")
plt.show()