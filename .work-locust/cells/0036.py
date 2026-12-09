# Posterior predictive alignment of the final fit (training-mean-centered
# predictors, 90% HDI, grid of 50), computed in locust_density_posthoc.
plots.plot_alignment(idata_hierarchical, df,
                     save_path="figures/locust/order_density_alignment.pdf")
plt.show()