# Posterior predictive density at the march direction (0 deg), computed in
# log space and exponentiated (90% HDI, grid of 50).
plots.plot_elpd0(idata_hierarchical, df,
                 save_path="figures/locust/order_density_elpd0.pdf")
plt.show()