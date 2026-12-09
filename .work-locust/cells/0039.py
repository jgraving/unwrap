# Fixed-effect coefficient posteriors (mu vs kappa, pre-link scale) with
# 95% HDI error bars; circular for the mu intercept.
plots.plot_coefficients(idata_hierarchical,
                        save_path="figures/locust/order_density_coefficients.pdf")
plt.show()