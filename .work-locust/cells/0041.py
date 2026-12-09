# Final-fit alignment curves (90% HDI, grid of 80) with the hierarchical
# data bootstrap (resample animals, then steps within animals; B=1000) at
# the observed order-density cells (open markers).
plots.plot_alignment_ppc_bootstrap(idata_hierarchical, df,
                                   save_path="figures/locust/order_density_alignment_ppc_bootstrap.pdf")
plt.show()