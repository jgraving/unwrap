# Individual-level PPC (36 panels, one per order-density condition):
# per-animal alignment, within-animal bootstrap of the data (open markers,
# B=800) vs the individual-level posterior predictive (filled markers,
# 400 posterior predicts) with 90% HDIs.
plots.plot_individual_ppc(idata_hierarchical, df,
                          save_path="figures/locust/order_density_individual_cell_ppc.pdf")
plt.show()