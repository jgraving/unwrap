# Cell-level alignment: data bootstrap (open markers, B=1000) vs the
# posterior predictive (filled markers; simulate the same number of steps
# per animal from the individual-level likelihood, B=600) at each observed
# order-density cell.
plots.plot_cell_ppc_dots(idata_hierarchical, df,
                         save_path="figures/locust/order_density_cell_ppc_dots.pdf")
plt.show()