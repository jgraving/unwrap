# Per-cell posterior predictive von Mises PDFs (median + 90% HDI band over
# a 900-point circle), per order (top row) and per density (bottom row).
plots.plot_polar_pdfs(idata_hierarchical, df,
                      save_path="figures/locust/order_density_polar_pdfs_grid.pdf")
plt.show()