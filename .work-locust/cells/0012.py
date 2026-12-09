# XY trajectories for every locust per (order, density) condition (colored
# by the shared 2D order/density key); the matplotlib "how" lives in the
# sibling plotting script.
plots.plot_trajectory_grid(merged_df,
                           save_path="figures/locust/trajectories_order_by_density_grid.pdf")
plt.show()