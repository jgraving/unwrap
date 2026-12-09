# Python twin: synthetic 6 x 6 order-density stimulus grid (7 x 6 figure).
# Rows = order (0.0 top -> 1.0 bottom), columns = density (1 left -> 64
# right); each panel shows density walks of 60 steps (length 0.04),
# von Mises about 0 degrees with kappa = inverse_A1(order) (order 1 is
# straight). Panel colors come from the shared deep-purple 2D map
# (black -> red along order + black -> blue along density, channelwise
# max), with the 2D color key on the right.
set.seed(SEED)
# These level vectors are consumed by the screening cells below (c15+);
# the schematic keeps using them as well.
density_levels <- c(1, 4, 8, 16, 32, 64)
order_levels <- seq(0, 1, by = 0.2)
save_figure(stimulus_grid_plot(), "order_density_pairwise_trajectories_only", 7, 6)
