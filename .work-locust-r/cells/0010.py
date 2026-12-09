# Data grids: one panel per (order, density) condition, colored by the
# shared deep-purple 2D map (black -> red along order, black -> blue along
# density, channelwise max) with the square 2D key on the right. Each panel
# title names its condition; every trajectory panel shares one +/-8 m window
# and every vector panel one shared scale, so cells compare at a glance.
orders_g <- sort(unique(merged_df$order))       # low at top -> high at bottom
densities_g <- sort(unique(merged_df$density))  # low at left -> high at right
n_rows_g <- length(orders_g)
n_cols_g <- length(densities_g)
stopifnot(all(table(merged_df$order, merged_df$density) > 0))
gtitle_levels <- unlist(lapply(orders_g, function(o)
  vapply(densities_g, function(d) cell_title(o, d), character(1))))
merged_df$gcol <- cell_color2(match(merged_df$order, orders_g) - 1L,
  match(merged_df$density, densities_g) - 1L, n_rows_g, n_cols_g)
merged_df$gtitle <- factor(cell_title(merged_df$order, merged_df$density),
  levels = gtitle_levels)
p_key <- grid_color_key(n_rows_g, n_cols_g)
p_paths <- trajectory_grid_plot(merged_df, n_cols_g)
save_figure(patchwork::wrap_plots(p_paths, p_key, widths = c(8.6, 1.35)),
  "trajectories_order_by_density_grid", 9.4, 8.4)
# Mean displacement per animal in step-length units (r = 1 = one 0.24 m
# step), inside the unit circle; one shared window across all panels.
vectors <- aggregate(cbind(dX, dY) ~ order + density + fname,
  data = merged_df, FUN = mean)
step_L_m <- 6 * 0.04
Lvec <- max(nice_ceil(max(abs(vectors$dX), abs(vectors$dY)) / step_L_m), 1.15)
vectors$vx <- vectors$dX / step_L_m
vectors$vy <- vectors$dY / step_L_m
vectors$gcol <- cell_color2(match(vectors$order, orders_g) - 1L,
  match(vectors$density, densities_g) - 1L, n_rows_g, n_cols_g)
vectors$gtitle <- factor(cell_title(vectors$order, vectors$density),
  levels = gtitle_levels)
circle <- data.frame(x = cos(seq(0, 2 * pi, length.out = 257)),
  y = sin(seq(0, 2 * pi, length.out = 257)))
zero_seg <- data.frame(x = 0, xend = 1, y = 0, yend = 0)
zero_tick <- data.frame(x = 0.96, xend = 1.02, y = 0, yend = 0)
p_vectors <- mean_vector_grid_plot(vectors, circle, zero_seg, zero_tick,
  n_cols_g, Lvec)
save_figure(patchwork::wrap_plots(p_vectors, p_key, widths = c(8.6, 1.35)),
  "mean_vectors_order_by_density_grid", 8.5, 7.5)
