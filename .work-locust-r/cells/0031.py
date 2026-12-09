grid_stats <- final_grid_stats(fit, data)
save_figure(alignment_order_plot(grid_stats$alignment_summary), "order_density_alignment", 10, 6)
save_figure(alignment_density_plot(grid_stats$density_summary), "density_order_alignment", 10, 6)

pdf0 <- summarize_log_density(grid_stats$mu_grid, grid_stats$k_grid, grid_stats$grid)
save_figure(elpd0_order_plot(pdf0), "order_density_elpd0", 10, 6)
pdf0_density <- summarize_log_density(grid_stats$mu_density, grid_stats$k_density, grid_stats$density_grid)
save_figure(elpd0_density_plot(pdf0_density), "density_order_elpd0", 10, 6)
