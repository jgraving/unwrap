# Initial uncentered screening-fit alignment, 68% HDI as in Python.
screen_alignment_df <- screen_alignment_stats(screen_fit)
save_figure(screen_alignment_plot(screen_alignment_df), "order_density_alignment_screening", 10, 6)
