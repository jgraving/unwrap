polar_stats <- polar_pdf_stats(fit, data)
# Two-row polar grid following the Python twin (locust_density_plots.py,
# plot_polar_pdfs): row 1 facets by order (curves = density levels, red
# shades), row 2 facets by density (curves = order levels, purple
# shades). The radius is 1 + pdf/peak_max, where peak_max is the shared
# peak of every cell's 90% HDI upper curve, so density zero sits on the
# ring at radius 1 and the shared peak on the ring at radius 2. The twin
# uses the mathematical orientation (0 at 3 o'clock,
# counter-clockwise) and no tick labels; the rings and a 0-degree spoke
# are drawn explicitly.
save_figure(polar_pdfs_plot(polar_stats$pdf_summary, polar_stats$theta), "order_density_polar_pdfs_grid", 11, 10)

cs <- coefficient_summary(fit, trace_parameters)
save_figure(coefficients_plot(cs), "order_density_coefficients", 2.6, 3.6)
