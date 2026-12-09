# Combined selection + coefficient figure: the sweep forest (left) beside
# the coefficient posteriors (right); both halves reuse the objects built
# above and share the inverted row order.
p_coef_comp <- coef_comp_plot(cs)
p_composite <- patchwork::wrap_plots(p_selection, p_coef_comp, ncol = 2)
save_figure(p_composite,
  "order_density_model_selection_and_coefficients", 4.0, 1.85)
