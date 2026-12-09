trace_parameters <- c("b_Intercept", "b_t_density", "b_t_order", "b_t_density:t_order",
  "b_kappa_Intercept", "b_kappa_t_density", "b_kappa_t_order", "b_kappa_t_density:t_order")
save_figure(trace_plot(fit, trace_parameters, circular_parameters), "trace", 9, 6)
