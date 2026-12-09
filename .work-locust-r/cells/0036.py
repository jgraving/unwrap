set.seed(SEED + 30L)
B_DATA <- if (quick_run) 150L else 1000L
B_MODEL <- if (quick_run) 100L else 600L
B_INDIV <- if (quick_run) 150L else 800L
N_REPLICATES <- if (quick_run) 100L else 400L
ppc_sim <- individual_ppc_simulation(fit, data)
yrep <- ppc_sim$yrep
animal_rows <- ppc_sim$animal_rows
animal_metadata <- ppc_sim$animal_metadata
individual_ppc <- ppc_sim$individual_ppc
# Python twin: 36-panel individual PPC (rows = density low top -> high
# bottom, columns = order). Per animal: the within-animal data bootstrap
# (open black marker + black CI) sits left of the individual-level
# posterior predictive (filled red marker + red CI); dashed zero,
# animal ids along x at 90 degrees, shared y on [-1.05, 1.05] with
# ticks every 0.5, "Model/Data" legend on the bottom-right panel.
ind_ppc <- individual_ppc_plot(individual_ppc)
save_figure(ind_ppc$plt, "order_density_individual_cell_ppc", ind_ppc$width,
  ind_ppc$height)