cell_ppc <- cell_ppc_stats(animal_metadata, data, animal_rows, yrep)
# 2 columns x 6 panels, one row per condition: the left column walks
# x = order inside each density row (reds, densest = darkest) and the right
# column walks x = density (log 2) inside each order row (purples, most
# ordered = darkest). Open markers = the data bootstrap, filled markers =
# the posterior predictive; marker size grows with the animal count in the
# cell; the dashed line is zero alignment. This build drops a labs call
# bundled into a theme object when the composite is added to a plot, so the
# per-panel labels are attached to the plot itself.
dens_row <- rev(sort(unique(cell_ppc$density)))
order_row <- rev(sort(unique(cell_ppc$order)))
save_figure(cell_ppc_plot(cell_ppc), "order_density_cell_ppc_dots", 7.4, 7.5)
