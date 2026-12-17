# Periodic but not circular: figure construction.
#
# Sourced by notebooks_r/periodic_not_circular.ipynb (no standalone
# output). R twin of notebooks/periodic_not_circular_plots.py.

# Black bear activity over the day: posterior median and 90% HDI of the
# hourly detection probability at a typical site, per 1,000 camera-hours
# (twin of plot_black_bear_activity in the Python plots script).
black_bear_plot <- function(curves) {
  ggplot(curves, aes(Time, 1000 * median, colour = Season, fill = Season)) +
    geom_ribbon(aes(ymin = 1000 * low, ymax = 1000 * high), colour = NA, alpha = 0.25) +
    geom_line(linewidth = 0.6) +
    scale_colour_manual(values = c(Spring = "#f4a300", Fall = "#2f64ad")) +
    scale_fill_manual(values = c(Spring = "#f4a300", Fall = "#2f64ad")) +
    scale_x_continuous(breaks = c(0, 6, 12, 18, 24), limits = c(0, 24)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Time (hours)", y = "Hours with a bear detected\n(per 1,000 camera-hours)",
         colour = NULL, fill = NULL) +
    bear_theme()
}

# House figure style, as in the Python twin: Arial, 0.6 pt axes (ggplot
# linewidth is in units of about 2.13 pt), outward 3 pt ticks, no grid, no
# top or right spines, frameless legend in the top left.
bear_theme <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.6 / 2.13),
          axis.ticks = element_line(linewidth = 0.6 / 2.13),
          axis.ticks.length = unit(3, "pt"),
          axis.text = element_text(colour = "black", size = base_size - 1),
          legend.text = element_text(size = base_size - 1),
          legend.background = element_blank(),
          legend.position = "inside",
          legend.position.inside = c(0.02, 0.98),
          legend.justification = c(0, 1))
}
