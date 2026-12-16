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
    expand_limits(y = 0) +
    labs(x = "Time (hours)", y = "Hours with a bear detected\n(per 1,000 camera-hours)",
         colour = NULL, fill = NULL)
}
