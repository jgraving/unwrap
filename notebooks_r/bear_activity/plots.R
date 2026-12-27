# Periodic predictors: figures.
#
# Sourced by notebooks_r/bear_activity/bear_activity.ipynb. R version of
# notebooks/bear_activity/plots.py.

# Green for spring and brown for autumn. The brown is much darker, so the two also
# differ for readers who do not see red and green.
BEAR_COLORS <- c(Spring = "#5aa02c", Fall = "#7a4a1e")
BEAR_GREY <- "#9e9e9e"
BEAR_DARK <- "#3a3a3a"

# Position of an hour on an axis from noon to noon, with midnight at 24.
hours_from_noon <- function(hours) ifelse(hours < 12, hours + 24, hours)

noon_axis <- function() list(
  geom_vline(xintercept = 24, colour = BEAR_GREY, linewidth = 0.3, linetype = "dotted"),
  scale_x_continuous(limits = c(12, 36), breaks = c(12, 18, 24, 30, 36),
                     labels = c("12:00", "18:00", "0:00", "6:00", "12:00"),
                     expand = expansion(mult = 0.02)),
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))),
  xlab("Time of day"))

# A curve from noon to noon, in two pieces that meet, or do not, at midnight.
split_at_midnight <- function(curves) {
  before <- curves[curves$Time <= 12, ]
  before$Time <- before$Time + 24
  rbind(cbind(curves[curves$Time >= 12, ], piece = "after noon"),
        cbind(before, piece = "after midnight"))
}

# Detections per 1,000 camera-hours from noon to noon, one panel per season. `observed`
# is bear_observed_activity(). `curves` and `previous` are bear_activity_curves() of the
# model and of the one before it (grey).
bear_activity_plot <- function(observed, curves = NULL, previous = NULL,
                               previous_label = "Previous model") {
  panels <- lapply(names(BEAR_COLORS), function(season) {
    color <- BEAR_COLORS[[season]]
    labels <- c("Model (90% HDI)", previous_label, "Observed")
    p <- ggplot() + noon_axis()
    if (!is.null(previous))
      p <- p + geom_line(data = split_at_midnight(previous[previous$Season == season, ]),
                         aes(Time, mean, group = piece, colour = labels[2]), linewidth = 0.6)
    if (!is.null(curves)) {
      d <- split_at_midnight(curves[curves$Season == season, ])
      p <- p + geom_ribbon(data = d, aes(Time, ymin = low, ymax = high, group = piece),
                           fill = color, alpha = 0.25) +
        geom_line(data = d, aes(Time, mean, group = piece, colour = labels[1]), linewidth = 0.6)
    }
    points <- observed[observed$Season == season, ]
    shown <- c(!is.null(curves), !is.null(previous), TRUE)
    p + geom_point(data = points, aes(hours_from_noon(Time), rate, colour = labels[3]),
                   shape = 21, fill = "white", size = 1.4, stroke = 0.4) +
      scale_colour_manual(values = setNames(c(color, BEAR_GREY, color), labels),
                          breaks = labels[shown], name = NULL,
                          guide = guide_legend(override.aes = list(
                            shape = c(NA, NA, 21)[shown],
                            linetype = c("solid", "solid", "blank")[shown]))) +
      labs(title = SEASON_NAMES[[season]],
           y = if (season == "Spring") "Hours with a bear detected\n(per 1,000 camera-hours)") +
      bear_theme()
  })
  same_height(panels)
}

# The panels side by side, with the same vertical axis.
same_height <- function(panels) {
  top <- max(vapply(panels, function(p)
    ggplot_build(p)$layout$panel_params[[1]]$y.range[2], numeric(1)))
  panels <- lapply(panels, function(p)
    p + coord_cartesian(ylim = c(0, 1.1 * top), expand = FALSE, clip = "off"))
  patchwork::wrap_plots(panels, nrow = 1L)
}

# ELPD differences from the best model, with standard errors across sites.
bear_comparison_plot <- function(table) {
  table$model <- factor(table$model, levels = rev(table$model))
  ggplot(table, aes(delta_elpd, model)) +
    geom_vline(xintercept = 0, colour = BEAR_GREY, linewidth = 0.3, linetype = "dashed") +
    geom_errorbar(aes(xmin = delta_elpd - se_delta_group, xmax = delta_elpd + se_delta_group),
                  width = 0.15, linewidth = 0.5, colour = BEAR_DARK, orientation = "y") +
    geom_point(colour = BEAR_DARK, size = 1.6) +
    labs(x = "ELPD difference from the best model", y = NULL) +
    bear_theme()
}

# Observed detections per hour (open circles) and the 90% interval of the detections
# simulated from the model, one panel per season.
bear_simulated_plot <- function(simulated) {
  panels <- lapply(names(BEAR_COLORS), function(season) {
    color <- BEAR_COLORS[[season]]
    labels <- c("Simulated (90% interval)", "Observed")
    d <- simulated[simulated$Season == season, ]
    d$x <- hours_from_noon(d$Time)
    ggplot(d, aes(x)) + noon_axis() +
      geom_linerange(aes(ymin = low, ymax = high), colour = color, linewidth = 0.5) +
      geom_point(aes(y = mean, colour = labels[1]), size = 1.2) +
      geom_point(aes(y = observed, colour = labels[2]), shape = 21, size = 1.7, stroke = 0.4) +
      scale_colour_manual(values = setNames(c(color, BEAR_DARK), labels), breaks = labels,
                          name = NULL,
                          guide = guide_legend(override.aes = list(shape = c(16, 21)))) +
      labs(title = SEASON_NAMES[[season]], y = if (season == "Spring") "Hours with a bear detected") +
      bear_theme()
  })
  same_height(panels)
}

# House figure style, Arial, 0.6 pt axes (ggplot
# linewidth is in units of about 2.13 pt), outward 3 pt ticks, no grid, no
# top or right spines, frameless legend in the top right.
bear_theme <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.6 / 2.13),
          axis.ticks = element_line(linewidth = 0.6 / 2.13),
          axis.ticks.length = unit(3, "pt"),
          axis.text = element_text(colour = "black", size = base_size - 1),
          legend.text = element_text(size = base_size - 1),
          plot.title = element_text(hjust = 0.5, size = base_size),
          plot.margin = margin(4, 10, 4, 4),
          legend.key.height = unit(9, "pt"),
          legend.background = element_blank(),
          legend.position = "inside",
          legend.position.inside = c(0.98, 1),
          legend.justification = c(1, 1))
}
