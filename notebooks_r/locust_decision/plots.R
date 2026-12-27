# Locust direction/mixture: figure construction.
#
# Sourced by notebooks_r/locust_decision/locust_decision.ipynb
# (no standalone output). R twin of notebooks/locust_decision/plots.py:
# the notebook keeps the data, the preprocessing, the fits (and their
# fit-cache names), the seeds and the printed post-hoc tables; only the
# figure construction lives here (plus the colour and axis-label
# constants the builders share).

BLUE <- "#0173B2"    # seaborn colorblind
ORANGE <- "#DE8F05"  # seaborn colorblind
HYP_COLORS <- c("Optic flow" = BLUE, "Vec. encoding" = ORANGE)

model_labels <- c(Bimodal = "Bimodal\n(Vec. encoding)",
                  Unimodal = "Unimodal\n(Optic flow)")

tab20 <- c("#1F77B4", "#AEC7E8", "#FF7F0E", "#FFBB78", "#2CA02C", "#98DF8A",
           "#D62728", "#FF9896", "#9467BD", "#C5B0D5", "#8C564B", "#C49C94",
           "#E377C2", "#F7B6D2", "#7F7F7F", "#C7C7C7", "#BCBD22", "#DBDB8D",
           "#17BECF", "#9EDAE5")

# One dark grey path per animal (the observation colour of the paper
# figures), as in the Python twin, in a +/-limit window; `points = TRUE`
# marks every step's end point. `segments` comes from trajectory_segments().
trajectory_panel <- function(segments, df, limit, points = FALSE) {
  p <- ggplot(segments, aes(x, y)) +
    geom_segment(aes(xend = xend, yend = yend), linewidth = 0.25,
      colour = PAPER_OBSERVED, alpha = 0.6) +
    coord_equal(xlim = c(-limit, limit), ylim = c(-limit, limit)) +
    labs(x = "x (m)", y = "y (m)",
      title = if (points) "Start of each path" else "All paths") +
    theme(legend.position = "none")
  if (points) p <- p + geom_point(data = df, aes(X, Y), inherit.aes = FALSE,
    size = 0.35, colour = PAPER_OBSERVED, alpha = 0.6)
  p
}

# The segments between successive step end points of every animal.
trajectory_segments <- function(df) {
  do.call(rbind, lapply(split(df, df$animal), function(g) {
    g <- g[order(g$iteration), ]
    n <- nrow(g)
    data.frame(animal_id = g$animal_id[-1L], iteration = g$iteration[-1L],
      x = g$X[-n], y = g$Y[-n], xend = g$X[-1L], yend = g$Y[-1L])
  }))
}

# Every animal's path, zoomed out (+/-30 m) and in (+/-5 m, with the step
# end points).
trajectory_figure <- function(df) {
  segments <- trajectory_segments(df)
  trajectory_panel(segments, df, 30) + trajectory_panel(segments, df, 5, points = TRUE)
}

observed_polar_plot <- function(raw_densities) {
  # Same radius convention as the other polar figures: density zero sits on
  # the ring at radius 1 (the bars rise from it) and the shared peak of all
  # histograms sits on the ring at radius 2; the 0-degree spoke marks the
  # 3 o'clock zero of the mathematical orientation.
  peak_max_hist <- max(raw_densities$density)
  raw_densities$radius <- 1 + raw_densities$density / peak_max_hist
  ggplot(raw_densities) +
    geom_rect(aes(xmin = left, xmax = right, ymin = 1, ymax = radius), fill = "grey35") +
    geom_hline(yintercept = c(1, 2), colour = "grey40", linewidth = 0.25) +
    geom_segment(data = data.frame(x = 0, xend = 0, y = 1, yend = 2.01),
      inherit.aes = FALSE,
      aes(x = x, xend = xend, y = y, yend = yend),
      colour = "grey20", linewidth = 0.25) +
    scale_x_continuous(limits = c(-pi, pi), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 2.05), expand = c(0, 0)) +
    coord_polar(start = pi / 2, direction = -1) +
    facet_wrap(~ individual, ncol = 7) + theme_void(base_size = 8)
}

# Traces of the named quantities of an extracted state (extract_state).
state_trace_plot <- function(state, parameters) {
  stopifnot(parameters %in% names(state$quantities))
  draws <- cbind(as.data.frame(state$draws)[c(".iteration", ".chain")],
                 as.data.frame(state$quantities[parameters], optional = TRUE))
  trace_plot(draws, parameters, angular = Filter(is_direction, parameters))
}

elpd_plot <- function(elpd_table) {
  ggplot(elpd_table, aes(elpd, factor(model, levels = c("Bimodal", "Unimodal")),
                                   colour = model, shape = model)) +
    scale_y_discrete(labels = model_labels) +
    geom_errorbar(aes(xmin = elpd - se, xmax = elpd + se), orientation = "y", width = 0.15) +
    geom_point(size = 2.5) + scale_colour_manual(values = c(Bimodal = ORANGE, Unimodal = BLUE)) +
    scale_shape_manual(values = c(Bimodal = 15, Unimodal = 16)) +
    labs(x = "ELPD (\u00b1 1 SE)", y = NULL) + theme(legend.position = "none")
}

elpd_individual_plot <- function(elpd_long) {
  ggplot(elpd_long,
    aes(value, factor(individual, levels = individual_levels), colour = model, shape = model)) +
    geom_point(position = position_dodge(width = 0.5), size = 1.8) +
    scale_colour_manual(values = c(Bimodal = ORANGE, Unimodal = BLUE)) +
    scale_shape_manual(values = c(Bimodal = 15, Unimodal = 16)) +
    labs(x = "ELPD contribution", y = "Individual", colour = NULL, shape = NULL) + theme(legend.position = "bottom")
}

elpd_delta_plot <- function(elpd_individual) {
  ggplot(elpd_individual,
    aes(delta, factor(individual, levels = individual_levels))) +
    geom_point(size = 1.8) + geom_vline(xintercept = 0, linetype = "dashed") +
    labs(x = "ELPD difference (bimodal \u2212 unimodal)", y = NULL)
}

# A ring plot of the density of density_ppc(), 0 on the inner ring and counterclockwise
# from 0\u00b0 on the right: the data (black) and the simulations (median and 90% HDI).
density_ring <- function(check, colour, base, scale, line) {
  ggplot(check, aes(theta)) +
    geom_hline(yintercept = c(base, 2 * base), colour = "grey75", linewidth = 0.25) +
    annotate("segment", x = 0, xend = 0, y = base, yend = 2 * base, colour = "grey75",
      linewidth = 0.25) +
    geom_ribbon(aes(ymin = base + low / scale, ymax = base + high / scale), fill = colour,
      alpha = 0.25) +
    geom_line(aes(y = base + median / scale, alpha = "Model"), colour = colour, linewidth = line) +
    geom_line(aes(y = base + observed / scale, alpha = "Data"), colour = "#3a3a3a",
      linewidth = 0.8 * line) +
    scale_y_continuous(limits = c(0, NA), expand = c(0, 0)) +
    coord_polar(start = pi / 2, direction = -1, clip = "off")
}

# The check of the population, one ring per model. `checks` is a named list of
# density_ppc() results.
population_ppc_plot <- function(checks) {
  colours <- c(Bimodal = ORANGE, Unimodal = BLUE)
  patchwork::wrap_plots(lapply(names(checks), function(model)
    density_ring(checks[[model]], colours[[model]], base = 0.5, scale = 1, line = 0.6) +
      scale_x_continuous(limits = c(-pi, pi), breaks = NULL, expand = c(0, 0)) +
      annotate("text", x = c(-pi / 2, 0, pi / 2, pi), y = 1.07,
        label = c("\u221290\u00b0", "0\u00b0", "90\u00b0", "\u00b1180\u00b0"),
        hjust = c(0.5, 0, 0.5, 1), vjust = c(1, 0.5, 0, 0.5), size = 8 / .pt,
        family = "Arial") +
      labs(title = model) + theme_void(base_size = 8) +
      # the margin leaves room for the labels between the two rings
      theme(plot.title = element_text(colour = colours[[model]], hjust = 0.5,
        margin = margin(b = 8)), plot.margin = margin(4, 24, 8, 24)) +
      data_model_key(shape = NA, linetype = "solid")), nrow = 1, guides = "collect") &
    theme(legend.position = "bottom")
}

# The check of each locust, from the most to the fewest headings, with the observed
# headings as dots on the outer ring. Each panel has its own scale.
individual_ppc_plot <- function(check, headings, individual) {
  order <- order(-tabulate(individual))
  top <- tapply(pmax(check$high, check$observed), check$individual, max) / 0.9
  for (v in c("observed", "median", "low", "high"))
    check[[v]] <- check[[v]] / top[check$individual]
  check$panel <- factor(check$individual, order)
  dots <- data.frame(theta = wrap_pi(headings), panel = factor(individual, order))
  density_ring(check, ORANGE, base = 1, scale = 1, line = 0.35) +
    geom_point(data = dots, aes(theta, 2), colour = "#3a3a3a", alpha = 0.5, size = 0.4,
      stroke = 0) +
    scale_x_continuous(limits = c(-pi, pi), expand = c(0, 0)) +
    facet_wrap(~ panel, ncol = 9) + theme_void(base_size = 8) +
    theme(strip.text = element_blank(), panel.spacing = grid::unit(2, "pt")) +
    data_model_key(shape = NA, linetype = "solid", colour = c("#3a3a3a", ORANGE))
}

population_dots <- function(table, label, baseline, invert = FALSE,
                          baseline_label = NULL) {
  levels <- if (invert) c("Optic flow", "Vec. encoding")
          else c("Vec. encoding", "Optic flow")
  p <- ggplot(table, aes(center, factor(hypothesis, levels = levels),
          colour = hypothesis, shape = hypothesis)) +
    geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", width = 0.15) +
    geom_point(size = 2.5) + geom_vline(xintercept = baseline, linetype = "dashed") +
    scale_colour_manual(values = HYP_COLORS) +
    scale_shape_manual(values = c("Optic flow" = 16, "Vec. encoding" = 15)) +
    labs(x = label, y = "") +
    # room on the right for a tick label at the end of the axis
    theme(legend.position = "none", plot.margin = margin(5.5, 12, 5.5, 5.5))
  if (!is.null(baseline_label)) {
    # A vertical label left of the dashed baseline, between the two rows. At
    # angle = 90 a negative vjust moves the text to the left, away from the line.
    p <- p +
      annotate("text",
               x = baseline, y = 1.5,
               label = baseline_label, angle = 90, hjust = 0.5, vjust = -0.6,
               size = 2.8)
  }
  p
}

individual_dots <- function(table, label, baseline, limits = NULL) {
  labels <- unique(table$individual)
  table$individual <- factor(table$individual, levels = rev(labels))
  dodge <- position_dodge(width = 0.5)
  main <- ggplot(table, aes(center, individual, colour = hypothesis, shape = hypothesis)) +
    geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", width = 0.2, position = dodge) +
    geom_point(size = 1.6, position = dodge) +
    geom_vline(xintercept = baseline, linetype = "dashed") +
    scale_colour_manual(values = HYP_COLORS) +
    scale_shape_manual(values = c("Optic flow" = 16, "Vec. encoding" = 15)) +
    labs(x = label, y = "Individual", tag = "a.") +
    theme(legend.position = "top",
          legend.background = element_rect(fill = "white", colour = "grey50"))
  if (!is.null(limits)) main <- main + coord_cartesian(xlim = limits)
  probs <- table[!duplicated(table$individual), ]
  probability <- ggplot(probs, aes(probability, individual)) +
    geom_point(size = 1.6) + geom_vline(xintercept = 0.5, linetype = "dashed") +
    geom_vline(xintercept = 1) + scale_x_continuous(limits = c(0, 1.02)) +
    labs(x = "P(Vec. encoding > Optic flow)", y = "", tag = "b.") +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  main + probability + plot_layout(widths = c(1.35, 1))
}
