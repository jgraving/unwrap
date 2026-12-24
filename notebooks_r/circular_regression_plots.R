# Circular regression: figure construction.
#
# Sourced by notebooks_r/circular_regression.ipynb (no standalone
# output). R twin of notebooks/circular_regression_plots.py: the
# notebook keeps the fit, the diagnostic values and the posterior
# computation; only the plot construction lives here.

bearing_degrees <- function(theta) (pi/2 + wrap_pi(theta - pi/2)) * 180/pi

# wrapped_band() for angles in degrees, on an axis from `lower`.
wrapped_deg <- function(..., lower = -90) wrapped_band(..., lower = lower, period = 360)

# Draws occupy rows. Center angles before taking quantiles so a band can
# cross the signed-angle boundary at 180 degrees (equal-tailed version,
# used by the replicated-data figure, twin of the Python _direction_summary).
direction_band <- function(x, draws) {
  center <- Arg(colMeans(exp(1i * draws)))
  deviations <- wrap_pi(sweep(draws, 2, center, "-"))
  offsets <- apply(deviations, 2, quantile, probs = c(0.05, 0.95)) * 180/pi
  value <- bearing_degrees(center)
  data.frame(x, value, low = value + offsets[1, ], high = value + offsets[2, ])
}

linear_band <- function(x, draws) {
  q <- apply(draws, 2, quantile, probs = c(0.05, 0.5, 0.95))
  data.frame(x, value = q[2, ], low = q[1, ], high = q[3, ])
}

# Median with the shortest (HDI) interval, as the Python twin's predictions
# figure draws the concentration band (linear_hdi); the PPC figure keeps
# the equal-tailed linear_band above.
hdi_band <- function(x, draws) {
  q <- t(apply(draws, 2, function(z) {
    iv <- as.numeric(linear_hdi(z, prob = 0.90))
    c(iv[1], iv[2], median(z))
  }))
  data.frame(x, value = q[, 3], low = q[, 1], high = q[, 2])
}

cue_facets <- function(p, labels) {
  p + facet_wrap(~ panel, scales = "free_y", labeller = as_labeller(labels)) +
    scale_x_continuous(breaks = seq(-1, 1, by = 0.5)) +
    labs(x = "Cue strength (x)", y = NULL) +
    theme(legend.position = "bottom", panel.grid = element_blank(),
          strip.background = element_blank(), strip.text = element_text(face = "bold"))
}

predictions_plot <- function(data, grid_x, pred, true_mu, true_kappa) {
  degrees <- 180 / pi
  band <- circular_band(pred$mu, prob = 0.90)
  fitted <- wrapped_deg(grid_x, degrees * band$center, degrees * band$low,
    degrees * band$high)
  truth <- wrapped_deg(grid_x, degrees * unwrap_angles(true_mu))
  kappa <- transform(hdi_band(grid_x, pred$kappa), truth = true_kappa)
  observed <- data.frame(x = data$x, value = bearing_degrees(data$y))
  colours <- c("Individual headings" = "#616161", "Fitted" = "#2f64ad",
    "90% HDI" = "#2f64ad", "Generating curve" = "#3a3a3a")
  linetypes <- c("Individual headings" = 1, "Fitted" = 1, "90% HDI" = 1,
    "Generating curve" = 2)
  cue_axes <- function(p) p +
    scale_x_continuous(breaks = seq(-1, 1, by = 0.5)) +
    labs(x = "Cue strength (x)") +
    theme_classic(base_size = 10) +
    theme(panel.grid.major.y = element_line(colour = "grey90",
      linewidth = 0.5), panel.grid.minor = element_blank(),
      plot.title = element_text(size = 11))
  p_bearing <- ggplot() +
    geom_point(data = observed, aes(x, value), size = 1, alpha = 0.25,
      colour = "#616161") +
    geom_ribbon(data = fitted, aes(x, ymin = low, ymax = high, group = piece),
      fill = "#2f64ad", alpha = 0.24) +
    geom_line(data = fitted, aes(x, value, group = piece), colour = "#2f64ad",
      linewidth = 0.9) +
    geom_line(data = truth, aes(x, value, group = piece), colour = "#3a3a3a",
      linetype = 2, linewidth = 0.7) +
    scale_y_continuous(breaks = c(-90, 0, 90, 180, 270)) +
    coord_cartesian(ylim = c(-90, 270), expand = FALSE) +
    labs(title = "Where do animals point?", y = "Bearing (degrees)")
  p_kappa <- ggplot(kappa, aes(x, value)) +
    geom_ribbon(aes(ymin = low, ymax = high), fill = "#2f64ad", alpha = 0.24) +
    geom_line(colour = "#2f64ad", linewidth = 0.9) +
    geom_line(aes(y = truth), colour = "#3a3a3a", linetype = 2,
      linewidth = 0.7) +
    coord_cartesian(ylim = c(0, max(kappa$high) * 1.05), expand = FALSE) +
    labs(title = "How tightly do they align?", y = "Concentration (\u03ba)")
  # One-row legend strip mirroring the twin's handles: the observed
  # points, the fitted line, the HDI band (a faint thick segment stands
  # in for the filled interval) and the dashed generating curve.
  strip_data <- data.frame(x = c(0, 1), y = 0)
  legend_plot <- ggplot() +
    geom_point(data = data.frame(x = 0, y = 0),
      aes(x, y, colour = "Individual headings"), size = 1.5) +
    geom_line(data = strip_data,
      aes(x, y, colour = "Fitted", linetype = "Fitted"), linewidth = 0.9) +
    geom_line(data = strip_data,
      aes(x, y, colour = "90% HDI", linetype = "90% HDI"), linewidth = 3,
      alpha = 0.24) +
    geom_line(data = strip_data,
      aes(x, y, colour = "Generating curve", linetype = "Generating curve"),
      linewidth = 0.7) +
    scale_colour_manual(name = NULL, breaks = names(colours),
      values = colours) +
    scale_linetype_manual(name = NULL,
      breaks = c("Fitted", "90% HDI", "Generating curve"),
      values = linetypes[c("Fitted", "90% HDI", "Generating curve")]) +
    # The strip data sits outside these limits: it exists only to
    # register the legend keys and stays clipped away.
    coord_cartesian(xlim = c(-10, -9), ylim = c(-10, -9)) +
    guides(colour = guide_legend(nrow = 1, keywidth = grid::unit(1.6, "cm"),
      override.aes = list(linetype = c(1, 1, 1, 2))), linetype = "none") +
    theme_void(base_size = 9) +
    theme(legend.position = "bottom", legend.key = element_blank(),
      legend.margin = margin())
  patchwork::wrap_plots(
    patchwork::wrap_plots(cue_axes(p_bearing), cue_axes(p_kappa), ncol = 2),
    legend_plot, ncol = 1, heights = c(10, 1.2))
}

ppc_plot <- function(levels, observed, predicted) {
  mu <- transform(direction_band(levels, Arg(predicted)), panel = "A",
                  observed = bearing_degrees(Arg(observed)))
  alignment <- transform(linear_band(levels, Mod(predicted)), panel = "B", observed = Mod(observed))
  intervals <- rbind(mu, alignment)
  limits <- data.frame(x = 0, value = c(-90, 270, 0, 1), panel = c("A", "A", "B", "B"))
  p <- ggplot(intervals, aes(x, value)) +
    geom_blank(data = limits) +
    geom_linerange(aes(ymin = low, ymax = high), colour = "#2f64ad", linewidth = 1.2) +
    geom_point(aes(shape = "Predictive center"), size = 2, colour = "#2f64ad") +
    geom_point(aes(y = observed, shape = "Observed group"), size = 2.6,
               fill = "#3a3a3a", colour = "white", stroke = 0.3) +
    scale_shape_manual(values = c("Predictive center" = 16, "Observed group" = 23),
                       name = NULL) +
    labs(caption = "Bars enclose 90% of replicated groups at the same cue strength.")
  cue_facets(p, c(A = "Group mean bearing (degrees)", B = "Group mean resultant length"))
}

# Two groups along the cue (twin of the Python plot_treatment): bearing
# with each group's fitted curve and 90% HDI, the turn from control to
# treated, and each group's concentration. group_pred holds, for each
# group name, list(mu = draws x grid, kappa = draws x grid); true_mu and
# true_kappa hold the generating curves by group; turn_draws is
# wrap_pi(mu_treated - mu_control) for each draw.
treatment_plot <- function(data, grid_x, group_pred, turn_draws, true_mu,
  true_kappa, true_turn) {
  degrees <- 180 / pi
  groups <- c("control", "treated")
  fills <- c(control = "#9e9e9e", treated = "#f4a300")
  lines <- c(control = "#6b6b6b", treated = "#b77a00")
  # wrapped_band numbers its copies; name them by group too, so a line never
  # joins two copies or two groups.
  pieces <- function(d, g) {
    d$piece <- paste(g, d$piece)
    d$group <- g
    d
  }
  fitted <- do.call(rbind, lapply(groups, function(g) {
    band <- circular_band(group_pred[[g]]$mu, prob = 0.90)
    pieces(wrapped_deg(grid_x, degrees * band$center, degrees * band$low,
      degrees * band$high), g)
  }))
  truth <- do.call(rbind, lapply(groups, function(g)
    pieces(wrapped_deg(grid_x, degrees * unwrap_angles(true_mu[[g]])), g)))
  observed <- data.frame(x = data$x, value = bearing_degrees(data$y),
    group = as.character(data$group))
  turn_band <- circular_band(turn_draws, prob = 0.90)
  turn <- pieces(wrapped_deg(grid_x, degrees * turn_band$center,
    degrees * turn_band$low, degrees * turn_band$high, lower = -180), "turn")
  turn_truth <- pieces(wrapped_deg(grid_x, degrees * unwrap_angles(true_turn),
    lower = -180), "turn")
  kappa <- do.call(rbind, lapply(groups, function(g)
    transform(hdi_band(grid_x, group_pred[[g]]$kappa), truth = true_kappa[[g]],
      group = g)))

  cue_axes <- function(p) p +
    scale_x_continuous(breaks = seq(-1, 1, by = 0.5)) +
    labs(x = "Cue strength (x)") +
    theme_classic(base_size = 10) +
    theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.5),
      panel.grid.minor = element_blank(), plot.title = element_text(size = 11),
      legend.position = "bottom")
  group_scales <- list(
    scale_colour_manual(name = NULL, values = lines,
      labels = c(control = "Control (fitted, 90% HDI)",
        treated = "Treated (fitted, 90% HDI)")),
    scale_fill_manual(values = fills, guide = "none"))

  p_bearing <- ggplot() +
    geom_point(data = observed, aes(x, value, fill = group), shape = 21,
      stroke = 0, size = 0.9, alpha = 0.2) +
    geom_ribbon(data = fitted, aes(x, ymin = low, ymax = high, fill = group,
      group = piece), alpha = 0.3) +
    geom_line(data = fitted, aes(x, value, colour = group, group = piece),
      linewidth = 0.9) +
    geom_line(data = truth, aes(x, value, group = piece), colour = "#3a3a3a",
      linetype = 2, linewidth = 0.5) +
    group_scales +
    scale_y_continuous(breaks = c(-90, 0, 90, 180, 270)) +
    coord_cartesian(ylim = c(-90, 270), expand = FALSE) +
    labs(title = "Where do animals point?", y = "Bearing (degrees)")
  p_turn <- ggplot() +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_ribbon(data = turn, aes(x, ymin = low, ymax = high, group = piece),
      fill = "#f4a300", alpha = 0.3) +
    geom_line(data = turn, aes(x, value, group = piece), colour = "#b77a00",
      linewidth = 0.9) +
    geom_line(data = turn_truth, aes(x, value, group = piece),
      colour = "#3a3a3a", linetype = 2, linewidth = 0.5) +
    scale_y_continuous(breaks = c(-180, -90, 0, 90, 180)) +
    coord_cartesian(ylim = c(-180, 180), expand = FALSE) +
    labs(title = "Turn from control to treated",
      y = "Treated minus control (degrees)")
  p_kappa <- ggplot(kappa, aes(x, value)) +
    geom_ribbon(aes(ymin = low, ymax = high, fill = group), alpha = 0.3) +
    geom_line(aes(colour = group), linewidth = 0.9) +
    geom_line(aes(y = truth, group = group), colour = "#3a3a3a", linetype = 2,
      linewidth = 0.5) +
    group_scales +
    coord_cartesian(ylim = c(0, max(kappa$high) * 1.05), expand = FALSE) +
    labs(title = "How tightly do they align?",
      y = "Concentration (κ)",
      caption = "Dashed: generating curves.")
  patchwork::wrap_plots(cue_axes(p_bearing), cue_axes(p_turn),
    cue_axes(p_kappa), ncol = 3) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
}

# Show a committed PNG of the repository (a paper figure) at `width`
# inches, through the same show_figure() path as the plots, so it renders
# both in Jupyter and in plain R / Quarto.
show_paper_png <- function(path, name, width = 7) {
  img <- png::readPNG(path)
  aspect <- dim(img)[1] / dim(img)[2]
  p <- ggplot2::ggplot() +
    ggplot2::annotation_raster(img, 0, 1, 0, 1) +
    ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::theme_void()
  show_figure(p, name, width, width * aspect, raster = TRUE)
}
