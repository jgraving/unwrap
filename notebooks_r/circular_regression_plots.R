# Circular regression: figure construction.
#
# Sourced by notebooks_r/circular_regression.ipynb (no standalone
# output). R twin of notebooks/circular_regression_plots.py: the
# notebook keeps the fit, the diagnostic values and the posterior
# computation; only the plot construction lives here.

# Posterior traces for the parameters: one line per chain against the
# post-warmup iteration, one panel per parameter (the Python twin's
# arviz trace plot).
trace_plot <- function(fit, parameters) {
  draws_df <- posterior::as_draws_df(fit, variables = parameters)
  trace_df <- do.call(rbind, lapply(seq_along(parameters), function(k)
    data.frame(parameter = parameters[k],
      iteration = as.integer(draws_df[[".iteration"]]),
      value = as.numeric(draws_df[[parameters[k]]]),
      chain = factor(as.integer(draws_df[[".chain"]])))))
  ggplot(trace_df, aes(x = iteration, y = value, colour = chain)) +
    geom_line(alpha = 0.4, linewidth = 0.3) +
    facet_wrap(~ parameter, scales = "free_y") +
    scale_color_discrete(name = "chain") +
    labs(x = "iteration", y = "") +
    theme(legend.position = "bottom")
}

bearing_degrees <- function(theta) (pi/2 + mod_circular(theta - pi/2)) * 180/pi

# Unwrap a sequence of angles so successive points move less than pi
# (numpy.unwrap): a continuous curve in angle that may leave (-pi, pi].
unwrap_angles <- function(theta) {
  cumsum(c(theta[1], mod_circular(diff(theta))))
}

# R twin of unwrap.circular.circular_band: the circular mean at each grid
# point, unwrapped along the grid, plus the shortest interval (HDI) of the
# wrapped deviations from it, added back to the centre. Returns continuous
# angles (radians) whose band is contiguous on the circle and continuous
# along the grid; display with wrapped_curve().
circular_band <- function(draws, prob = 0.90) {
  center <- unwrap_angles(Arg(colMeans(exp(1i * draws))))
  deviations <- mod_circular(sweep(draws, 2, center, "-"))
  offsets <- apply(deviations, 2, function(z)
    as.numeric(hdi(z, prob = prob)))
  list(center = center, low = center + offsets[1, ],
    high = center + offsets[2, ])
}

# R twin of unwrap.plots.plot_wrapped_band: rather than wrapping values,
# which makes lines and bands jump from top to bottom at the seam, emit
# the curve (and optional band) once per whole-turn shift that overlaps
# the display window; coord_cartesian() then clips the pieces, so a band
# crossing the top edge leaves the plot and re-enters from the bottom.
# Angles are degrees.
wrapped_curve <- function(x, center, low = NULL, high = NULL, lower = -90,
  period = 360) {
  low_v <- if (is.null(low)) center else low
  high_v <- if (is.null(high)) center else high
  k_min <- floor((lower - max(high_v)) / period)
  k_max <- ceiling((lower + period - min(low_v)) / period)
  pieces <- lapply(seq(k_min, k_max), function(k) {
    shift <- k * period
    if (max(high_v) + shift < lower || min(low_v) + shift > lower + period) {
      return(NULL)
    }
    data.frame(x = x, value = center + shift, low = low_v + shift,
      high = high_v + shift)
  })
  do.call(rbind, pieces[!vapply(pieces, is.null, logical(1))])
}

# Draws occupy rows. Center angles before taking quantiles so a band can
# cross the signed-angle boundary at 180 degrees (equal-tailed version,
# used by the replicated-data figure, twin of the Python _direction_summary).
direction_band <- function(x, draws) {
  center <- Arg(colMeans(exp(1i * draws)))
  deviations <- mod_circular(sweep(draws, 2, center, "-"))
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
    iv <- as.numeric(hdi(z, prob = 0.90))
    c(iv[1], iv[2], median(z))
  }))
  data.frame(x, value = q[, 3], low = q[, 1], high = q[, 2])
}

cue_facets <- function(p, labels) {
  p + facet_wrap(~ panel, scales = "free_y", labeller = as_labeller(labels)) +
    scale_x_continuous(breaks = seq(-1, 1, by = 0.5)) +
    labs(x = "Cue strength (x)", y = NULL) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(), strip.text = element_text(face = "bold"))
}

predictions_plot <- function(data, grid_x, pred, true_mu, true_kappa) {
  degrees <- 180 / pi
  band <- circular_band(pred$mu, prob = 0.90)
  fitted <- wrapped_curve(grid_x, degrees * band$center, degrees * band$low,
    degrees * band$high)
  truth <- wrapped_curve(grid_x, degrees * unwrap_angles(true_mu))
  kappa <- transform(hdi_band(grid_x, pred$kappa), truth = true_kappa)
  observed <- data.frame(x = data$x, value = bearing_degrees(data$y))
  colours <- c("Individual headings" = "#616161", "Fitted" = "#086b72",
    "90% HDI" = "#086b72", "Generating curve" = "#a33b12")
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
    geom_ribbon(data = fitted, aes(x, ymin = low, ymax = high),
      fill = "#086b72", alpha = 0.24) +
    geom_line(data = fitted, aes(x, value), colour = "#086b72",
      linewidth = 0.9) +
    geom_line(data = truth, aes(x, value), colour = "#a33b12",
      linetype = 2, linewidth = 0.7) +
    scale_y_continuous(breaks = c(-90, 0, 90, 180, 270)) +
    coord_cartesian(ylim = c(-90, 270), expand = FALSE) +
    labs(title = "Where do animals point?", y = "Bearing (degrees)")
  p_kappa <- ggplot(kappa, aes(x, value)) +
    geom_ribbon(aes(ymin = low, ymax = high), fill = "#086b72", alpha = 0.24) +
    geom_line(colour = "#086b72", linewidth = 0.9) +
    geom_line(aes(y = truth), colour = "#a33b12", linetype = 2,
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
    geom_linerange(aes(ymin = low, ymax = high), colour = "#086b72", linewidth = 1.2) +
    geom_point(aes(shape = "Predictive center"), size = 2, colour = "#086b72") +
    geom_point(aes(y = observed, shape = "Observed group"), size = 2.6,
               fill = "#a33b12", colour = "white", stroke = 0.3) +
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
# wrap(mu_treated - mu_control) for each draw.
treatment_plot <- function(data, grid_x, group_pred, turn_draws, true_mu,
  true_kappa, true_turn) {
  degrees <- 180 / pi
  groups <- c("control", "treated")
  fills <- c(control = "#9e9e9e", treated = "#f4a300")
  lines <- c(control = "#6b6b6b", treated = "#b77a00")
  # wrapped_curve stacks one copy per whole-turn shift; number the copies
  # so a line never joins the end of one copy to the start of the next.
  pieces <- function(d, g) {
    d$piece <- paste(g, cumsum(c(1, diff(d$x) < 0)))
    d$group <- g
    d
  }
  fitted <- do.call(rbind, lapply(groups, function(g) {
    band <- circular_band(group_pred[[g]]$mu, prob = 0.90)
    pieces(wrapped_curve(grid_x, degrees * band$center, degrees * band$low,
      degrees * band$high), g)
  }))
  truth <- do.call(rbind, lapply(groups, function(g)
    pieces(wrapped_curve(grid_x, degrees * unwrap_angles(true_mu[[g]])), g)))
  observed <- data.frame(x = data$x, value = bearing_degrees(data$y),
    group = as.character(data$group))
  turn_band <- circular_band(turn_draws, prob = 0.90)
  turn <- pieces(wrapped_curve(grid_x, degrees * turn_band$center,
    degrees * turn_band$low, degrees * turn_band$high, lower = -180), "turn")
  turn_truth <- pieces(wrapped_curve(grid_x, degrees * unwrap_angles(true_turn),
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
