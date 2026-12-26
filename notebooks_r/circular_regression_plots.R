# Circular regression: figures. R version of
# notebooks/circular_regression_plots.py. Sourced by circular_regression.ipynb
# after paper_style.R and circular_regression_posthoc.R.

DENSITY_COLORS <- c("Constant concentration" = "#8a8a8a", "Changing concentration" = "#2f64ad",
                    "Control" = "#8a8a8a", "Treated" = "#d48f00")
TRUTH_COLOR <- "#3a3a3a"  # true values and observations

bearing_degrees <- function(theta) (pi/2 + wrap_pi(theta - pi/2)) * 180/pi

# wrapped_band() for angles in degrees, on an axis from `lower`.
wrapped_deg <- function(..., lower = -90) wrapped_band(..., lower = lower, period = 360)

minus_labels <- function(v) sub("-", "\u2212", format(v, trim = TRUE, drop0trailing = TRUE))

# Median with the shortest (HDI) interval of the draws at each cue strength.
hdi_band <- function(x, draws) {
  q <- t(apply(draws, 2, function(z) {
    iv <- as.numeric(linear_hdi(z, prob = 0.90))
    c(iv[1], iv[2], median(z))
  }))
  data.frame(x, value = q[, 3], low = q[, 1], high = q[, 2])
}


cue_axis <- function() {
  list(scale_x_continuous(breaks = seq(-1, 1, by = 0.5), labels = minus_labels),
       labs(x = "Cue strength (x)"), theme_paper(9), theme(legend.position = "bottom"))
}

direction_axis <- function() {
  list(scale_y_continuous(breaks = seq(-90, 270, 90), labels = minus_labels),
       coord_cartesian(ylim = c(-90, 270), expand = FALSE, xlim = c(-1.07, 1.07), clip = "off"),
       labs(y = "Direction (degrees)"))
}

# The headings with the mean direction at each cue strength (left), and the
# mean resultant length (right).
headings_plot <- function(data) {
  observed <- do.call(rbind, lapply(split(data, data$x), function(rows) {
    v <- mean(exp(1i * rows$y))
    data.frame(x = rows$x[1], direction = bearing_degrees(Arg(v)), length = Mod(v))
  }))
  key <- c("Heading of one animal" = 16, "All animals at one cue strength" = 21)
  left <- ggplot(observed, aes(x)) +
    geom_point(data = data, aes(y = bearing_degrees(y), shape = names(key)[1]),
               colour = "#666666", alpha = 0.3, size = 0.9) +
    geom_point(aes(y = direction, shape = names(key)[2]), fill = "white",
               colour = TRUTH_COLOR, size = 2.2) +
    scale_shape_manual(values = key, breaks = names(key), name = NULL) +
    cue_axis() + direction_axis()
  right <- ggplot(observed, aes(x, length)) +
    geom_point(shape = 21, fill = "white", colour = TRUTH_COLOR, size = 2.2) +
    cue_axis() + coord_cartesian(ylim = c(0, 1), expand = FALSE, xlim = c(-1.07, 1.07)) +
    labs(y = "Mean resultant length")
  patchwork::wrap_plots(left, right, guides = "collect") & theme(legend.position = "bottom")
}

# Posterior predictive density of a heading at a few cue strengths, as ring
# plots. `predictions` maps a name in DENSITY_COLORS to list(mu, kappa), draws
# by cue. `observed` maps such a name to its rows of the data, and `true` is a
# list of list(mu, kappa) with the values that generated the data. Curves are
# the posterior mean and the pointwise 90% HDI, open circles the observed
# density in bins of 30 degrees, and dashed lines the true density.
predictive_density_plot <- function(cues, predictions, observed, true) {
  base <- 0.6
  scale <- 0.75
  theta <- seq(0, 2 * pi, length.out = 361)
  panel <- function(j) factor(paste("Cue strength", minus_labels(cues[j])),
                              levels = paste("Cue strength", minus_labels(cues)))
  each_cue <- function(f) do.call(rbind, lapply(seq_along(cues), function(j)
    data.frame(f(j), cue = panel(j))))
  curves <- do.call(rbind, lapply(names(predictions), function(name) each_cue(function(j)
    cbind(predictive_density(theta, predictions[[name]]$mu[, j], predictions[[name]]$kappa[, j]),
          name = name))))
  breaks <- seq(0, 2 * pi, length.out = 13)
  points <- do.call(rbind, lapply(names(observed), function(name) each_cue(function(j) {
    angles <- observed[[name]]$y[abs(observed[[name]]$x - cues[j]) < 1e-9] %% (2 * pi)
    count <- hist(angles, breaks = breaks, plot = FALSE)$counts
    data.frame(theta = breaks[-1] - pi / 12, density = count / length(angles) / (pi / 6),
               name = name)
  })))
  truth <- do.call(rbind, lapply(seq_along(true), function(k) each_cue(function(j)
    data.frame(theta, density = vonmises_pdf(theta, true[[k]]$mu[j], true[[k]]$kappa[j]),
               set = k))))
  curves$name <- factor(curves$name, levels = names(predictions))
  ggplot(curves, aes(theta)) +
    paper_ring(ring = 1.25, rmax = 1.42, crosshair = FALSE) +
    annotate("path", x = theta, y = base, colour = PAPER_RING, linewidth = pt(0.7)) +
    geom_text(data = data.frame(theta = c(0, 0.5, 1, 1.5) * pi,
                label = c("0\u00b0", "90\u00b0", "180\u00b0", "\u221290\u00b0")),
              aes(theta, 1.4, label = label), size = 2.3, colour = PAPER_MUTED, family = "Arial") +
    geom_ribbon(aes(ymin = base + scale * low, ymax = base + scale * high, fill = name),
                alpha = 0.25, show.legend = FALSE) +
    geom_path(aes(y = base + scale * mean, colour = name), linewidth = pt(1.5)) +
    geom_path(data = truth, aes(y = base + scale * density, group = set, linetype = "True density"),
              colour = TRUTH_COLOR, linewidth = pt(0.9)) +
    geom_point(data = points, aes(y = base + scale * density, colour = name,
                                  shape = "Observed density"), fill = "white", size = 1.4) +
    facet_wrap(~ cue, nrow = 1) +
    scale_colour_manual(values = DENSITY_COLORS, breaks = names(predictions), name = NULL,
                        aesthetics = c("colour", "fill")) +
    scale_shape_manual(values = c("Observed density" = 21), name = NULL) +
    scale_linetype_manual(values = c("True density" = "42"), name = NULL) +
    guides(colour = guide_legend(order = 1, override.aes = list(shape = NA)),
           shape = guide_legend(order = 2), linetype = guide_legend(order = 3)) +
    theme(legend.position = "bottom", legend.text = element_text(size = 8),
          strip.text = element_text(size = 9, margin = margin(b = 4)))
}

# The mean direction and the concentration over the range of the cue, with
# their 90% HDI, the headings and the true values.
predictions_plot <- function(data, grid_x, pred, true_mu, true_kappa) {
  degrees <- 180 / pi
  band <- circular_band(pred$mu, prob = 0.90)
  fitted <- wrapped_deg(grid_x, degrees * band$center, degrees * band$low, degrees * band$high)
  truth <- wrapped_deg(grid_x, degrees * unwrap_angles(true_mu))
  kappa <- transform(hdi_band(grid_x, pred$kappa), truth = true_kappa)
  lines <- scale_linetype_manual(values = c("Estimate and 90% HDI" = "solid", "True value" = "42"),
                                 name = NULL)
  left <- ggplot(fitted, aes(x, group = piece)) +
    geom_point(data = data, aes(x, bearing_degrees(y)), inherit.aes = FALSE, colour = "#666666",
               alpha = 0.3, size = 0.9) +
    geom_ribbon(aes(ymin = low, ymax = high), fill = "#2f64ad", alpha = 0.24) +
    geom_line(aes(y = value, linetype = "Estimate and 90% HDI"), colour = "#2f64ad",
              linewidth = 0.8) +
    geom_line(data = truth, aes(y = value, linetype = "True value"), colour = TRUTH_COLOR,
              linewidth = 0.5) +
    lines + cue_axis() + direction_axis() + labs(title = "Mean direction")
  right <- ggplot(kappa, aes(x)) +
    geom_ribbon(aes(ymin = low, ymax = high), fill = "#2f64ad", alpha = 0.24) +
    geom_line(aes(y = value, linetype = "Estimate and 90% HDI"), colour = "#2f64ad",
              linewidth = 0.8) +
    geom_line(aes(y = truth, linetype = "True value"), colour = TRUTH_COLOR, linewidth = 0.5) +
    lines + cue_axis() + coord_cartesian(ylim = c(0, max(kappa$high) * 1.05), expand = FALSE) +
    labs(title = "Concentration", y = "Concentration (\u03ba)")
  patchwork::wrap_plots(left, right, guides = "collect") & theme(legend.position = "bottom")
}

# ELPD of the model with a constant concentration minus that of the model with
# a changing concentration, at each cue strength (elpd_difference()).
elpd_by_cue_plot <- function(table) {
  ggplot(table, aes(x, delta_elpd)) +
    geom_hline(yintercept = 0, linetype = "42", colour = TRUTH_COLOR, linewidth = 0.3) +
    geom_errorbar(aes(ymin = delta_elpd - se_delta, ymax = delta_elpd + se_delta), width = 0.05,
                  colour = "#8a8a8a", linewidth = 0.6) +
    geom_point(colour = "#8a8a8a", size = 1.8) +
    scale_y_continuous(labels = minus_labels) + cue_axis() + labs(y = "ELPD difference")
}

# Observed mean direction and mean resultant length of the animals at each cue
# strength, with the 90% predictive interval of each model. `predicted` maps a
# model's name to its replicated mean vectors (replicated_vectors()).
ppc_plot <- function(levels, observed, predicted) {
  intervals <- do.call(rbind, lapply(seq_along(predicted), function(i) {
    v <- predicted[[i]]
    center <- Arg(colMeans(v / Mod(v)))
    off <- apply(wrap_pi(sweep(Arg(v), 2, center, "-")), 2, quantile, probs = c(0.05, 0.95))
    len <- apply(Mod(v), 2, quantile, probs = c(0.05, 0.5, 0.95))
    middle <- bearing_degrees(center)
    data.frame(x = levels + 0.05 * (i - (length(predicted) + 1) / 2), name = names(predicted)[i],
      panel = rep(c("direction", "length"), each = length(levels)),
      low = c(middle + off[1, ] * 180 / pi, len[1, ]), center = c(middle, len[2, ]),
      high = c(middle + off[2, ] * 180 / pi, len[3, ]))
  }))
  intervals$name <- factor(intervals$name, levels = names(predicted))
  points <- data.frame(x = levels, panel = rep(c("direction", "length"), each = length(levels)),
                       value = c(bearing_degrees(Arg(observed)), Mod(observed)))
  one <- function(which) ggplot(intervals[intervals$panel == which, ], aes(x, colour = name)) +
    geom_errorbar(aes(ymin = low, ymax = high), width = 0.04, linewidth = 0.6) +
    geom_point(aes(y = center), size = 1.5) +
    geom_point(data = points[points$panel == which, ], aes(x, value, shape = "Observed"),
               inherit.aes = FALSE, fill = "white", colour = TRUTH_COLOR, size = 2) +
    scale_colour_manual(values = DENSITY_COLORS, breaks = names(predicted), name = NULL,
                        labels = paste(names(predicted), "(90% predictive interval)")) +
    scale_shape_manual(values = c(Observed = 21), name = NULL) + cue_axis()
  patchwork::wrap_plots(one("direction") + direction_axis(),
    one("length") + coord_cartesian(ylim = c(0, 1), expand = FALSE, xlim = c(-1.07, 1.07)) +
      labs(y = "Mean resultant length"), guides = "collect") & theme(legend.position = "bottom")
}

# Two groups along the cue : bearing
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

  cue_axes <- function(p) p + cue_axis()
  group_scales <- list(
    scale_colour_manual(name = NULL, values = lines,
      labels = c(control = "Control (estimate and 90% HDI)",
        treated = "Treated (estimate and 90% HDI)")),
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
    scale_y_continuous(breaks = seq(-90, 270, 90), labels = minus_labels) +
    coord_cartesian(ylim = c(-90, 270), expand = FALSE) +
    labs(title = "Mean direction", y = "Direction (degrees)")
  p_turn <- ggplot() +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_ribbon(data = turn, aes(x, ymin = low, ymax = high, group = piece),
      fill = "#f4a300", alpha = 0.3) +
    geom_line(data = turn, aes(x, value, group = piece), colour = "#b77a00",
      linewidth = 0.9) +
    geom_line(data = turn_truth, aes(x, value, group = piece),
      colour = "#3a3a3a", linetype = 2, linewidth = 0.5) +
    scale_y_continuous(breaks = seq(-180, 180, 90), labels = minus_labels) +
    coord_cartesian(ylim = c(-180, 180), expand = FALSE) +
    labs(title = "Difference in direction",
      y = "Treated minus control (degrees)")
  p_kappa <- ggplot(kappa, aes(x, value)) +
    geom_ribbon(aes(ymin = low, ymax = high, fill = group), alpha = 0.3) +
    geom_line(aes(colour = group), linewidth = 0.9) +
    geom_line(aes(y = truth, group = group), colour = "#3a3a3a", linetype = 2,
      linewidth = 0.5) +
    group_scales +
    coord_cartesian(ylim = c(0, max(kappa$high) * 1.05), expand = FALSE) +
    labs(title = "Concentration",
      y = "Concentration (κ)",
      caption = "Dashed: true values.")
  patchwork::wrap_plots(cue_axes(p_bearing), cue_axes(p_turn),
    cue_axes(p_kappa), ncol = 3) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
}
