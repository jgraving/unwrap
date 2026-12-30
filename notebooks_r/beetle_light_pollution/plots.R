# Beetles (security light): figure construction.
#
# Sourced by notebooks_r/beetle_light_pollution/beetle_light_pollution.ipynb (no standalone output). R twin of
# notebooks/beetle_light_pollution/plots.py: the notebook keeps the fit, the diagnostic
# values, the KDE grids and the tables of the checks; only the plot
# construction lives here.

# One ring per beetle, drawn like panel b of the paper figure (twin of
# beetle_light_pollution/plots.py's plot_data_polar): bearings clockwise from
# north, light-off exits as grey dots on the ring and light-on exits as gold
# dots just outside it, each condition's mean resultant vector as an arrow
# from the centre (length = mean resultant length, 1 at the ring), and the
# floodlight sector as a capped arc.
data_polar_plot <- function(data, condition_colors, flood_dir, flood_halfwidth) {
  radii <- c(1.0, 1.2)
  dots <- transform(data, theta = HeadingRadians %% (2 * pi),
    r = radii[as.integer(condition)], colour = condition_colors[as.character(condition)])
  vectors <- do.call(rbind, lapply(split(data, list(data$Individual, data$condition),
    drop = TRUE), function(g) {
    C <- mean(cos(g$HeadingRadians)); S <- mean(sin(g$HeadingRadians))
    data.frame(Individual = g$Individual[1], theta = atan2(S, C) %% (2 * pi),
      r = sqrt(C^2 + S^2), colour = condition_colors[[as.character(g$condition[1])]])
  }))
  compass <- data.frame(Individual = factor(levels(data$Individual)[1],
    levels = levels(data$Individual)), theta = (0:3) * pi / 2,
    r = c(1.36, 1.36, 1.62, 1.36), label = c("N", "E", "S", "W"))
  ggplot() +
    paper_ring(rmax = 1.68) +
    paper_arc(flood_dir - flood_halfwidth, flood_dir + flood_halfwidth, 1.42, width = 0.8,
      tick = 0.04) +
    geom_segment(data = vectors, aes(x = theta, xend = theta, y = 0, yend = r,
      colour = I(colour)), linewidth = pt(1.4),
      arrow = grid::arrow(length = grid::unit(3.5, "pt"), type = "closed")) +
    geom_point(data = dots, aes(theta, r, fill = I(colour)), shape = 21,
      colour = "white", stroke = 0.3, size = 1.4) +
    geom_text(data = compass, aes(theta, r, label = label), colour = PAPER_MUTED,
      size = 7 / .pt, family = "Arial") +
    facet_wrap(~ Individual, ncol = 5,
      labeller = as_labeller(function(v) paste("Individual", v))) +
    theme(strip.text = element_text(size = 8, colour = PAPER_INK, family = "Arial"),
      panel.spacing = grid::unit(8, "pt"))
}

# The population-level posterior predictive density of the bearings with the
# light off and on, for any of the four models (twin of plots.py's
# plot_new_individual). `density` is beetle_new_individual_density()'s result. The curve
# is drawn outward from the inner ring, on the same scale for every model
# (`rim` is the density at the outer ring), the dashed ring is the density of
# uniform directions, and open circles are the beetles' observed mean
# directions. `together` draws the two conditions in one ring.
new_individual_plot <- function(density, data, condition_colors, flood_dir, flood_halfwidth,
                            rim = 1.15, together = FALSE) {
  base <- 0.40
  radius <- function(d) base + (1 - base) * d / rim
  ring <- expand.grid(theta = seq(0, 2 * pi, length.out = 361),
                      condition = levels(data$condition))
  density$theta <- density$theta %% (2 * pi)
  density <- density[order(density$condition, density$theta), ]
  # Close the circle: the first angle is drawn again at 2 pi.
  first <- density[!duplicated(density$condition), ]
  density <- rbind(density, transform(first, theta = theta + 2 * pi))
  means <- do.call(rbind, lapply(split(data, list(data$Individual, data$condition),
    drop = TRUE), function(g) data.frame(theta = circular_mean(g$HeadingRadians) %% (2 * pi),
    condition = g$condition[1])))
  compass <- data.frame(theta = (0:3) * pi / 2, r = c(1.13, 1.13, 1.31, 1.13),
                        label = c("N", "E", "S", "W"))
  p <- ggplot(density, aes(theta, colour = condition, fill = condition)) +
    paper_ring(rmax = 1.36, crosshair = FALSE) +
    geom_path(data = ring, aes(theta, radius(1 / (2 * pi)), group = condition),
      inherit.aes = FALSE, colour = PAPER_MUTED, linewidth = pt(0.7), linetype = "42") +
    geom_ribbon(aes(ymin = radius(low), ymax = radius(high)), alpha = 0.3, colour = NA) +
    geom_path(aes(y = radius(mean), alpha = "Model"), linewidth = pt(1.7)) +
    geom_point(data = means, aes(y = 1, alpha = "Data"), shape = 21, fill = "white",
      stroke = 0.9, size = 1.9) +
    data_model_key(shape = c(21, NA), linetype = c("blank", "solid"), linewidth = pt(1.7),
                   order = 1) +
    geom_text(data = compass, aes(theta, r, label = label), inherit.aes = FALSE,
      colour = PAPER_MUTED, size = 7.5 / .pt, family = "Arial") +
    paper_arc(flood_dir - flood_halfwidth, flood_dir + flood_halfwidth, 1.15)
  names <- c("light OFF" = "Light off", "light ON" = "Light on")
  if (together)
    return(p + scale_colour_manual(values = condition_colors, labels = names, name = NULL,
                                   aesthetics = c("colour", "fill")) +
             theme(legend.position = "bottom", legend.text = element_text(size = 8)))
  # The panel titles name the conditions, so the legend shows only Data and Model.
  p + scale_colour_manual(values = condition_colors, aesthetics = c("colour", "fill"),
                          guide = "none") +
    facet_wrap(~ condition, labeller = as_labeller(names)) +
    theme(strip.text = element_text(size = 9, colour = PAPER_INK, family = "Arial"),
      panel.spacing = grid::unit(14, "pt"))
}

summary_rows <- function(off, on, condition_colors, label = c("Off", "On")) {
  do.call(rbind, Map(function(x, lab, col) {
    iv <- interval_row(x, prob = 0.90)
    data.frame(label = lab, value = iv[["mean"]], low = iv[["low"]],
      high = iv[["high"]], colour = col)
  }, list(off, on)[seq_along(label)], label,
     unname(condition_colors)[seq_along(label)]))
}

individual_points <- function(mats, labels, colours) {
  do.call(rbind, Map(function(m, lab, col) data.frame(label = lab,
    value = as.numeric(colMeans(as.matrix(m))), colour = col), mats, labels, colours))
}

# Panels c-e of the paper figure (twin of figures.py's summary_panels): the
# mean resultant length within a typical individual and between individuals, and the
# probability of an exit within the floodlight sector (dashed line: the
# uniform 0.25). Large points and bars are the population (posterior mean and
# 90% HDI), small points each beetle's posterior mean. population_kappa,
# between and flood_mass are draws x condition matrices, and the
# *_individual lists hold draws x beetle matrices ($off, $on).
treatment_hdi_row <- function(population_kappa, between, flood_mass, condition_colors,
                              kappa_individual, mass_individual) {
  points <- function(values) individual_points(list(values$off, values$on), c("Off", "On"),
                                               unname(condition_colors))
  rows <- function(values) summary_rows(values[, 1], values[, 2], condition_colors)
  patchwork::wrap_plots(
    paper_row_panel(rows(resultant_length_from_concentration(population_kappa)),
      points(lapply(kappa_individual, resultant_length_from_concentration)),
      xlab = "Mean resultant length", title = "Within individuals"),
    paper_row_panel(rows(between), xlab = "Mean resultant length",
      title = "Between individuals"),
    paper_row_panel(rows(flood_mass), points(mass_individual),
      xlab = "Exit probability (\u00b145\u00b0)", title = "Floodlight attraction",
      uniform = 0.25), nrow = 1) &
    theme(plot.margin = margin(4, 10, 4, 4))
}

# The paper's floodlight-density supplement (twin of figures.py's
# build_density_svg): predictive density at the lamp bearing (per radian)
# by condition, against the uniform 1/(2 pi), and its on-minus-off
# change. population_density is a draws x 2 matrix; individual_density a
# list of draws x beetle matrices ($off, $on).
floodlight_density_plot <- function(population_density, individual_density,
  condition_colors) {
  # Grey and gold stand for the light, so the change between the conditions is blue.
  rows <- summary_rows(population_density[, 1], population_density[, 2], condition_colors)
  indiv <- individual_points(list(individual_density$off, individual_density$on),
    c("Off", "On"), unname(condition_colors))
  top <- max(c(rows$high, indiv$value))
  breaks <- pretty(c(0, top), n = 4)
  breaks <- breaks[breaks >= 0]
  density <- paper_row_panel(rows, indiv, xlab = density_label("Predictive density"),
    title = "Density at the floodlight", limits = c(0, max(breaks)), breaks = breaks,
    minor = NULL, uniform = 1 / (2 * pi))
  delta <- population_density[, 2] - population_density[, 1]
  d_rows <- summary_rows(delta, NULL, PAPER_POSTERIOR, label = "On \u2212 off")
  d_indiv <- individual_points(list(as.matrix(individual_density$on) -
    as.matrix(individual_density$off)), "On \u2212 off", PAPER_POSTERIOR)
  lower <- min(0, d_rows$low, d_indiv$value)
  d_breaks <- pretty(c(lower, max(breaks)), n = 5)
  change <- paper_row_panel(d_rows, d_indiv,
    xlab = density_label("Change in predictive density"), title = "Treatment effect",
    limits = range(d_breaks), breaks = d_breaks, minor = NULL)
  patchwork::wrap_plots(density, change, nrow = 1) &
    theme(plot.margin = margin(4, 12, 4, 4))
}

# Posterior predictive check of ppc_stats() (twin of Python's plot_ppc). Open
# markers are the data, and filled markers the mean and 90% HDI of the simulations.
# Top: the mean direction and the mean resultant length of the beetles' mean
# directions, against beetles drawn from the population. The light-off population has no
# mean direction.
# Below: the mean direction and the mean resultant length of each beetle.
ppc_plot <- function(check, condition_colors) {
  shapes <- stats::setNames(c(15, 16), names(condition_colors))
  open_shapes <- stats::setNames(c(22, 21), names(condition_colors))
  panel <- function(rows, y, labels, title) {
    rows$y <- y
    angular <- rows$quantity[1] == "mu"
    if (angular) {
      # Degrees, with copies a turn apart so that a bar can cross 0\u00b0.
      rows$observed <- rows$mean + wrap_pi(rows$observed - rows$mean)
      turned <- lapply(c(-360, 0, 360), function(turn) {
        for (v in c("observed", "mean", "low", "high")) rows[[v]] <- rows[[v]] * 180 / pi + turn
        rows
      })
      rows <- do.call(rbind, turned)
    }
    rows$condition <- as.character(rows$condition)
    ggplot(rows, aes(colour = condition, shape = condition)) +
      geom_segment(aes(x = low, xend = high, y = y + 0.14, yend = y + 0.14),
        linewidth = pt(1)) +
      geom_point(aes(x = mean, y = y + 0.14, alpha = "Model"), size = 1.5) +
      geom_point(aes(x = observed, y = y - 0.14, alpha = "Data"), shape = open_shapes[rows$condition],
        fill = "white", size = 1.5) +
      scale_colour_manual(values = condition_colors, guide = "none") +
      scale_shape_manual(values = shapes, guide = "none") +
      scale_y_reverse(breaks = seq_along(labels), labels = labels) +
      scale_x_continuous(breaks = if (angular) seq(0, 360, 90) else c(0, 0.5, 1),
        labels = if (angular) function(v) paste0(v, "\u00b0") else c("0", "0.5", "1")) +
      coord_cartesian(xlim = if (angular) c(0, 360) else c(0, 1),
        ylim = c(length(labels) + 0.5, 0.5), expand = FALSE) +
      labs(x = if (angular) "Mean direction" else "Mean resultant length", y = NULL,
        title = title) +
      data_model_key() +
      theme(plot.title = element_text(size = 9, face = "plain"), plot.margin = margin(4, 8, 4, 4))
  }
  conditions <- rev(names(condition_colors))
  between <- lapply(c("mu", "R"), function(quantity) {
    rows <- check[check$level == "between" & check$quantity == quantity &
      (quantity == "R" | check$condition == conditions[1]), ]
    panel(rows, match(rows$condition, conditions), c("On", "Off"), NULL)
  })
  beetles <- unique(check$beetle[check$level == "within"])
  beetles <- beetles[order(as.numeric(beetles))]
  within <- lapply(c("mu", "R"), function(quantity) lapply(rev(conditions), function(condition) {
    rows <- check[check$level == "within" & check$quantity == quantity &
      check$condition == condition, ]
    panel(rows, match(rows$beetle, beetles), beetles,
      if (condition == conditions[1]) "Light on" else "Light off")
  }))
  # One heading per level, centered above its row.
  heading <- function(text) patchwork::wrap_elements(full = grid::textGrob(text,
    gp = grid::gpar(fontsize = 10, fontfamily = "Arial")))
  patchwork::wrap_plots(heading("Population level"), patchwork::wrap_plots(between, nrow = 1),
    heading("Individual level"), patchwork::wrap_plots(do.call(c, within), nrow = 1),
    ncol = 1, heights = c(0.25, 1, 0.25, 4),
    guides = "collect") & theme(legend.position = "bottom")
}

# Leave-one-beetle-out comparison (as plot_group_loo_comparison in
# notebooks/beetle_light_pollution/plots.py): (a) panel g of the paper
# figure, each model's LOIO ELPD +/- 1 SE across individuals (or the paired
# differences from the best model where those intervals overlap); (b) each
# beetle's ELPD difference, treatment minus no treatment, in blue because grey and
# gold stand for the light. `table` is
# compare_group_loo() output (kept for the call signature) and `results` the
# named list of group_loo_* results (treatment model first, the model without
# light terms last).
group_loo_comparison_plot <- function(table, results) {
  treat <- results[[1]]$elpd_i
  base <- results[[length(results)]]$elpd_i
  n <- length(treat)
  se <- function(x) sqrt(n * stats::var(x))
  elpd <- lapply(results, function(r) r$elpd_i)
  total <- vapply(elpd, sum, numeric(1))
  half <- vapply(elpd, se, numeric(1))
  best <- which.max(total)
  overlap <- any((total + half)[-best] >= (total - half)[best])
  rows <- if (overlap) data.frame(value = total - total[best],
    se = vapply(elpd, function(e) se(e - elpd[[best]]), numeric(1))) else
    data.frame(value = total, se = half)
  rows$se[!is.finite(rows$se)] <- 0
  style <- data.frame(row.names = c("Pooled light-on only", "Pooled per treatment",
                                    "Pooled contrast", "No treatment"),
    colour = c("#262626", "#505050", "#7a7a7a", "#a8a8a8"), shape = c(21, 24, 23, 22))
  rows$label <- names(results)
  rows$colour <- style[names(results), "colour"]
  rows$shape <- style[names(results), "shape"]
  rows$y <- seq_along(results) - 1
  step <- if (diff(range(c(rows$value - rows$se, rows$value + rows$se))) <= 60) 25 else 50
  ticks <- seq(step * floor(min(rows$value - rows$se) / step),
    step * ceiling(max(c(if (overlap) 0, rows$value + rows$se)) / step), by = step)
  labelled <- ticks[abs((ticks / (2 * step)) - round(ticks / (2 * step))) < 1e-9]
  p_a <- ggplot(rows) +
    { if (overlap) geom_vline(xintercept = 0, colour = PAPER_MUTED, linewidth = pt(0.9),
        linetype = "22") } +
    geom_errorbar(aes(y = y, xmin = value - se, xmax = value + se, colour = I(colour)),
      width = 0.26, orientation = "y", linewidth = pt(1.5)) +
    geom_point(aes(value, y, fill = I(colour), shape = I(shape)), colour = "white",
      stroke = 0.45, size = 2.4) +
    scale_y_reverse(breaks = rows$y, labels = rows$label, limits = c(max(rows$y) + 0.48, -0.42),
      expand = c(0, 0)) +
    scale_x_continuous(limits = range(ticks), breaks = labelled,
      minor_breaks = setdiff(ticks, labelled), expand = expansion(mult = 0.03),
      labels = function(v) sub("-", "\u2212", v), guide = paper_minor_ticks()) +
    labs(x = if (overlap) "ELPD difference" else "ELPD (\u00b1 1 SE)", y = NULL,
      title = "a. Model comparison") +
    theme_paper_rows() + theme(plot.title = element_text(hjust = 0))
  d <- data.frame(beetle = as.numeric(results[[1]]$groups), diff = treat - base)
  p_b <- ggplot(d, aes(beetle, diff)) +
    geom_hline(yintercept = 0, colour = PAPER_MUTED, linewidth = pt(0.7)) +
    geom_segment(aes(xend = beetle, y = 0, yend = diff), colour = PAPER_POSTERIOR,
      linewidth = pt(1.5)) +
    geom_point(shape = 21, fill = PAPER_POSTERIOR, colour = "white", stroke = 0.45,
      size = 2.2) +
    scale_x_continuous(breaks = sort(d$beetle)) +
    scale_y_continuous(labels = function(v) sub("-", "\u2212", v)) +
    labs(x = "Individual", y = "ELPD difference\n(from no treatment)",
      title = "b. Per-individual difference") +
    theme_paper() + theme(plot.title = element_text(hjust = 0))
  patchwork::wrap_plots(p_a, p_b, widths = c(1, 1.5))
}
