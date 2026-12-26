# Beetles (security light): figure construction.
#
# Sourced by notebooks_r/beetle_light_pollution/beetle_light_pollution.ipynb (no standalone output). R twin of
# notebooks/beetle_light_pollution/plots.py: the notebook keeps the fit, the diagnostic
# values, the KDE grids and the bootstrap tables; only the plot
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
      labeller = as_labeller(function(v) paste("Beetle", v))) +
    theme(strip.text = element_text(size = 8, colour = PAPER_INK, family = "Arial"),
      panel.spacing = grid::unit(8, "pt"))
}

# The posterior predictive density of the bearings of a new beetle with the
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
    geom_path(aes(y = radius(mean)), linewidth = pt(1.7)) +
    geom_point(data = means, aes(y = 1), shape = 21, fill = "white", stroke = 0.9,
      size = 1.9) +
    geom_text(data = compass, aes(theta, r, label = label), inherit.aes = FALSE,
      colour = PAPER_MUTED, size = 7.5 / .pt, family = "Arial") +
    paper_arc(flood_dir - flood_halfwidth, flood_dir + flood_halfwidth, 1.15)
  names <- c("light OFF" = "Light off", "light ON" = "Light on")
  if (together)
    return(p + scale_colour_manual(values = condition_colors, labels = names, name = NULL,
                                   aesthetics = c("colour", "fill")) +
             theme(legend.position = "bottom", legend.text = element_text(size = 8)))
  p + scale_colour_manual(values = condition_colors, aesthetics = c("colour", "fill")) +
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
# mean resultant length within a typical beetle and between beetles, and the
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
  density <- paper_row_panel(rows, indiv, xlab = "Predictive density (per radian)",
    title = "Density at the floodlight", limits = c(0, max(breaks)), breaks = breaks,
    minor = NULL, uniform = 1 / (2 * pi))
  delta <- population_density[, 2] - population_density[, 1]
  d_rows <- summary_rows(delta, NULL, PAPER_POSTERIOR, label = "On \u2212 off")
  d_indiv <- individual_points(list(as.matrix(individual_density$on) -
    as.matrix(individual_density$off)), "On \u2212 off", PAPER_POSTERIOR)
  lower <- min(0, d_rows$low, d_indiv$value)
  d_breaks <- pretty(c(lower, max(breaks)), n = 5)
  change <- paper_row_panel(d_rows, d_indiv,
    xlab = "Change in predictive density\n(per radian)", title = "Treatment effect",
    limits = range(d_breaks), breaks = d_breaks, minor = NULL)
  patchwork::wrap_plots(density, change, nrow = 1) &
    theme(plot.margin = margin(4, 12, 4, 4))
}

# Python-twin supplemental PPC figure: group mean direction (a) and group
# alignment (b) by condition on top, per-individual mean direction
# (c = OFF, d = ON) and per-individual concentration (e = OFF, f = ON)
# below. Bootstrap = open marker, posterior = filled; light OFF grey,
# light ON gold; circular intervals wrapped to 0-360 degrees with
# minimal-arc error widths.
ppc_twin_plot <- function(J, ids, individual_summary, boot_individual,
  boot_group_mu, boot_group_R, population_mu, group_alignment,
  condition_labels, condition_colors) {
    off_idx <- 1L
  on_idx <- 2L
  nT <- J
to360 <- function(rad) (rad * 180 / pi + 360) %% 360
  # Python twin reports every bootstrap/posterior interval at 90% HDI
  # (beetle_light_pollution/plots.py's PPC_HDI_PROB).
  dir_iv <- function(samples) interval_row(samples, angular = TRUE, prob = 0.90)
  lin_iv <- function(samples) interval_row(samples, prob = 0.90)
  ppc_cond_colors <- c(Off = condition_colors[["light OFF"]],
    On = condition_colors[["light ON"]])
  ppc_fill_vals <- c(boot_Off = "white", post_Off = ppc_cond_colors[["Off"]],
    boot_On = "white", post_On = ppc_cond_colors[["On"]])
  mu_row <- function(iv, cond, y, kind) {
    m <- iv["mean"]; lo <- iv["low"]; hi <- iv["high"]
    w <- c(abs(wrap_pi(m - lo)), abs(wrap_pi(hi - m))) * 180 / pi
    x <- to360(m)
    data.frame(cond = cond, y = y, x = x, xlo = x - w[1], xhi = x + w[2],
      kind = kind)
  }
  lin_row <- function(iv, cond, y, kind) {
    data.frame(cond = cond, y = y, x = iv["mean"], xlo = iv["low"],
      xhi = iv["high"], kind = kind)
  }
  add_key <- function(d) {
    d$key <- paste(d$kind, d$cond, sep = "_")
    d
  }
  df_gmu <- rbind(
    mu_row(dir_iv(boot_group_mu[, off_idx]), "Off", -0.12, "boot"),
    mu_row(dir_iv(population_mu[, off_idx]), "Off", 0.12, "post"),
    mu_row(dir_iv(boot_group_mu[, on_idx]), "On", 1 - 0.12, "boot"),
    mu_row(dir_iv(population_mu[, on_idx]), "On", 1 + 0.12, "post"))
  df_gr <- rbind(
    lin_row(lin_iv(boot_group_R[, off_idx]), "Off", -0.12, "boot"),
    lin_row(lin_iv(group_alignment[, off_idx]), "Off", 0.12, "post"),
    lin_row(lin_iv(boot_group_R[, on_idx]), "On", 1 - 0.12, "boot"),
    lin_row(lin_iv(group_alignment[, on_idx]), "On", 1 + 0.12, "post"))
  top_y <- scale_y_continuous(limits = c(-0.35, 1.35), expand = c(0, 0),
    breaks = c(0, 1), labels = c("OFF", "ON"))
  panel_label <- function(txt, x, y) annotate("text", x = x, y = y,
    label = txt, size = 3.6, fontface = "bold", hjust = 0, vjust = 1,
    colour = "black")
  p_g_mu <- ggplot(add_key(df_gmu), aes(x = x, y = y)) +
    # na.rm: bootstrap-CI ends missing or outside the panel scale are
    # intentionally dropped (they are simply not drawn); the stat warning
    # would only be noise in the published notebook.
    geom_segment(aes(xend = xlo, yend = y, colour = cond), linewidth = 0.3, na.rm = TRUE) +
    geom_segment(aes(xend = xhi, yend = y, colour = cond), linewidth = 0.3, na.rm = TRUE) +
    geom_point(aes(shape = cond, colour = cond, fill = key), size = 1.5) +
    scale_colour_manual(values = ppc_cond_colors, guide = "none") +
    scale_fill_manual(values = ppc_fill_vals, guide = "none") +
    scale_shape_manual(values = c(Off = 22, On = 21), guide = "none") +
    scale_x_continuous(limits = c(0, 360), breaks = c(0, 90, 180, 270, 360)) +
    top_y +
    labs(x = "Group mean direction (deg)", y = "",
      title = "Group mean direction") +
    panel_label("a.", 4, 1.32) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, size = 11.5),
      legend.position = "none")
  p_gr <- ggplot(add_key(df_gr), aes(x = x, y = y)) +
    geom_segment(aes(xend = xlo, yend = y, colour = cond), linewidth = 0.3, na.rm = TRUE) +
    geom_segment(aes(xend = xhi, yend = y, colour = cond), linewidth = 0.3, na.rm = TRUE) +
    geom_point(aes(shape = cond, colour = cond, fill = key), size = 1.5) +
    scale_colour_manual(values = ppc_cond_colors, guide = "none") +
    scale_fill_manual(values = ppc_fill_vals, guide = "none") +
    scale_shape_manual(values = c(Off = 22, On = 21), guide = "none") +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2)) +
    top_y +
    labs(x = "Mean resultant length", y = "", title = "Between-individual concentration") +
    panel_label("b.", 0.02, 1.32) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, size = 11.5),
      legend.position = "none")
  # Per-individual rows: open bootstrap (y - 0.14) under filled posterior
  # (y + 0.14) for every beetle in every condition.
  ind_mu_off <- ind_mu_on <- NULL
  ind_r_off <- ind_r_on <- NULL
  po_pick <- function(id, cond, qty) {
    x <- individual_summary[individual_summary$id == id &
      individual_summary$condition == cond & individual_summary$quantity == qty, ]
    stopifnot(nrow(x) == 1L)
    c(mean = x$mean[1], low = x$low[1], high = x$high[1])
  }
  for (t in seq_len(J)) {
    id <- as.character(ids[t])
    ind_mu_off <- rbind(ind_mu_off,
      mu_row(dir_iv(boot_individual[[t]]$mu), "Off", t - 0.14, "boot"),
      mu_row(po_pick(id, condition_labels[1], "mean direction (rad)"),
        "Off", t + 0.14, "post"))
    ind_r_off <- rbind(ind_r_off,
      lin_row(lin_iv(boot_individual[[t]]$R), "Off", t - 0.14, "boot"),
      lin_row(po_pick(id, condition_labels[1], "within-individual R(kappa)"),
        "Off", t + 0.14, "post"))
    ind_mu_on <- rbind(ind_mu_on,
      mu_row(dir_iv(boot_individual[[J + t]]$mu), "On", t - 0.14, "boot"),
      mu_row(po_pick(id, condition_labels[2], "mean direction (rad)"),
        "On", t + 0.14, "post"))
    ind_r_on <- rbind(ind_r_on,
      lin_row(lin_iv(boot_individual[[J + t]]$R), "On", t - 0.14, "boot"),
      lin_row(po_pick(id, condition_labels[2], "within-individual R(kappa)"),
        "On", t + 0.14, "post"))
  }
  ind_y <- function(show_labels) scale_y_reverse(
    limits = c(0.25, nT + 0.75), expand = c(0, 0),
    breaks = seq_len(nT),
    labels = if (show_labels) as.character(ids) else NULL)
  ind_grid <- geom_hline(yintercept = seq(0.5, nT - 0.5, by = 1),
    colour = "#e6e6e6", linewidth = 0.15)
  ind_mu_panel <- function(rows, lab, show_labels, xlab) {
    ggplot(add_key(rows), aes(x = x, y = y)) +
      ind_grid +
      geom_segment(aes(xend = xlo, yend = y, colour = cond), linewidth = 0.25, na.rm = TRUE) +
      geom_segment(aes(xend = xhi, yend = y, colour = cond), linewidth = 0.25, na.rm = TRUE) +
      geom_point(aes(shape = cond, colour = cond, fill = key), size = 1.9) +
      scale_colour_manual(values = ppc_cond_colors, guide = "none") +
      scale_fill_manual(values = ppc_fill_vals, guide = "none") +
      scale_shape_manual(values = c(Off = 22, On = 21), guide = "none") +
      scale_x_continuous(limits = c(0, 360), breaks = c(0, 180, 360)) +
      ind_y(show_labels) +
      labs(x = xlab, y = "") +
      panel_label(lab, 3, 0.3) +
      theme_classic(base_size = 9) +
      theme(legend.position = "none")
  }
  ind_r_panel <- function(rows, lab, show_labels, xlab) {
    ggplot(add_key(rows), aes(x = x, y = y)) +
      ind_grid +
      geom_segment(aes(xend = xlo, yend = y, colour = cond), linewidth = 0.25, na.rm = TRUE) +
      geom_segment(aes(xend = xhi, yend = y, colour = cond), linewidth = 0.25, na.rm = TRUE) +
      geom_point(aes(shape = cond, colour = cond, fill = key), size = 1.9) +
      scale_colour_manual(values = ppc_cond_colors, guide = "none") +
      scale_fill_manual(values = ppc_fill_vals, guide = "none") +
      scale_shape_manual(values = c(Off = 22, On = 21), guide = "none") +
      scale_x_continuous(expand = c(0.05, 0.05)) +
      ind_y(show_labels) +
      labs(x = xlab, y = "") +
      panel_label(lab, 0.55, 0.3) +
      theme_classic(base_size = 9) +
      theme(legend.position = "none")
  }
  p_c <- ind_mu_panel(ind_mu_off, "c.", TRUE, "")
  p_d <- ind_mu_panel(ind_mu_on, "d.", FALSE, "Individual mean direction (deg)")
  p_e <- ind_r_panel(ind_r_off, "e.", FALSE, "")
  p_f <- ind_r_panel(ind_r_on, "f.", FALSE, "Individual concentration (R)")
  # Manual figure legend row (the Python fig.legend items).
  leg_items <- data.frame(
    x = c(0.7, 2.9, 5.0, 7.0),
    label = c("Bootstrap (data)", "Posterior (model)", "Light OFF", "Light ON"))
  p_leg <- ggplot(leg_items, aes(x = x, y = 1)) +
    geom_point(shape = c(21, 21, 15, 16),
      colour = c("black", "black", ppc_cond_colors[["Off"]],
        ppc_cond_colors[["On"]]),
      fill = c("white", "black", ppc_cond_colors[["Off"]],
        ppc_cond_colors[["On"]]),
      size = 2.2) +
    geom_text(aes(x = x + 0.34, y = 1, label = label),
      hjust = 0, size = 3.6, colour = "black") +
    scale_x_continuous(limits = c(0, 8.4), expand = c(0, 0)) +
    theme_void(base_size = 10)
  ppc_twin <- ((p_g_mu | p_gr) /
      (p_c | p_d | p_e | p_f) / p_leg) +
    patchwork::plot_layout(heights = c(0.55, 1.2, 0.16))
  ppc_twin
}

# Conventional replicated-data check: replicated mean resultant length
# per individual/condition with the observed R as an open marker.
replicated_r_plot <- function(rep_stats, condition_colors) {
  p_replicates <- ggplot(rep_stats, aes(id, mean, colour = condition)) +
    geom_pointrange(aes(ymin = low, ymax = high)) +
    geom_point(aes(y = observed), shape = 1) +
    facet_wrap(~ condition) + scale_colour_manual(values = condition_colors) +
    labs(x = "Beetle", y = "Replicated mean resultant length (90% HDI)\nopen: observed",
      colour = NULL) +
    theme(
          legend.position = "bottom")
  p_replicates
}

# Leave-one-beetle-out comparison (as plot_group_loo_comparison in
# notebooks/beetle_light_pollution/plots.py): (a) panel g of the paper
# figure, each model's LOIO ELPD +/- 1 SE across beetles (or the paired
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
    labs(x = "Beetle", y = "ELPD difference\n(from no treatment)",
      title = "b. Per-beetle difference") +
    theme_paper() + theme(plot.title = element_text(hjust = 0))
  patchwork::wrap_plots(p_a, p_b, widths = c(1, 1.5))
}
