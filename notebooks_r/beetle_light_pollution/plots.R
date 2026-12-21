# Beetles (security light): figure construction.
#
# Sourced by notebooks_r/beetle_light_pollution/beetle_light_pollution.ipynb (no standalone output). R twin of
# notebooks/beetle_light_pollution/plots.py: the notebook keeps the fit, the diagnostic
# values, the KDE grids and the bootstrap tables; only the plot
# construction lives here.

trace_plot <- function(fit, trace_parameters, circular_parameters) {
  # as_draws_df is wide: explicitly assemble a long trace table.
  draws_df <- posterior::as_draws_df(posterior::subset_draws(
      posterior::as_draws_array(fit), variable = trace_parameters))
  trace_df <- do.call(rbind, lapply(trace_parameters, function(p) {
    value <- as.numeric(draws_df[[p]])
    if (p %in% circular_parameters) value <- mod_circular(value - circ_mean(value))
    data.frame(parameter = p, value = value,
               iteration = draws_df[[".iteration"]],
               chain = factor(draws_df[[".chain"]]))
  }))
  p_trace <- ggplot(trace_df, aes(iteration, value, colour = chain)) +
    geom_line(alpha = 0.6, linewidth = 0.25) +
    facet_wrap(~ parameter, scales = "free_y", ncol = 2) +
    labs(x = "Retained iteration", y = "Draw (angular traces centred)", colour = "Chain") +
    theme(legend.position = "bottom")
  p_trace
}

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

# Panel b of the paper figure (twin of figures.py's draw_polar): kernel
# density estimates of the posterior population mean direction per
# condition on a common scale, drawn outward from a ring at radius 0.40,
# each beetle's observed circular mean bearing as a dot on the outer ring,
# compass labels and the floodlight sector as a capped arc.
# `population_mu` is a draws x 2 (off, on) matrix of radians; a column of
# NA (the treatment model's light off, which has no population mean
# direction) draws no curve.
polar_mu_kde_plot <- function(population_mu, data, condition_colors, flood_dir,
  flood_halfwidth, kde_kappa = 80) {
  theta <- seq(-pi, pi, length.out = 721)
  drawn <- which(!is.na(population_mu[1, ]))
  density <- sapply(1:2, function(k) if (k %in% drawn) vapply(theta, function(t)
    mean(exp(vm_logpdf(t, population_mu[, k], kde_kappa))), numeric(1)) else
    rep(NA_real_, length(theta)))
  base <- 0.40; amplitude <- 0.48
  density <- density / max(density, na.rm = TRUE)
  curves <- do.call(rbind, lapply(drawn, function(k) data.frame(
    theta = theta %% (2 * pi), r = base + amplitude * density[, k],
    condition = levels(data$condition)[k])))
  curves <- curves[order(curves$condition, curves$theta), ]
  means <- do.call(rbind, lapply(split(data, list(data$Individual, data$condition),
    drop = TRUE), function(g) data.frame(theta = circ_mean(g$HeadingRadians) %% (2 * pi),
    condition = g$condition[1])))
  ggplot(curves, aes(theta, r, colour = condition, fill = condition)) +
    paper_ring(rmax = 1.36) +
    geom_ribbon(aes(ymin = base, ymax = r), alpha = 0.17, colour = NA) +
    geom_path(linewidth = pt(1.7), lineend = "round") +
    geom_point(data = means, aes(theta, 1, fill = condition), shape = 21,
      colour = "white", stroke = 0.45, size = 2.3, inherit.aes = FALSE) +
    paper_compass(radii = list(S = 1.31)) +
    paper_arc(flood_dir - flood_halfwidth, flood_dir + flood_halfwidth, 1.15,
      centre = TRUE) +
    scale_colour_manual(values = unname(condition_colors), aesthetics = c("colour", "fill"))
}

# Panels c-f of the paper figure (twin of figures.py's draw_summary row):
# within-individual concentration, between-individual concentration, the
# probability of an exit within the floodlight sector (dashed line: the
# uniform 0.25) and its on-minus-off change. Population posterior mean and
# 90% HDI per condition (Off above On); with mass_individual (draws x
# beetle matrices $off and $on) each beetle's posterior mean is a small
# point below the bars in e and f. The between-individual panel shows the
# agreement of the fitted beetles; with new_alignment (draws x condition)
# the agreement expected for a new beetle is drawn below it as open points
# and intervals (twin of figures.py's draw_summary `new`).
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

# Axis limits and breaks for a difference panel: 0-1, extended to the
# next 0.25 below zero only when a value needs it (as in figures.py).
difference_scale <- function(values, top = 1, step = 0.25) {
  floor_value <- min(values)
  lower <- if (floor_value > -0.03 * top) 0 else floor_value - 0.04 * top
  ticks <- seq(-step * ceiling(max(0, -lower) / step), top, by = step)
  list(limits = c(min(lower, ticks[1]), top), breaks = ticks[abs(ticks %% 0.5) < 1e-9],
    minor = ticks[abs(ticks %% 0.5) > 1e-9])
}

treatment_hdi_row <- function(population_kappa, group_alignment, flood_mass,
  condition_colors, mass_individual = NULL, new_alignment = NULL) {
  on_colour <- unname(condition_colors[2])
  within <- paper_row_panel(summary_rows(A1_safe(population_kappa[, 1]),
    A1_safe(population_kappa[, 2]), condition_colors), xlab = "Mean resultant length",
    title = "Within-individual")
  between <- paper_row_panel(summary_rows(group_alignment[, 1], group_alignment[, 2],
    condition_colors), xlab = "Mean resultant length", title = "Between-individual")
  if (!is.null(new_alignment)) {
    new_rows <- summary_rows(new_alignment[, 1], new_alignment[, 2], condition_colors)
    new_rows$y <- seq_len(nrow(new_rows)) - 1 + 0.3
    between <- between +
      ggplot2::geom_errorbar(data = new_rows, ggplot2::aes(y = y, xmin = low,
        xmax = high, colour = I(colour)), width = 0.16, orientation = "y",
        linewidth = pt(1)) +
      ggplot2::geom_point(data = new_rows, ggplot2::aes(value, y, colour = I(colour)),
        shape = 21, fill = "white", stroke = 0.8, size = 2)
  }
  indiv <- if (is.null(mass_individual)) NULL else individual_points(
    list(mass_individual$off, mass_individual$on), c("Off", "On"), unname(condition_colors))
  attraction <- paper_row_panel(summary_rows(flood_mass[, 1], flood_mass[, 2],
    condition_colors), indiv, xlab = "Exit probability (\u00b145\u00b0)",
    title = "Attraction", uniform = 0.25)
  delta <- flood_mass[, 2] - flood_mass[, 1]
  delta_rows <- summary_rows(delta, NULL, c(on_colour), label = "On \u2212 off")
  delta_indiv <- if (is.null(mass_individual)) NULL else individual_points(
    list(as.matrix(mass_individual$on) - as.matrix(mass_individual$off)),
    "On \u2212 off", on_colour)
  sc <- difference_scale(c(delta_rows$low, delta_rows$value, delta_indiv$value))
  change <- paper_row_panel(delta_rows, delta_indiv,
    xlab = "Change in exit\nprobability (\u00b145\u00b0)", title = "Treatment effect",
    limits = sc$limits, breaks = sc$breaks, minor = sc$minor)
  patchwork::wrap_plots(within, between, attraction, change, nrow = 1) &
    theme(plot.margin = margin(4, 10, 4, 4))
}

# The paper's floodlight-density supplement (twin of figures.py's
# build_density_svg): predictive density at the lamp bearing (per radian)
# by condition, against the uniform 1/(2 pi), and its on-minus-off
# change. population_density is a draws x 2 matrix; individual_density a
# list of draws x beetle matrices ($off, $on).
floodlight_density_plot <- function(population_density, individual_density,
  condition_colors) {
  on_colour <- unname(condition_colors[2])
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
  d_rows <- summary_rows(delta, NULL, c(on_colour), label = "On \u2212 off")
  d_indiv <- individual_points(list(as.matrix(individual_density$on) -
    as.matrix(individual_density$off)), "On \u2212 off", on_colour)
  lower <- min(0, d_rows$low, d_indiv$value)
  d_breaks <- pretty(c(lower, max(breaks)), n = 5)
  change <- paper_row_panel(d_rows, d_indiv,
    xlab = "Change in predictive density\n(per radian)", title = "Treatment effect",
    limits = range(d_breaks), breaks = d_breaks, minor = NULL)
  patchwork::wrap_plots(density, change, nrow = 1) &
    theme(plot.margin = margin(4, 12, 4, 4))
}

# Density of the posterior ON-minus-OFF change in floodlight-sector mass.
mass_delta_plot <- function(mass_delta) {
  p_mass_delta <- ggplot(mass_delta, aes(delta)) +
    geom_density(fill = PAPER_TREATMENT, colour = PAPER_TREATMENT, alpha = 0.25,
      linewidth = pt(1.2)) +
    geom_vline(xintercept = 0, colour = PAPER_MUTED, linewidth = pt(0.9), linetype = "22") +
    labs(x = "Change in exit probability (\u00b145\u00b0), on \u2212 off",
      y = "Posterior density")
  p_mass_delta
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
    w <- c(abs(mod_circular(m - lo)), abs(mod_circular(hi - m))) * 180 / pi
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
    labs(x = "Mean resultant length", y = "", title = "Group alignment") +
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

# Individual posterior summaries: paired mean direction and
# within-individual R(kappa) by individual and condition.
individual_plot <- function(individual_summary, condition_colors) {
  p_individual <- ggplot(individual_summary,
    aes(id, mean, colour = condition, group = condition)) +
    geom_pointrange(aes(ymin = low, ymax = high),
      position = position_dodge(width = 0.5), linewidth = 0.25) +
    facet_wrap(~ quantity, scales = "free_y", ncol = 1) +
    scale_colour_manual(values = condition_colors) +
    labs(x = "Beetle", y = "Posterior mean and 90% HDI", colour = NULL) +
    theme(
          legend.position = "bottom")
  p_individual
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

# Leave-one-beetle-out comparison (twin of beetle_light_pollution/plots.py,
# plot_loio_comparison): (a) panel g of the paper figure, each model's
# LOIO ELPD +/- 1 SE across beetles (or the paired differences from the
# best model where those intervals overlap); (b) each beetle's ELPD
# difference, treatment minus no treatment. `table` is compare_group_loo()
# output (kept for the call signature) and `results` the named loio list
# (treatment model first).
loio_comparison_plot <- function(table, results) {
  treat <- results[[1]]$elpd_i; base <- results[[2]]$elpd_i
  n <- length(treat)
  se <- function(x) sqrt(n * stats::var(x))
  overlap <- max(sum(treat) - se(treat), sum(base) - se(base)) <=
    min(sum(treat) + se(treat), sum(base) + se(base))
  best <- if (sum(treat) >= sum(base)) treat else base
  rows <- if (overlap) data.frame(value = c(sum(treat - best), sum(base - best)),
    se = c(se(treat - best), se(base - best))) else
    data.frame(value = c(sum(treat), sum(base)), se = c(se(treat), se(base)))
  rows$se[!is.finite(rows$se) | rows$se == 0] <- 0
  rows$label <- c("Per-treatment offsets\n(off unpooled)", "No treatment")
  rows$colour <- c("#262626", "#a8a8a8")
  rows$shape <- c(21, 22)
  rows$y <- 0:1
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
    scale_y_reverse(breaks = rows$y, labels = rows$label, limits = c(1.48, -0.42),
      expand = c(0, 0)) +
    scale_x_continuous(limits = range(ticks), breaks = labelled,
      minor_breaks = setdiff(ticks, labelled), expand = expansion(mult = 0.03),
      labels = function(v) sub("-", "\u2212", v), guide = paper_minor_ticks()) +
    labs(x = if (overlap) "ELPD difference" else "ELPD (\u00b1 1 SE)", y = NULL,
      title = "a. Model comparison") +
    theme_paper_rows() + theme(plot.title = element_text(hjust = 0))
  d <- data.frame(beetle = as.numeric(results[[1]]$groups), diff = treat - base)
  d$colour <- ifelse(d$diff > 0, PAPER_TREATMENT, PAPER_REFERENCE)
  p_b <- ggplot(d, aes(beetle, diff)) +
    geom_hline(yintercept = 0, colour = PAPER_MUTED, linewidth = pt(0.7)) +
    geom_segment(aes(xend = beetle, y = 0, yend = diff, colour = I(colour)),
      linewidth = pt(1.5)) +
    geom_point(aes(fill = I(colour)), shape = 21, colour = "white", stroke = 0.45,
      size = 2.2) +
    scale_x_continuous(breaks = sort(d$beetle)) +
    scale_y_continuous(labels = function(v) sub("-", "\u2212", v)) +
    labs(x = "Beetle", y = "ELPD difference\n(selected \u2212 no treatment)",
      title = "b. Per-beetle difference") +
    theme_paper() + theme(plot.title = element_text(hjust = 0))
  patchwork::wrap_plots(p_a, p_b, widths = c(1, 1.5))
}
