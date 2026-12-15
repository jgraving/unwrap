# Normative and mechanistic interpretations of heading: figure construction.
#
# Sourced by notebooks_r/normative_mechanistic.ipynb (no standalone
# output). R twin of notebooks/normative_mechanistic_plots.py: the
# two-row navigation figure (exact density as a radial modulation of
# the policy plane on top, the Monte-Carlo trajectories below), the
# heading-belief figure (circular Kalman filter and ring attractor), the
# spin-model paths and the two-goal mixture figure. The notebook defines
# the models and runs every simulation; only the figure construction
# lives here.

navigation_panels <- function(x_start, target, kappas, theta_grid, radials,
  trajectories, T_steps, num_traj, mu0, R_policy, amp) {
  policy_panels <- trajectory_panels <- vector("list", length(kappas))
  # Policy panels follow the Python twin (normative_mechanistic_plots.py,
  # plot_navigation): the density curve is embedded in the policy plane as
  # x_start + radius * cos/sin(theta) - the same plane as the trajectory
  # panels below - with the policy circle (radius R_policy around the
  # start), a dot at the start and the goal-direction marker drawn
  # directly, instead of a separate polar panel.
  Rmax_policy <- R_policy + amp
  ref_ring <- data.frame(
    x = x_start[1] + R_policy * cos(seq(0, 2 * pi, length.out = 361L)),
    y = x_start[2] + R_policy * sin(seq(0, 2 * pi, length.out = 361L)))
  for (i in seq_along(kappas)) {
    polar <- data.frame(x = x_start[1] + radials[[i]] * cos(theta_grid),
      y = x_start[2] + radials[[i]] * sin(theta_grid))
    policy_panels[[i]] <- ggplot(polar, aes(x, y)) +
      geom_path(aes(group = 1), colour = "black", linewidth = 0.6) +
      geom_path(data = ref_ring, inherit.aes = FALSE, aes(x, y),
        colour = "black", alpha = 0.95, linewidth = 0.3) +
      annotate("point", x = x_start[1], y = x_start[2], colour = "black", size = 2) +
      annotate("point",
        x = x_start[1] + (R_policy + amp + 0.22) * cos(mu0),
        y = x_start[2] + (R_policy + amp + 0.22) * sin(mu0),
        colour = "black", shape = 17, size = 2.5) +
      scale_x_continuous(limits = x_start[1] + c(-1, 1) * (Rmax_policy + 0.3),
        expand = c(0, 0)) +
      scale_y_continuous(limits = x_start[2] + c(-1, 1) * (Rmax_policy + 0.3),
        expand = c(0, 0)) +
      coord_equal() +
      labs(title = paste("kappa =", kappas[i]), x = "", y = "Policy density") +
      theme_void(base_size = 12)
    pos <- trajectories[[i]]
    seg <- do.call(rbind, lapply(seq_len(num_traj), function(j) {
      data.frame(iteration = seq_len(T_steps), trajectory = factor(j),
        x = pos[-(T_steps + 1L), j, 1], y = pos[-(T_steps + 1L), j, 2],
        xend = pos[-1L, j, 1], yend = pos[-1L, j, 2])
    }))
    # Segments encode consecutive time points explicitly: no sorting of an
    # x/y path can change a trajectory's temporal order.
    trajectory_panels[[i]] <- ggplot(seg, aes(x, y, colour = trajectory)) +
      geom_segment(aes(xend = xend, yend = yend), linewidth = 0.3, alpha = 0.9) +
      annotate("point", x = x_start[1], y = x_start[2], colour = "black", size = 2) +
      annotate("point", x = target[1], y = target[2], colour = "black", shape = 17, size = 2.5) +
      scale_colour_manual(values = c("#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD",
        "#8C564B", "#E377C2", "#7F7F7F", "#BCBD22", "#17BECF")) +
      coord_equal(xlim = c(-7.5, 7.5), ylim = c(-3.5, 10.8)) +
      theme_void(base_size = 12) + theme(legend.position = "none")
  }
  list(policy = policy_panels, trajectory = trajectory_panels)
}

# --- Shared style ---------------------------------------------------------------

# Colours by role (house style): reference grey, treatment amber, estimate
# blue, observations dark grey.
NM_GREY <- "#9e9e9e"
NM_AMBER <- "#f4a300"
NM_BLUE <- "#2f64ad"
NM_DARK <- "#3a3a3a"

nm_theme <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(axis.line = element_line(linewidth = 0.3),
      axis.ticks = element_line(linewidth = 0.3),
      legend.title = element_blank(),
      legend.background = element_blank(),
      plot.tag = element_text(face = "bold"))
}

# Twin of unwrap.plots.plot_wrapped_band: instead of wrapping values (which
# makes lines jump at the seam), repeat the curve and band once per whole
# turn that overlaps the window; coord_cartesian() clips the pieces. Angles
# in degrees; `piece` groups each copy.
wrapped_pieces <- function(x, center, low = NULL, high = NULL,
  lower = -180, period = 360) {
  low_v <- if (is.null(low)) center else low
  high_v <- if (is.null(high)) center else high
  k_min <- floor((lower - max(high_v)) / period)
  k_max <- ceiling((lower + period - min(low_v)) / period)
  pieces <- lapply(seq(k_min, k_max), function(k) {
    shift <- k * period
    if (max(high_v) + shift < lower || min(low_v) + shift > lower + period)
      return(NULL)
    data.frame(x = x, value = center + shift, low = low_v + shift,
      high = high_v + shift, piece = k)
  })
  do.call(rbind, pieces[!vapply(pieces, is.null, logical(1))])
}

# Sequential unwrap along time (numpy.unwrap): remove 2*pi jumps between
# neighbouring values so a curve stays continuous.
nm_unwrap <- function(x) x[1] + c(0, cumsum(wrap(diff(x))))

# Half-width of the central `prob` interval of a von Mises(0, kappa).
vm_halfwidth <- function(kappa, prob = 0.9) {
  w <- seq(0, pi, length.out = 2001L)
  vapply(kappa, function(k) {
    dens <- exp(k * (cos(w) - 1))
    cum <- cumsum(dens) / sum(dens)
    w[which(cum >= prob)[1]]
  }, numeric(1))
}

dark_spans <- function(t, light) {
  dark <- as.integer(!light)
  edges <- which(diff(c(0L, dark, 0L)) != 0)
  if (!length(edges)) return(data.frame(xmin = numeric(0), xmax = numeric(0)))
  starts <- edges[c(TRUE, FALSE)]
  ends <- pmin(edges[c(FALSE, TRUE)], length(t))
  data.frame(xmin = t[starts], xmax = t[ends])
}

# --- Heading belief: filter and ring attractor -----------------------------------

belief_figure <- function(t, phi, light, mu_filter, kappa_filter, pref, rates,
  x_net, prob = 0.9) {
  spans <- dark_spans(t, light)
  shade <- geom_rect(data = spans, inherit.aes = FALSE,
    aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
    fill = "#ececec", colour = NA)
  centre <- nm_unwrap(mu_filter) * 180 / pi
  half <- vm_halfwidth(kappa_filter, prob) * 180 / pi
  mu_net <- atan2(x_net[, 2], x_net[, 1])
  k_net <- sqrt(rowSums(x_net^2))
  belief <- wrapped_pieces(t, centre, centre - half, centre + half)
  ring <- wrapped_pieces(t, nm_unwrap(mu_net) * 180 / pi)
  truth <- data.frame(x = t, value = ((phi * 180 / pi) + 180) %% 360 - 180)
  # Landmark strip above panel a: pale amber while the landmark is visible,
  # grey in darkness.
  strip <- data.frame(x = t, lit = light)
  p_strip <- ggplot(strip, aes(x = x, y = 0, fill = lit)) +
    geom_tile(height = 1) +
    scale_fill_manual(values = c(`TRUE` = "#f9d98a", `FALSE` = "#d0d0d0"),
      guide = "none") +
    coord_cartesian(expand = FALSE) + theme_void()
  p_a <- ggplot() + shade +
    geom_ribbon(data = belief, aes(x, ymin = low, ymax = high, group = piece),
      fill = NM_BLUE, alpha = 0.22) +
    geom_line(data = belief, aes(x, value, group = piece,
      colour = "Filter"), linewidth = 0.5) +
    geom_line(data = ring, aes(x, value, group = piece,
      colour = "Ring"), linewidth = 0.45, linetype = "22") +
    geom_point(data = truth, aes(x, value, colour = "True"), size = 0.15) +
    scale_colour_manual(values = c("Filter" = NM_BLUE, "Ring" = NM_AMBER,
      "True" = NM_DARK)) +
    guides(colour = guide_legend(override.aes = list(size = 1.2))) +
    scale_y_continuous(breaks = c(-180, -90, 0, 90, 180)) +
    coord_cartesian(ylim = c(-180, 180), expand = FALSE) +
    labs(x = NULL, y = "Heading (°)", tag = "a") + nm_theme() +
    theme(legend.position = "top", legend.justification = "left",
      legend.margin = margin(0, 0, 0, 0))
  activity <- data.frame(x = rep(t, times = length(pref)),
    y = rep(pref * 180 / pi, each = length(t)), rate = as.vector(rates))
  readout <- data.frame(x = t, y = (mu_net * 180 / pi) %% 360)
  p_b <- ggplot(activity, aes(x, y, fill = rate)) +
    geom_raster() +
    scale_fill_gradient(low = "white", high = "black", guide = "none") +
    geom_point(data = readout, inherit.aes = FALSE, aes(x, y),
      colour = NM_AMBER, size = 0.1) +
    scale_y_continuous(breaks = c(0, 90, 180, 270, 360)) +
    coord_cartesian(ylim = c(0, 360), expand = FALSE) +
    labs(x = NULL, y = "Preferred\ndirection (°)", tag = "b") + nm_theme()
  certainty <- rbind(
    data.frame(x = t, value = kappa_filter, what = "Filter κ"),
    data.frame(x = t, value = k_net, what = "Ring bump amplitude"))
  p_c <- ggplot(certainty, aes(x, value, colour = what, linetype = what)) +
    guides(colour = "none", linetype = "none") +
    shade + geom_line(linewidth = 0.5) +
    scale_colour_manual(values = c("Filter κ" = NM_BLUE,
      "Ring bump amplitude" = NM_AMBER)) +
    scale_linetype_manual(values = c("Filter κ" = "solid",
      "Ring bump amplitude" = "22")) +
    coord_cartesian(ylim = c(0, NA), expand = FALSE) +
    labs(x = "Time", y = "Certainty", tag = "c") + nm_theme()
  patchwork::wrap_plots(p_strip, p_a, p_b, p_c, ncol = 1,
    heights = c(0.05, 1.2, 1, 0.8))
}

# --- Spin model -------------------------------------------------------------------

subtended_angle <- function(X, Y, targets) {
  d0x <- targets[1, 1] - X; d0y <- targets[1, 2] - Y
  d1x <- targets[2, 1] - X; d1y <- targets[2, 2] - Y
  cosang <- (d0x * d1x + d0y * d1y) /
    (sqrt(d0x^2 + d0y^2) * sqrt(d1x^2 + d1y^2))
  acos(pmin(pmax(cosang, -1), 1)) * 180 / pi
}

spin_figure <- function(targets, start, results) {
  xs <- seq(-1.6, 1.6, length.out = 321L)
  ys <- seq(start[2] - 0.3, max(targets[, 2]) + 0.3, length.out = 401L)
  grid <- expand.grid(x = xs, y = ys)
  grid$angle <- subtended_angle(grid$x, grid$y, targets)
  panels <- lapply(seq_along(results), function(i) {
    res <- results[[i]]
    paths <- do.call(rbind, lapply(seq_along(res$paths), function(j)
      data.frame(x = res$paths[[j]][, 1], y = res$paths[[j]][, 2], path = j)))
    panel <- ggplot() +
      geom_contour(data = grid, aes(x, y, z = angle),
        breaks = res$kernel_zero, colour = NM_GREY, linewidth = 0.4,
        linetype = "dashed") +
      geom_contour(data = grid, aes(x, y, z = angle), breaks = res$split,
        colour = NM_BLUE, linewidth = 0.4) +
      geom_path(data = paths, aes(x, y, group = path), colour = NM_DARK,
        linewidth = 0.25, alpha = 0.6) +
      annotate("point", x = start[1], y = start[2], size = 1.5) +
      annotate("point", x = targets[, 1], y = targets[, 2], shape = 17,
        size = 2) +
      coord_equal(xlim = range(xs), ylim = range(ys), expand = FALSE) +
      labs(tag = letters[i]) +
      theme_void(base_size = 9) +
      theme(plot.tag = element_text(face = "bold"))
    # Inset: the coupling kernel against the angle between two units, with
    # its sign change (dashed, as on the map).
    th <- seq(0, 180, by = 1)
    inset <- ggplot(data.frame(th = th, J = cos(pi * (th / 180)^res$nu)),
      aes(th, J)) +
      geom_hline(yintercept = 0, colour = NM_GREY, linewidth = 0.25) +
      geom_vline(xintercept = res$kernel_zero, colour = NM_GREY,
        linewidth = 0.4, linetype = "dashed") +
      geom_line(colour = NM_DARK, linewidth = 0.4) +
      scale_x_continuous(breaks = c(0, 180), labels = c("0°", "180°")) +
      coord_cartesian(xlim = c(0, 180), ylim = c(-1.1, 1.1), expand = FALSE) +
      theme_classic(base_size = 7) +
      theme(axis.title = element_blank(), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        plot.background = element_blank(), panel.background = element_blank())
    panel + patchwork::inset_element(inset, 0.02, 0.02, 0.4, 0.27)
  })
  patchwork::wrap_plots(panels, nrow = 1)
}

# --- Two-goal mixture -------------------------------------------------------------

mixture_figure <- function(grid, k, seps, mixtures, fits, sep_curve,
  kappa_curve, threshold) {
  peak <- max(vapply(mixtures, max, numeric(1)))
  scale <- 0.9 / peak
  circle <- seq(0, 2 * pi, length.out = 361L)
  unit_ring <- data.frame(x = sin(circle), y = cos(circle))
  # Ring plots: density outward from radius 1, zero at the top, clockwise.
  ring_df <- function(dens) {
    r <- 1 + scale * dens
    data.frame(x = r * sin(grid), y = r * cos(grid))
  }
  panels <- lapply(seq_along(seps), function(i) {
    mu <- fits[[i]][1]; kap <- fits[[i]][2]
    fit <- exp(vm_logpdf(grid, mu, kap))
    goals <- data.frame(x = 2.05 * sin(c(-1, 1) * seps[i] / 2),
      y = 2.05 * cos(c(-1, 1) * seps[i] / 2))
    ggplot() +
      geom_path(data = unit_ring, aes(x, y), colour = NM_GREY, linewidth = 0.3) +
      geom_path(data = ring_df(mixtures[[i]]), aes(x, y), colour = NM_DARK,
        linewidth = 0.5) +
      geom_path(data = ring_df(fit), aes(x, y), colour = NM_BLUE,
        linewidth = 0.45, linetype = "22") +
      geom_point(data = goals, aes(x, y), shape = 17, size = 1.5) +
      coord_equal(xlim = c(-2.2, 2.2), ylim = c(-2.2, 2.3)) +
      labs(tag = letters[i]) +
      theme_void(base_size = 9) +
      theme(plot.tag = element_text(face = "bold"))
  })
  curve <- data.frame(sep = sep_curve * 180 / pi, kappa = kappa_curve)
  marks <- data.frame(sep = seps * 180 / pi,
    kappa = vapply(fits, function(f) f[2], numeric(1)),
    lab = letters[seq_along(seps)])
  p_curve <- ggplot(curve, aes(sep, kappa)) +
    geom_hline(yintercept = k, colour = NM_GREY, linetype = "dashed",
      linewidth = 0.4) +
    geom_vline(xintercept = threshold * 180 / pi, colour = NM_DARK,
      linetype = "dotted", linewidth = 0.3) +
    geom_line(colour = NM_BLUE, linewidth = 0.5) +
    geom_point(data = marks, aes(sep, kappa), shape = 21, fill = "white",
      colour = NM_BLUE, size = 1.6, stroke = 0.6) +
    geom_text(data = marks, aes(sep, kappa, label = lab), nudge_x = 5,
      nudge_y = 0.4, fontface = "bold", size = 2.8) +
    scale_x_continuous(breaks = c(0, 45, 90, 135, 180)) +
    coord_cartesian(xlim = c(0, 180), ylim = c(0, 1.15 * k), expand = FALSE) +
    labs(x = "Goal separation (°)", y = "Fitted κ",
      tag = letters[length(seps) + 1]) + nm_theme()
  patchwork::wrap_plots(c(panels, list(p_curve)), nrow = 1,
    widths = c(rep(1, length(panels)), 1.55))
}
