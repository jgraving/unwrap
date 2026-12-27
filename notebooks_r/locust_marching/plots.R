# Locust density/order: figure construction.
#
# Sourced by notebooks_r/locust_marching/locust_marching.ipynb (no standalone
# output). R twin of notebooks/locust_marching/plots.py: the notebook
# keeps the data, the preprocessing, the fits and their fit-cache
# names, the diagnostics and the post-hoc tables; only the figure
# construction lives here (plus the colour and theme helpers the
# grids need).


cell_color2 <- function(r, c2, n_rows, n_cols, tmin = 0.10, tmax = 0.95,
  blue = c(0.10, 0.25, 1.00), red = c(1.00, 0.15, 0.15), gamma = 1.15) {
  to <- tmin + (tmax - tmin) * (r / max(n_rows - 1, 1)) ^ gamma
  td <- tmin + (tmax - tmin) * (c2 / max(n_cols - 1, 1)) ^ gamma
  # Channelwise max, per-channel (no matrix ops: keeps scalar and
  # vectorised calls warning-free and dimension-stable).
  rr <- pmax(0, pmin(1, pmax(to * red[1], td * blue[1])))
  gg <- pmax(0, pmin(1, pmax(to * red[2], td * blue[2])))
  bb <- pmax(0, pmin(1, pmax(to * red[3], td * blue[3])))
  sprintf("#%02X%02X%02X", round(rr * 255), round(gg * 255), round(bb * 255))
}

cell_title <- function(o, d)
  paste0("Density = ", format(d, nsmall = 1, trim = TRUE), "\nOrder = ", format(o, nsmall = 1))

grid_thm <- function() theme_classic(base_size = 8) +
  theme(strip.text = element_text(size = 8, hjust = 0.5, lineheight = 0.95),
    strip.background = element_blank(),
    axis.line = element_line(colour = "black", linewidth = 0.28),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    plot.margin = margin(1, 1, 1, 1, "pt"))

nice_ceil <- function(v) {
  if (v <= 0) return(1.0)
  v <- v * 1.10
  e <- floor(log10(v))
  f <- v / 10 ^ e
  for (n in c(1.0, 2.0, 2.5, 5.0, 10.0)) if (f <= n) return(n * 10 ^ e)
  10.0 * 10 ^ e
}

grid_color_key <- function(n_rows, n_cols) {
  key_grid <- expand.grid(rr = 0:(n_rows - 1), cc = 0:(n_cols - 1))
  key_grid$ypos <- n_rows - 1L - key_grid$rr
  key_grid$col <- cell_color2(key_grid$rr, key_grid$cc, n_rows, n_cols)
  ggplot(key_grid, aes(x = cc + 0.5, y = ypos + 0.5, fill = col)) +
    geom_tile() +
    annotate("rect", xmin = 0, xmax = n_cols, ymin = 0, ymax = n_rows,
      fill = NA, colour = "black", linewidth = 0.28) +
    scale_fill_identity(guide = "none") +
    scale_x_continuous(limits = c(-2, n_cols), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-6.5, n_rows + 6.5), expand = c(0, 0)) +
    annotate("text", x = 0.5, y = -0.85, label = "low", size = 2.3) +
    annotate("text", x = n_cols - 0.5, y = -0.85, label = "high", size = 2.3) +
    annotate("text", x = n_cols / 2, y = -1.5, label = "Density", size = 2.3) +
    annotate("text", x = -0.60, y = n_rows - 0.5, label = "low", hjust = 1,
      size = 2.3) +
    annotate("text", x = -0.60, y = 0.5, label = "high", hjust = 1, size = 2.3) +
    annotate("text", x = -1.60, y = n_rows / 2, label = "Order", angle = 90,
      size = 2.3) +
    coord_equal() +
    theme_void(base_size = 7) +
    theme(plot.margin = margin(1.5, 1.5, 1.5, 1.5, "pt"))
}

trajectory_grid_plot <- function(df, n_cols) {
  ggplot(df, aes(X, Y, group = fname, colour = gcol)) +
    geom_path(linewidth = 0.28, alpha = 0.75) +
    annotate("segment", x = 0, xend = 8, y = 0, yend = 0,
      colour = "black", linewidth = 0.35) +
    facet_wrap(~ gtitle, ncol = n_cols, axes = "all") +
    scale_colour_identity(guide = "none") +
    scale_x_continuous(breaks = c(-8, 0, 8), expand = c(0, 0)) +
    scale_y_continuous(breaks = c(-8, 0, 8), expand = c(0, 0)) +
    coord_equal(xlim = c(-8, 8), ylim = c(-8, 8)) +
    labs(x = "", y = "") +
    grid_thm()
}

mean_vector_grid_plot <- function(vectors, circle, zero_seg, zero_tick, n_cols, Lvec) {
  ggplot(vectors, aes(group = fname)) +
    geom_path(data = circle, aes(x, y), inherit.aes = FALSE, colour = "black",
      linewidth = 0.28) +
    geom_segment(aes(x = 0, y = 0, xend = vx, yend = vy, colour = gcol),
      linewidth = 0.39, alpha = 0.8) +
    geom_point(data = data.frame(x = 0, y = 0), aes(x, y), inherit.aes = FALSE,
      size = 0.12, colour = "black") +
    geom_segment(data = zero_seg, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE,
      colour = "black", linewidth = 0.32) +
    geom_segment(data = zero_tick, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE,
      colour = "black", linewidth = 0.35, lineend = "round") +
    facet_wrap(~ gtitle, ncol = n_cols) +
    scale_colour_identity(guide = "none") +
    scale_x_continuous(limits = c(-Lvec, Lvec), breaks = NULL) +
    scale_y_continuous(limits = c(-Lvec, Lvec), breaks = NULL) +
    coord_equal() +
    labs(x = "", y = "") +
    grid_thm() +
    theme(axis.line = element_blank())
}

stimulus_grid_plot <- function() {
  orders_s <- order_levels
  densities_s <- density_levels
  n_rows_s <- length(orders_s)
  n_cols_s <- length(densities_s)
  n_steps_s <- 60L
  step_L_s <- 0.04
  cell_color_s <- function(r, c2) {
    to <- 0.10 + 0.85 * (r / (n_rows_s - 1)) ^ 1.15
    td <- 0.10 + 0.85 * (c2 / (n_cols_s - 1)) ^ 1.15
    rgb <- pmax(0, pmin(1, pmax(to * c(1.00, 0.15, 0.15),
      td * c(0.10, 0.25, 1.00))))
    sprintf("#%02X%02X%02X", round(rgb[1] * 255), round(rgb[2] * 255),
      round(rgb[3] * 255))
  }
  walks <- vector("list", n_rows_s * n_cols_s)
  wi <- 0L
  for (r in 0:(n_rows_s - 1)) {
    for (c2 in 0:(n_cols_s - 1)) {
      o <- orders_s[r + 1L]
      n_traj <- densities_s[c2 + 1L]
      wi <- wi + 1L
      set.seed(123 + 1000L * r + 10L * c2)
      if (o == 0) {
        x0 <- runif(n_traj, 0.10, 0.90)
        y0 <- runif(n_traj, 0.10, 0.90)
      } else {
        x0 <- rep(0, n_traj)
        y0 <- if (n_traj == 1L) 0.5 else seq(0.05, 0.95, length.out = n_traj)
      }
      k <- concentration_from_resultant_length(o)
      pts <- matrix(0, nrow = 0, ncol = 2)
      for (i in seq_len(n_traj)) {
        if (o == 1) {
          angles <- rep(0, n_steps_s)
        } else {
          angles <- wrap_pi(as.numeric(circular::rvonmises(n_steps_s,
            mu = vmu(0.0), kappa = k, control.circular = vm_ctrl)))
        }
        pts <- rbind(pts, cbind(
          c(x0[i], x0[i] + cumsum(step_L_s * cos(angles))),
          c(y0[i], y0[i] + cumsum(step_L_s * sin(angles)))))
      }
      walks[[wi]] <- data.frame(o = r + 1L, d = c2 + 1L,
        i = rep(seq_len(n_traj), each = n_steps_s + 1L),
        x = pts[, 1], y = pts[, 2])
    }
  }
  schematic <- do.call(rbind, walks)
  schematic$o_lab <- factor(orders_s[schematic$o],
    levels = orders_s, labels = format(orders_s, nsmall = 1))
  schematic$d_lab <- factor(densities_s[schematic$d],
    levels = densities_s, labels = format(densities_s))
  schematic$cell <- mapply(cell_color_s, schematic$o - 1L, schematic$d - 1L)
  schematic$lw <- ifelse(densities_s[schematic$d] >= 16, 0.11, 0.19)

  border_thm <- element_rect(colour = "black", linewidth = 0.28, fill = NA)
  p_panels <- list()
  for (r in 0:(n_rows_s - 1)) {
    for (c2 in 0:(n_cols_s - 1)) {
      sub <- schematic[schematic$o == r + 1L & schematic$d == c2 + 1L, ,
        drop = FALSE]
      p <- ggplot(sub[densities_s[sub$d] < 16, , drop = FALSE],
        aes(x, y, group = i, colour = cell)) +
        geom_path(data = sub[densities_s[sub$d] >= 16, , drop = FALSE],
          aes(x, y, group = i, colour = cell),
          linewidth = 0.11, alpha = 0.85) +
        geom_path(linewidth = 0.19, alpha = 0.85) +
        scale_colour_identity(guide = "none") +
        scale_x_continuous(expand = c(0, 0)) +
        scale_y_continuous(expand = c(0, 0)) +
        coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
        theme_void() +
        theme(panel.border = border_thm,
          plot.margin = margin(1.5, 1.5, 1.5, 1.5, "pt"),
          plot.title = element_text(size = 8, hjust = 0.5))
      if (r == 0L) {
        p <- p + labs(title = format(densities_s[c2 + 1L]))
      }
      p_panels[[length(p_panels) + 1L]] <- p
    }
  }
  grid_block <- patchwork::wrap_plots(p_panels, ncol = n_cols_s)
  gutter_df <- data.frame(lbl = format(orders_s, nsmall = 1),
    y = n_rows_s:1L)
  p_gutter <- ggplot(gutter_df) +
    geom_text(aes(x = 0.98, y = y, label = lbl), hjust = 1, size = 2.6) +
    annotate("text", x = 0.30, y = (n_rows_s + 1) / 2,
      label = "Order", angle = 90, size = 2.6) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, n_rows_s + 0.5), expand = c(0, 0)) +
    theme_void() +
    labs(title = "") +
    theme(plot.margin = margin(1.5, 2, 1.5, 2, "pt"))
  key_grid <- expand.grid(rr = 0:(n_rows_s - 1), cc = 0:(n_cols_s - 1))
  key_grid$ypos <- n_rows_s - 1L - key_grid$rr
  key_grid$col <- mapply(cell_color_s, key_grid$rr, key_grid$cc)
  p_key <- ggplot(key_grid, aes(x = cc + 0.5, y = ypos + 0.5, fill = col)) +
    geom_tile() +
    annotate("rect", xmin = 0, xmax = n_cols_s, ymin = 0, ymax = n_rows_s,
      fill = NA, colour = "black", linewidth = 0.28) +
    scale_fill_identity(guide = "none") +
    scale_x_continuous(limits = c(-2, n_cols_s), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-6.5, n_rows_s + 6.5),
      expand = c(0, 0)) +
    annotate("text", x = 0.5, y = -0.75, label = "low", size = 2.3) +
    annotate("text", x = n_cols_s - 0.5, y = -0.75, label = "high",
      size = 2.3) +
    annotate("text", x = n_cols_s / 2, y = -1.35, label = "Density",
      size = 2.3) +
    annotate("text", x = -0.60, y = n_rows_s - 0.5, label = "low",
      hjust = 1, size = 2.3) +
    annotate("text", x = -0.60, y = 0.5, label = "high", hjust = 1,
      size = 2.3) +
    annotate("text", x = -1.75, y = n_rows_s / 2, label = "Order",
      angle = 90, size = 2.3) +
    coord_equal() +
    labs(title = "") +
    theme_void(base_size = 7) +
    theme(plot.margin = margin(1.5, 1.5, 1.5, 1.5, "pt"))
  p_title <- ggplot(data.frame(), aes(x = 0, y = 0)) +
    # Plotmath superscript with the minus as text, so every glyph is Arial
    # (Arial has no superscript minus, U+207B).
    annotate("text", x = 0.5, y = 0.5,
      label = 'paste("Density (m", ""^"\u22122", ")")', parse = TRUE,
      size = 3.2) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void()
  patchwork::wrap_plots(
    p_title,
    patchwork::wrap_plots(p_gutter, grid_block, p_key,
      widths = c(0.4, 6, 1)),
    ncol = 1, heights = c(0.07, 1))
}

schematic_plot <- function() {
  sc_orders <- c(1.0, 0.8, 0.6, 0.4, 0.2, 0.0)
  sc_denss <- c(64, 32, 16, 8, 4, 1)
  sc_reds <- c("64" = "#7E0610", "32" = "#AC1117", "16" = "#CA181D",
    "8" = "#E83429", "4" = "#F6583E", "1" = "#FB7A5A")
  sc_purps <- c("1.0" = "#470F84", "0.8" = "#582F93", "0.6" = "#6950A3",
    "0.4" = "#7B74B5", "0.2" = "#928FC3", "0.0" = "#AAA8D0")
  sc_A1 <- function(k)
    besselI(k, 1, expon.scaled = TRUE) / besselI(k, 0, expon.scaled = TRUE)
  sc_kappa <- function(o) {
    if (o <= 0) return(0)
    if (o >= 1) return(Inf)
    uniroot(function(k) sc_A1(k) - o, c(1e-8, 500))$root
  }
  sc_n_traj <- 12L
  sc_n_steps <- 100L
  sc_step <- 0.04
  sc_box <- theme_void() +
    theme(panel.border = element_rect(colour = "black", fill = NA,
      linewidth = 0.28),
      plot.margin = margin(1, 1, 1, 1, "pt"))
  p_dots <- vector("list", 6)
  p_walks <- vector("list", 6)
  for (r in seq_len(6)) {
    d <- sc_denss[r]
    if (d == 1L) {
      xs <- 0.5; ys <- 0.5
    } else if (d == 4L) {
      g <- expand.grid(c(0.25, 0.75), c(0.25, 0.75))
      xs <- g$Var1; ys <- g$Var2
    } else {
      ns <- ceiling(sqrt(d))
      axis_seq <- seq(0.1, 0.9, length.out = ns)
      g <- expand.grid(axis_seq, axis_seq)
      xs <- g$Var1[seq_len(d)]
      ys <- g$Var2[seq_len(d)]
    }
    xs <- pmin(0.925, pmax(0.075, xs + rnorm(length(xs), 0, 0.025)))
    ys <- pmin(0.925, pmax(0.075, ys + rnorm(length(ys), 0, 0.025)))
    p_dots[[r]] <- ggplot(data.frame(x = xs, y = ys), aes(x, y)) +
      geom_point(size = 0.06, colour = sc_reds[as.character(d)]) +
      scale_x_continuous(expand = c(0, 0)) +
      scale_y_continuous(expand = c(0, 0)) +
      coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + sc_box
    o <- sc_orders[r]
    k <- sc_kappa(o)
    if (o == 0) {
      x0 <- runif(sc_n_traj, 0.1, 0.9)
      y0 <- runif(sc_n_traj, 0.1, 0.9)
    } else {
      x0 <- rep(0.05, sc_n_traj)
      y0 <- seq(0.15, 0.85, length.out = sc_n_traj)
    }
    pts <- data.frame()
    for (i in seq_len(sc_n_traj)) {
      angles <- if (o == 1) rep(0, sc_n_steps)
        else as.numeric(circular::rvonmises(sc_n_steps, mu = vmu(0.0),
          kappa = k, control.circular = vm_ctrl))
      pts <- rbind(pts, data.frame(
        i = i,
        x = c(x0[i], x0[i] + cumsum(sc_step * cos(angles))),
        y = c(y0[i], y0[i] + cumsum(sc_step * sin(angles)))))
    }
    p_walks[[r]] <- ggplot(pts, aes(x, y, group = i)) +
      geom_path(linewidth = 0.25, colour = sc_purps[sprintf("%.1f", o)]) +
      scale_x_continuous(expand = c(0, 0)) +
      scale_y_continuous(expand = c(0, 0)) +
      coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + sc_box
  }
  gutters_l <- data.frame(y = rev(seq_len(6)), lbl = as.character(sc_denss))
  gutters_r <- data.frame(y = rev(seq_len(6)),
    lbl = format(sc_orders, nsmall = 1))
  p_gut_l <- ggplot(gutters_l) +
    geom_text(aes(x = 0.9, y = y, label = lbl), hjust = 1, size = 2.4) +
    scale_y_continuous(limits = c(0.5, 6.5), expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void()
  p_gut_r <- ggplot(gutters_r) +
    geom_text(aes(x = 0.1, y = y, label = lbl), hjust = 0, size = 2.4) +
    scale_y_continuous(limits = c(0.5, 6.5), expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void()
  patchwork::wrap_plots(
    patchwork::wrap_plots(p_gut_l,
      patchwork::wrap_plots(p_dots, ncol = 1),
      patchwork::wrap_plots(p_walks, ncol = 1), p_gut_r,
      widths = c(0.30, 1, 1, 0.38)),
    ncol = 1)
}

wrap_label <- function(s, width = 40)
  vapply(s, function(x) paste(strwrap(x, width = width), collapse = "\n"),
    character(1))

ORDER_INCLUDED <- "#54278f"
ORDER_EXCLUDED <- "#808080"

# ELPD difference of each candidate against the best (+-1 SE), purple circles
# with order and gray squares without, the model names coloured to match.
selection_forest_plot <- function(sweep_df) {
  pretty_names <- sweep_df$model
  pretty_names[pretty_names == "Density x Order"] <- "Density \u00d7 Order"
  has_order <- grepl("Order", sweep_df$model)
  sweep_df$group_name <- ifelse(has_order, "Order included", "Order excluded")
  sweep_df$ypos <- nrow(sweep_df):1L
  sweep_df$label <- paste0(wrap_label(pretty_names), "  ")
  ggplot(sweep_df, aes(x = delta_elpd, y = ypos, colour = group_name)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = PAPER_MUTED,
      linewidth = pt(0.6)) +
    geom_errorbar(aes(xmin = delta_elpd - se_delta_elpd,
      xmax = delta_elpd + se_delta_elpd), orientation = "y",
      width = 0.3, linewidth = pt(0.8)) +
    geom_point(aes(shape = group_name), size = 1.8) +
    scale_colour_manual(values = c("Order included" = ORDER_INCLUDED,
      "Order excluded" = ORDER_EXCLUDED), guide = "none") +
    scale_shape_manual(values = c("Order included" = 16,
      "Order excluded" = 15), guide = "none") +
    # The model names, coloured like their rows (an axis cannot colour
    # its labels one by one).
    geom_text(aes(x = -Inf, label = label), hjust = 1, size = 8 / .pt,
      family = "Arial") +
    scale_y_continuous(limits = c(0.5, nrow(sweep_df) + 0.5), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = "ELPD difference from the best model", y = NULL) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
      axis.line.y = element_blank(), plot.margin = margin(5.5, 5.5, 5.5, 72))
}

LEVEL_LABELS <- c(within = "within individuals: concentration\nof each locust's headings",
                  between = "between individuals: concentration\nof locusts' mean directions")
LEVEL_COLOURS <- c(within = "#f4a300", between = "#2f64ad")
LEVEL_SHAPES <- c(within = 15, between = 16)
LEVEL_OPEN_SHAPES <- c(within = 0, between = 1)  # observed values
order_effect_scales <- function() {
  list(scale_colour_manual(values = LEVEL_COLOURS, breaks = names(LEVEL_LABELS),
         labels = LEVEL_LABELS, name = NULL),
       scale_x_continuous(breaks = seq(0, 1, 0.2)),
       coord_cartesian(ylim = c(0, 1)),
       labs(x = "Order", y = "Mean resultant length"))
}

# Observed mean resultant lengths within and between locusts at each order
# (observed_resultant_lengths).
observed_resultant_lengths_plot <- function(observed) {
  ggplot(observed, aes(order, value, colour = level, shape = level)) +
    geom_line(linewidth = pt(1)) + geom_point(size = 2) + order_effect_scales() +
    scale_shape_manual(values = LEVEL_OPEN_SHAPES, breaks = names(LEVEL_LABELS),
      labels = LEVEL_LABELS, name = NULL)
}

# Estimated mean resultant lengths within and between locusts at each order
# with 90% HDIs, and the values in the data (observed_resultant_lengths, open
# markers).
order_effects_plot <- function(effects, observed) {
  ggplot(effects, aes(order, mean, colour = level, shape = level)) +
    geom_errorbar(aes(ymin = low, ymax = high), width = 0.03, linewidth = pt(0.8)) +
    geom_line(linewidth = pt(1)) + geom_point(size = 1.6) +
    geom_point(data = observed[observed$level %in% effects$level, ], aes(y = value),
      shape = LEVEL_OPEN_SHAPES[observed$level[observed$level %in% effects$level]],
      size = 2.4, show.legend = FALSE) +
    order_effect_scales() +
    scale_shape_manual(values = LEVEL_SHAPES, breaks = names(LEVEL_LABELS),
      labels = LEVEL_LABELS, name = NULL)
}

# Mean resultant length within (top) and between locusts (bottom) against order,
# one column per density: the data (open markers) and the simulated experiments
# (filled markers, 90% HDI) of resultant_length_ppc.
resultant_length_ppc_plot <- function(check) {
  check$row <- factor(check$level, c("within", "between"), c("Within locusts", "Between locusts"))
  check$column <- factor(check$density, sort(unique(check$density)),
    paste("Density", sort(unique(check$density))))
  ggplot(check, aes(order, colour = level, shape = level)) +
    geom_errorbar(aes(x = order + 0.025, ymin = low, ymax = high), width = 0.06,
      linewidth = pt(0.9)) +
    geom_point(aes(x = order + 0.025, y = mean), size = 1.4) +
    geom_point(aes(x = order - 0.025, y = observed), shape = LEVEL_OPEN_SHAPES[check$level],
      size = 1.8) +
    facet_grid(row ~ column, switch = "y", axes = "all", axis.labels = "margins") +
    scale_colour_manual(values = LEVEL_COLOURS, guide = "none") +
    scale_shape_manual(values = LEVEL_SHAPES, guide = "none") +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    coord_cartesian(xlim = c(-0.09, 1.09), ylim = c(0, 1), expand = FALSE) +
    labs(x = "Order", y = "Mean resultant length") +
    theme(strip.background = element_blank(), strip.placement = "outside",
      panel.spacing = grid::unit(6, "pt"))
}

# Curves for each level of `group` across `x` (order or density), with
# their interval bands: red shades over density, purple over order, the
# darkest for the highest level, as in panel h of the paper figure.
DENSITY_RAMP <- grDevices::colorRamp(c("#fff5f0", "#fee0d2", "#fcbba1", "#fc9272",
  "#fb6a4a", "#ef3b2c", "#cb181d", "#a50f15", "#67000d"))
ORDER_RAMP <- grDevices::colorRamp(c("#fcfbfd", "#efedf5", "#dadaeb", "#bcbddc",
  "#9e9ac8", "#807dba", "#6a51a3", "#54278f", "#3f007d"))
level_colours <- function(levels, ramp) {
  shade <- seq(0.45, 0.95, length.out = length(levels))
  stats::setNames(grDevices::rgb(ramp(shade), maxColorValue = 255), format(levels))
}
level_curves_plot <- function(summary, x, group, y_label) {
  levels <- sort(unique(summary[[group]]))
  colours <- level_colours(levels, if (group == "density") DENSITY_RAMP else ORDER_RAMP)
  summary$level <- factor(format(summary[[group]]), levels = rev(format(levels)))
  p <- ggplot(summary, aes(.data[[x]], mean, colour = level, fill = level))
  p <- p +
    geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.35, colour = NA) +
    geom_line(linewidth = pt(1)) +
    scale_colour_manual(values = colours, name = tools::toTitleCase(group)) +
    scale_fill_manual(values = colours, name = tools::toTitleCase(group)) +
    labs(x = tools::toTitleCase(x), y = y_label) +
    theme(legend.key.width = grid::unit(10, "pt"), legend.key.height = grid::unit(8, "pt"))
  if (x == "density")
    p <- p + scale_x_continuous(trans = "log2", breaks = c(1, 2, 4, 8, 16, 32, 64),
      expand = c(0, 0))
  else
    p <- p + scale_x_continuous(breaks = seq(0, 1, 0.2), expand = c(0, 0))
  p
}

# Posterior predictive density in the marching direction between (left) and
# within individuals (right), against order and against density, with the
# density of uniform directions as a dashed line
# (direction_agreement_predictive_density).
predictive_density_plot <- function(predictive) {
  top <- 1.04 * max(predictive$order$high, predictive$density$high)
  panel <- function(level, x, group, first) {
    p <- level_curves_plot(predictive[[x]][predictive[[x]]$level == level, ], x, group,
      if (first) "Predictive density (1/rad)" else NULL) +
      geom_hline(yintercept = 1 / (2 * pi), linetype = "dashed", colour = PAPER_MUTED,
        linewidth = pt(0.6)) +
      coord_cartesian(ylim = c(0, top), expand = FALSE)
    p <- p + theme(plot.margin = margin(5.5, 9, 5.5, 5.5))
    if (x == "order") p <- p + ggtitle(paste(tools::toTitleCase(level), "individuals"))
    p
  }
  patchwork::wrap_plots(panel("between", "order", "density", TRUE),
    panel("between", "density", "order", FALSE), panel("within", "order", "density", FALSE),
    panel("within", "density", "order", FALSE), nrow = 1, guides = "collect")
}

polar_pdfs_plot <- function(pdf_summary, theta) {
  peak_max <- max(pdf_summary$high)
  pdf_summary$r_med <- 1 + pdf_summary$median / peak_max
  pdf_summary$r_low <- 1 + pdf_summary$low / peak_max
  pdf_summary$r_high <- 1 + pdf_summary$high / peak_max
  RMAX_polar <- 1 + 1.03
  order_levels <- sort(unique(pdf_summary$order))
  density_levels <- sort(unique(pdf_summary$density))
  order_colors <- setNames(
    scales::colour_ramp(c("white", "purple"))(
      seq(0.45, 0.95, length.out = length(order_levels))),
    as.character(order_levels))
  density_colors <- setNames(
    scales::colour_ramp(c("white", "red"))(
      seq(0.45, 0.95, length.out = length(density_levels))),
    as.character(density_levels))
  polar_rings <- rbind(
    data.frame(theta = theta %% (2 * pi), y = 1, ring = 1),
    data.frame(theta = theta %% (2 * pi), y = 2, ring = 2))
  polar_deco <- function(p) {
    p + geom_path(data = polar_rings, inherit.aes = FALSE,
      aes(x = theta, y = y, group = ring),
      colour = "grey25", linewidth = 0.2) +
      geom_segment(data = data.frame(x = 0, xend = 0, y = 1,
        yend = RMAX_polar), inherit.aes = FALSE,
      aes(x = x, xend = xend, y = y, yend = yend),
      colour = "grey20", linewidth = 0.3) +
      scale_x_continuous(limits = c(0, 2 * pi), expand = c(0, 0),
        breaks = NULL) +
      scale_y_continuous(limits = c(0, RMAX_polar), expand = c(0, 0),
        breaks = NULL) +
      coord_polar(start = -pi / 2, direction = -1)
  }
  p_row_orders <- polar_deco(ggplot(pdf_summary,
    aes(theta, r_med,
      colour = as.factor(density), group = as.factor(density))) +
    geom_ribbon(aes(ymin = r_low, ymax = r_high, fill = as.factor(density)),
      alpha = 0.5, colour = NA) +
    geom_line(linewidth = 0.2) +
    facet_wrap(~ as.factor(order), ncol = length(order_levels)) +
    scale_colour_manual(values = density_colors) +
    scale_fill_manual(values = density_colors, name = "Density") +
    theme_void(base_size = 8) + theme(legend.position = "right") +
    guides(colour = "none"))
  p_row_density <- polar_deco(ggplot(pdf_summary,
    aes(theta, r_med,
      colour = as.factor(order), group = as.factor(order))) +
    geom_ribbon(aes(ymin = r_low, ymax = r_high, fill = as.factor(order)),
      alpha = 0.5, colour = NA) +
    geom_line(linewidth = 0.2) +
    facet_wrap(~ as.factor(density), ncol = length(order_levels)) +
    scale_colour_manual(values = order_colors) +
    scale_fill_manual(values = order_colors, name = "Order") +
    theme_void(base_size = 8) + theme(legend.position = "right") +
    guides(colour = "none"))
  patchwork::wrap_plots(p_row_orders, p_row_density, ncol = 1)
}

model_red <- "#D62728"

fmt_num <- function(v) format(v, digits = 15, trim = TRUE)

individual_ppc_plot <- function(individual_ppc) {
  dens_levels_ppc <- sort(unique(individual_ppc$density))
  order_levels_ppc <- sort(unique(individual_ppc$order))
  nrows_ppc <- length(dens_levels_ppc)
  ncols_ppc <- length(order_levels_ppc)
  model_red <- "#D62728"
  fmt_num <- function(v) format(v, digits = 15, trim = TRUE)
  ppc_panel <- function(sub, show_y, top_row, left_col, last_panel, o, d) {
    sub <- sub[order(as.character(sub$animal_id)), , drop = FALSE]
    aids <- unique(sub$animal_id)
    n_an <- length(aids)
    xpos <- match(sub$animal_id, aids) +
      ifelse(sub$source == "data bootstrap", -0.14, 0.14)
    pdata <- data.frame(x = xpos[sub$source == "data bootstrap"],
      y = sub$mean[sub$source == "data bootstrap"],
      low = sub$low[sub$source == "data bootstrap"],
      high = sub$high[sub$source == "data bootstrap"])
    pmodel <- data.frame(x = xpos[sub$source == "posterior predictive"],
      y = sub$mean[sub$source == "posterior predictive"],
      low = sub$low[sub$source == "posterior predictive"],
      high = sub$high[sub$source == "posterior predictive"])
    p <- ggplot() +
      geom_segment(data = pdata, inherit.aes = FALSE,
        aes(x = x, y = y, xend = x, yend = low),
        colour = "black", linewidth = 0.32) +
      geom_segment(data = pdata, inherit.aes = FALSE,
        aes(x = x, y = y, xend = x, yend = high),
        colour = "black", linewidth = 0.32) +
      geom_segment(data = pmodel, inherit.aes = FALSE,
        aes(x = x, y = y, xend = x, yend = low),
        colour = model_red, linewidth = 0.35) +
      geom_segment(data = pmodel, inherit.aes = FALSE,
        aes(x = x, y = y, xend = x, yend = high),
        colour = model_red, linewidth = 0.35) +
      geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
      geom_point(data = pdata, inherit.aes = FALSE, aes(x = x, y = y),
        shape = 21, colour = "black", fill = "white", size = 1.4) +
      geom_point(data = pmodel, inherit.aes = FALSE, aes(x = x, y = y),
        shape = 16, colour = model_red, size = 1.3) +
      scale_x_continuous(
        limits = c(0.25, n_an + if (last_panel) 4.2 else 0.75),
        breaks = seq_len(n_an), labels = aids, expand = c(0, 0)) +
      scale_y_continuous(limits = c(-1.05, 1.05), expand = c(0, 0),
        breaks = seq(-1, 1, by = 0.5)) +
      labs(x = NULL, y = if (left_col) paste0("Density=", fmt_num(d),
        "\nAlignment") else "") +
      theme_classic(base_size = 7) +
      theme(axis.text.x = element_text(size = 5.5, angle = 90, hjust = 1,
        vjust = 0.5),
        axis.title.y = element_text(size = 7),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
    if (!show_y) {
      p <- p + theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())
    }
    if (top_row) {
      p <- p + labs(title = paste0("Order=", fmt_num(o))) +
        theme(plot.title = element_text(size = 8, hjust = 0.5))
    }
    if (last_panel) {
      lg_x <- n_an + 0.30
      p <- p +
        annotate("rect", xmin = lg_x, xmax = lg_x + 3.6,
          ymin = -1.00, ymax = -0.56,
          fill = "white", colour = "black", linewidth = 0.3) +
        annotate("point", x = lg_x + 0.30, y = -0.66, shape = 16,
          colour = model_red, size = 1.5) +
        annotate("text", x = lg_x + 0.50, y = -0.66, hjust = 0,
          vjust = 0.5, size = 2.4, colour = "black", label = "Model") +
        annotate("point", x = lg_x + 0.30, y = -0.90, shape = 21,
          colour = "black", fill = "white", size = 1.5) +
        annotate("text", x = lg_x + 0.50, y = -0.90, hjust = 0,
          vjust = 0.5, size = 2.4, colour = "black", label = "Data")
    }
    p
  }
  ppc_panels <- list()
  for (ri in seq_len(nrows_ppc)) {
    for (ci in seq_len(ncols_ppc)) {
      d <- dens_levels_ppc[ri]
      o <- order_levels_ppc[ci]
      sub <- individual_ppc[individual_ppc$density == d &
        individual_ppc$order == o, , drop = FALSE]
      ppc_panels[[length(ppc_panels) + 1L]] <- ppc_panel(
        sub, show_y = (ci == 1L), top_row = (ri == 1L),
        left_col = (ci == 1L),
        last_panel = (ri == nrows_ppc && ci == ncols_ppc), o, d)
    }
  }
  p_individual_ppc <- do.call(patchwork::wrap_plots,
    c(ppc_panels, list(ncol = ncols_ppc)))
  list(plt = p_individual_ppc, width = max(6.8, 2.2 * ncols_ppc),
    height = max(3.2, 1.8 * nrows_ppc))
}

cell_ppc_plot <- function(cell_ppc) {
  dens_row <- rev(sort(unique(cell_ppc$density)))
  order_row <- rev(sort(unique(cell_ppc$order)))
  dens_reds <- c("64" = "#980C13", "32" = "#B81419", "16" = "#D32020",
    "8" = "#ED392B", "4" = "#F75B40", "1" = "#FB7A5A")
  order_purples <- c("1" = "#4F1F8B", "0.8" = "#5F3C99", "0.6" = "#6F5BA8",
    "0.4" = "#7F7BB9", "0.2" = "#9490C3", "0" = "#AAA8D0")
  msize <- function(n) (2.6 + 0.12 * sqrt(n)) * 25.4 / 72.27
  pcc_thm <- function(bottom) {
    theme_classic(base_size = 8) +
      theme(axis.line = element_line(colour = "black", linewidth = 0.28),
        panel.grid = element_blank(),
        axis.text.x = if (bottom) element_text(size = 7) else element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5),
        plot.margin = margin(1, 1, 1, 1, "pt"))
  }
  p_cell_left <- lapply(seq_along(dens_row), function(r) {
    d <- as.character(dens_row[r])
    sub <- cell_ppc[cell_ppc$density == dens_row[r], , drop = FALSE]
    sub$xd <- sub$order - 0.02
    sub$xm <- sub$order + 0.02
    sub$col <- dens_reds[d]
    p <- ggplot(sub, aes(mean, mean, colour = col)) +
      geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35) +
      geom_segment(data = sub[sub$source == "data bootstrap", , drop = FALSE],
        aes(x = xd, y = mean, xend = xd, yend = low),
        linewidth = 0.32) +
      geom_segment(data = sub[sub$source == "data bootstrap", , drop = FALSE],
        aes(x = xd, y = mean, xend = xd, yend = high),
        linewidth = 0.32) +
      geom_segment(data = sub[sub$source == "data bootstrap", , drop = FALSE],
        aes(x = xd - 0.02, y = low, xend = xd + 0.02, yend = low),
        linewidth = 0.32) +
      geom_segment(data = sub[sub$source == "data bootstrap", , drop = FALSE],
        aes(x = xd - 0.02, y = high, xend = xd + 0.02, yend = high),
        linewidth = 0.32) +
      geom_point(data = sub[sub$source == "data bootstrap", , drop = FALSE],
        aes(x = xd, size = msize(n_an)), shape = 1, fill = "white") +
      geom_segment(data = sub[sub$source == "posterior predictive", , drop = FALSE],
        aes(x = xm, y = mean, xend = xm, yend = low),
        linewidth = 0.35) +
      geom_segment(data = sub[sub$source == "posterior predictive", , drop = FALSE],
        aes(x = xm, y = mean, xend = xm, yend = high),
        linewidth = 0.35) +
      geom_segment(data = sub[sub$source == "posterior predictive", , drop = FALSE],
        aes(x = xm - 0.02, y = low, xend = xm + 0.02, yend = low),
        linewidth = 0.35) +
      geom_segment(data = sub[sub$source == "posterior predictive", , drop = FALSE],
        aes(x = xm - 0.02, y = high, xend = xm + 0.02, yend = high),
        linewidth = 0.35) +
      geom_point(data = sub[sub$source == "posterior predictive", , drop = FALSE],
        aes(x = xm, size = msize(n_an) * sqrt(0.9)), shape = 16) +
      scale_colour_identity(guide = "none") +
      scale_x_continuous(limits = c(-0.05, 1.05),
        breaks = seq(0, 1, by = 0.2),
        labels = format(seq(0, 1, by = 0.2), nsmall = 1)) +
      scale_y_continuous(limits = c(-0.55, 1.05), breaks = c(-0.5, 0, 0.5, 1)) +
      pcc_thm(r == length(dens_row)) +
      labs(title = paste0("Density = ", d),
        x = if (r == length(dens_row)) "Order" else "",
        y = if (r == 1L) "Alignment" else "") +
      scale_size_identity(guide = "none")
    p
  })
  p_cell_right <- lapply(seq_along(order_row), function(r) {
    o <- order_row[r]
    sub <- cell_ppc[cell_ppc$order == o, , drop = FALSE]
    sub$xd <- sub$density / 1.08
    sub$xm <- sub$density * 1.08
    sub$col <- order_purples[format(o, nsmall = 0)]
    p <- ggplot(sub, aes(mean, mean, colour = col)) +
      geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35) +
      geom_segment(data = sub[sub$source == "data bootstrap", , drop = FALSE],
        aes(x = xd, y = mean, xend = xd, yend = low),
        linewidth = 0.32) +
      geom_segment(data = sub[sub$source == "data bootstrap", , drop = FALSE],
        aes(x = xd, y = mean, xend = xd, yend = high),
        linewidth = 0.32) +
      geom_segment(data = sub[sub$source == "data bootstrap", , drop = FALSE],
        aes(x = xd / 1.02, y = low, xend = xd * 1.02, yend = low),
        linewidth = 0.32) +
      geom_segment(data = sub[sub$source == "data bootstrap", , drop = FALSE],
        aes(x = xd / 1.02, y = high, xend = xd * 1.02, yend = high),
        linewidth = 0.32) +
      geom_point(data = sub[sub$source == "data bootstrap", , drop = FALSE],
        aes(x = xd, size = msize(n_an)), shape = 1, fill = "white") +
      geom_segment(data = sub[sub$source == "posterior predictive", , drop = FALSE],
        aes(x = xm, y = mean, xend = xm, yend = high),
        linewidth = 0.35) +
      geom_segment(data = sub[sub$source == "posterior predictive", , drop = FALSE],
        aes(x = xm, y = mean, xend = xm, yend = low),
        linewidth = 0.35) +
      geom_segment(data = sub[sub$source == "posterior predictive", , drop = FALSE],
        aes(x = xm / 1.02, y = high, xend = xm * 1.02, yend = high),
        linewidth = 0.35) +
      geom_segment(data = sub[sub$source == "posterior predictive", , drop = FALSE],
        aes(x = xm / 1.02, y = low, xend = xm * 1.02, yend = low),
        linewidth = 0.35) +
      geom_point(data = sub[sub$source == "posterior predictive", , drop = FALSE],
        aes(x = xm, size = msize(n_an) * sqrt(0.9)), shape = 16) +
      scale_colour_identity(guide = "none") +
      scale_x_continuous(
        transform = scales::trans_new("log2", log2, function(x) 2 ^ x),
        limits = c(0.8, 75), breaks = c(1, 2, 4, 8, 16, 32, 64)) +
      scale_y_continuous(limits = c(-0.55, 1.05), breaks = c(-0.5, 0, 0.5, 1)) +
      pcc_thm(r == length(order_row)) +
      labs(title = paste0("Order = ", format(o, nsmall = 0)),
        x = if (r == length(order_row)) "Density" else "",
        y = "") +
      scale_size_identity(guide = "none")
    if (r == length(order_row)) {
      # framed Model/Data legend in the bottom-right panel, drawn by hand in
      # data coordinates (legend positions in corners are dropped silently
      # by this ggplot2 build).
      p <- p +
        annotate("rect", xmin = 32, xmax = 74, ymin = 0.48, ymax = 0.99,
          fill = "white", colour = "black", linewidth = 0.3) +
        annotate("point", x = 40, y = 0.85, shape = 16, colour = "black",
          size = 2.2) +
        annotate("text", x = 48, y = 0.85, label = "Model", hjust = 0,
          vjust = 0.5, size = 2.2) +
        annotate("point", x = 40, y = 0.60, shape = 1, colour = "black",
          fill = "white", size = 2.2) +
        annotate("text", x = 48, y = 0.60, label = "Data", hjust = 0,
          vjust = 0.5, size = 2.2)
    }
    p
  })
  patchwork::wrap_plots(
    patchwork::wrap_plots(p_cell_left, ncol = 1),
    patchwork::wrap_plots(p_cell_right, ncol = 1),
    ncol = 2)
}

# The two data grids, one panel per (order, density) condition: every
# trajectory, and every animal's mean displacement in step-length units
# (r = 1 = one step) inside the unit circle. Panels are coloured by
# the shared deep-purple 2D map (black -> red along order, black -> blue
# along density, channelwise max) with the square 2D key on the right; each
# panel title names its condition, every trajectory panel shares one +/-8 m
# window and every vector panel one scale. Saves both figures.
locust_data_grid_figures <- function(merged_df) {
  orders_g <- sort(unique(merged_df$order))       # low at top -> high at bottom
  densities_g <- sort(unique(merged_df$density))  # low at left -> high at right
  n_rows_g <- length(orders_g)
  n_cols_g <- length(densities_g)
  stopifnot(all(table(merged_df$order, merged_df$density) > 0))
  gtitle_levels <- unlist(lapply(orders_g, function(o)
    vapply(densities_g, function(d) cell_title(o, d), character(1))))
  merged_df$gcol <- cell_color2(match(merged_df$order, orders_g) - 1L,
    match(merged_df$density, densities_g) - 1L, n_rows_g, n_cols_g)
  merged_df$gtitle <- factor(cell_title(merged_df$order, merged_df$density),
    levels = gtitle_levels)
  p_key <- grid_color_key(n_rows_g, n_cols_g)
  p_paths <- trajectory_grid_plot(merged_df, n_cols_g)
  save_figure(patchwork::wrap_plots(p_paths, p_key, widths = c(8.6, 1.35)),
    "trajectories_order_by_density_grid", 9.4, 8.4)
  vectors <- aggregate(cbind(dX, dY) ~ order + density + fname,
    data = merged_df, FUN = mean)
  step_L_m <- LOCUST_STEP_LENGTH
  Lvec <- max(nice_ceil(max(abs(vectors$dX), abs(vectors$dY)) / step_L_m), 1.15)
  vectors$vx <- vectors$dX / step_L_m
  vectors$vy <- vectors$dY / step_L_m
  vectors$gcol <- cell_color2(match(vectors$order, orders_g) - 1L,
    match(vectors$density, densities_g) - 1L, n_rows_g, n_cols_g)
  vectors$gtitle <- factor(cell_title(vectors$order, vectors$density),
    levels = gtitle_levels)
  circle <- data.frame(x = cos(seq(0, 2 * pi, length.out = 257)),
    y = sin(seq(0, 2 * pi, length.out = 257)))
  zero_seg <- data.frame(x = 0, xend = 1, y = 0, yend = 0)
  zero_tick <- data.frame(x = 0.96, xend = 1.02, y = 0, yend = 0)
  p_vectors <- mean_vector_grid_plot(vectors, circle, zero_seg, zero_tick,
    n_cols_g, Lvec)
  save_figure(patchwork::wrap_plots(p_vectors, p_key, widths = c(8.6, 1.35)),
    "mean_vectors_order_by_density_grid", 8.5, 7.5)
}
