# Zebra escape: figure construction.
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb (no standalone output). R twin
# of the model figures of notebooks/zebra_group_escape/plots.py: the LOO comparison,
# the alignment response, alignment and speed together, the approach
# decomposition, the group / individual summary and the posterior
# predictive check. Figures are
# set in Arial (AGENTS.md); orange is before the approach, purple after.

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
    labs(x = "retained iteration", y = "draw (angular traces centered)") +
    theme(legend.position = "bottom")
  p_trace
}

ZEBRA_PRE <- "#DE8F05"    # seaborn colorblind[1], Python PRE_COLOR
ZEBRA_POST <- "#CC78BC"   # seaborn colorblind[4], Python POST_COLOR
ZEBRA_OBS <- "#3a3a3a"
zebra_condition_colors <- c("pre-approach" = ZEBRA_PRE, "post-approach" = ZEBRA_POST,
                            pre = ZEBRA_PRE, post = ZEBRA_POST)
zebra_condition_shapes <- c("pre-approach" = 15, "post-approach" = 16,
                            pre = 15, post = 16)

# The Type-1 pdf() device (Rscript's default device, and the pdf(NULL)
# device some kernels record plots on) has no "Arial" entry and fails on
# text in that family; give it Helvetica metrics there. The figures
# themselves are drawn by cairo_pdf and ragg, which use the installed Arial.
if (!"Arial" %in% names(grDevices::pdfFonts()))
  grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)

zebra_theme <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.3),
          axis.ticks = element_line(linewidth = 0.3),
          axis.text = element_text(colour = "black"),
          plot.title = element_text(hjust = 0.5, size = base_size))
}

# Locust-style forest of ELPD differences (best model at zero, on top),
# with +/- one zebra-level SE. Every model has the neighbor direction in the
# mean, so one colour and no key (twin of Python's plot_loo_comparison).
zebra_loo_plot <- function(loo_table) {
  df <- loo_table[order(loo_table$delta_elpd, decreasing = TRUE), ]
  df$y <- rev(seq_len(nrow(df)))
  ggplot(df, aes(delta_elpd, y)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
    geom_errorbar(aes(xmin = delta_elpd - se_delta_track,
                      xmax = delta_elpd + se_delta_track),
                  orientation = "y", width = 0.25, linewidth = 0.4, colour = ZEBRA_OBS) +
    geom_point(size = 1.8, colour = ZEBRA_OBS) +
    scale_y_continuous(breaks = df$y, labels = df$label,
                       limits = c(0.5, nrow(df) + 0.5)) +
    labs(x = "ELPD difference", y = NULL) +
    zebra_theme()
}

# Shades of a colour from light to dark (Python's _shades): n levels.
zebra_shades <- function(color, n) {
  if (n == 1L) return(color)
  f <- seq(0.45, 1.25, length.out = n)
  rgb <- grDevices::col2rgb(color)[, 1] / 255
  vapply(f, function(k) {
    v <- if (k <= 1) 1 - k * (1 - rgb) else rgb * (2 - k)
    grDevices::rgb(v[1], v[2], v[3])
  }, "")
}

# Alignment and speed together (twin of Python's plot_speed_alignment): rows
# are before and after the approach; left, mean resultant length against
# neighbor alignment at fixed speeds; right, against speed (log axis) at
# fixed alignments. Darker shades are faster or more aligned; bands are 90%
# HDIs.
zebra_speed_alignment_plot <- function(resp) {
  panel <- function(cond, which) {
    df <- resp[resp$condition == cond & resp$panel == which, ]
    lev <- sort(unique(df$level))
    df$lev <- factor(df$level, levels = rev(lev),
                     labels = if (which == "by_speed") paste(rev(lev), "m/s") else rev(lev))
    cols <- setNames(rev(zebra_shades(zebra_condition_colors[[cond]], length(lev))),
                     levels(df$lev))
    p <- ggplot(df, aes(x, mean, colour = lev, fill = lev)) +
      geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.25, colour = NA) +
      geom_line(linewidth = 0.6) +
      scale_colour_manual(values = cols, name = if (which == "by_speed") "Speed" else "Alignment") +
      scale_fill_manual(values = cols, name = if (which == "by_speed") "Speed" else "Alignment") +
      scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1.0")) +
      labs(y = "Heading concentration\n(resultant length)") +
      zebra_theme() + theme(legend.key.size = grid::unit(0.3, "cm"))
    if (which == "by_speed") {
      p + scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                             labels = c("0", "0.5", "1.0")) +
        labs(x = "Neighbor alignment",
             title = if (cond == "pre-approach") "Pre-approach" else "Post-approach") +
        theme(plot.title = element_text(hjust = 0, face = "bold",
                                        colour = zebra_condition_colors[[cond]]))
    } else {
      p + scale_x_log10(limits = c(0.02, 10), breaks = c(0.03, 0.1, 0.3, 1, 3, 10),
                        labels = c("0.03", "0.1", "0.3", "1", "3", "10")) +
        labs(x = "Speed (m/s)")
    }
  }
  patchwork::wrap_plots(panel("pre-approach", "by_speed"), panel("pre-approach", "by_alignment"),
                        panel("post-approach", "by_speed"), panel("post-approach", "by_alignment"),
                        ncol = 2)
}

# Mean resultant length against group alignment, before and after the
# approach: posterior mean and 90% HDI band, with observed binned values
# (open markers sized by the number of steps).
zebra_alignment_plot <- function(response, bins) {
  ggplot(response, aes(alignment, mean, colour = condition, fill = condition)) +
    geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.25, colour = NA) +
    geom_line(linewidth = 0.8) +
    geom_point(data = bins, aes(alignment, R, size = n, shape = condition),
               fill = NA, stroke = 0.5, inherit.aes = FALSE,
               colour = zebra_condition_colors[bins$condition]) +
    scale_colour_manual(values = zebra_condition_colors,
                        breaks = c("pre-approach", "post-approach"), name = NULL) +
    scale_fill_manual(values = zebra_condition_colors,
                      breaks = c("pre-approach", "post-approach"), name = NULL) +
    scale_shape_manual(values = c("pre-approach" = 0, "post-approach" = 1),
                       guide = "none") +
    scale_size_area(max_size = 3, guide = "none") +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
    labs(x = "Neighbor alignment", y = "Mean resultant length A(κ)") +
    zebra_theme() +
    theme(legend.position = "top")
}

# Main summary (twin of Python's plot_group_summary), in the style of the
# published zebra figure: a. model selection; group level (b, c) and
# individual level (d, e) rows, each with the mean direction as compass
# bearings (rings: posterior densities, radius 1 + density / peak; rim
# markers: group posterior mean or each zebra's observed mean) and the
# alignment effect (mean resultant length against group alignment).
zebra_group_summary_plot <- function(summary, loo_table) {
  deg <- c(0, 45, 90, 135, 180, -135, -90, -45)
  polar <- function(rings, rim) {
    spokes <- data.frame(x = deg * pi / 180)
    circles <- expand.grid(theta = seq(-pi, pi, length.out = 200), r = c(1, 2))
    ggplot() +
      geom_path(data = circles, aes(theta, r, group = r), colour = "grey45",
                linewidth = 0.3) +
      geom_segment(data = spokes, aes(x = x, xend = x, y = 0, yend = 2),
                   colour = "grey45", linewidth = 0.3) +
      annotate("text", x = pi / 8, y = c(1, 2) + 0.12, label = c("0", "1.0"),
               size = 1.9, family = "Arial") +
      geom_path(data = rings, aes(theta, r, group = id, colour = condition),
                linewidth = ifelse(rings$level[1] == "group", 0.6, 0.25),
                alpha = ifelse(rings$level[1] == "group", 1, 0.6)) +
      geom_point(data = rim, aes(mu, 2.25, colour = condition, shape = condition),
                 size = ifelse(nrow(rim) > 2, 0.9, 1.8)) +
      scale_x_continuous(limits = c(-pi, pi), breaks = deg * pi / 180,
                         labels = paste0(deg %% 360, "°")) +
      scale_y_continuous(limits = c(0, 2.5), breaks = NULL) +
      coord_polar(start = pi, direction = 1, clip = "off") +
      scale_colour_manual(values = zebra_condition_colors, guide = "none") +
      scale_shape_manual(values = zebra_condition_shapes, guide = "none") +
      zebra_theme() +
      theme(axis.line = element_blank(), axis.title = element_blank(),
            axis.ticks = element_blank(), panel.grid = element_blank(),
            axis.text.x = element_text(size = 6))
  }
  lines_axes <- list(
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                       labels = c("0", "0.5", "1.0")),
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                       labels = c("0", "0.5", "1.0")),
    scale_colour_manual(values = zebra_condition_colors, guide = "none"),
    scale_fill_manual(values = zebra_condition_colors, guide = "none"),
    labs(x = "Group alignment", y = "Mean resultant length"),
    zebra_theme())
  rings <- summary$rings
  p_b <- polar(rings[rings$level == "group", ], summary$group_mu) +
    labs(title = "Mean direction", tag = "b.")
  p_d <- polar(rings[rings$level == "individual", ], summary$observed) +
    labs(tag = "d.")
  p_c <- ggplot(summary$band, aes(alignment, mean, colour = condition,
                                  fill = condition)) +
    geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.25, colour = NA) +
    geom_line(linewidth = 0.7) + lines_axes +
    labs(title = "Alignment effect", tag = "c.")
  p_e <- ggplot(summary$curves, aes(alignment, R, colour = condition,
                                    group = interaction(condition, Track))) +
    geom_line(linewidth = 0.3, alpha = 0.6) + lines_axes + labs(tag = "e.")

  res <- loo_table[order(loo_table$delta_elpd, decreasing = TRUE), ]
  res$y <- rev(seq_len(nrow(res)))
  p_a <- ggplot(res, aes(delta_elpd, y)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_errorbar(aes(xmin = delta_elpd - se_delta_track,
                      xmax = delta_elpd + se_delta_track),
                  orientation = "y", width = 0.25, linewidth = 0.4, colour = ZEBRA_OBS) +
    geom_point(size = 1.6, colour = ZEBRA_OBS) +
    scale_y_continuous(breaks = res$y, labels = res$label,
                       limits = c(0.5, nrow(res) + 0.5)) +
    labs(x = "ELPD difference", y = NULL, title = "Model selection", tag = "a.") +
    zebra_theme() + theme(plot.title = element_text(face = "bold", size = 8))

  heading <- function(label) ggplot() +
    annotate("text", x = 0, y = 0, label = label, fontface = "bold", size = 2.8,
             family = "Arial") + theme_void()
  key <- ggplot(data.frame(x = c(0, 1), y = 0, condition = c("pre", "post")),
                aes(x, y, colour = condition, shape = condition)) +
    geom_point(size = 1.6) +
    annotate("text", x = c(0.12, 1.12), y = 0, label = c("Pre", "Post"),
             hjust = 0, size = 2.5, family = "Arial") +
    scale_x_continuous(limits = c(-0.6, 1.8)) +
    scale_colour_manual(values = zebra_condition_colors, guide = "none") +
    scale_shape_manual(values = zebra_condition_shapes, guide = "none") +
    theme_void()
  patchwork::wrap_plots(
    patchwork::wrap_plots(patchwork::plot_spacer(), p_a, widths = c(0.25, 1)),
    heading("Group level"), patchwork::wrap_plots(p_b, p_c),
    heading("Individual level"), patchwork::wrap_plots(p_d, p_e),
    patchwork::wrap_plots(patchwork::plot_spacer(), key, patchwork::plot_spacer(),
                          widths = c(1, 0.9, 1)),
    ncol = 1, heights = c(0.7, 0.12, 1, 0.12, 1, 0.12)) &
    theme(plot.tag = element_text(face = "bold", size = 10, family = "Arial"))
}

# Posterior predictive check (twin of Python's plot_ppc): mean resultant
# length of the heading from the group direction; open markers are the data
# (bootstrap mean, 90% interval), filled markers the posterior predictive
# (mean, 90% HDI). a. by group-alignment bin; b. per zebra, ordered by its
# observed pre-approach value.
zebra_ppc_plot <- function(ppc) {
  long <- function(df, xvar, dx) rbind(
    data.frame(df[c("condition")], x = df[[xvar]] - dx, source = "Data",
               mean = df$boot_mean, low = df$boot_low, high = df$boot_high),
    data.frame(df[c("condition")], x = df[[xvar]] + dx,
               source = "Posterior predictive",
               mean = df$ppc_mean, low = df$ppc_low, high = df$ppc_high))
  shapes <- c("pre-approach.Data" = 22, "post-approach.Data" = 21,
              "pre-approach.Posterior predictive" = 15,
              "post-approach.Posterior predictive" = 16)
  layer <- function(df) list(
    geom_linerange(data = df, aes(x, ymin = low, ymax = high, colour = condition),
                   linewidth = 0.35),
    geom_point(data = df, aes(x, mean, colour = condition,
                              shape = interaction(condition, source)),
               fill = "white", size = 1.2, stroke = 0.5),
    scale_colour_manual(values = zebra_condition_colors, guide = "none"),
    scale_shape_manual(values = shapes, guide = "none"),
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                       labels = c("0", "0.5", "1.0")),
    zebra_theme(),
    theme(plot.title = element_text(face = "bold", size = 8)))
  pop <- long(ppc$population, "alignment", 0.008)
  # The upper limit leaves room for the top bin (alignment near 1) after
  # the data/prediction nudge of 0.008.
  p_a <- ggplot() + layer(pop) +
    scale_x_continuous(limits = c(0, 1.02), breaks = c(0, 0.5, 1),
                       labels = c("0", "0.5", "1.0")) +
    labs(x = "Group alignment", y = "Mean resultant length",
         title = "Population", tag = "a.")
  ind <- ppc$individual
  pre <- ind[ind$condition == "pre-approach", ]
  ord <- pre$Track[order(pre$observed)]
  ord <- c(ord, setdiff(unique(ind$Track), ord))
  ind$pos <- match(ind$Track, ord) + ifelse(ind$condition == "pre-approach", -0.2, 0.2)
  p_b <- ggplot() + layer(long(ind, "pos", 0.09)) +
    # Every tenth zebra labelled: one label per zebra overlaps at this size.
    scale_x_continuous(breaks = unique(c(1, seq(10, length(ord), by = 10)))) +
    labs(x = "Zebra (ordered by pre-approach alignment)",
         y = "Mean resultant length", title = "Individuals", tag = "b.")
  patchwork::wrap_plots(p_a, p_b, ncol = 1) &
    theme(plot.tag = element_text(face = "bold", size = 10, family = "Arial"))
}

# Horizontal waterfall of zebra_approach_decomposition (twin of Python's
# draw_decomposition): the pre-approach level (orange point, 90% HDI), the
# contributions of the approach itself (Direct) and of the three mediators
# (blue bars, posterior mean; black lines, 90% HDI), and the post-approach
# level (purple point). Total, direct and indirect are written top right.
ZEBRA_NEGATIVE <- "#D55E00"   # seaborn colorblind[3], Python NEGATIVE_COLOR
ZEBRA_MEDIATOR_ALPHA <- 0.6   # Python MEDIATOR_ALPHA
# The approach-effect waterfall (twin of Python's draw_decomposition, panel f
# of the publication figure): the pre-approach level (orange point); the
# direct effect and the joint effect of the mediators as bars, each
# mediator's share as a lighter bar under them; the post-approach level
# (purple point); and the total effect, a bar from the pre- to the
# post-approach level under a rule. Bars carry their 90% HDI at the bar's
# end and are blue when they raise the density, red when they lower it;
# each row's label has the colour of its bar or point.
zebra_decomposition_plot <- function(dec) {
  c <- dec$contrib
  rownames(c) <- c$factor
  R <- dec$R
  rownames(R) <- R$state
  mediators <- setdiff(c$factor, c("Total", "Indirect", "Direct"))
  shown <- ifelse(mediators == "Speed", "Speed (focal & neighbors)", mediators)
  rows <- c("Pre-approach", "Direct effect", "Mediators", shown, "Post-approach", "Total effect")
  y <- stats::setNames(rev(seq_along(rows)), rows)
  lighten <- function(col) {
    v <- grDevices::col2rgb(col) / 255
    grDevices::rgb(t(1 - ZEBRA_MEDIATOR_ALPHA * (1 - v)))
  }
  bar <- function(row, key, left, light = FALSE) {
    m <- c[key, "mean"]
    col <- if (m >= 0) ZEBRA_ESTIMATE else ZEBRA_NEGATIVE
    if (light) col <- lighten(col)
    h <- if (light) 0.22 else 0.275
    data.frame(row = row, y = y[[row]], xmin = min(left, left + m), xmax = max(left, left + m),
               end = left + m, lo = left + c[key, "lo"], hi = left + c[key, "hi"],
               half = h, colour = col)
  }
  pre <- R["pre", "mean"]
  bars <- bar("Direct effect", "Direct", pre)
  level <- bars$end
  bars <- rbind(bars, bar("Mediators", "Indirect", level))
  for (k in seq_along(mediators)) {
    b <- bar(shown[k], mediators[k], level, light = TRUE)
    bars <- rbind(bars, b)
    level <- b$end
  }
  bars <- rbind(bars, bar("Total effect", "Total", pre))
  ends <- data.frame(row = c("Pre-approach", "Post-approach"), state = c("pre", "post"),
                     y = y[c("Pre-approach", "Post-approach")],
                     x = R[c("pre", "post"), "mean"],
                     lo = R[c("pre", "post"), "lo"], hi = R[c("pre", "post"), "hi"])
  ends$colour <- zebra_condition_colors[ends$state]
  # Grey connectors from each step's end down to the next row.
  top <- function(r) y[[r]] + bars$half[bars$row == r]
  bottom <- function(r) y[[r]] - bars$half[bars$row == r]
  end_of <- function(r) bars$end[bars$row == r]
  direct_end <- end_of("Direct effect")
  med_rows <- c("Mediators", shown)
  links <- data.frame(
    x = c(pre, direct_end, direct_end, vapply(head(shown, -1), end_of, 0), level),
    y = c(y[["Pre-approach"]], bottom("Direct effect"), bottom("Mediators"),
          vapply(head(shown, -1), bottom, 0), bottom(tail(shown, 1))),
    yend = c(top("Direct effect"), top("Mediators"), top(shown[1]),
             vapply(shown[-1], top, 0), y[["Post-approach"]]))
  labels <- data.frame(row = rows, y = unname(y),
    colour = vapply(rows, function(r) {
      if (r %in% ends$row) ends$colour[ends$row == r] else bars$colour[bars$row == r]
    }, character(1)))
  fmt <- function(k) gsub("-", "\u2212", sprintf("%+.2f [%.2f, %.2f]",
                                                c[k, "mean"], c[k, "lo"], c[k, "hi"]))
  xlab <- if (identical(dec$stat, "mrl")) "Heading concentration (resultant length)" else
    # Plotmath superscript with the minus as text, so every glyph is Arial
    # (Arial has no superscript minus, U+207B).
    expression(paste("Predictive density (rad", ""^"\u22121", ")"))
  ggplot() +
    geom_segment(data = links, aes(x = x, xend = x, y = y, yend = yend),
                 colour = "grey65", linewidth = 0.3) +
    geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = y - half, ymax = y + half,
                               fill = I(colour))) +
    geom_errorbar(orientation = "y", data = bars, aes(xmin = lo, xmax = hi, y = y), width = 0,
                  linewidth = 0.4, colour = "black") +
    geom_errorbar(orientation = "y", data = ends, aes(xmin = lo, xmax = hi, y = y, colour = I(colour)),
                  width = 0, linewidth = 0.4) +
    geom_point(data = ends, aes(x, y, colour = I(colour)), size = 1.6) +
    annotate("segment", x = -Inf, xend = Inf, y = 1.5, yend = 1.5, colour = "grey25",
             linewidth = 0.3) +
    geom_text(data = labels, aes(x = -Inf, y = y, label = paste0(row, "  "), colour = I(colour)),
              hjust = 1, size = 7 / .pt, family = "Arial") +
    scale_y_continuous(limits = c(0.5, length(rows) + 0.5), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = xlab, y = NULL, title = "Approach effect contribution",
         caption = paste0("Total effect ", fmt("Total"), ", direct ", fmt("Direct"),
                          ", mediators ", fmt("Indirect"))) +
    zebra_theme() +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_blank(), plot.margin = margin(5.5, 5.5, 5.5, 95),
          plot.title = element_text(face = "bold", hjust = 0, size = 8),
          plot.caption = element_text(hjust = 1, size = 6, colour = "grey30"))
}

# Speed, neighbor distance, neighbor alignment and heading alignment over one
# flight (twin of Python's plot_time_series, panel d of the publication
# figure), from zebra_flight_time_series: thin lines are single zebras and
# thick lines the median (speed, distance, neighbor alignment) or the pooled
# heading alignment, the mean cosine of headings measured from the neighbor
# direction. Time in minutes from the approach (dashed line); orange before
# and purple after, heading alignment in blue.
ZEBRA_ESTIMATE <- "#0173B2"   # seaborn colorblind[0], Python ESTIMATE_COLOR
zebra_time_series_plot <- function(ts) {
  sp <- ts$speeds; gr <- ts$group
  sp$minute <- sp$time_s / 60; gr$minute <- gr$time_s / 60
  period <- function(t) factor(ifelse(t < 0, "pre", "post"), levels = c("pre", "post"))
  sp$period <- period(sp$time_s); gr$period <- period(gr$time_s)
  sp$line <- interaction(sp$Track, sp$period, drop = TRUE)
  # Speed lines above the axis are cut at its top (the panel is unclipped
  # for the period labels).
  top_cap <- function(v, hi) ifelse(v > hi, hi, v)
  med <- function(col) {
    m <- tapply(sp[[col]], sp$time_s, function(v) {
      v <- v[!is.na(v)]; if (length(v)) stats::median(v) else NA_real_ })
    t <- as.numeric(names(m))
    data.frame(minute = t / 60, value = as.numeric(m), period = period(t))
  }
  ticks3 <- function(hi) {
    step <- max(c(0.5, 1, 2, 2.5, 5, 10, 20, 25, 50)[c(0.5, 1, 2, 2.5, 5, 10, 20, 25, 50) * 2 <= hi |
                                                       c(TRUE, rep(FALSE, 8))])
    c(0, step, 2 * step)
  }
  row <- function(col, ylab, ylim, breaks, labels = waiver(), thick = med(col)) {
    ggplot() +
      geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
      geom_line(data = sp, aes(minute, .data[[col]], group = line, colour = period),
                linewidth = 0.2, alpha = 0.35, na.rm = TRUE) +
      geom_line(data = thick, aes(minute, value, colour = period), linewidth = 0.7,
                na.rm = TRUE) +
      scale_colour_manual(values = zebra_condition_colors, guide = "none") +
      scale_y_continuous(breaks = breaks, labels = labels) +
      coord_cartesian(ylim = ylim, clip = if (col == "speed") "off" else "on") +
      labs(x = NULL, y = ylab) + zebra_theme() +
      theme(axis.text.x = element_blank())
  }
  m_s <- med("speed"); m_d <- med("distance")
  top_s <- max(stats::quantile(sp$speed, 0.995, na.rm = TRUE), 1.08 * max(m_s$value, na.rm = TRUE), 0.5)
  top_d <- max(stats::quantile(sp$distance, 0.995, na.rm = TRUE), 1.08 * max(m_d$value, na.rm = TRUE))
  sp$speed <- top_cap(sp$speed, top_s); m_s$value <- top_cap(m_s$value, top_s)
  p_s <- row("speed", "Speed\n(m/s)", c(0, top_s), ticks3(top_s), thick = m_s) +
    ggtitle(NULL, subtitle = " ") +
    annotate("text", x = c(-20, 5), y = Inf, vjust = -0.6, label = c("Pre-approach", "Post-approach"),
             colour = c(ZEBRA_PRE, ZEBRA_POST), fontface = "bold", size = 7 / .pt,
             family = "Arial")
  p_d <- row("distance", "Neighbor\ndistance (m)", c(0, top_d), ticks3(top_d), thick = m_d)
  g_a <- data.frame(minute = gr$minute, value = gr$alignment, period = gr$period)
  p_a <- row("alignment", "Neighbor\nalignment", c(0, 1.05), c(0, 0.5, 1),
             c("0", "0.5", "1.0"), thick = g_a)
  p_f <- ggplot() +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25, linetype = "22") +
    geom_line(data = sp, aes(minute, following, group = Track), colour = ZEBRA_ESTIMATE,
              linewidth = 0.16, alpha = 0.35, na.rm = TRUE) +
    geom_line(data = gr, aes(minute, following), colour = ZEBRA_ESTIMATE, linewidth = 0.55,
              na.rm = TRUE) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1.0")) +
    coord_cartesian(ylim = c(-0.5, 1.05)) +
    labs(x = "Time from approach (min)", y = "Heading\nalignment") + zebra_theme()
  (p_s / p_d / p_a / p_f) + plot_annotation(tag_levels = list(c("a.", "b.", "c.", "d."))) &
    theme(plot.tag = element_text(face = "bold", size = 10, family = "Arial"))
}
