# Zebra escape: figure construction.
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb (no standalone output). R twin
# of the model figures of notebooks/zebra_group_escape/plots.py: the LOO comparison,
# the density against each predictor, the approach decomposition, the group / individual summary and the posterior
# predictive check. Figures are
# set in Arial (AGENTS.md); orange is before the approach, purple after.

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

# Forest of ELPD differences, with the best model at zero, on top,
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

# Posterior predictive density at the neighbor direction against speed, neighbor
# distance and neighbor alignment (zebra_study_density_response): posterior mean and
# 90% HDI before and after the approach. The dashed line is the uniform density.
zebra_density_response_plot <- function(response) {
  labels <- c(pre = "Before the approach", post = "After the approach")
  top <- max(response$high)
  panel <- function(name, xlab, scale, ylab = NULL) {
    ggplot(response[response$predictor == name, ],
           aes(value, mean, colour = condition, fill = condition)) +
      geom_hline(yintercept = 1 / (2 * pi), linetype = "dashed", linewidth = 0.3,
                 colour = "grey50") +
      geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.25, colour = NA) +
      geom_line(linewidth = 0.6) + scale +
      scale_y_continuous(limits = c(0, top), expand = expansion(mult = c(0, 0.03))) +
      scale_colour_manual(values = zebra_condition_colors, breaks = names(labels),
                          labels = labels, name = NULL) +
      scale_fill_manual(values = zebra_condition_colors, guide = "none") +
      labs(x = xlab, y = ylab) + zebra_theme()
  }
  patchwork::wrap_plots(
    panel("speed", "Speed (m/s)", scale_x_log10(breaks = c(0.03, 0.1, 0.3, 1, 3, 10),
                                                labels = c("0.03", "0.1", "0.3", "1", "3", "10")),
          density_label("Predictive density")),
    panel("distance", "Neighbor distance (m)", scale_x_log10(breaks = c(1, 3, 10, 30))),
    panel("alignment", "Neighbor alignment",
          scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1.0"))),
    nrow = 1, guides = "collect") & theme(legend.position = "bottom")
}

# Following and persistence (concentrations, log axis) before and after the approach.
# a. A typical individual: mean and 90% HDI of zebra_study_concentrations(). b, c. Every
# individual of zebra_study_individuals(), by flight, and the geometric mean of the flight in
# black.
zebra_following_plot <- function(concentrations, individuals) {
  breaks <- c(0.1, 1, 10, 100)
  log_axis <- function(limits) scale_y_log10(breaks = breaks, labels = c("0.1", "1", "10", "100"),
                                             limits = limits)
  periods <- c("before the approach" = "pre", "after the approach" = "post")
  typical <- concentrations[concentrations$quantity %in% names(periods), ]
  typical$period <- unname(periods[typical$quantity])
  typical$x <- match(typical$concentration, c("Following", "Persistence")) +
    ifelse(typical$period == "pre", -0.12, 0.12)
  limits <- range(individuals$nbr, individuals$own)
  a <- ggplot(typical, aes(x, mean, colour = period)) +
    geom_linerange(aes(ymin = low, ymax = high), linewidth = 0.5) +
    geom_point(aes(shape = period), size = 1.8) + log_axis(limits) +
    scale_x_continuous(breaks = 1:2, labels = c("Following", "Persistence"), limits = c(0.6, 2.4)) +
    scale_colour_manual(values = zebra_condition_colors, breaks = c("pre", "post"),
                        labels = c("Before the approach", "After the approach"), name = NULL) +
    scale_shape_manual(values = zebra_condition_shapes, breaks = c("pre", "post"),
                       labels = c("Before the approach", "After the approach"), name = NULL) +
    labs(x = NULL, y = "Concentration", title = "Typical individual", tag = "a") + zebra_theme()
  flights <- sort(unique(individuals$Observation))
  individuals$flight <- match(individuals$Observation, flights)
  individuals$x <- individuals$flight + ifelse(individuals$Approach == 1, 0.18, -0.18)
  individuals$period <- ifelse(individuals$Approach == 1, "post", "pre")
  panel <- function(part, title, tag) {
    individuals$value <- individuals[[part]]
    means <- aggregate(value ~ flight + x, individuals, function(v) exp(mean(log(v))))
    ggplot(individuals, aes(x, value)) +
      geom_line(aes(group = Track), colour = "grey75", linewidth = 0.25) +
      geom_point(aes(colour = period, shape = period), size = 0.9, alpha = 0.7) +
      geom_segment(data = means, aes(x = x - 0.14, xend = x + 0.14, yend = value), linewidth = 0.7) +
      log_axis(limits) +
      scale_x_continuous(breaks = seq_along(flights), labels = sub("observation", "", flights)) +
      scale_colour_manual(values = zebra_condition_colors, guide = "none") +
      scale_shape_manual(values = zebra_condition_shapes, guide = "none") +
      labs(x = "Flight", y = NULL, title = title, tag = tag) + zebra_theme()
  }
  patchwork::wrap_plots(a, panel("nbr", "Following", "b"), panel("own", "Persistence", "c"),
                        widths = c(1, 1.6, 1.6), guides = "collect") &
    theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 10, family = "Arial"))
}

# Labels for the means of bins, with `digits` decimals, or as many more as a value needs
# to differ from the others and from 1 (0.98, 0.99, 0.996).
distinct_labels <- function(values, digits = 2L) vapply(unname(values), function(value) {
  n <- digits
  repeat {
    label <- sprintf("%.*f", n, value)
    others <- sprintf("%.*f", n, values)
    if (n >= 8L || (sum(others == label) == 1L && !(value < 1 && as.numeric(label) == 1)))
      return(label)
    n <- n + 1L
  }
}, character(1))

# Posterior predictive check of zebra_study_ppc(): open markers are the data, and
# filled markers the mean and 90% HDI of the simulations. a. Zebras drawn from the
# population, by bin of neighbor alignment. b. Each zebra, ordered by its observed value before the approach.
zebra_ppc_plot <- function(ppc) {
  panel <- function(table, x) {
    before <- table$condition == "pre-approach"
    table$x <- x + ifelse(before, -0.2, 0.2)
    ggplot(table, aes(colour = condition)) +
      geom_linerange(aes(x + 0.08, ymin = low, ymax = high), linewidth = 0.35,
        show.legend = FALSE) +
      geom_point(aes(x + 0.08, mean, shape = condition, alpha = "Model"), size = 1.1) +
      geom_point(aes(x - 0.08, observed, alpha = "Data"), shape = ifelse(before, 22, 21),
        fill = "white", size = 1.1, stroke = 0.4) +
      scale_colour_manual(values = zebra_condition_colors, name = NULL,
        breaks = c("pre-approach", "post-approach"), labels = c("Pre", "Post"),
        guide = guide_legend(order = 1, override.aes = list(size = 1.6,
          shape = unname(zebra_condition_shapes[c("pre-approach", "post-approach")])))) +
      scale_shape_manual(values = zebra_condition_shapes, guide = "none") +
      scale_y_log10(breaks = c(5, 10, 20, 50, 100), labels = function(x) paste0(x, "\u00b0")) +
      coord_cartesian(ylim = c(3, 180), expand = TRUE) +
      zebra_theme() + data_model_key()
  }
  bins <- ppc$population
  centers <- tapply(bins$alignment, bins$bin, mean)
  individuals <- ppc$individual
  before <- individuals[individuals$condition == "pre-approach", ]
  tracks <- unique(c(before$Track[order(before$observed)], individuals$Track))
  patchwork::wrap_plots(
    panel(bins, bins$bin) +
      scale_x_continuous(breaks = seq_along(centers), labels = distinct_labels(centers)) +
      labs(x = "Neighbor alignment", y = "Circular SD", title = "Population level",
        tag = "a"),
    panel(individuals, match(individuals$Track, tracks)) +
      scale_x_continuous(breaks = NULL) +
      labs(x = "Individuals, sorted by their value before the approach",
        y = "Circular SD", title = "Individual level", tag = "b"),
    ncol = 1, guides = "collect") & theme(legend.position = "bottom",
    plot.tag = element_text(face = "bold", size = 10, family = "Arial"))
}

# Horizontal waterfall of zebra_study_decomposition (twin of Python's
# draw_decomposition): the pre-approach level (orange point, 90% HDI), the
# contributions of the approach itself (Direct) and of the three mediators
# (blue bars, posterior mean; black lines, 90% HDI), and the post-approach
# level (purple point). Total, direct and indirect are written top right.
ZEBRA_NEGATIVE <- "#D55E00"   # seaborn colorblind[3], Python NEGATIVE_COLOR
ZEBRA_MEDIATOR_ALPHA <- 0.6   # Python MEDIATOR_ALPHA
# The approach-effect waterfall (twin of Python's draw_decomposition, panel f
# of the publication figure): the pre-approach level (orange point); the
# direct effect and the joint effect of the mediators as bars, each
# mediator's share as a lighter bar above them; the post-approach level
# (purple point); and the total effect, a bar from the pre- to the
# post-approach level above a rule. Bars carry their 90% HDI at the bar's
# end and are blue when they raise the density, red when they lower it;
# each row's label has the colour of its bar or point.
zebra_decomposition_plot <- function(dec) {
  c <- dec$contrib
  rownames(c) <- c$factor
  R <- dec$R
  rownames(R) <- R$state
  # From bottom to top in the order of the model comparison: the zebra's own features, then
  # its neighbors'. Speed is that of both.
  mediators <- intersect(c("Previous heading", "Speed", "Neighbor alignment", "Neighbor distance"), c$factor)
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
    density_label("Predictive density")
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
    scale_y_reverse(limits = c(length(rows) + 0.5, 0.5), expand = c(0, 0)) +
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
