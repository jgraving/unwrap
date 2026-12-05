# Zebra escape: figure construction.
#
# Sourced by notebooks_r/zebra_escape.ipynb (no standalone output). R twin
# of the model figures of notebooks/zebra_plots.py: the LOO comparison,
# the alignment response and the group / individual summary. Figures are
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
# with +/- one zebra-level SE; purple circles = models with the group,
# orange squares = approach only.
zebra_loo_plot <- function(loo_table) {
  df <- loo_table
  df$y <- rev(seq_len(nrow(df)))
  df$set <- ifelse(df$group, "With group", "Approach only")
  ggplot(df, aes(delta_elpd, y, colour = set, shape = set)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
    geom_errorbar(aes(xmin = delta_elpd - se_delta_track,
                      xmax = delta_elpd + se_delta_track),
                  orientation = "y", width = 0.25, linewidth = 0.4) +
    geom_point(size = 1.8) +
    scale_colour_manual(values = c("With group" = ZEBRA_POST,
                                   "Approach only" = ZEBRA_PRE), name = NULL) +
    scale_shape_manual(values = c("With group" = 16, "Approach only" = 15),
                       name = NULL) +
    scale_y_continuous(breaks = df$y, labels = df$model,
                       limits = c(0.5, nrow(df) + 0.5)) +
    labs(x = "ELPD difference", y = NULL) +
    zebra_theme() +
    theme(legend.position = "top", legend.justification = "left",
          legend.margin = margin(0, 0, 0, 0))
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
    labs(x = "Group alignment", y = "Mean resultant length A(κ)") +
    zebra_theme() +
    theme(legend.position = "top")
}

# Two-by-two summary of the interaction model (twin of Python's
# plot_group_summary): headings relative to the group direction (0 at the
# top, clockwise) as ring plots, and alignment A(kappa) at average group
# alignment, at the group (population) and individual (zebra) level.
zebra_group_summary_plot <- function(summary) {
  radii <- c(pre = 1.75, post = 2.25)
  arc <- function(df, lw) {
    do.call(rbind, lapply(seq_len(nrow(df)), function(i) {
      t <- seq(df$mu_low[i], df$mu_high[i], length.out = 40)
      data.frame(id = paste(df$condition[i], i), condition = df$condition[i],
                 theta = t, r = radii[[df$condition[i]]])
    }))
  }
  polar_base <- function() {
    rings <- expand.grid(theta = seq(-pi, pi, length.out = 200), r = c(1, 2))
    list(
      geom_path(data = rings, aes(theta, r, group = r), colour = "grey45",
                linewidth = 0.25, inherit.aes = FALSE),
      annotate("segment", x = c(0, pi / 2, pi, -pi / 2), xend = c(0, pi / 2, pi, -pi / 2),
               y = 0, yend = 2.5, colour = "grey45", linewidth = 0.25),
      scale_x_continuous(limits = c(-pi, pi), breaks = c(0, pi / 2, pi, -pi / 2),
                         labels = c("0°", "90°", "180°", "−90°")),
      scale_y_continuous(limits = c(0, 2.6), breaks = NULL),
      coord_polar(start = pi, direction = 1),
      scale_colour_manual(values = zebra_condition_colors, guide = "none"),
      scale_shape_manual(values = zebra_condition_shapes, guide = "none"),
      zebra_theme(),
      theme(axis.line = element_blank(), axis.title = element_blank(),
            axis.ticks = element_blank(), panel.grid = element_blank(),
            plot.caption = element_text(hjust = 0.5, colour = "grey35"))
    )
  }
  g <- summary$group
  ind <- summary$individual
  g$r <- radii[g$condition]
  ind$r <- radii[ind$condition]
  p_mu_group <- ggplot() +
    polar_base() +
    geom_path(data = summary$density, aes(theta, r, colour = condition),
              linewidth = 0.6) +
    geom_path(data = arc(g), aes(theta, r, group = id, colour = condition),
              linewidth = 0.7) +
    geom_point(data = g, aes(mu, r, colour = condition, shape = condition),
               size = 1.8) +
    labs(title = "Group level:\nheading", caption = "0° = group direction")
  # Observed circular means as hollow grey markers under each estimate.
  obs <- ind[is.finite(ind$observed_mu), ]
  p_mu_ind <- ggplot() +
    polar_base() +
    geom_path(data = arc(ind), aes(theta, r, group = id, colour = condition),
              linewidth = 0.3) +
    geom_point(data = obs, aes(observed_mu, r),
               shape = ifelse(obs$condition == "pre", 0, 1),
               colour = ZEBRA_OBS, size = 0.9, stroke = 0.3) +
    geom_point(data = ind, aes(mu, r, colour = condition, shape = condition),
               size = 0.9) +
    labs(title = "Individual level:\nheading", caption = "0\u00b0 = group direction")

  x_of <- c(pre = 0, post = 1)
  r_axes <- list(
    scale_x_continuous(limits = c(-0.5, 1.5), breaks = c(0, 1),
                       labels = c("Pre", "Post")),
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)),
    scale_colour_manual(values = zebra_condition_colors, guide = "none"),
    scale_shape_manual(values = zebra_condition_shapes, guide = "none"),
    labs(x = NULL, y = "Mean resultant length A(κ)"),
    zebra_theme())
  g$x <- x_of[g$condition]
  p_R_group <- ggplot(g, aes(x, R, colour = condition, shape = condition)) +
    geom_linerange(aes(ymin = R_low, ymax = R_high), linewidth = 0.6) +
    geom_point(size = 2) + r_axes + labs(title = "Group level:\nalignment")
  set.seed(123)
  jitter <- setNames(rnorm(length(unique(ind$Track)), 0, 0.15), unique(ind$Track))
  ind$x <- x_of[ind$condition] + jitter[ind$Track]
  p_R_ind <- ggplot(ind, aes(x, R)) +
    geom_line(aes(group = Track), colour = "black", linewidth = 0.3) +
    geom_linerange(aes(ymin = R_low, ymax = R_high, colour = condition),
                   linewidth = 0.3) +
    geom_point(aes(colour = condition, shape = condition), size = 1) +
    r_axes + labs(title = "Individual level:\nalignment")
  patchwork::wrap_plots(p_mu_group, p_R_group, p_mu_ind, p_R_ind, ncol = 2) +
    patchwork::plot_annotation(
      caption = "Orange squares: before the approach. Purple circles: after. Hollow grey: observed.",
      theme = theme(plot.caption = element_text(family = "Arial", size = 6,
                                                hjust = 0.5)))
}
