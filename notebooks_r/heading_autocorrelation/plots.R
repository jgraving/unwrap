# Serial dependence: figure construction.
#
# Sourced by notebooks_r/heading_autocorrelation/heading_autocorrelation.ipynb
# (no standalone output). R twin of notebooks/heading_autocorrelation/plots.py:
#
# * hac_plot_autocorrelation(): residual autocorrelation (blue, posterior mean
#   and 90% interval), heading autocorrelation (open dark-grey circles, 90%
#   bootstrap interval over animals) and the 90% range of the permutation
#   null (dashed grey), one panel per study (supp_autocorrelation);
# * hac_plot_thinning(): the effects fitted to all steps (blue) and to every
#   second step (amber), concentration terms above and mean-direction terms
#   below, and the density-order ranking by leave-one-locust-out on all steps
#   and every third step (supp_thinning_robustness).
#
# Figures are set in Arial (AGENTS.md).

HAC_BLUE <- "#2f64ad"
HAC_AMBER <- "#f4a300"
HAC_DARK <- "#3a3a3a"
HAC_GREY <- "#9e9e9e"

# The Type-1 pdf() device has no "Arial" entry; give it Helvetica metrics
# there. The figures themselves are drawn by cairo_pdf and ragg.
if (!"Arial" %in% names(grDevices::pdfFonts()))
  grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)

hac_theme <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.3),
          axis.ticks = element_line(linewidth = 0.3),
          axis.ticks.length = unit(3 * 0.3528, "mm"),
          axis.text = element_text(colour = "black", size = base_size - 1),
          plot.title = element_text(hjust = 0.5, size = base_size),
          legend.text = element_text(size = base_size - 1),
          legend.title = element_blank(),
          legend.background = element_blank())
}

HAC_PANEL_TITLES <- c(
  locust_alignment = "Locust density–order\n(6 BL steps)",
  locust_decision = "Locust mixture\n(6 BL steps)",
  bat_homing = "Bats\n(20 m steps)",
  zebra_group_escape = "Zebra, + neighbor alignment\n(5 m steps)",
  beetle_light_pollution = "Beetles\n(successive trials)")
HAC_X_LABELS <- c("body lengths" = "Separation (body lengths)", m = "Separation (m)",
                  trials = "Trials apart")

# One panel per study. `results` is a named list (by study key) of
# list(residual = hac_residual_acf(), heading = hac_heading_acf()).
hac_plot_autocorrelation <- function(results, studies = names(HAC_PANEL_TITLES)) {
  keys <- c("Residual", "Heading, centred per animal",
            "Residual, permutation null (90%)")
  colours <- setNames(c(HAC_BLUE, HAC_DARK, HAC_GREY), keys)
  panels <- lapply(seq_along(studies), function(i) {
    key <- studies[i]
    r <- results[[key]]$residual
    h <- results[[key]]$heading
    r$what <- keys[1]
    h$what <- keys[2]
    null <- rbind(data.frame(separation = r$separation, y = r$null_lo, side = "lo"),
                  data.frame(separation = r$separation, y = r$null_hi, side = "hi"))
    null$what <- keys[3]
    p <- ggplot() +
      geom_hline(yintercept = 0, colour = HAC_GREY, linewidth = 0.3) +
      geom_line(data = null, aes(separation, y, group = side, colour = what),
                linetype = "dashed", linewidth = 0.4) +
      geom_ribbon(data = h, aes(separation, ymin = lo, ymax = hi), fill = HAC_GREY,
                  alpha = 0.3) +
      geom_line(data = h, aes(separation, mean, colour = what), linewidth = 0.5) +
      geom_point(data = h, aes(separation, mean, colour = what), shape = 21,
                 fill = "white", size = 1.2, stroke = 0.4) +
      geom_ribbon(data = r, aes(separation, ymin = lo, ymax = hi), fill = HAC_BLUE,
                  alpha = 0.3) +
      geom_line(data = r, aes(separation, mean, colour = what), linewidth = 0.6) +
      geom_point(data = r, aes(separation, mean, colour = what), size = 1.2) +
      scale_colour_manual(values = colours, breaks = keys) +
      scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
      labs(title = HAC_PANEL_TITLES[[key]],
           x = HAC_X_LABELS[[HAC_STUDIES[key, "unit"]]],
           y = if (i == 1L) "Autocorrelation" else NULL) +
      hac_theme()
    if (i > 1L) p <- p + theme(axis.text.y = element_blank())
    p
  })
  ylim <- range(unlist(lapply(results[studies], function(x)
    c(x$residual$lo, x$residual$hi, x$residual$null_lo, x$residual$null_hi,
      x$heading$lo, x$heading$hi))))
  panels <- lapply(panels, function(p) p + coord_cartesian(ylim = ylim))
  patchwork::wrap_plots(panels, nrow = 1L, guides = "collect") &
    theme(legend.position = "bottom")
}

HAC_THIN_PANELS <- data.frame(
  letter = c("a", "b", "c", "d"),
  study = c("locust_alignment", "locust_decision", "bat_homing", "zebra_group_escape"),
  title = c("Locust density–order", "Locust mixture", "Bats", "Zebras (5 m)"))
HAC_KAPPA_XLABEL <- c(locust_alignment = "Concentration (link scale)",
                      locust_decision = "Concentration (link scale)",
                      bat_homing = "Effect (link scale)",
                      zebra_group_escape = "Concentration (log link, per SD)")

# Interval and mean of each effect (rows, top to bottom in table order) per
# fit, dodged vertically.
hac_forest <- function(rows, fits, colours, xlab, title = NULL) {
  effects <- unique(rows$effect)
  n <- length(fits)
  rows <- rows[rows$fit %in% fits, ]
  rows$y <- match(rows$effect, effects) + (match(rows$fit, fits) - (n + 1) / 2) * 0.28
  rows$fit <- factor(rows$fit, levels = fits)
  ggplot(rows, aes(y = y, colour = fit)) +
    geom_vline(xintercept = 0, colour = HAC_GREY, linewidth = 0.3) +
    geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = 0.7, lineend = "butt") +
    geom_point(aes(x = mean), size = 1.3) +
    scale_colour_manual(values = setNames(colours, fits), drop = FALSE) +
    scale_y_reverse(breaks = seq_along(effects), labels = effects,
                    limits = c(length(effects) + 0.5, 0.5), expand = c(0, 0)) +
    labs(x = xlab, y = NULL, title = title) +
    hac_theme() +
    theme(axis.ticks.y = element_blank())
}

# The thinning figure. `effects` is hac_effect_table() for the four
# trajectory studies (rbind-ed); `loio` is a named list (fit label ->
# the leave-one-locust-out table of loio_comparison()$table).
hac_plot_thinning <- function(effects, loio = NULL,
                              fits = c("All steps", "Every 2nd step")) {
  colours <- c(HAC_BLUE, HAC_AMBER)
  cells <- lapply(seq_len(nrow(HAC_THIN_PANELS)), function(i) {
    key <- HAC_THIN_PANELS$study[i]
    rows <- effects[effects$study == key, ]
    kap <- rows[rows$kind == "kappa", ]
    mu <- rows[rows$kind == "mu", ]
    p_k <- hac_forest(kap, fits, colours, HAC_KAPPA_XLABEL[[key]],
                      HAC_THIN_PANELS$title[i]) +
      labs(tag = paste0(HAC_THIN_PANELS$letter[i], "."))
    p_m <- hac_forest(mu, fits, colours, "Mean direction (°)")
    patchwork::wrap_plots(p_k, p_m, ncol = 1L,
      heights = c(length(unique(kap$effect)) + 1.6, length(unique(mu$effect)) + 1.6))
  })
  tag_theme <- theme(plot.tag = element_text(face = "bold", size = 10, family = "Arial"))
  top <- patchwork::wrap_plots(cells, ncol = 2L) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "top") & tag_theme
  if (is.null(loio)) return(top)
  labels <- names(loio)
  order <- loio[[labels[1]]]$model
  t <- do.call(rbind, lapply(seq_along(labels), function(j) {
    x <- loio[[labels[j]]]
    x <- x[match(order, x$model), ]
    se <- x$se_delta_elpd
    se[is.na(se)] <- 0
    data.frame(model = order, delta = x$delta_elpd, se = se, fit = labels[j],
               y = seq_along(order) + (j - 1.5) * 0.3)
  }))
  t$fit <- factor(t$fit, levels = labels)
  p_e <- ggplot(t, aes(y = y, colour = fit)) +
    geom_vline(xintercept = 0, colour = HAC_GREY, linewidth = 0.3) +
    geom_segment(aes(x = delta - se, xend = delta + se, yend = y), linewidth = 0.7) +
    geom_point(aes(x = delta), size = 1.3) +
    scale_colour_manual(values = setNames(colours[seq_along(labels)], labels)) +
    scale_y_reverse(breaks = seq_along(order), labels = order,
                    limits = c(length(order) + 0.5, 0.5), expand = c(0, 0)) +
    labs(x = "Δ ELPD vs best, leave one animal out (± SE)", y = NULL,
         title = "Locust density–order model ranking", tag = "e.") +
    hac_theme() +
    theme(axis.ticks.y = element_blank(), legend.position = "inside",
          legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1))
  patchwork::wrap_plots(top, p_e + tag_theme, ncol = 1L, heights = c(2, 0.62))
}
