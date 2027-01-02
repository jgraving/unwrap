# Correlated steps: figure construction.
#
# Sourced by notebooks_r/correlated_steps/correlated_steps.ipynb
# (no standalone output). R twin of notebooks/correlated_steps/plots.py:
#
# * hac_plot_autocorrelation(): residual autocorrelation (blue, posterior mean
#   and 90% interval), heading autocorrelation (open dark-grey circles, 90%
#   bootstrap interval over animals) and the 90% range of the permutation
#   null (dashed grey), one panel per study (supp_autocorrelation);
# * hac_plot_thinning(): the effects fitted to all steps (blue) and to every
#   second step (amber), concentration terms above and mean-direction terms
#   below, and the density-order ranking by leave-one-locust-out on all steps
#   and every third step (supp_thinning_robustness);
# * hac_plot_metric_comparison(): within-animal concentration, heading correlation,
#   centred heading autocorrelation and turning-angle correlation against their
#   within-animal permutation nulls, by treatment;
# * hac_plot_step_length_choice(): the turning-angle correlation against
#   step length with its two permutation nulls (supp_step_length_choice).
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
  locust_marching = "Locust density–order\n(9 BL steps)",
  locust_decision = "Locust mixture\n(9 BL steps)",
  bat_homing = "Bats\n(20 m steps)",
  zebra_group_escape = "Zebras\n(5 m steps)",
  beetle_light_pollution = "Beetles\n(successive trials)")
HAC_X_LABELS <- c("body lengths" = "Separation (body lengths)", m = "Separation (m)",
                  trials = "Trials apart")

# One panel per study. `results` is a named list (by study key) of
# list(residual = hac_residual_acf(), heading = hac_heading_acf()).
hac_plot_autocorrelation <- function(results, studies = names(HAC_PANEL_TITLES)) {
  keys <- c("Residual", "Heading, centered per individual",
            "Random (90%)")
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
  study = c("locust_marching", "locust_decision", "bat_homing", "zebra_group_escape"),
  title = c("Locust density–order", "Locust mixture", "Bats", "Zebras (5 m)"))
HAC_KAPPA_XLABEL <- c(locust_marching = "κ and κ_μ (link scale)",
                      locust_decision = "Concentration (link scale)",
                      bat_homing = "Effect (link scale)",
                      zebra_group_escape = "Concentration (log link, per SD)")

# Axis text in which "κ_μ", "κ_neighbor", "κ_previous" and "κ_group" are set with a
# subscript. The parts are quoted strings, so plotmath draws them in the figure's font
# (bare kappa and mu would come from the Symbol font).
hac_subscript <- function(labels) {
  as.expression(lapply(as.character(labels), function(label) {
    at <- regexpr("κ_(μ|neighbor|previous|group)", label)
    if (at < 0L) return(label)
    end <- at + attr(at, "match.length")
    bquote(.(substr(label, 1L, at - 1L)) * "κ"[.(substr(label, at + 2L, end - 1L))] *
             .(substring(label, end)))
  }))
}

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
    scale_y_reverse(breaks = seq_along(effects), labels = hac_subscript(effects),
                    limits = c(length(effects) + 0.5, 0.5), expand = c(0, 0)) +
    labs(x = hac_subscript(xlab)[[1]], y = NULL, title = title) +
    hac_theme() +
    theme(axis.ticks.y = element_blank())
}

# The thinning figure. `effects` is hac_effect_table() for the four
# trajectory studies (rbind-ed); `loio` is a named list (fit label ->
# the leave-one-individual-out table of direction_agreement_comparison()$table).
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
    if (!nrow(mu)) return(p_k)  # no effects on a mean direction
    p_m <- hac_forest(mu, fits, colours, "Mean direction (°)")
    patchwork::wrap_plots(p_k, p_m, ncol = 1L,
      heights = c(length(unique(kap$effect)) + 1.6, length(unique(mu$effect)) + 1.6))
  })
  tag_theme <- theme(plot.tag = element_text(face = "bold", size = 10, family = "Arial"))
  top <- patchwork::wrap_plots(cells, ncol = 2L) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "top") & tag_theme
  if (is.null(loio)) return(top)
  p_e <- hac_plot_group_loo(loio) + labs(title = "Locust density–order model ranking", tag = "e.")
  patchwork::wrap_plots(top, p_e + tag_theme, ncol = 1L, heights = c(2, 0.62))
}

# The ELPD difference of each density-order model from the best one (± SE), one
# color per fit of `loio` (as in hac_plot_thinning()).
hac_plot_group_loo <- function(loio) {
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
  ggplot(t, aes(y = y, colour = fit)) +
    geom_vline(xintercept = 0, colour = HAC_GREY, linewidth = 0.3) +
    geom_segment(aes(x = delta - se, xend = delta + se, yend = y), linewidth = 0.7) +
    geom_point(aes(x = delta), size = 1.3) +
    scale_colour_manual(values = setNames(c(HAC_BLUE, HAC_AMBER)[seq_along(labels)], labels)) +
    scale_y_reverse(breaks = seq_along(order), labels = unname(HAC_MODEL_LABELS[order]),
                    limits = c(length(order) + 0.5, 0.5), expand = c(0, 0)) +
    labs(x = "Δ ELPD vs best, leave-one-individual-out (± SE)", y = NULL) +
    hac_theme() +
    theme(axis.ticks.y = element_blank(), legend.position = "inside",
          legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1))
}

# ELPD differences between two models with their standard errors across steps
# (grey) and across animals (blue), one row per row of hac_se_table().
hac_plot_standard_errors <- function(se) {
  labels <- ifelse(se$subset == "Total", se$data, paste0(se$data, ": ", se$subset))
  kinds <- c("SE across steps", "SE across animals")
  y <- seq_len(nrow(se))
  t <- rbind(data.frame(delta = se$delta_elpd, se = se$se_step, y = y - 0.15, what = kinds[1]),
             data.frame(delta = se$delta_elpd, se = se$se_animal, y = y + 0.15, what = kinds[2]))
  t$what <- factor(t$what, levels = kinds)
  ggplot(t, aes(y = y, colour = what)) +
    geom_vline(xintercept = 0, colour = HAC_GREY, linewidth = 0.3) +
    geom_segment(aes(x = delta - se, xend = delta + se, yend = y), linewidth = 0.7) +
    geom_point(aes(x = delta), size = 1.3) +
    scale_colour_manual(values = setNames(c(HAC_GREY, HAC_BLUE), kinds)) +
    scale_y_reverse(breaks = seq_along(labels), labels = labels,
                    limits = c(length(labels) + 0.5, 0.5), expand = c(0, 0)) +
    labs(x = "ELPD difference (± SE)", y = NULL) +
    hac_theme() +
    theme(axis.ticks.y = element_blank(), legend.position = "inside",
          legend.position.inside = c(0.98, 0.02), legend.justification = c(1, 0))
}

# ----------------------------------------------------------------------
# The two permutation nulls as grey bands: turns
# shuffled (darker, dashed), the reference for the step length, and headings
# shuffled (lighter, dotted), what independent steps would give.
HAC_NULL_STYLE <- data.frame(name = c("turns", "headings"), alpha = c(0.4, 0.2),
                             linetype = c("dashed", "dotted"),
                             label = c("Turns shuffled", "Headings shuffled"))

hac_null_layers <- function(x, mean, lo, hi, name) {
  st <- HAC_NULL_STYLE[HAC_NULL_STYLE$name == name, ]
  d <- data.frame(x = x, mean = mean, lo = lo, hi = hi, what = st$label)
  list(geom_ribbon(data = d, aes(x, ymin = lo, ymax = hi, fill = what), alpha = st$alpha),
       geom_line(data = d, aes(x, mean), colour = HAC_GREY, linetype = st$linetype,
                 linewidth = 0.4))
}

HAC_NULL_FILLS <- c("Turns shuffled" = HAC_GREY, "Headings shuffled" = HAC_GREY)

# The one legend of a figure: the null bands keyed with their own opacity.
hac_null_guide <- function()
  guides(fill = guide_legend(override.aes = list(alpha = HAC_NULL_STYLE$alpha)))

hac_sweep_layers <- function(t, colour, open = FALSE) {
  list(geom_ribbon(data = t, aes(step_length, ymin = turning_lo, ymax = turning_hi),
                   fill = colour, alpha = 0.18),
       geom_line(data = t, aes(step_length, turning), colour = colour, linewidth = 0.5),
       geom_point(data = t, aes(step_length, turning), colour = colour,
                  fill = if (open) "white" else colour, shape = 21, size = 1.2, stroke = 0.4))
}

HAC_CHOSEN <- c(locust = 9, zebra_group_escape = 5, bat_homing = 20)

# Turning-angle correlation against step length (supp_step_length_choice):
# `sweeps` is a named list (by study key) of hac_step_length_sweep() tables.
hac_plot_step_length_choice <- function(sweeps) {
  nulls <- function(t)
    hac_null_layers(t$step_length, t$turns_null, t$turns_null_lo, t$turns_null_hi, "turns")
  chosen <- function(x, label)
    list(geom_vline(xintercept = x, colour = HAC_AMBER, linetype = "dashed", linewidth = 0.4),
         annotate("text", x = x, y = Inf, label = paste0(" chosen\n ", label), hjust = 0,
                  vjust = 1.1, colour = HAC_AMBER, size = 2.6, family = "Arial"))
  ylim <- range(unlist(lapply(sweeps, function(t)
    c(t$turning_lo, t$turning_hi, t$turns_null_lo))))
  base <- function(p, title, xlab, letter)
    p + geom_hline(yintercept = 0, colour = HAC_GREY, linewidth = 0.3) +
      scale_fill_manual(values = HAC_NULL_FILLS, breaks = HAC_NULL_STYLE$label) +
      coord_cartesian(ylim = ylim) +
      labs(title = title, x = xlab, y = NULL, tag = letter) + hac_theme()
  la <- sweeps$locust_marching
  ld <- sweeps$locust_decision
  a <- base(ggplot() + nulls(la) + nulls(ld) + hac_sweep_layers(ld, HAC_DARK, open = TRUE) +
              hac_sweep_layers(la, HAC_BLUE) + chosen(HAC_CHOSEN[["locust"]], "9 BL") +
              scale_x_continuous(breaks = seq(3, 15, 3)),
            "Locusts (blue: density–order, open: mixture)", "Step length (body lengths)", "a") +
    labs(y = "Turning-angle correlation")
  b <- base(ggplot() + nulls(sweeps$zebra_group_escape) +
              hac_sweep_layers(sweeps$zebra_group_escape, HAC_BLUE) +
              chosen(HAC_CHOSEN[["zebra_group_escape"]], "5 m") + xlim(0, NA),
            "Zebras", "Step length (m)", "b")
  c <- base(ggplot() + nulls(sweeps$bat_homing) + hac_sweep_layers(sweeps$bat_homing, HAC_BLUE) +
              chosen(HAC_CHOSEN[["bat_homing"]], "20 m") + xlim(0, NA),
            "Bats", "Step length (m)", "c")
  # one legend, from the bats panel
  a <- a + guides(fill = "none")
  b <- b + guides(fill = "none")
  c <- c + guides(fill = guide_legend(override.aes = list(alpha = HAC_NULL_STYLE$alpha[
    HAC_NULL_STYLE$name == "turns"])))
  patchwork::wrap_plots(a, b, c, nrow = 1L, guides = "collect") &
    theme(legend.position = "bottom")
}

# Within-animal concentration and three measures of the correlation between successive
# steps against `by` (hac_metric_comparison()): observed (blue, 90%
# bootstrap interval over animals) against the headings-shuffled null and,
# for the turning-angle correlation, the turns-shuffled null.
hac_plot_metric_comparison <- function(table, by = "order", xlab = "Order") {
  titles <- c(resultant = "Within-individual\nconcentration", plain = "Heading correlation\n",
              centred = "Heading autocorrelation,\ncentered per individual",
              turning = "Turning-angle\ncorrelation")
  ylabs <- c(resultant = "Mean resultant length", plain = "Lag-1 correlation",
             centred = "Lag-1 autocorrelation", turning = "Lag-1 correlation")
  panels <- lapply(seq_along(titles), function(i) {
    key <- names(titles)[i]
    t <- table[table$metric == key, ]
    t$x <- t[[by]]
    p <- ggplot()
    if (key != "resultant")
      p <- p + geom_hline(yintercept = 0, colour = HAC_GREY, linewidth = 0.3) +
        hac_null_layers(t$x, t$null_mean, t$null_lo, t$null_hi, "headings")
    if (key == "turning")
      p <- p + hac_null_layers(t$x, t$turns_null_mean, t$turns_null_lo, t$turns_null_hi,
                               "turns")
    last <- key == "turning"
    p + geom_linerange(data = t, aes(x, ymin = lo, ymax = hi, colour = "Observed"),
                       linewidth = 0.6) +
      geom_line(data = t, aes(x, value, colour = "Observed"), linewidth = 0.5) +
      geom_point(data = t, aes(x, value, colour = "Observed"), size = 1.3) +
      scale_colour_manual(values = c(Observed = HAC_BLUE)) +
      scale_fill_manual(values = HAC_NULL_FILLS, breaks = HAC_NULL_STYLE$label) +
      # one legend, from the turning-angle panel, which has both nulls
      (if (last) hac_null_guide() else guides(fill = "none", colour = "none")) +
      coord_cartesian(ylim = if (key == "resultant") c(0, 1) else c(-0.6, 1)) +
      labs(title = titles[[key]], x = xlab, y = ylabs[[key]], tag = letters[i]) +
      hac_theme()
  })
  patchwork::wrap_plots(panels, nrow = 1L, guides = "collect") &
    theme(legend.position = "bottom")
}
