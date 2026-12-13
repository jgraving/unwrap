# Figures of the periwinkle rotation example (R twin of
# notebooks/periwinkle_rotation/plots.py). Sourced after posthoc.R.

PERIWINKLE_COLORS <- c(vm_identity = "#4c72b0", vm_tan2 = "#dd8452", gaussian = "#55a868")
FRAME_TITLES <- c(original = "Original", rotated = "Rotated")
PI_BREAKS <- c(-pi, 0, pi)
PI_LABELS <- c("−π", "0", "π")

unwrap_angles <- function(theta) cumsum(c(theta[1], mod_circular(diff(theta))))

# Twin of unwrap.circular.circular_band: circular mean at each grid point,
# unwrapped along the grid, and the shortest interval of the wrapped
# deviations from it.
circular_band <- function(draws, prob = 0.90) {
  center <- unwrap_angles(Arg(colMeans(exp(1i * draws))))
  deviations <- mod_circular(sweep(draws, 2, center, "-"))
  offsets <- apply(deviations, 2, function(z) as.numeric(hdi(z, prob = prob)))
  list(center = center, low = center + offsets[1, ], high = center + offsets[2, ])
}

# Twin of unwrap.plots.plot_wrapped_band: one copy of the curve and band
# per whole-turn shift overlapping [-pi, pi); coord_cartesian() clips them,
# so nothing jumps across the seam.
wrapped_band <- function(x, band, lower = -pi, period = 2 * pi) {
  k <- seq(floor((lower - max(band$high)) / period),
           ceiling((lower + period - min(band$low)) / period))
  do.call(rbind, lapply(k, function(i) data.frame(x = x, piece = i,
    value = band$center + i * period, low = band$low + i * period,
    high = band$high + i * period)))
}

model_factor <- function(m) factor(m, levels = PERIWINKLE_MODELS,
                                   labels = PERIWINKLE_LABELS[PERIWINKLE_MODELS])
frame_factor <- function(f) factor(f, levels = names(FRAME_TITLES), labels = FRAME_TITLES)

theme_periwinkle <- function() {
  theme_classic(base_size = 9, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          strip.background = element_blank(), strip.text = element_text(face = "bold"),
          legend.position = "none", panel.spacing = unit(0.8, "lines"))
}

# Fitted mean direction (90% HDI) against distance, both frames shown in
# the original frame, one panel per frame and model.
fitted_means_plot <- function(fits, data, gate, n_grid = 400) {
  dist <- seq(min(data$distance), max(data$distance), length.out = n_grid)
  bands <- do.call(rbind, lapply(names(fits), function(frame)
    do.call(rbind, lapply(PERIWINKLE_MODELS, function(name) {
      b <- circular_band(mean_direction_draws(frame, name, fits[[frame]][[name]], log1p(dist)))
      cbind(wrapped_band(dist, b), frame = frame, model = name)
    }))))
  bands$panel <- paste(bands$frame, bands$model, bands$piece)
  points <- merge(expand.grid(frame = names(fits), model = PERIWINKLE_MODELS,
                               stringsAsFactors = FALSE),
                   data.frame(distance = data$distance,
                              direction = wrap(data$direction_unshifted)))
  notes <- gate[!gate$passed, ]
  notes$label <- sprintf("did not converge\n(R-hat %.2f, bulk ESS %.0f)", notes$rhat, notes$ess)
  for (d in list("bands", "points", "notes")) {
    v <- get(d)
    v$frame <- frame_factor(v$frame)
    v$model <- model_factor(v$model)
    assign(d, v)
  }
  ggplot(bands, aes(x)) +
    geom_ribbon(aes(ymin = low, ymax = high, group = panel, fill = model), alpha = 0.35) +
    geom_line(aes(y = value, group = panel, colour = model), linewidth = 0.6) +
    geom_point(data = points, aes(distance, direction), size = 0.6) +
    geom_label(data = notes, aes(x = mean(range(data$distance)), y = -2.4, label = label),
               size = 2.2, linewidth = 0, fill = "white", alpha = 0.8) +
    facet_grid(frame ~ model) +
    scale_fill_manual(values = setNames(PERIWINKLE_COLORS, PERIWINKLE_LABELS[PERIWINKLE_MODELS])) +
    scale_colour_manual(values = setNames(PERIWINKLE_COLORS, PERIWINKLE_LABELS[PERIWINKLE_MODELS])) +
    scale_y_continuous(breaks = PI_BREAKS, labels = PI_LABELS) +
    coord_cartesian(ylim = c(-pi, pi), expand = FALSE) +
    labs(x = "Distance (m)", y = "Mean direction (rad)") +
    theme_periwinkle()
}

# Violins of the per-draw residual bias, in the original frame.
bias_plot <- function(fits, data, gate) {
  df <- do.call(rbind, lapply(names(fits), function(frame)
    do.call(rbind, lapply(PERIWINKLE_MODELS, function(name)
      data.frame(frame = frame, model = name,
                 bias = residual_bias(frame, name, fits[[frame]][[name]], data),
                 converged = converged(gate, frame, name))))))
  df$frame <- frame_factor(df$frame)
  df$model <- model_factor(df$model)
  ggplot(df, aes(model, bias, fill = model, alpha = converged)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_violin(colour = "black", linewidth = 0.3, scale = "width") +
    facet_wrap(~ frame) +
    scale_fill_manual(values = setNames(PERIWINKLE_COLORS, PERIWINKLE_LABELS[PERIWINKLE_MODELS])) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3)) +
    labs(x = NULL, y = "Residual bias (rad)") +
    theme_periwinkle()
}

# ELPD difference from the best converged model of each frame +/- SE.
elpd_plot <- function(elpd) {
  elpd$frame <- frame_factor(elpd$frame)
  elpd$model <- model_factor(elpd$model)
  ggplot(elpd, aes(model, diff, colour = model)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_errorbar(aes(ymin = diff - se, ymax = diff + se, alpha = converged), width = 0.15) +
    geom_point(aes(alpha = converged), size = 1.8) +
    facet_wrap(~ frame) +
    scale_colour_manual(values = setNames(PERIWINKLE_COLORS, PERIWINKLE_LABELS[PERIWINKLE_MODELS])) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3)) +
    labs(x = NULL, y = "ELPD difference") +
    theme_periwinkle()
}
