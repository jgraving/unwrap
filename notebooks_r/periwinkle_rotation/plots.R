# Figures of the periwinkle rotation example. R version of
# notebooks/periwinkle_rotation/plots.py. Sourced after posthoc.R.

PERIWINKLE_COLORS <- c(vm_identity = "#4c72b0", vm_tan2 = "#dd8452", gaussian = "#55a868")
FRAME_TITLES <- c(original = "Recorded headings", rotated = "Rotated headings")
PERIWINKLE_INK <- "#3a3a3a"
DENSITY_MAX <- 4  # top of the density scale, shared by the models (1 = uniform)

model_factor <- function(m) factor(m, levels = PERIWINKLE_MODELS,
                                   labels = PERIWINKLE_LABELS[PERIWINKLE_MODELS])
frame_factor <- function(f) factor(f, levels = names(FRAME_TITLES), labels = FRAME_TITLES)

theme_periwinkle <- function() {
  theme_classic(base_size = 9, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          strip.background = element_blank(), strip.text = element_text(size = 9),
          legend.position = "none", panel.spacing = unit(0.8, "lines"))
}

scale_y_heading <- function(...) {
  scale_y_continuous(limits = c(-180, 180), breaks = seq(-180, 180, 90),
    labels = c("\u2212180\u00b0", "\u221290\u00b0", "0\u00b0", "90\u00b0", "180\u00b0"),
    expand = c(0, 0), oob = scales::oob_keep, ...)
}

# The recorded and the rotated headings against distance.
headings_plot <- function(data) {
  points <- do.call(rbind, lapply(names(PERIWINKLE_FRAMES), function(frame)
    data.frame(frame = frame, distance = data$distance,
               heading = data[[PERIWINKLE_FRAMES[[frame]]]] * 180 / pi)))
  points$frame <- frame_factor(points$frame)
  ggplot(points, aes(distance, heading)) +
    geom_point(shape = 21, fill = "white", colour = PERIWINKLE_INK, size = 1.6, stroke = 0.4) +
    facet_wrap(~ frame) + scale_y_heading() +
    scale_x_continuous(limits = c(0, 125), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = "Distance (cm)", y = "Heading") + theme_periwinkle()
}

# Posterior predictive density of a new heading against distance, from the
# recorded and the rotated headings, with the mean direction (90% HDI) and
# the observed headings. Rotated fits are drawn rotated back.
predictive_density_plot <- function(fits, name, data, gate = NULL) {
  distances <- seq(min(data$distance), max(data$distance), length.out = 90)
  directions <- seq(-180, 180, length.out = 145) * pi / 180
  grid <- do.call(rbind, lapply(names(fits), function(frame)
    data.frame(expand.grid(direction = directions * 180 / pi, distance = distances),
               density = 2 * pi * c(predictive_density(frame, name, fits[[frame]],
                                                       distances, directions)),
               frame = frame)))
  lines <- do.call(rbind, lapply(names(fits), function(frame) {
    b <- circular_band(mean_direction_draws(frame, name, fits[[frame]], log1p(distances)))
    cbind(wrapped_band(distances, b$center, b$low, b$high), frame = frame)
  }))
  lines[c("value", "low", "high")] <- lines[c("value", "low", "high")] * 180 / pi
  notes <- if (is.null(gate)) gate else gate[!gate$passed, ]
  grid$frame <- frame_factor(grid$frame)
  lines$frame <- frame_factor(lines$frame)
  levels(grid$frame) <- levels(lines$frame) <- paste("Fitted to the", tolower(FRAME_TITLES))
  p <- ggplot(lines, aes(x)) +
    geom_raster(data = grid, aes(distance, direction, fill = density), interpolate = TRUE) +
    geom_line(aes(y = low, group = piece), linetype = "42", linewidth = 0.3,
              colour = PERIWINKLE_INK) +
    geom_line(aes(y = high, group = piece), linetype = "42", linewidth = 0.3,
              colour = PERIWINKLE_INK) +
    geom_line(aes(y = value, group = piece, alpha = "Model"), linewidth = 0.6,
              colour = PERIWINKLE_INK) +
    geom_point(data = data, aes(distance, direction_unshifted * 180 / pi, alpha = "Data"), shape = 21,
               fill = "white", colour = PERIWINKLE_INK, size = 1.6, stroke = 0.4) +
    facet_wrap(~ frame) + scale_y_heading() +
    scale_x_continuous(limits = c(0, 125), breaks = seq(0, 100, 25), expand = c(0, 0), oob = scales::oob_keep) +
    scale_fill_gradient(low = "white", high = PERIWINKLE_COLORS[[name]],
      limits = c(0, DENSITY_MAX), oob = scales::oob_squish,
      name = "Density\nrelative to\nuniform\nheadings") +
    scale_alpha_manual(values = c(Data = 1, Model = 1), limits = c("Data", "Model"), name = NULL,
      guide = guide_legend(position = "bottom", override.aes = list(shape = c(21, NA),
        linetype = c("blank", "solid")))) +
    coord_cartesian(ylim = c(-180, 180)) +
    labs(x = "Distance (cm)", y = "Heading") +
    theme_periwinkle() + theme(legend.position = "right", legend.title = element_text(size = 7),
                               panel.spacing = unit(1.4, "lines"))
  if (!is.null(notes) && nrow(notes)) {
    notes$label <- sprintf("did not converge\n(R-hat %.2f, bulk ESS %.0f)", notes$rhat, notes$ess)
    notes$frame <- frame_factor(notes$frame)
    levels(notes$frame) <- levels(lines$frame)
    p <- p + geom_text(data = notes, aes(x = 121, y = -155, label = label), hjust = 1,
                       size = 2.3, lineheight = 0.95, family = "Arial", colour = PERIWINKLE_INK)
  }
  p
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
    scale_y_continuous(labels = function(v) sub("-", "\u2212", v)) +
    labs(x = NULL, y = "Mean residual (rad)") +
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
    scale_y_continuous(labels = function(v) sub("-", "\u2212", v)) +
    labs(x = NULL, y = "ELPD difference") +
    theme_periwinkle()
}
