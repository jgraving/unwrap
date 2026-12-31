# Classical circular tests: figures. R version of
# notebooks/classical_tests/plots.py. Sourced by classical_tests.ipynb after
# paper_style.R and circular_regression/posthoc.R.

DATA_COLOR <- "#3a3a3a"
FIT_COLOR <- "#2f64ad"
CONTROL_COLOR <- "#8a8a8a"
TREATED_COLOR <- "#d48f00"

# Density of a mixture at `theta`: posterior mean and 90% HDI. `mu`, `kappa`
# and `weight` are matrices of draws by component.
mixture_density <- function(theta, mu, kappa, weight) {
  density <- Reduce(`+`, lapply(seq_len(ncol(mu)), function(k)
    weight[, k] * sapply(theta, function(t) vonmises_pdf(t, mu[, k], kappa[, k]))))
  hdi <- apply(density, 2, function(d) as.numeric(linear_hdi(d, prob = 0.90)))
  data.frame(theta = theta, mean = colMeans(density), low = hdi[1, ], high = hdi[2, ])
}

# A radius for every heading, so that headings within 5 degrees do not cover
# each other.
stacked_radii <- function(y, rim, step = 0.075) {
  bin <- round((y %% (2 * pi)) / (2 * pi / 72)) %% 72
  rim + step * (ave(seq_along(y), bin, FUN = seq_along) - 1)
}

# One ring plot. `panel` is a list with `title` and `y` (headings), and
# optionally `mu` and `kappa` (posterior draws, or matrices of draws by
# component together with `weight`), `true` (true mean directions), `expected`
# (an expected direction), `color` and `data_color`. Dots are headings. The curve
# is the posterior mean of the density of the headings with its 90% HDI, and the
# arc inside the ring is the 90% HDI of the mean direction.
ring_panel <- function(panel) {
  base <- 0.7; rim <- 1.55; scale <- 0.75
  theta <- seq(0, 2 * pi, length.out = 361)
  turn <- function(a) a %% (2 * pi)
  color <- if (is.null(panel$color)) FIT_COLOR else panel$color
  dots <- data.frame(theta = turn(panel$y), r = stacked_radii(panel$y, rim))
  outside <- max(rim, dots$r) + 0.24
  p <- ggplot() +
    paper_ring(ring = rim, rmax = outside, crosshair = FALSE) +
    annotate("path", x = theta, y = base, colour = PAPER_RING, linewidth = pt(0.7)) +
    annotate("text", x = c(0, 0.5, 1, 1.5) * pi, y = outside,
             label = c("0\u00b0", "90\u00b0", "180\u00b0", "\u221290\u00b0"),
             size = 2.4, colour = PAPER_MUTED, family = "Arial")
  if (!is.null(panel$mu)) {
    mu <- as.matrix(panel$mu)
    density <- if (ncol(mu) > 1) mixture_density(theta, mu, panel$kappa, panel$weight) else
      predictive_density(theta, mu[, 1], panel$kappa)
    p <- p +
      geom_ribbon(data = density, aes(theta, ymin = base + scale * low, ymax = base + scale * high),
                  fill = color, alpha = 0.25) +
      geom_path(data = density, aes(theta, base + scale * mean, linetype = "Model: density of the headings"),
                colour = color, linewidth = pt(1.4))
    for (k in seq_len(ncol(mu))) {
      center <- circular_mean(mu[, k])
      interval <- center + as.numeric(linear_hdi(wrap_pi(mu[, k] - center), prob = 0.90))
      p <- p + paper_arc(interval[1], interval[2], 0.55, colour = color, width = 1.6, tick = 0.04) +
        geom_point(data = data.frame(theta = turn(center)),
                   aes(theta, 0.55, shape = "Model: mean direction"), colour = color, size = 1.8)
    }
  }
  ray <- function(angles, label, colour)
    geom_segment(data = data.frame(theta = turn(angles), label = label),
                 aes(x = theta, xend = theta, y = 0, yend = 0.42, linetype = label),
                 colour = colour, linewidth = pt(1.2))
  if (!is.null(panel$true)) p <- p + ray(panel$true, "True mean direction", DATA_COLOR)
  if (!is.null(panel$expected)) p <- p + ray(panel$expected, "Expected direction", "#c23b22")
  p + geom_point(data = dots, aes(theta, r, shape = "Data"), size = 0.9,
                 colour = if (is.null(panel$data_color)) DATA_COLOR else panel$data_color) +
    scale_shape_manual(values = c("Data" = 16, "Model: mean direction" = 19), name = NULL,
                       guide = guide_legend(order = 1)) +
    # a panel of headings alone has no lines
    (if (!is.null(panel$mu) || !is.null(panel$true) || !is.null(panel$expected))
      scale_linetype_manual(values = c("Model: density of the headings" = "solid",
      "True mean direction" = "32", "Expected direction" = "solid"), name = NULL,
      guide = guide_legend(order = 2, override.aes = list(colour = c(
        "Model: density of the headings" = color, "True mean direction" = DATA_COLOR,
        "Expected direction" = "#c23b22")[sort(c(
          if (!is.null(panel$mu)) "Model: density of the headings",
          if (!is.null(panel$true)) "True mean direction",
          if (!is.null(panel$expected)) "Expected direction"))])))) +
    labs(title = panel$title) +
    theme(plot.title = element_text(size = 9, hjust = 0.5, margin = margin(b = 6)),
          legend.position = "bottom", legend.direction = "vertical", legend.box = "vertical",
          legend.box.just = "left", legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0),
          legend.text = element_text(size = 7.5), legend.key.height = unit(9, "pt"))
}

# Ring plots side by side, one per argument (see ring_panel).
ring_panels <- function(...) patchwork::wrap_plots(lapply(list(...), ring_panel), nrow = 1)

# Headings against a continuous predictor, with the fitted mean direction, its
# 90% HDI and the true mean direction. `mu` holds draws by value of `grid`. The
# vertical axis shows one turn from -80 to 280 degrees.
predictor_plot <- function(rows, grid, mu, true_mu) {
  lower <- -80
  degrees <- 180 / pi
  curve <- function(...) wrapped_band(grid, ..., lower = lower, period = 360)
  band <- circular_band(mu, prob = 0.90)
  fitted <- curve(degrees * band$center, degrees * band$low, degrees * band$high)
  rows$degrees <- (rows$heading * degrees - lower) %% 360 + lower
  ggplot(fitted, aes(x, value, group = piece)) +
    geom_point(data = rows, aes(x, degrees, shape = "Data"), inherit.aes = FALSE,
               colour = DATA_COLOR, size = 1.3) +
    geom_ribbon(aes(ymin = low, ymax = high), fill = FIT_COLOR, alpha = 0.24) +
    geom_line(aes(linetype = "Model: mean direction"), colour = FIT_COLOR, linewidth = pt(1.8)) +
    geom_line(data = curve(degrees * true_mu), aes(linetype = "True mean direction"),
              colour = DATA_COLOR, linewidth = pt(1.2)) +
    scale_shape_manual(values = c("Data" = 16), name = NULL, guide = guide_legend(order = 1)) +
    scale_linetype_manual(values = c("Model: mean direction" = "solid",
                                     "True mean direction" = "42"), name = NULL) +
    scale_x_continuous(breaks = seq(-1, 1, 0.5),
                       labels = function(v) sub("-", "\u2212", format(v, drop0trailing = TRUE, trim = TRUE))) +
    scale_y_continuous(breaks = c(0, 90, 180, 270)) +
    coord_cartesian(ylim = c(lower, lower + 360), expand = FALSE, xlim = c(-1.07, 1.07)) +
    labs(x = "Predictor (x)", y = "Direction (degrees)") +
    theme_paper(9) + theme(legend.position = "bottom")
}
