# The figure style of the paper, for the R notebooks.
#
# Sourced by the R notebooks after library(ggplot2). It is the ggplot2
# counterpart of the Python figure code (notebooks/*/figures.py and
# unwrap/plots/__init__.py): Arial, 0.6 pt axes with outward ticks, no grid and no
# top or right spines, and the colours by role of AGENTS.md ("Figure
# style"). `theme_set(theme_paper())` makes it the default for a notebook.

PAPER_INK <- "#262626"
PAPER_MUTED <- "#686868"
PAPER_RULE <- "#dededc"
PAPER_RING <- "#c9c9c9"
PAPER_REFERENCE <- "#9e9e9e"  # reference, prior, population, light off
PAPER_TREATMENT <- "#f4a300"  # treatment, likelihood, light on
PAPER_POSTERIOR <- "#2f64ad"  # posteriors and estimates
PAPER_OBSERVED <- "#3a3a3a"   # observations

# Line widths in ggplot2 units (1 unit = 0.75 mm, about 2.13 pt).
pt <- function(points) points / ggplot2::.pt

theme_paper <- function(base_size = 8, base_family = "Arial") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = PAPER_INK),
      axis.text = ggplot2::element_text(colour = PAPER_INK, size = base_size),
      axis.line = ggplot2::element_line(colour = PAPER_INK, linewidth = pt(0.7)),
      axis.ticks = ggplot2::element_line(colour = PAPER_INK, linewidth = pt(0.7)),
      axis.ticks.length = grid::unit(3, "pt"),
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1.5,
        hjust = 0.5, colour = PAPER_INK),
      plot.title.position = "panel",
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = base_size, colour = PAPER_INK),
      legend.key = ggplot2::element_blank(),
      legend.background = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = base_size),
      legend.title = ggplot2::element_text(size = base_size)
    )
}

# Minor ticks on a continuous axis (ggplot2 3.5 or newer; renv pins 4.x).
paper_minor_ticks <- function() {
  if (utils::packageVersion("ggplot2") >= "3.5.0") ggplot2::guide_axis(minor.ticks = TRUE)
  else ggplot2::guide_axis()
}

# Category rows with values running horizontally (the measurement is the
# x-axis label), as in the summary rows of the paper figures: no y axis
# line or ticks, only the bottom (value) spine.
theme_paper_rows <- function(base_size = 8) {
  theme_paper(base_size) +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank())
}

# Ring plot of directions: bearings clockwise from north, a faint
# crosshair, and the ring at radius `ring`. Add layers in (theta, r) with
# theta in radians on [0, 2 pi).
paper_ring <- function(ring = 1, rmax = 1.36, crosshair = TRUE) {
  theta <- seq(0, 2 * pi, length.out = 361)
  layers <- list(
    if (crosshair) ggplot2::annotate("segment", x = (0:3) * pi / 2, xend = (0:3) * pi / 2,
      y = 0, yend = ring, colour = PAPER_RULE, linewidth = pt(0.5)),
    ggplot2::annotate("path", x = theta, y = ring, colour = PAPER_RING,
      linewidth = pt(0.7)),
    ggplot2::scale_x_continuous(limits = c(0, 2 * pi), expand = c(0, 0)),
    ggplot2::scale_y_continuous(limits = c(0, rmax), expand = c(0, 0)),
    ggplot2::coord_polar(start = 0, direction = 1, clip = "off"),
    ggplot2::theme_void(base_family = "Arial"),
    ggplot2::theme(legend.position = "none",
      plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  )
  layers
}

# Compass labels N, E, S, W just beyond the ring.
paper_compass <- function(radius = 1.13, size = 7.5, skip = NULL, radii = NULL) {
  labels <- c("N", "E", "S", "W")
  r <- rep(radius, 4)
  if (!is.null(radii)) r[match(names(radii), labels)] <- unlist(radii)
  keep <- !labels %in% skip
  ggplot2::annotate("text", x = ((0:3) * pi / 2)[keep], y = r[keep], label = labels[keep],
    colour = PAPER_MUTED, size = size / ggplot2::.pt, family = "Arial")
}

# A capped arc (an interval on the circle) from `from` to `to` (radians,
# clockwise from north) at `radius`, with ticks at both ends and,
# optionally, at the centre.
paper_arc <- function(from, to, radius, colour = PAPER_INK, width = 0.9,
  tick = 0.03, centre = FALSE) {
  theta <- seq(from, to, length.out = 100) %% (2 * pi)
  path <- data.frame(theta = theta, r = radius,
    piece = cumsum(c(0, diff(theta) < 0)))
  ends <- c(from, to, if (centre) (from + to) / 2) %% (2 * pi)
  list(
    ggplot2::geom_path(data = path, ggplot2::aes(theta, r, group = piece),
      inherit.aes = FALSE, colour = colour, linewidth = pt(width)),
    ggplot2::annotate("segment", x = ends, xend = ends, y = radius - tick,
      yend = radius + tick, colour = colour, linewidth = pt(width))
  )
}

# An axis label with the unit of a density, "label (rad^-1)", on one or two lines. The
# minus is text, so that every glyph is Arial (Arial has no superscript minus, U+207B).
density_label <- function(label) {
  lines <- strsplit(label, "\n", fixed = TRUE)[[1]]
  last <- bquote(paste(.(lines[length(lines)]), " (rad", ""^"\u22121", ")"))
  as.expression(if (length(lines) == 1L) last else bquote(atop(.(lines[1]), .(last))))
}

# The key of a posterior predictive check, "Data" and "Model", for layers that map `alpha`
# to these two names. `shape`, `linetype` and `linewidth` say how each is drawn, data first.
# `order` is the place of this key among the legends (see guide_legend()).
data_model_key <- function(shape = c(21, 16), linetype = c("blank", "blank"), linewidth = 0.6,
                           colour = c(PAPER_INK, "grey45"), order = 0) {
  list(
    scale_alpha_manual(values = c(Data = 1, Model = 1), limits = c("Data", "Model"), name = NULL,
      guide = guide_legend(order = order, override.aes = list(shape = shape, linetype = linetype,
        linewidth = linewidth, colour = colour, fill = "white", size = 1.6))),
    theme(legend.position = "bottom", legend.text = element_text(size = 8)))
}

# One row panel of the paper's summary figures: the population posterior
# mean (large point) and 90% HDI (capped bar) per category row, first
# category on top, with each individual's posterior mean as a small point
# in a jittered strip below it. `rows` has columns label, value, low, high,
# colour; `individuals` (optional) has label, value, colour. `uniform`
# adds a dashed reference line labelled "Uniform"; a negative value adds a
# zero line.
paper_row_panel <- function(rows, individuals = NULL, xlab, title = NULL,
  limits = c(0, 1), breaks = c(0, 0.5, 1), minor = c(0.25, 0.75),
  uniform = NULL, below = 0.3, jitter = 0.16) {
  rows$y <- seq_len(nrow(rows)) - 1
  p <- ggplot2::ggplot(rows)
  if (!is.null(uniform)) {
    p <- p + ggplot2::geom_vline(xintercept = uniform, colour = PAPER_MUTED,
      linewidth = pt(0.9), linetype = "22") +
      ggplot2::annotate("text", x = uniform, y = -0.42, label = "Uniform",
        vjust = 0, size = 7.5 / ggplot2::.pt, colour = PAPER_INK, family = "Arial")
  }
  if (limits[1] < 0) {
    p <- p + ggplot2::geom_vline(xintercept = 0, colour = PAPER_MUTED, linewidth = pt(0.7))
  }
  if (!is.null(individuals)) {
    individuals$y <- rows$y[match(individuals$label, rows$label)] + below +
      ave(seq_len(nrow(individuals)), individuals$label, FUN = function(i) {
        set.seed(20261219 + i[1]); (stats::runif(length(i)) - 0.5) * jitter
      })
    p <- p + ggplot2::geom_point(data = individuals,
      ggplot2::aes(value, y, fill = I(colour)), shape = 21, colour = "white",
      stroke = 0.35, size = 1.3, alpha = 0.85)
  }
  p <- p +
    ggplot2::geom_errorbar(ggplot2::aes(y = y, xmin = low, xmax = high, colour = I(colour)),
      width = 0.26, orientation = "y", linewidth = pt(1.5)) +
    ggplot2::geom_point(ggplot2::aes(value, y, fill = I(colour)), shape = 21,
      colour = "white", stroke = 0.45, size = 2.4) +
    ggplot2::scale_y_reverse(breaks = rows$y, labels = rows$label,
      limits = c(max(rows$y) + 0.48, -0.42), expand = c(0, 0)) +
    # Squish rather than drop: a sector mass of 0 can come out a hair
    # below it in floating point.
    ggplot2::scale_x_continuous(limits = limits, breaks = breaks, oob = scales::oob_squish,
      minor_breaks = minor, labels = function(v) sub("-", "\u2212", format(v, drop0trailing = TRUE)),
      expand = ggplot2::expansion(mult = 0.03), guide = paper_minor_ticks()) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = xlab, y = NULL, title = title) +
    theme_paper_rows() +
    ggplot2::theme(plot.title = ggplot2::element_text(margin = ggplot2::margin(b = 10)))
  if (utils::packageVersion("ggplot2") >= "3.5.0") {
    p <- p + ggplot2::theme(axis.minor.ticks.length = grid::unit(2, "pt"))
  }
  p
}

# Show a committed paper figure (an SVG under assets/), or one region of
# it, in the notebook. `region` is c(x0, y0, x1, y1) as fractions of the
# figure's width and height from its top left; only the view box changes,
# not the drawing (the R twin of figures.crop_svg in the Python notebooks).
show_paper_figure <- function(path, region = NULL) {
  svg <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  if (!is.null(region)) {
    head <- regmatches(svg, regexpr("<svg[^>]*>", svg))
    box <- as.numeric(strsplit(sub('.*viewBox="([^"]*)".*', "\\1", head), " ")[[1]])
    view <- c(box[1] + region[1] * box[3], box[2] + region[2] * box[4],
      (region[3] - region[1]) * box[3], (region[4] - region[2]) * box[4])
    scale_attr <- function(h, key, fraction) {
      value <- sub(sprintf('.*\\b%s="([0-9.]+)([a-z]*)".*', key), "\\1", h)
      unit <- sub(sprintf('.*\\b%s="([0-9.]+)([a-z]*)".*', key), "\\2", h)
      sub(sprintf('\\b%s="[^"]*"', key),
        sprintf('%s="%.3f%s"', key, as.numeric(value) * fraction, unit), h)
    }
    new_head <- sub('viewBox="[^"]*"', sprintf('viewBox="%s"',
      paste(sprintf("%.3f", view), collapse = " ")), head)
    new_head <- scale_attr(new_head, "width", region[3] - region[1])
    new_head <- scale_attr(new_head, "height", region[4] - region[2])
    svg <- sub("<svg[^>]*>", new_head, svg)
  }
  if (isTRUE(getOption("jupyter.in_kernel"))) IRdisplay::display_svg(svg)
  invisible(svg)
}

# Show `region` (fractions of the page: x0, y0, x1, y1 from the top left)
# of a figure's committed PNG snapshot, box-averaged down to about `width`
# pixels. Used for the photographs and artwork of a paper figure, which
# would make an SVG crop as heavy as the whole figure.
show_paper_image <- function(path, region = c(0, 0, 1, 1), width = 900) {
  page <- png::readPNG(path)
  rows <- seq.int(max(1L, round(region[2] * dim(page)[1]) + 1L), round(region[4] * dim(page)[1]))
  cols <- seq.int(max(1L, round(region[1] * dim(page)[2]) + 1L), round(region[3] * dim(page)[2]))
  crop <- page[rows, cols, 1:3, drop = FALSE]
  factor <- max(1L, floor(length(cols) / width))
  if (factor > 1L) {
    n_r <- floor(dim(crop)[1] / factor); n_c <- floor(dim(crop)[2] / factor)
    crop <- crop[seq_len(n_r * factor), seq_len(n_c * factor), , drop = FALSE]
    small <- array(0, c(n_r, n_c, 3))
    for (i in seq_len(factor)) for (j in seq_len(factor))
      small <- small + crop[seq(i, n_r * factor, by = factor), seq(j, n_c * factor, by = factor), , drop = FALSE]
    crop <- small / factor^2
  }
  bytes <- png::writePNG(crop)
  if (isTRUE(getOption("jupyter.in_kernel"))) IRdisplay::display_png(bytes)
  invisible(bytes)
}
