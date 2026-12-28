# Figures: Arial, saving and showing, and directions on linear axes.

# Every figure is set in Arial (AGENTS.md, "Figure fonts: Arial only").
# Text that names no family ("" or "sans", the default of ggplot2 themes
# and of base graphics) would otherwise go to fontconfig's sans default,
# usually DejaVu Sans or Liberation Sans. ragg (the PNG device) resolves
# fonts through systemfonts, which looks a family up in its registry
# before asking the system, so registering the Arial files under "" and
# "sans" makes Arial the default there. cairo_pdf resolves through
# fontconfig instead and takes its default family as an argument, which
# arial_pdf() sets. repr.plot.family does the same for IRkernel's own
# plot rendering.
#' Set figures in Arial
#'
#' `use_arial()` makes Arial the default font of the ragg devices, of the plots that a Jupyter
#' kernel draws and of all text without a font family. It stops if Arial is not installed.
#' `arial_pdf()` is [grDevices::cairo_pdf()] with Arial as its default font.
#' [show_figure()] and [save_figure()] use both.
#'
#' @param filename File to write.
#' @param ... Other arguments of [grDevices::cairo_pdf()].
#' @return `use_arial()` returns the paths of the font files, invisibly.
#' @examples
#' \dontrun{
#' use_arial()
#' ggplot2::ggsave("figure.pdf", device = arial_pdf)
#' }
#' @export
use_arial <- function() {
  fonts <- systemfonts::system_fonts()
  fonts <- fonts[fonts$family == "Arial", , drop = FALSE]
  bold <- as.character(fonts$weight) == "bold"
  pick <- function(is_bold, is_italic) {
    hit <- fonts$path[bold == is_bold & fonts$italic == is_italic]
    if (length(hit)) hit[[1]] else NA_character_
  }
  files <- c(plain = pick(FALSE, FALSE), bold = pick(TRUE, FALSE),
             italic = pick(FALSE, TRUE), bolditalic = pick(TRUE, TRUE))
  if (anyNA(files))
    stop("Arial (regular, bold, italic and bold italic) is not installed. ",
         "Figures must be set in Arial: install the Microsoft core fonts ",
         "(ttf-mscorefonts-installer on Debian/Ubuntu), run fc-cache -f ",
         "and restart R.", call. = FALSE)
  registered <- systemfonts::registry_fonts()$family
  for (name in setdiff(c("", "sans"), registered))
    systemfonts::register_font(name, files[["plain"]], files[["bold"]],
                               files[["italic"]], files[["bolditalic"]])
  options(repr.plot.family = "Arial")
  invisible(files)
}

#' @rdname use_arial
#' @export
arial_pdf <- function(filename, ...) {
  grDevices::cairo_pdf(filename, ..., family = "Arial")
}

# The notebook defines FIG_DIR in its Setup before this is first called.
# Each figure renders to a PNG through ragg (which needs no X11) at twice
# `res`, kept in FIG_DIR, and a vector PDF is saved alongside as the
# portable copy. In a Jupyter (ir) kernel the figure is displayed inline as
# an SVG drawn by cairo (glyphs outlined, so it reads in Arial anywhere),
# which stays sharp at any zoom on the docs site; a figure whose SVG would
# be larger than `max_svg_bytes`, or one passed with `raster = TRUE`, is
# displayed as the 2x PNG at its 1x size instead, re-encoded with a
# 256-colour palette (see palette_png). Outside Jupyter there is
# no display channel, so the plot object is returned instead and a native-R
# renderer (RStudio, Quarto) draws it - the twin of the fallback
# tools/ipynb_to_qmd.py has always spliced into the generated .qmd files.
#' Show a figure in a notebook and save it
#'
#' `show_figure()` writes `<name>.png` and shows the figure. `save_figure()` writes
#' `<name>.pdf` as well. The example notebooks use them. The variable `FIG_DIR` has to exist in
#' the calling session, with the folder for the files.
#'
#' @param plot A ggplot, a gtable or another plot that can be printed.
#' @param name Name of the file, without the extension.
#' @param width,height Size in inches.
#' @param res Resolution of the PNG on the screen. The file has twice this.
#' @param raster Show the PNG in Jupyter instead of an SVG.
#' @param max_svg_bytes Largest SVG to show in Jupyter. A larger figure is shown as a PNG.
#' @return `plot`, or `NULL` in Jupyter, where the figure is displayed.
#' @seealso [use_arial()]
#' @examples
#' \dontrun{
#' FIG_DIR <- "figures"
#' save_figure(plot, "headings", width = 5, height = 4)
#' }
#' @export
show_figure <- function(plot, name, width, height, res = 110, raster = FALSE,
                        max_svg_bytes = 500000) {
  use_arial()
  # gtable objects (such as a grid with a hand-drawn legend row) draw
  # through the grid engine; a plain print leaves the device blank.
  draw <- function() {
    if (inherits(plot, "gtable")) grid::grid.draw(plot) else print(plot)
  }
  file <- file.path(FIG_DIR, paste0(name, ".png"))
  ragg::agg_png(file, width = width, height = height, units = "in",
                res = 2 * res)
  draw()
  invisible(grDevices::dev.off())
  if (!isTRUE(getOption("jupyter.in_kernel"))) return(plot)
  # Without cairo there is no SVG device; the PNG is shown instead.
  if (!raster && isTRUE(capabilities("cairo"))) {
    svg_file <- tempfile(fileext = ".svg")
    on.exit(unlink(svg_file), add = TRUE)
    grDevices::svg(svg_file, width = width, height = height, family = "Arial",
                   bg = "white")
    draw()
    invisible(grDevices::dev.off())
    if (file.size(svg_file) <= max_svg_bytes) {
      IRdisplay::display_svg(file = svg_file)
      return(invisible(NULL))
    }
  }
  if (requireNamespace("png", quietly = TRUE)) palette_png(file)
  IRdisplay::display_png(file = file, width = round(width * res),
                         height = round(height * res))
  invisible(NULL)
}

# Dense figures that fall back to a PNG are re-encoded with a 256-colour
# palette, as the Python notebooks do (unwrap.plots._palette_png): plots use
# few colours, so the file is several times smaller and looks the same. The
# palette is a 32-step grey ramp (antialiased text and axes) plus colours added
# one at a time, each the one with the largest remaining error (its number of pixels
# times the squared distance to the palette), so the many rare colours of a
# gradient are covered too. Every pixel maps to its nearest palette colour, with no
# dithering. Written with base R, png and digest (crc32), since no package in
# the pinned environment writes indexed PNGs.
#' Re-encode a PNG file with a 256-colour palette
#'
#' @param file Path of an RGB PNG, rewritten in place. Files with
#'   transparency, or that are already grey or indexed, are left as they are.
#' @param colors Palette size, at most 256.
#' @return `file`, invisibly.
#' @keywords internal
palette_png <- function(file, colors = 256L) {
  img <- png::readPNG(file, native = FALSE)
  dims <- dim(img)
  if (length(dims) == 2L) return(invisible(file))
  h <- dims[1]; w <- dims[2]; ch <- dims[3]
  if (ch == 4L && any(img[, , 4] < 1)) return(invisible(file))
  to8 <- function(k) as.integer(round(img[, , k] * 255))
  # row-major pixel order (PNG scanlines), as packed 24-bit RGB keys
  r <- t(matrix(to8(1), h, w)); g <- t(matrix(to8(2), h, w)); b <- t(matrix(to8(3), h, w))
  key <- as.integer(r) * 65536L + as.integer(g) * 256L + as.integer(b)
  counts <- tabulate(match(key, uniq <- unique(key)), length(uniq))
  if (length(uniq) <= colors) {
    pal <- uniq
  } else {
    # a grey ramp for antialiased text and axes, then the colours with the largest error
    grey <- round(seq(0, 255, length.out = 32L))
    grey <- grey * 65536L + grey * 256L + grey
    rgb <- cbind(uniq %/% 65536L, (uniq %/% 256L) %% 256L, uniq %% 256L)
    distance <- function(k) colSums((t(rgb) - c(k %/% 65536L, (k %/% 256L) %% 256L, k %% 256L))^2)
    pal <- grey
    error <- do.call(pmin, lapply(grey, distance))
    while (length(pal) < colors && any(error > 0)) {
      pal <- c(pal, uniq[which.max(counts * error)])
      error <- pmin(error, distance(pal[length(pal)]))
    }
  }
  # nearest palette colour for each distinct colour
  ur <- uniq %/% 65536L; ug <- (uniq %/% 256L) %% 256L; ub <- uniq %% 256L
  pr <- pal %/% 65536L; pg <- (pal %/% 256L) %% 256L; pb <- pal %% 256L
  nearest <- integer(length(uniq))
  chunk <- 4096L
  for (s in seq(1L, length(uniq), by = chunk)) {
    i <- s:min(s + chunk - 1L, length(uniq))
    d <- outer(ur[i], pr, "-")^2 + outer(ug[i], pg, "-")^2 + outer(ub[i], pb, "-")^2
    nearest[i] <- max.col(-d, ties.method = "first")
  }
  index <- nearest[match(key, uniq)] - 1L
  rows <- matrix(as.raw(index), nrow = w)          # one column per scanline
  scan <- rbind(as.raw(0L), rows)                   # filter byte 0 per row
  be32 <- function(x) as.raw(c(x %/% 16777216, (x %/% 65536) %% 256, (x %/% 256) %% 256, x %% 256))
  chunk_raw <- function(type, data) {
    body <- c(charToRaw(type), data)
    crc <- digest::digest(body, algo = "crc32", serialize = FALSE)
    crc <- sprintf("%08s", crc); crc <- gsub(" ", "0", crc)
    c(be32(length(data)), body, as.raw(strtoi(substring(crc, seq(1, 7, 2), seq(2, 8, 2)), 16L)))
  }
  plte <- as.raw(rbind(pal %/% 65536L, (pal %/% 256L) %% 256L, pal %% 256L))
  out <- c(as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a)),
           chunk_raw("IHDR", c(be32(w), be32(h), as.raw(c(8L, 3L, 0L, 0L, 0L)))),
           chunk_raw("PLTE", plte),
           chunk_raw("IDAT", memCompress(as.vector(scan), "gzip")),
           chunk_raw("IEND", raw(0)))
  writeBin(out, file)
  invisible(file)
}

# All figure call sites in the current examples pass width and height
# explicitly; the defaults only serve a standalone script calling bare.
#' @rdname show_figure
#' @export
save_figure <- function(plot, name, width = 8, height = 4) {
  # cairo_pdf instead of the default pdf device: the Type-1 fonts that
  # grDevices::pdf uses cannot encode Greek axis labels (mu/kappa), which both
  # warns (mbcsToSbcs) and silently degrades the vector copy; cairo_pdf
  # shapes the same text the inline ragg PNG already shows, warning-free.
  # arial_pdf is cairo_pdf with Arial as the default family.
  use_arial()
  ggplot2::ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), plot,
         width = width, height = height, device = arial_pdf)
  show_figure(plot, name, width, height)
}

#' Prepare a mean direction and its interval for an axis that shows one turn
#'
#' Makes a data frame for `ggplot2` with one copy of the curve for every whole turn that
#' reaches the axis. `ggplot2::coord_cartesian()` then cuts the copies at the edges of the
#' axis, so a band that leaves the plot at the top comes back from the bottom.
#'
#' @param x Values of the predictor.
#' @param center Continuous angles along `x`, from [circular_band()].
#' @param low,high The interval, as continuous angles. The default is no interval.
#' @param lower Start of the axis.
#' @param period Length of one turn: `2 * pi`, or 360 for angles in degrees.
#' @return A data frame with the columns `x`, `value`, `low`, `high` and `piece`, the
#'   number of the copy, for the `group` aesthetic.
#' @seealso [circular_band()]
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' x <- seq(-1, 1, length.out = 50)
#' set.seed(1)
#' draws <- outer(rnorm(200, 3, 0.1), x, `+`)
#' band <- circular_band(draws)
#' curve <- wrapped_band(x, band$center, band$low, band$high)
#' library(ggplot2)
#' ggplot(curve, aes(x, value, group = piece)) +
#'   geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.3) +
#'   geom_line() +
#'   coord_cartesian(ylim = c(-pi, pi), expand = FALSE)
#' @export
wrapped_band <- function(x, center, low = center, high = center,
                         lower = -pi, period = 2 * pi) {
  turns <- seq(floor((lower - max(high)) / period),
               ceiling((lower + period - min(low)) / period))
  reaches <- max(high) + turns * period >= lower &
    min(low) + turns * period <= lower + period
  do.call(rbind, lapply(turns[reaches], function(k)
    data.frame(x = x, value = center + k * period, low = low + k * period,
               high = high + k * period, piece = k)))
}
