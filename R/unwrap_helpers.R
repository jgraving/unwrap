# Shared R helpers and model components for the unwrap R examples.
#
# Part of the unwrap R package (library(unwrap)). Every R notebook sources this file in its Setup cell, right after
# R/unwrap_family.R and R/unwrap_functions.R and before its own
# notebooks_r/<stem>_posthoc.R / <stem>_plots.R scripts, so a stem script
# can still specialise any definition here for a single example.
#
# Layers:
#   1. Data and figure plumbing: ensure_data, use_arial, arial_pdf,
#      show_figure, save_figure.
#   2. Circular statistics: wrap, mod_circular, the unwrap helpers,
#      circ_mean, circ_sd, resultant, A1_safe, vm_logpdf, vmu,
#      simulate_angles, target_density, sector_probability, hdi,
#      interval_row, inverse_A1, softplus, Rhat_unwrap.
#   3. Reusable model components: the vector von Mises Stan accumulator
#      (stan_unwrap_vector_lpdf), the von Mises / lognormal
#      posterior-target prior builders (vm_target_prior,
#      vm_vector_target_prior, lognormal_target_prior), the cached brms
#      fit runner (unwrap_brms_fit over the unwrap_*_fit_cache
#      primitives), and the shared convergence diagnostic gate
#      (diagnose_fit).
#
# Provenance: each definition below is the copy the examples carried in
# duplicate. show_figure sat in all eight notebooks, save_figure in seven,
# ensure_data in four, and the circular statistics in the notebook setup
# cells and again in the per-stem *_posthoc.R scripts. Where those copies
# had drifted in cosmetics only (argument names, line layout, a missing
# dimension-preserving guard), the copy here is the most general body and
# the stems keep their existing call sites. The fit-cache primitives now
# live only here: the byte-identical duplicate in R/unwrap_functions.R has
# been pruned, so this file is their single source.

# --- Data and figure plumbing -------------------------------------------------

# The notebook defines data_root in its Setup before this is first called
# (each example keeps its own UNWRAP_DATA_ROOT override there).
#' Fetch one study's data from jgraving/unwrap-data
#'
#' Sparse-clones `https://github.com/jgraving/unwrap-data` into `data_root`
#' (on first use) and checks out `subdir`. Needs `git`. Notebook plumbing:
#' `data_root` must be defined in the calling session.
#'
#' @param subdir Study subdirectory of the data repository.
#' @return The path of the study data.
#' @export
ensure_data <- function(subdir) {
  target <- file.path(data_root, subdir)
  if (!dir.exists(target)) {
    if (!dir.exists(data_root)) {
      status <- system2("git", c("clone", "--depth", "1",
        "--filter=blob:none", "--sparse",
        "https://github.com/jgraving/unwrap-data.git", shQuote(data_root)))
      if (status != 0L) stop("Could not fetch the published study data.")
    }
    # Sparse checkout downloads only this study; later notebooks may add
    # their own subdirectory to the same checkout without replacing it.
    status <- system2("git", c("-C", shQuote(data_root),
                              "sparse-checkout", "add", subdir))
    if (status != 0L) stop("Could not materialize the study subdirectory.")
  }
  stopifnot(dir.exists(target))
  target
}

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
#' `use_arial()` makes Arial the default typeface of the ragg devices (the
#' notebook PNGs), of plots that IRkernel renders itself, and of text
#' that names no font family. It stops if Arial is not installed rather
#' than fall back to another typeface. It is safe to call more than once;
#' `show_figure()` and `save_figure()` call it themselves.
#' `arial_pdf()` is [grDevices::cairo_pdf()] with Arial as its default
#' family, for `ggplot2::ggsave(device = arial_pdf)`.
#'
#' @param filename,... Passed to [grDevices::cairo_pdf()].
#' @return `use_arial()` returns the paths of the regular, bold, italic
#'   and bold italic Arial files, invisibly.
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
#' Render a figure for a notebook
#'
#' `show_figure()` renders `plot` to `FIG_DIR/<name>.png` with ragg and
#' displays it inline in Jupyter as an SVG (or as that PNG when the SVG
#' would be too large), or returns the plot elsewhere. `save_figure()`
#' also saves a vector PDF. Notebook plumbing: `FIG_DIR` must be defined
#' in the calling session, and the ragg (and, for Jupyter, IRdisplay)
#' packages installed. Both set the figure in Arial through [use_arial()].
#'
#' @param plot A ggplot, gtable or other printable plot.
#' @param name File name without extension.
#' @param width,height Size in inches.
#' @param res Display resolution of the PNG; it is drawn at twice this.
#' @param raster Show the PNG inline even when the SVG would be small.
#' @param max_svg_bytes Largest SVG shown inline; larger figures show the PNG.
#' @return `NULL` invisibly in Jupyter, otherwise `plot`.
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

#' Trace plot of posterior draws
#'
#' One panel per parameter and one line per chain, against the retained
#' iteration.
#'
#' @param draws A fit, or any object that [posterior::as_draws_df()] reads,
#'   such as a data frame with the columns `.chain`, `.iteration` and one
#'   per parameter.
#' @param parameters Names of the parameters to draw.
#' @param angular Those that are angles in radians: they are drawn as
#'   deviations from their circular mean, so a chain at the seam does not
#'   jump.
#' @return A ggplot.
#' @export
trace_plot <- function(draws, parameters, angular = character()) {
  if (!is.data.frame(draws)) {
    draws <- posterior::as_draws_df(posterior::subset_draws(
      posterior::as_draws_array(draws), variable = parameters))
  }
  traces <- do.call(rbind, lapply(parameters, function(p) {
    value <- as.numeric(draws[[p]])
    if (p %in% angular) value <- mod_circular(value - circ_mean(value))
    data.frame(parameter = p, value = value, iteration = draws[[".iteration"]],
               chain = factor(draws[[".chain"]]))
  }))
  ylab <- if (any(parameters %in% angular)) "Draw (angular traces centered)" else "Draw"
  ggplot2::ggplot(traces, ggplot2::aes(iteration, value, colour = chain, group = chain)) +
    ggplot2::geom_line(alpha = 0.6, linewidth = 0.25) +
    ggplot2::facet_wrap(~ parameter, scales = "free_y", ncol = 2) +
    ggplot2::labs(x = "Retained iteration", y = ylab, colour = "Chain") +
    ggplot2::theme(legend.position = "bottom")
}

# Dense figures that fall back to a PNG are re-encoded with a 256-colour
# palette, as the Python notebooks do (unwrap.plots._palette_png): plots use
# few colours, so the file is several times smaller and looks the same. The
# palette is a 32-step grey ramp (antialiased text and axes) plus the most
# frequent colours; every pixel maps to its nearest palette colour, with no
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
    # a grey ramp for antialiased text and axes, then the most frequent colours
    grey <- round(seq(0, 255, length.out = 32L))
    grey <- grey * 65536L + grey * 256L + grey
    frequent <- uniq[order(counts, decreasing = TRUE)]
    pal <- c(grey, head(frequent[!frequent %in% grey], colors - length(grey)))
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
  # cairo_pdf instead of the default pdf device: the Type-1 fonts behind
  # grDevices::pdf cannot encode Greek axis labels (mu/kappa), which both
  # warns (mbcsToSbcs) and silently degrades the vector copy; cairo_pdf
  # shapes the same text the inline ragg PNG already shows, warning-free.
  # arial_pdf is cairo_pdf with Arial as the default family.
  use_arial()
  ggplot2::ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), plot,
         width = width, height = height, device = arial_pdf)
  show_figure(plot, name, width, height)
}

# --- Circular statistics -------------------------------------------------------

# Canonical modulo wrap (-pi, pi]; byte-identical to the copies in the
# bats, locust-mixture and policy examples, and value-identical to the
# older atan2(sin(x), cos(x)) form on all reals (wrap PR #126).
#' Wrap angles to the circle
#'
#' `wrap()` wraps radians to `[-pi, pi)` by modulo; `mod_circular()` does
#' the same with `atan2(sin(x), cos(x))`, giving `(-pi, pi]`. Use either to
#' report mean-direction draws, predictions and contrasts.
#' `unwrap_circular()` and `unwrap_circular_median()` instead return each
#' angle within `pi` of the circular mean (or median) of all of them, so a
#' cluster that straddles the `+-pi` seam stays continuous.
#'
#' @param x Angles in radians.
#' @return Angles in radians.
#' @examples
#' wrap(c(-4, 0, 4))
#' mod_circular(c(-4, 0, 4))
#' unwrap_circular(c(3.1, -3.1))
#' @export
wrap <- function(x) (x + pi) %% (2 * pi) - pi

# the radian equivalent
#' @rdname wrap
#' @export
mod_circular = function(x)
{
  atan2(y = sin(x),
        x = cos(x))
}

# the unwrapped (no discontinuities)
#' @rdname wrap
#' @export
unwrap_circular = function(x)
{
  mux = circular::mean.circular(x = circular::circular(x = x, template = 'none'))
  centx = atan2(y = sin(x - mux),
                x = cos(x  - mux))
  unwrx = centx + mux
}

# the unwrapped (no discontinuities)
#' @rdname wrap
#' @export
unwrap_circular_median = function(x)
{
  mux = circular::median.circular(x = circular::circular(x = x, template = 'none'))[[1]]
  centx = atan2(y = sin(x - mux),
                x = cos(x  - mux))
  unwrx = centx + mux
}

# R-hat for an angular parameter, measured on the circle. x holds the draws
# shaped [iteration, chain]. The default "mean" centres the draws on the
# circular mean of all chains pooled, wraps them to (-pi, pi] and computes
# posterior::rhat on those deviations, the same as
# unwrap.diagnostics.circular_rhat in Python and
# arviz_stats.rhat(..., circular = TRUE). One centre for every chain:
# centring each chain on its own mean would hide disagreement between
# chains. The von Mises likelihood is periodic in mu, so chains can agree
# on a direction while their values differ by a multiple of 2*pi, and a
# posterior near +-pi is split at the seam; linear R-hat on the raw draws
# reads both as non-convergence, the circular R-hat does not. Use it for
# intercepts, contrasts on the mean direction (e.g. angular differences
# between treatment groups), group-level direction offsets (e.g. an
# animal's angular deviation from the population mean direction) and
# mixture means; continuous slopes and kappa coefficients keep
# posterior::rhat. "median" centres on the circular median instead.
#' Circular R-hat and Monte Carlo standard error
#'
#' R-hat for an angular parameter, measured on the circle: the draws are
#' centred on the circular mean of all chains pooled, wrapped to
#' `(-pi, pi]` and passed to [posterior::rhat()]. Chains that agree on a
#' direction but whose raw values differ by a multiple of `2*pi` therefore
#' count as agreeing. The same as `unwrap.diagnostics.circular_rhat` in
#' Python. `circular_rhat()` is `Rhat_unwrap(x, "mean")`.
#' `circular_mcse()` is the Monte Carlo standard error of the circular
#' mean.
#'
#' Use these for intercepts, contrasts on the mean direction, group-level
#' direction offsets and mixture means; continuous slopes and kappa
#' coefficients keep [posterior::rhat()].
#'
#' @param x Draws of one angle, shaped `[iteration, chain]`.
#' @param method `"mean"` (default) or `"median"`, the centre used.
#' @return A number.
#' @seealso [diagnose_fit()], [UnwrapRhats()]
#' @examples
#' x <- matrix(c(rnorm(500, pi, 0.1), rnorm(500, -pi, 0.1)), ncol = 2)
#' circular_rhat(x)
#' @export
Rhat_unwrap = function(x,
                       method = 'mean')
{
  m <- atan2(mean(sin(x)), mean(cos(x)))  # circular mean, all chains pooled
  switch(EXPR = method,
         mean = posterior::rhat(atan2(sin(x - m), cos(x - m))),
         median = posterior::rhat(unwrap_circular_median(x)),
         stop("method must be 'mean' or 'median'") )

}

# Clearer name for the circular R-hat, matching Python's circular_rhat.
#' @rdname Rhat_unwrap
#' @export
circular_rhat <- function(x) Rhat_unwrap(x, method = "mean")

# Monte Carlo standard error of the circular mean of an angle, for draws
# shaped [iteration, chain]: the circular SD of the deviations from the
# circular mean of all chains pooled, divided by the square root of their
# posterior::ess_mean. Same as unwrap.diagnostics.circular_mcse and
# arviz_stats.mcse(..., circular = TRUE).
#' @rdname Rhat_unwrap
#' @export
circular_mcse <- function(x) {
  m <- atan2(mean(sin(x)), mean(cos(x)))
  d <- atan2(sin(x - m), cos(x - m))
  sqrt(-2 * log(Mod(mean(exp(1i * d))))) / sqrt(posterior::ess_mean(d))
}

#' Circular summary statistics
#'
#' `circ_mean()` is the circular mean, `resultant()` the mean resultant
#' length, `circ_sd()` the circular SD `sqrt(-2 log R)` about `m`,
#' `A1_safe()` the ratio of Bessel functions `I1(k) / I0(k)` (kappa to mean
#' resultant length) without overflow, and `inverse_A1()` its inverse
#' (mean resultant length to kappa).
#'
#' @param a Angles in radians.
#' @param m Centre for the SD (the circular mean by default).
#' @param k Concentration (vector or matrix).
#' @param r Mean resultant length in `[0, 1]`.
#' @return A number (or, for `A1_safe()`, an object shaped like `k`).
#' @examples
#' a <- c(0.1, -0.2, 0.3)
#' circ_mean(a)
#' resultant(a)
#' inverse_A1(A1_safe(2))
#' @export
circ_mean <- function(a) atan2(mean(sin(a)), mean(cos(a)))
#' @rdname circ_mean
#' @export
resultant <- function(a) Mod(mean(exp(1i * a)))
#' @rdname circ_mean
#' @export
circ_sd <- function(a, m = circ_mean(a)) {
  sqrt(-2 * log(min(1, Mod(mean(exp(1i * (a - m)))))))
}
# Scaled Bessel functions avoid overflow when concentrations are large.
#' @rdname circ_mean
#' @export
A1_safe <- function(k) {
  out <- besselI(k, 1, expon.scaled = TRUE) /
    besselI(k, 0, expon.scaled = TRUE)
  if (is.matrix(k)) dim(out) <- dim(k)
  out
}
#' Von Mises log density and simulation
#'
#' `vm_logpdf()` is the von Mises log density, stable for large `kappa`.
#' `simulate_angles()` draws one angle for each element of the matrices
#' `mu` and `kappa` (e.g. posterior predictive draws) and wraps it to
#' `(-pi, pi]`. `vmu()` and `vm_ctrl` are the `circular` settings it uses.
#'
#' @param y Angles in radians.
#' @param mu,kappa Mean direction and concentration (matrices of the same
#'   shape for `simulate_angles()`).
#' @param m Mean direction for [circular::rvonmises()].
#' @return Log densities, a matrix of angles, or a `circular` object.
#' @examples
#' vm_logpdf(0, 0, 2)
#' @export
vm_logpdf <- function(y, mu, kappa) {
  kappa * (cos(y - mu) - 1) - log(2 * pi) -
    log(besselI(kappa, 0, expon.scaled = TRUE))
}
# Exact tutorial sampler convention: scalar mu/kappa, then wrap the draw.
#' @rdname vm_logpdf
#' @export
vmu <- function(m) circular::circular(
    m, units = "radians", template = "none", modulo = "2pi")
#' @rdname vm_logpdf
#' @format NULL
#' @export
vm_ctrl <- list(units = "radians", template = "none", modulo = "2pi")
#' @rdname vm_logpdf
#' @export
simulate_angles <- function(mu, kappa) {
  stopifnot(is.matrix(mu), identical(dim(mu), dim(kappa)))
  replicated <- matrix(0, nrow = nrow(mu), ncol = ncol(mu))
  for (d in seq_len(nrow(mu))) {
    for (i in seq_len(ncol(mu))) {
      replicated[d, i] <- as.numeric(circular::rvonmises(1,
        mu = vmu(mu[d, i]), kappa = kappa[d, i],
        control.circular = vm_ctrl))
    }
  }
  mod_circular(replicated)
}
#' Goal-directed summaries: target density and sector probability
#'
#' `target_density()` is the predictive density (per radian) of a heading
#' at `target`, and `sector_probability()` the probability that a heading
#' falls within `half_width` of `center`, for a von Mises heading with mean
#' direction `mu` and concentration `kappa` mixed with a uniform component
#' of weight `uniform_weight`. Angles are in radians, and a sector that
#' crosses `+-pi` needs no special handling. Uniform headings give
#' `1 / (2 * pi)` and `half_width / pi`; a `half_width` of `pi` or more
#' gives 1. These are the twins of `unwrap.vonmises.target_density` and
#' `unwrap.vonmises.sector_probability` in Python.
#'
#' Arguments are recycled to a common length, and the result keeps the
#' dimensions of `mu` (for example a draws x individuals matrix), so pass
#' posterior draws and take treatment contrasts within draws before
#' summarizing. `sector_probability()` integrates the density with
#' composite Simpson's rule on a grid fine enough for the largest `kappa`
#' (at least `n` nodes and at least 16 per standard deviation of the
#' heading), so its error is far below Monte Carlo error.
#'
#' @param mu,kappa Mean direction (radians) and concentration.
#' @param target,center Direction of the target or the sector's centre.
#' @param half_width Half-width of the sector, in radians.
#' @param uniform_weight Weight of a uniform component, between 0 and 1.
#' @param n Minimum number of quadrature nodes.
#' @return Numeric values with the dimensions of `mu`.
#' @examples
#' target_density(0, 10)                       # 1.245 per radian
#' sector_probability(0, 10, 5 * pi / 180)     # 0.2146
#' sector_probability(210 * pi / 180, 3, 5 * pi / 180,
#'                    center = pi)             # 0.0764
#' @export
target_density <- function(mu, kappa, target = 0, uniform_weight = 0) {
  dens <- exp(vm_logpdf(target, mu, kappa))
  out <- (1 - uniform_weight) * dens + uniform_weight / (2 * pi)
  if (!is.null(dim(mu))) dim(out) <- dim(mu)
  out
}
#' @rdname target_density
#' @export
sector_probability <- function(mu, kappa, half_width, center = 0,
                               uniform_weight = 0, n = 401L) {
  len <- max(length(mu), length(kappa), length(half_width),
             length(center), length(uniform_weight))
  m <- rep_len(as.numeric(wrap(mu - center)), len)
  k <- rep_len(as.numeric(kappa), len)
  h <- pmin(pmax(rep_len(as.numeric(half_width), len), 0), pi)
  w <- rep_len(as.numeric(uniform_weight), len)
  # Integrate over u in [-1, 1], with t = h * u the offset from the centre.
  nodes <- max(as.integer(n), ceiling(16 * max(h * sqrt(k), 0)))
  nodes <- nodes + (nodes %% 2L == 0L)          # Simpson needs an odd count
  u <- seq(-1, 1, length.out = nodes)
  simpson <- c(1, rep(c(4, 2), length.out = nodes - 2L), 1) * (2 / (nodes - 1L)) / 3
  mass <- numeric(len)
  for (j in seq_len(nodes)) {
    mass <- mass + simpson[j] * exp(vm_logpdf(h * u[j], m, k))
  }
  vm <- pmin(pmax(h * mass, 0), 1)
  vm[h >= pi] <- 1
  out <- (1 - w) * vm + w * h / pi
  if (!is.null(dim(mu)) && length(mu) == len) dim(out) <- dim(mu)
  out
}
#' Highest density intervals
#'
#' `hdi()` is the shortest interval holding `prob` of the draws.
#' `interval_row()` returns the mean and HDI, on the circle when
#' `angular = TRUE` (the draws are unwrapped around their circular mean
#' first, so endpoints can lie just beyond `+-pi`).
#'
#' @param x Draws.
#' @param prob Interval mass.
#' @param angular Treat `x` as angles in radians.
#' @return A named numeric vector.
#' @examples
#' hdi(rnorm(1000), 0.9)
#' interval_row(c(3.1, -3.1, 3.0), angular = TRUE)
#' @export
hdi <- function(x, prob = 0.95) {
  x <- sort(as.numeric(x))
  stopifnot(length(x) > 1L, all(is.finite(x)))
  gap <- min(length(x) - 1L, floor(prob * length(x)))
  starts <- seq_len(length(x) - gap)
  j <- starts[which.min(x[starts + gap] - x[starts])]
  c(low = x[j], high = x[j + gap])
}
#' @rdname hdi
#' @export
interval_row <- function(x, angular = FALSE, prob = 0.95) {
  m <- if (angular) circ_mean(x) else mean(x)
  # Unwrap angular intervals around their circular mean before drawing;
  # display endpoints can lie just beyond +/-pi to avoid a false long arc.
  z <- if (angular) m + mod_circular(x - m) else x
  c(mean = m, hdi(z, prob))
}
#' Draw directions along a grid without jumps at the seam
#'
#' `circular_band()` gives the circular mean direction at each grid point,
#' unwrapped along the grid, and the shortest interval of the draws around
#' it. The angles are continuous, so they can leave `[-pi, pi]`.
#' `wrapped_band()` makes such a curve, with or without its interval, ready
#' to plot on an axis from `lower` to `lower + period`: it repeats the curve
#' once for every whole turn that reaches the axis, and
#' `ggplot2::coord_cartesian()` then clips the copies, so a band that leaves
#' at the top comes back in at the bottom. `unwrap_angles()` removes the
#' whole-turn jumps between neighbouring angles. These are the twins of
#' `unwrap.intervals.circular_band`, `unwrap.plots.plot_wrapped_band` and
#' `numpy.unwrap` in Python.
#'
#' @param draws Matrix of angles in radians, one row per draw and one
#'   column per grid point.
#' @param prob Interval mass.
#' @param x Grid.
#' @param center,low,high Continuous angles along the grid, in the units of
#'   `period`.
#' @param lower,period Lower end of the axis and the length of one turn.
#' @param theta Angles in radians, in order.
#' @return `circular_band()` returns a list with `center`, `low` and `high`
#'   in radians, `wrapped_band()` a data frame with the columns `x`,
#'   `value`, `low`, `high` and `piece` (one number per copy, for the
#'   `group` aesthetic), and `unwrap_angles()` a numeric vector.
#' @examples
#' x <- seq(-1, 1, length.out = 20)
#' draws <- outer(rnorm(200, 3, 0.1), x, `+`)
#' band <- circular_band(draws)
#' wrapped_band(x, band$center, band$low, band$high)
#' @export
circular_band <- function(draws, prob = 0.90) {
  center <- unwrap_angles(Arg(colMeans(exp(1i * draws))))
  deviations <- mod_circular(sweep(draws, 2, center, "-"))
  offsets <- apply(deviations, 2, function(z) as.numeric(hdi(z, prob = prob)))
  list(center = center, low = center + offsets[1, ], high = center + offsets[2, ])
}
#' @rdname circular_band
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
#' @rdname circular_band
#' @export
unwrap_angles <- function(theta) cumsum(c(theta[1], mod_circular(diff(theta))))
#' @rdname circ_mean
#' @export
inverse_A1 <- function(r) {
  if (r <= 0) {
    return(0)
  }
  if (r >= 1) {
    return(Inf)
  }
  upper <- max(2, 1 / (1 - r))
  uniroot(function(k) A1_safe(k) - r, c(0, upper), tol = 1e-9)$root
}

# Stable inverse softplus link. Mathematically identical to
# log(exp(x) + 1) in R/unwrap_functions.R but finite for large |x|; the
# stems that source this file pick up this copy.
#' Softplus inverse link
#'
#' `log(1 + exp(x))`, computed stably. The inverse link for `kappa` in
#' [unwrap_von_mises].
#'
#' @param x Values on the predictor scale.
#' @return Positive values.
#' @seealso [inv_softplus()]
#' @examples
#' softplus(c(-50, 0, 50))
#' @export
softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))

# --- Reusable model components -------------------------------------------------

# Vector-valued von Mises log pdf (Stan): applies a scalar von Mises
# density to every element of a direction-coefficient vector and sums
# the log densities. This is the accumulator the `target += ...` prior
# terms below apply to a whole coefficient vector. It composes with the
# family's unwrap_von_mises_lpdf from R/unwrap_family.R, so supply it to
# brm() together with stan_unwrap_fun. The Stan text is the exact block
# the examples carried inline.
#' Vector von Mises Stan function and posterior-target priors
#'
#' `stan_unwrap_vector_lpdf` is a [brms::stanvar()] defining
#' `unwrap_von_mises_vect_lpdf(vector y | mu, kappa)`, the summed von Mises
#' log density of a coefficient vector. Supply it together with
#' [stan_unwrap_fun].
#'
#' `vm_target_prior()` adds a von Mises prior on one direction coefficient
#' straight to the target (`target += unwrap_von_mises_lpdf(...)`), so the
#' coefficient stays an unbounded real instead of being boxed in by a
#' uniform prior. `vm_vector_target_prior()` does the same for a whole
#' coefficient vector (it needs `stan_unwrap_vector_lpdf`), and
#' `lognormal_target_prior()` adds a log-normal prior on a declared
#' positive parameter.
#'
#' @param coef,param Stan name of the coefficient or parameter.
#' @param center,kappa Prior mean direction and concentration (numbers or
#'   Stan expressions).
#' @param mu,sigma Log-normal location and scale.
#' @return A `brmsprior` object (or, for `stan_unwrap_vector_lpdf`, a
#'   `stanvars` object).
#' @examples
#' vm_target_prior("b_Intercept", 0, 1e-16)
#' @export
stan_unwrap_vector_lpdf <- brms::stanvar(scode = "
  real unwrap_von_mises_vect_lpdf(vector y, real mu, real kappa) {
    real lp = 0;
    for (i in 1:num_elements(y)) {
      lp += unwrap_von_mises_lpdf(y[i] | mu, kappa);
    }
    return lp;
  }
", block = "functions")

# Von Mises posterior-target prior for one direction coefficient. The
# coefficient is an unconstrained real with a periodic von Mises prior:
# its log density is added straight to the target instead of using a
# bounded uniform (uniform boxes pin NUTS chains against the +-pi walls).
#' @rdname stan_unwrap_vector_lpdf
#' @export
vm_target_prior <- function(coef, center, kappa) {
  brms::set_prior(paste0("target += unwrap_von_mises_lpdf(", coef,
                   " | ", center, ", ", kappa, ")"), check = FALSE)
}

# Same, applied to a whole direction-coefficient vector (it needs the
# stan_unwrap_vector_lpdf Stan function supplied via stanvars).
#' @rdname stan_unwrap_vector_lpdf
#' @export
vm_vector_target_prior <- function(coef, center, kappa) {
  brms::set_prior(paste0("target += unwrap_von_mises_vect_lpdf(", coef,
                   " | ", center, ", ", kappa, ")"), check = FALSE)
}

# LogNormal posterior-target prior for a declared positive parameter.
#' @rdname stan_unwrap_vector_lpdf
#' @export
lognormal_target_prior <- function(param, mu, sigma) {
  brms::set_prior(paste0("target += lognormal_lpdf(", param,
                   " | ", mu, ", ", sigma, ")"), check = FALSE)
}

# Development fit cache.
# When UNWRAP_R_FIT_CACHE=1, a notebook's brms fits are reused across
# local runs instead of resampled: before fitting, a cell asks
# unwrap_load_fit_cache() for a saved snapshot; when none is valid it
# fits as usual and stores the result with unwrap_save_fit_cache().
# A snapshot is only reused when name, seed, iter, and warmup all match
# (and the fixed-effects size still matches) and, when the caller passes
# data =, the stored hash of the model's input data equals the hash of
# the current data (unwrap_data_hash). The data check is what catches a
# stale or changed unwrap-data checkout: name, seed and settings alone
# cannot. Without data = a data change goes unnoticed, and a message
# says so.
# The hash is exact, and the same preprocessing can differ in the last
# digits between R versions or platforms. So when the hashes differ, a brms
# fit's own copy of its data is compared with the current data, and the fit
# is kept if they differ only by rounding (unwrap_data_rounding).
# Snapshots saved before data hashing have no stored data hash. With
# data = they count as stale and are refit, unless
# UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH=1 is set (reuse them once and stamp
# the current data hash) or unwrap_stamp_fit_cache_data_hash() is run on
# them first. Only adopt a snapshot you know was fit to the current data;
# one whose stored hash differs is never adopted.
# name is caller-provided, so it must identify the MODEL as well as its
# budget: a model change (priors/formula/family) under an unchanged name
# would silently reuse the old snapshot. Bump the name (e.g. a version
# suffix like "fit_v2") whenever the model changes.
# With UNWRAP_R_FIT_CACHE unset (the default,
# and how committed notebooks are validated) these helpers are silent
# no-ops and nothing is read from or written to disk.
#' Development fit cache
#'
#' With the environment variable `UNWRAP_R_FIT_CACHE=1`, brms fits are
#' saved to and reused from `UNWRAP_R_FIT_CACHE_DIR` (default
#' `~/.unwrap_fit_cache`) across sessions. A snapshot is reused only when
#' `name`, `seed`, `iter`, `warmup` and the number of fixed effects match
#' and, when `data` is given, the hash of the input data
#' ([unwrap_data_hash()]) is unchanged. Bump `name` whenever the model
#' changes. With the variable unset these functions do nothing.
#'
#' If the hash differs, `data` is compared with the data stored in the brms
#' fit, and the snapshot is still reused when the two differ only by
#' rounding: non-integer numbers may differ by up to 1e-9 of their column's
#' range, and everything else must be identical. That includes the columns
#' of `data` that the model does not use. Fits without stored data need the
#' same hash.
#'
#' `unwrap_brms_fit()` is the usual entry point: it loads a valid snapshot
#' or calls `fit_call()` and saves the result.
#' `unwrap_stamp_fit_cache_data_hash()` backfills the data hash of a
#' snapshot saved before data hashing.
#'
#' @param name Snapshot name; identifies the model and its settings.
#' @param fit A brms fit.
#' @param seed,iter,warmup Sampler settings the snapshot must match.
#' @param data The model's input data, hashed to detect changes.
#' @param fit_call A function with no arguments that runs the fit.
#' @return `unwrap_brms_fit()` and `unwrap_load_fit_cache()` return a fit
#'   (or `NULL` on a miss); `unwrap_fit_cache_path()` a file path or
#'   `NULL`; `unwrap_fit_cache_enabled()` a logical.
#' @export
unwrap_fit_cache_enabled <- function() {
  identical(Sys.getenv("UNWRAP_R_FIT_CACHE"), "1")
}

#' @rdname unwrap_fit_cache_enabled
#' @export
unwrap_fit_cache_path <- function(name) {
  if (!unwrap_fit_cache_enabled()) {
    return(NULL)
  }
  dir <- Sys.getenv("UNWRAP_R_FIT_CACHE_DIR")
  if (!nzchar(dir)) {
    # Stable across R sessions (tempdir() is per-session and would be
    # wiped on kernel exit, defeating the cache). Override with
    # UNWRAP_R_FIT_CACHE_DIR for a shared or scratch location.
    home <- Sys.getenv("HOME")
    dir <- if (nzchar(home)) file.path(home, ".unwrap_fit_cache")
    else file.path(tempdir(), "unwrap_fit_cache")
  }
  file.path(dir, paste0(name, ".rds"))
}

# sha256 of a model's input data (a data frame, or a list of vectors for
# a model built from several arrays). Column names, types, row order and
# values count; row names do not, because the models never see them. The
# encoding is canonical (not serialize()), so the hash does not depend on
# the R version.
#' SHA-256 hash of a model's input data
#'
#' Column names, types, row order and values count; row names do not. The
#' encoding is canonical, so the hash does not depend on the R version.
#'
#' @param data A data frame, or a list of vectors.
#' @return A hex string.
#' @examples
#' unwrap_data_hash(data.frame(y = c(0.1, 0.2)))
#' @export
unwrap_data_hash <- function(data) {
  chunks <- list()
  put <- function(kind, payload = raw(0)) {
    chunks[[length(chunks) + 1L]] <<- c(
      charToRaw(paste0(kind, ":", length(payload), ":")), payload)
  }
  int_raw <- function(x) writeBin(as.integer(x), raw(), size = 4L,
                                  endian = "little")
  feed <- function(x) {
    dims <- dim(x)
    if (!is.null(dims) && !is.data.frame(x)) {
      put("dim", int_raw(dims))
    }
    if (is.null(x)) {
      put("null")
    } else if (is.data.frame(x)) {
      put("frame", charToRaw(paste(dim(x), collapse = "x")))
      for (nm in names(x)) {
        put("col", charToRaw(enc2utf8(nm)))
        feed(x[[nm]])
      }
    } else if (is.factor(x)) {
      put("factor", charToRaw(as.character(is.ordered(x))))
      feed(levels(x))
      feed(as.integer(x))
    } else if (inherits(x, c("Date", "POSIXct", "difftime"))) {
      put("time", charToRaw(paste(class(x), collapse = ",")))
      feed(as.double(unclass(x)))
    } else if (is.list(x)) {
      put("list", int_raw(length(x)))
      feed(if (is.null(names(x))) NULL else names(x))
      for (el in x) feed(el)
    } else if (is.character(x)) {
      na <- is.na(x)
      s <- enc2utf8(ifelse(na, "", x))
      put("chr", c(int_raw(length(x)), int_raw(na),
                   int_raw(nchar(s, type = "bytes")),
                   charToRaw(paste(s, collapse = ""))))
    } else if (is.logical(x)) {
      put("lgl", int_raw(x))
    } else if (is.integer(x)) {
      put("int", int_raw(x))
    } else if (is.double(x)) {
      put("dbl", writeBin(x, raw(), size = 8L, endian = "little"))
    } else if (is.complex(x)) {
      put("cplx", writeBin(c(Re(x), Im(x)), raw(), size = 8L,
                           endian = "little"))
    } else {
      stop("unwrap_data_hash: unsupported input of class ",
           paste(class(x), collapse = "/"))
    }
  }
  feed(data)
  digest::digest(do.call(c, chunks), algo = "sha256", serialize = FALSE)
}

# Whether two versions of a model's data frame differ only by rounding, as
# the same preprocessing can between R versions or platforms. Compares the
# values themselves, because rounding them before hashing would still split
# two values on either side of a rounding boundary. saved is the data a fit
# holds and may have extra columns (brms adds its own). It lacks columns of
# current that the model's formula doesn't use, and those must not have
# changed at all: current with the saved values put back in the columns the
# fit does hold must give stored_hash, the hash recorded with the fit. So a
# column added for a new model is still a change. Doubles may differ by
# up to tol times the range of the saved column; types, factor levels, row
# order, missing values and everything else must be identical. An angle that
# rounding moves across the -pi/pi wrap counts as a change. Returns the
# largest difference in any column, or NULL if the data differ by more.
#' @noRd
unwrap_data_rounding <- function(saved, current, stored_hash, tol = 1e-9) {
  if (!is.data.frame(saved) || !is.data.frame(current) ||
        nrow(saved) != nrow(current)) {
    return(NULL)
  }
  shared <- intersect(names(current), names(saved))
  if (length(shared) < length(names(current))) {
    original <- current
    for (nm in shared) original[[nm]] <- saved[[nm]]
    if (!identical(unwrap_data_hash(original), stored_hash)) return(NULL)
  }
  largest <- 0
  for (nm in shared) {
    a <- saved[[nm]]
    b <- current[[nm]]
    if (is.double(a) && is.double(b) && identical(class(a), class(b)) &&
          identical(dim(a), dim(b)) && length(a) == length(b)) {
      a <- as.double(unclass(a))
      b <- as.double(unclass(b))
      finite <- is.finite(a)
      if (!identical(finite, is.finite(b)) || !identical(a[!finite], b[!finite])) {
        return(NULL)
      }
      if (!any(finite)) next
      difference <- max(abs(a[finite] - b[finite]))
      if (difference > tol * diff(range(a[finite]))) return(NULL)
      largest <- max(largest, difference)
    } else if (!identical(unwrap_data_hash(list(a)), unwrap_data_hash(list(b)))) {
      return(NULL)
    }
  }
  largest
}

#' @rdname unwrap_fit_cache_enabled
#' @export
unwrap_load_fit_cache <- function(name, seed, iter, warmup, data = NULL) {
  path <- unwrap_fit_cache_path(name)
  if (is.null(path)) {
    return(NULL)
  }
  if (is.null(data)) {
    message("Unwrap fit cache: '", name, "' has no input-data hash ",
            "(pass data =), so a change in its data will not be detected.")
  }
  if (!file.exists(path)) {
    return(NULL)
  }
  entry <- tryCatch(readRDS(path), error = function(e) NULL)
  meta <- if (is.list(entry)) attr(entry, "unwrap_fit_cache_meta") else NULL
  ok <- is.list(meta) &&
    identical(as.character(meta$name), name) &&
    identical(as.numeric(meta$seed), as.numeric(seed)) &&
    identical(as.numeric(meta$iter), as.numeric(iter)) &&
    identical(as.numeric(meta$warmup), as.numeric(warmup))
  if (ok && !is.na(meta$n_fixed)) {
    # `==` (not identical): length() is integer, the stored count numeric.
    ok <- tryCatch(
      length(brms::fixef(entry)) == as.numeric(meta$n_fixed),
      error = function(e) FALSE)
  }
  if (!ok) {
    message("Unwrap fit cache: '", name, "' is stale; refitting.")
    return(NULL)
  }
  # Last, so a snapshot is only adopted once everything else has passed.
  if (!is.null(data)) {
    current <- unwrap_data_hash(data)
    stored <- meta$data_hash
    if (is.null(stored)) {
      if (!identical(Sys.getenv("UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH"), "1")) {
        message("Unwrap fit cache: '", name, "' predates input-data ",
                "hashing, so it can't be checked against the current data; ",
                "refitting. If you know it was fit to this data, keep it ",
                "with unwrap_stamp_fit_cache_data_hash(\"", name,
                "\", data) or UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH=1.")
        return(NULL)
      }
      meta$data_hash <- current
      attr(entry, "unwrap_fit_cache_meta") <- meta
      unwrap_write_fit_cache(path, entry)
      message("Unwrap fit cache: adopting '", name, "', which had no ",
              "input-data hash, and stamping the current data hash ",
              substr(current, 1, 12),
              " (UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH=1).")
    } else if (!identical(stored, current)) {
      rounding <- if (inherits(entry, "brmsfit")) unwrap_data_rounding(entry$data, data, stored)
      if (is.null(rounding)) {
        message("Unwrap fit cache: '", name, "' input data changed since it ",
                "was fit (stored data hash ", substr(stored, 1, 12),
                ", current ", substr(current, 1, 12), "); refitting.")
        return(NULL)
      }
      message("Unwrap fit cache: '", name, "' input data differ from the ",
              "data it was fit to only by rounding (at most ",
              signif(rounding, 2), ").")
    }
  }
  message("Unwrap fit cache: reusing '", name, "' (seed ", meta$seed,
          ", iter ", meta$iter, ", warmup ", meta$warmup, ").")
  entry
}

#' @noRd
unwrap_write_fit_cache <- function(path, fit) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp")
  saveRDS(fit, tmp)
  file.rename(tmp, path)
}

#' @rdname unwrap_fit_cache_enabled
#' @export
unwrap_save_fit_cache <- function(name, fit, seed, iter, warmup,
                                  data = NULL) {
  path <- unwrap_fit_cache_path(name)
  if (is.null(path)) {
    return(invisible(NULL))
  }
  n_fixed <- tryCatch(length(brms::fixef(fit)), error = function(e) NA_real_)
  meta <- list(name = name, seed = seed, iter = iter, warmup = warmup,
               n_fixed = n_fixed,
               saved_utc = format(Sys.time(), usetz = TRUE))
  if (!is.null(data)) {
    meta$data_hash <- unwrap_data_hash(data)
  }
  if (is.list(fit)) {
    attr(fit, "unwrap_fit_cache_meta") <- meta
  }
  unwrap_write_fit_cache(path, fit)
  invisible(NULL)
}

# Backfill the input-data hash of a snapshot saved before data hashing:
# run it once with the data the snapshot was fit to, and later
# unwrap_load_fit_cache(..., data = data) calls reuse it instead of
# refitting. Refuses to overwrite a different hash that is already
# stored, since that means the data really did change. Returns the hash.
#' @rdname unwrap_fit_cache_enabled
#' @export
unwrap_stamp_fit_cache_data_hash <- function(name, data) {
  path <- unwrap_fit_cache_path(name)
  if (is.null(path)) {
    stop("The fit cache is disabled; set UNWRAP_R_FIT_CACHE=1.")
  }
  if (!file.exists(path)) {
    stop("No saved fit snapshot for '", name, "' at ", path, ".")
  }
  entry <- readRDS(path)
  meta <- attr(entry, "unwrap_fit_cache_meta")
  if (!is.list(meta)) {
    stop("'", name, "' has no fit-cache metadata.")
  }
  current <- unwrap_data_hash(data)
  if (!is.null(meta$data_hash) && !identical(meta$data_hash, current)) {
    stop("'", name, "' already records data hash ",
         substr(meta$data_hash, 1, 12), ", which differs from this data (",
         substr(current, 1, 12), "); not overwriting.")
  }
  meta$data_hash <- current
  attr(entry, "unwrap_fit_cache_meta") <- meta
  unwrap_write_fit_cache(path, entry)
  invisible(current)
}

# Standard load-or-fit-for this example: reuse a valid cached snapshot
# when the fit cache is enabled; otherwise run the (quoted) brm() call
# and store its result. fit_call is only evaluated on a cache miss.
# data is the model's input data, hashed so a data change is a miss.
#' @rdname unwrap_fit_cache_enabled
#' @export
unwrap_brms_fit <- function(name, seed, iter, warmup, fit_call,
                            data = NULL) {
  fit <- unwrap_load_fit_cache(name, seed, iter, warmup, data = data)
  if (is.null(fit)) {
    fit <- fit_call()
    unwrap_save_fit_cache(name, fit, seed, iter, warmup, data = data)
  }
  fit
}

# NUTS divergences. Stan keeps the per-iteration divergent__ flag among
# the sampler parameters (an attribute of each chain in the stanfit, for
# the rstan and cmdstanr backends alike), not as a draw column, so read it
# with brms::nuts_params(), which excludes warmup.
#' Count NUTS divergences in a brms fit
#'
#' Sums the post-warmup `divergent__` sampler flag over all chains.
#'
#' @param fit A brms fit, or a data frame in the long format returned by
#'   [brms::nuts_params()] (columns `Parameter` and `Value`).
#' @return The number of divergent transitions, or `NA` when the fit
#'   carries no sampler parameters (for example a fit with no draws).
#' @seealso [diagnose_fit()]
#' @export
count_divergences <- function(fit) {
  params <- if (is.data.frame(fit)) fit else
    tryCatch(brms::nuts_params(fit), error = function(e) NULL)
  if (is.null(params) || !all(c("Parameter", "Value") %in% names(params))) {
    return(NA_real_)
  }
  flags <- params$Value[as.character(params$Parameter) == "divergent__"]
  if (!length(flags)) return(NA_real_)
  sum(flags)
}

# Convergence diagnostic gate shared by the examples. The R-hat and ESS
# values are the primary convergence checks; divergences are reported
# alongside them and kept as the "divergences" attribute of the result.
#' Convergence diagnostics for a brms fit
#'
#' Prints the number of NUTS divergences and returns mean, SD, R-hat and
#' bulk ESS for every `b_`, `sd_`, `r_` and `kmu_` parameter. Parameters
#' named in `circular_parameters` are summarised on the circle, with
#' [circular_rhat()]. With `gate = TRUE` it stops when there is a
#' divergence, an R-hat of 1.01 or more, or a bulk ESS of 400 or less.
#'
#' @param fit A brms fit.
#' @param circular_parameters Names of angular parameters, such as
#'   `"b_Intercept"`.
#' @param parameters Names of the parameters to check, instead of all of
#'   the ones above.
#' @param gate Stop when the fit has not converged.
#' @return A data frame with one row per parameter, with the divergence
#'   count from [count_divergences()] in its `"divergences"` attribute.
#' @export
diagnose_fit <- function(fit, circular_parameters = character(), parameters = NULL,
                         gate = FALSE) {
  divergences <- count_divergences(fit)
  if (is.na(divergences)) {
      cat("Divergences: no sampler parameters in this fit object.\n")
  } else {
      cat("Divergences:", divergences, "\n")
  }
  draws_array <- posterior::as_draws_array(fit)
  if (is.null(parameters)) {
    available <- posterior::variables(draws_array)
    parameters <- available[grepl("^(b_|sd_|r_|kmu_)", available)]
  }
  stopifnot(length(parameters) > 0L)
  # Preserve iteration x chain shape: flattening loses between-chain
  # information and would make the R-hat/ESS checks misleading.
  out <- do.call(rbind, lapply(parameters, function(p) parameter_diagnostics(
    p, posterior::extract_variable_matrix(draws_array, p), p %in% circular_parameters)))
  out$rhat <- round(out$rhat, 4)
  out$ess_bulk <- round(out$ess_bulk, 1)
  if (gate) {
    stopifnot(is.na(divergences) || divergences == 0,
      all(is.finite(out$rhat)), all(out$rhat < 1.01),
      all(is.finite(out$ess_bulk)), all(out$ess_bulk > 400))
  }
  attr(out, "divergences") <- divergences
  out
}

# Mean, SD, R-hat and bulk ESS of one parameter's iteration x chain matrix,
# on the circle when `angular`.
parameter_diagnostics <- function(name, x, angular = FALSE) {
  stopifnot(is.matrix(x), all(is.finite(x)))
  data.frame(parameter = name,
    mean = if (angular) circ_mean(x) else mean(x),
    sd = if (angular) circ_sd(x) else sd(as.numeric(x)),
    rhat = if (angular) circular_rhat(x) else posterior::rhat(x),
    ess_bulk = posterior::ess_bulk(if (angular) mod_circular(x - circ_mean(x)) else x),
    row.names = NULL, check.names = FALSE)
}

# --- Leave-one-group-out with integrated group effects ------------------------
# R twin of unwrap.inference.group_marginal_log_likelihood /
# loo_group_marginal / compare_group_loo. A group (individual,
# track, recording) is scored as a new group: its own direction offset b and
# concentration offset a are integrated over their population distributions,
# and PSIS reweights the full-data posterior towards the fit without it.

# log(I0(x)) for x >= 0. besselI() returns 0 above 1e5, so x above 50 uses
# the asymptotic series (error below 1e-13).
log_i0 <- function(x) {
  large <- !is.na(x) & x > 50
  out <- x
  out[!large] <- log(besselI(x[!large], 0, expon.scaled = TRUE)) + x[!large]
  y <- 1 / (8 * x[large])
  out[large] <- x[large] - 0.5 * log(2 * pi * x[large]) +
    log1p(y * (1 + y * (9 / 2 + y * (75 / 2 + y * (3675 / 8 + y * (59535 / 8 + y * 2401245 / 16))))))
  out
}

# Gauss-Hermite nodes and log weights for E[f(z)], z ~ Normal(0, 1)
# (Golub-Welsch on the probabilists' Hermite recurrence).
gauss_hermite_normal <- function(n_nodes) {
  n <- as.integer(n_nodes)
  if (n == 1L) return(list(z = 0, logw = 0))
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  J[cbind(seq_len(n - 1L), 2:n)] <- off
  J[cbind(2:n, seq_len(n - 1L))] <- off
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(z = e$values[o], logw = log(e$vectors[1, o]^2))
}

log_sum_exp_rows <- function(m) {
  mx <- apply(m, 1, max)
  mx + log(rowSums(exp(m - mx)))
}

# k = link(x) with its first and second derivatives, analytic for softplus
# and exp, numerical for any other link.
link_derivs <- function(kappa_link) {
  if (identical(kappa_link, softplus)) {
    function(x) { s <- plogis(x); list(k = softplus(x), d1 = s, d2 = s * (1 - s)) }
  } else if (identical(kappa_link, exp)) {
    function(x) { k <- exp(pmin(x, 700)); list(k = k, d1 = k, d2 = k) }
  } else {
    function(x, h = 1e-4) {
      k <- kappa_link(x); kp <- kappa_link(x + h); km <- kappa_link(x - h)
      list(k = k, d1 = (kp - km) / (2 * h), d2 = (kp - 2 * k + km) / h^2)
    }
  }
}

# Elementwise log(exp(a) + exp(b)), with -Inf on both sides giving -Inf.
log_add_exp <- function(a, b) {
  m <- pmax(a, b)
  out <- m + log1p(exp(-abs(a - b)))
  bad <- !is.finite(m)
  out[bad] <- m[bad]
  out
}

# The two highest local maxima of a coarse scan (a list of S x G matrices,
# one per scan point) and the lowest point between them, per cell, with
# which.max / which.min tie-breaking (first index). Streams over the scan
# points, so no cell-by-cell apply().
scan_two_modes <- function(scan) {
  Z <- length(scan)
  dims <- dim(scan[[1]])
  ranked <- vector("list", Z)
  first <- matrix(1L, dims[1], dims[2])
  best <- matrix(-Inf, dims[1], dims[2])
  for (i in seq_len(Z)) {
    v <- scan[[i]]
    pk <- if (Z == 1L) TRUE else if (i == 1L) v >= scan[[2]] else if (i == Z)
      v >= scan[[Z - 1L]] else v >= scan[[i - 1L]] & v >= scan[[i + 1L]]
    r <- v
    r[!pk] <- -Inf
    ranked[[i]] <- r
    up <- r > best
    best[up] <- r[up]
    first[up] <- i
  }
  second <- matrix(1L, dims[1], dims[2])
  best2 <- matrix(-Inf, dims[1], dims[2])
  for (i in seq_len(Z)) {
    r <- ranked[[i]]
    r[first == i] <- -Inf
    up <- r > best2
    best2[up] <- r[up]
    second[up] <- i
  }
  has_second <- is.finite(best2)
  second[!has_second] <- first[!has_second]
  lo <- pmin(first, second)
  hi <- pmax(first, second)
  valley <- matrix(1L, dims[1], dims[2])
  low <- matrix(Inf, dims[1], dims[2])
  for (i in seq_len(Z)) {
    v <- scan[[i]]
    v[!(i > lo & i < hi)] <- Inf
    dn <- v < low
    low[dn] <- v[dn]
    valley[dn] <- i
  }
  list(first = first, second = second, has_second = has_second,
       any_between = hi - lo > 1L, valley = valley)
}

# Adaptive quadrature over a Normal concentration offset a ~ N(0, sd_a^2)
# (the R twin of unwrap.inference._adaptive_group_ll for one dimension).
# Units u are observations (w = 1, the default) or whole groups with their
# sufficient statistics: cos_r, sin_r (S x U) are the unit's sums of
# cos(y - mu) and sin(y - mu), eta (S x U) its linear predictor and w (length
# U) its number of observations, so a unit contributes
# k cos_r - w (log 2 pi + log I0(k)). codes maps units to groups and gsum
# sums an S x U matrix into S x G.
adaptive_concentration_ll <- function(cos_r, sin_r, eta, codes, sd_a, kb,
                                      kappa_link, gsum, step, reach,
                                      max_iter = 60, w = NULL) {
  S <- nrow(eta)
  G <- max(codes)
  ld <- link_derivs(kappa_link)
  identity_codes <- length(codes) == G && all(codes == seq_len(G))
  expand <- if (identity_codes) function(a) a else function(a) a[, codes, drop = FALSE]
  wmul <- if (is.null(w) || all(w == 1)) function(m) m else {
    W <- rep(as.numeric(w), each = S)
    function(m) m * W
  }
  log_2pi <- log(2 * pi)
  prec <- 1 / sd_a^2                                   # length S
  value <- function(a) {
    k <- ld(eta + expand(a))$k
    norm <- -gsum(wmul(log_2pi + log_i0(k)))
    ll <- if (is.null(kb)) norm + gsum(k * cos_r) else {
      C <- gsum(k * cos_r) + kb
      norm + log_i0(sqrt(C^2 + gsum(k * sin_r)^2)) - log_i0(kb)
    }
    ll <- ll - 0.5 * a^2 * prec - 0.5 * log(2 * pi / prec)
    ll[!is.finite(ll)] <- -Inf
    ll
  }
  ratio <- function(k) {
    A <- besselI(k, 1, expon.scaled = TRUE) / besselI(k, 0, expon.scaled = TRUE)
    dA <- 1 - A / k - A^2
    small <- !(k > 1e-6)
    dA[small] <- 0.5
    list(A = A, dA = dA)
  }
  derivs <- function(a) {
    l <- ld(eta + expand(a))
    r <- ratio(l$k)
    if (is.null(kb)) {
      res <- cos_r - wmul(r$A)
      g <- gsum(res * l$d1)
      h <- gsum(res * l$d2 - wmul(r$dA * l$d1^2))
    } else {
      g <- -gsum(wmul(r$A * l$d1))
      h <- -gsum(wmul(r$A * l$d2 + r$dA * l$d1^2))
      C <- gsum(l$k * cos_r) + kb
      Sn <- gsum(l$k * sin_r)
      R <- pmax(sqrt(C^2 + Sn^2), 1e-300)
      dC <- gsum(l$d1 * cos_r); dS <- gsum(l$d1 * sin_r)
      d2C <- gsum(l$d2 * cos_r); d2S <- gsum(l$d2 * sin_r)
      dR <- (C * dC + Sn * dS) / R
      d2R <- (dC^2 + C * d2C + dS^2 + Sn * d2S - dR^2) / R
      rR <- ratio(R)
      g <- g + rR$A * dR
      h <- h + rR$dA * dR^2 + rR$A * d2R
    }
    g <- g - a * prec
    h <- h - prec
    # Far from the mode the sums can overflow; fall back on the prior there.
    bad <- !is.finite(g) | !is.finite(h)
    if (any(bad)) {
      g[bad] <- (-a * prec)[bad]
      h[bad] <- matrix(-prec, nrow(a), ncol(a))[bad]
    }
    list(g = g, h = h)
  }
  floor <- 1e-3 * prec
  # Damped Newton's method for a mode of every (draw, group), from a: a cell
  # whose step does not increase the integrand retries with a quarter of the
  # step.
  newton <- function(a) {
    f <- value(a)
    t <- matrix(1, S, G)
    active <- matrix(TRUE, S, G)
    for (it in seq_len(max_iter)) {
      d <- derivs(a)
      lam <- pmax(-d$h, floor)
      dirn <- d$g / lam
      # Trust region: no step longer than 4 prior SDs.
      dirn <- pmax(pmin(dirn, 4 * sd_a), -4 * sd_a)
      active <- active & (d$g * dirn > 1e-10)
      if (!any(active)) break
      prop <- a + active * t * dirn
      f_new <- value(prop)
      ok <- active & (f_new >= f - 1e-9 * (1 + abs(f)))
      a[ok] <- prop[ok]
      f[ok] <- f_new[ok]
      t <- ifelse(ok, pmin(1, 2 * t), ifelse(active, 0.25 * t, t))
      active <- active & (t > 1e-12)
    }
    list(a = a, lam = pmax(-derivs(a)$h, floor))
  }
  # The integrand can have two modes: a group heading against its predicted
  # direction is explained either by kappa -> 0 or, with a direction offset,
  # by a high kappa about the flipped direction. A coarse scan over +-7
  # prior SDs finds the two highest peaks, Newton's method refines each, and
  # each mode integrates its share under a smooth split at the valley.
  zs <- seq(-7, 7, length.out = 57)
  pk <- scan_two_modes(lapply(zs, function(z) value(matrix(sd_a * z, S, G))))
  m1 <- newton(matrix(sd_a * zs[pk$first], S, G))
  candidates <- pk$has_second & pk$any_between
  valley <- matrix(sd_a * zs[pk$valley], S, G)
  if (any(candidates)) {
    m2 <- newton(matrix(sd_a * zs[pk$second], S, G))
    two <- candidates & ((m1$a - valley) * (m2$a - valley) < 0)
  } else {
    two <- matrix(FALSE, S, G)
  }
  # The weight must be ~1 at each mode, so the split is sharp next to the
  # distances to the valley; a finer step resolves it where needed.
  h <- step * (if (any(two)) 0.4 else 1)
  contribution <- function(m, first_mode) {
    tau <- 1 / sqrt(m$lam)
    r <- max((reach * sd_a + abs(m$a)) / tau)
    r <- min(max(r, 4), 1e5)
    i_max <- ceiling(asinh(r) / h)
    tt <- h * seq(-i_max, i_max)
    sgn <- ifelse(m$a < valley, 1, -1)
    width <- if (any(two)) pmax(pmin(abs(m1$a - valley), abs(m2$a - valley)) / 20, 1e-12)
    acc <- matrix(-Inf, S, G)
    for (ti in tt) {
      node <- m$a + tau * sinh(ti)
      v <- value(node) + log(h * cosh(ti))
      if (any(two)) {
        part <- -softplus(-sgn * (valley - node) / width)
        v <- if (first_mode) ifelse(two, v + part, v) else ifelse(two, v + part, -Inf)
      }
      acc <- log_add_exp(acc, v)
    }
    log(tau) + acc
  }
  c1 <- contribution(m1, TRUE)
  if (!any(two)) return(c1)
  log_add_exp(c1, contribution(m2, FALSE))
}

# Scrambled Sobol points (n x d, n a power of 2, d <= 8): Joe and Kuo's
# direction numbers (new-joe-kuo-6.21201), a random linear matrix scramble
# and a random digital shift (Matousek 1998), 30 bits. The R twin of the
# points scipy.stats.qmc.Sobol(scramble = TRUE) gives the Python QMC rule;
# the two use different random scrambles, so they agree in distribution, not
# point for point. The global random number stream is left untouched.
sobol_points <- function(n, d, seed) {
  B <- 30L
  # (s, a, m_1..m_s) of dimensions 2 to 8
  jk <- list(c(1, 0, 1), c(2, 1, 1, 3), c(3, 1, 1, 3, 1), c(3, 2, 1, 1, 1),
             c(4, 1, 1, 1, 3, 3), c(4, 4, 1, 3, 5, 13), c(5, 2, 1, 1, 5, 5, 17))
  if (d > length(jk) + 1L) stop("sobol_points supports up to 8 dimensions")
  m_bits <- as.integer(ceiling(log2(max(n, 2))))
  if (2^m_bits != n) stop("n must be a power of 2")
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  to_bits <- function(v) as.integer(rev(intToBits(v)[seq_len(B)]))   # MSB first
  from_bits <- function(b) sum(b * 2^(rev(seq_len(B)) - 1))
  out <- matrix(0, n, d)
  for (j in seq_len(d)) {
    m <- numeric(B)
    if (j == 1L) {
      m[] <- 1
    } else {
      p <- jk[[j - 1L]]
      sdeg <- p[1]; a <- p[2]
      m[seq_len(sdeg)] <- p[-(1:2)]
      if (B > sdeg) for (k in (sdeg + 1):B) {
        v <- bitwXor(as.integer(m[k - sdeg] * 2^sdeg), as.integer(m[k - sdeg]))
        if (sdeg > 1) for (i in seq_len(sdeg - 1)) {
          if (bitwAnd(bitwShiftR(as.integer(a), sdeg - 1 - i), 1L))
            v <- bitwXor(v, as.integer(m[k - i] * 2^i))
        }
        m[k] <- v
      }
    }
    v <- as.integer(m * 2^(B - seq_len(B)))       # direction numbers
    # Linear matrix scramble: a random lower-triangular binary matrix with
    # a unit diagonal applied to each direction number's bits.
    L <- matrix(0L, B, B)
    L[lower.tri(L)] <- sample(0:1, B * (B - 1) / 2, replace = TRUE)
    diag(L) <- 1L
    v <- vapply(v, function(x) as.integer(from_bits((L %*% to_bits(x)) %% 2)), 1L)
    shift <- as.integer(from_bits(sample(0:1, B, replace = TRUE)))
    x <- integer(n)
    cur <- 0L
    for (i in seq_len(n - 1L)) {
      c <- 1L                                        # lowest zero bit of i - 1
      k <- i - 1L
      while (bitwAnd(k, 1L) == 1L) { k <- bitwShiftR(k, 1L); c <- c + 1L }
      cur <- bitwXor(cur, v[c])
      x[i + 1L] <- cur
    }
    out[, j] <- bitwXor(x, shift) / 2^B
  }
  out
}

# Points of the defensive QMC rule (unwrap.inference._qmc_points):
# Student-t (df) points for each of n_modes modes, each from its own
# scrambled Sobol sequence, and standard normal points for the prior part.
qmc_points <- function(n_points, d, df, seed, n_modes) {
  m <- as.integer(ceiling(log2(max(n_points, 8))))
  m_t <- m - as.integer(ceiling(log2(n_modes)))
  clip <- function(q) pmin(pmax(q, 1e-12), 1 - 1e-12)
  t_parts <- lapply(seq_len(n_modes), function(i) {
    q <- clip(sobol_points(2^m_t, d + 1L, seed + 1L + i))
    qnorm(q[, seq_len(d), drop = FALSE]) * sqrt(df / qchisq(q[, d + 1L], df))
  })
  list(t = t_parts, prior = qnorm(clip(sobol_points(2^(m - 2L), d, seed + 1L))))
}

# log of the group integral by defensive importance sampling (twin of
# unwrap.inference._defensive_qmc): the proposal mixes a Student-t on each
# mode (theta = mode + L u, from the curvature there) with n_points points
# and the population distribution N(0, diag(sd^2)) with a quarter as many,
# so the prior part keeps the estimate sound when the integrand has mass
# away from the modes found and the modes keep it precise when the
# likelihood is narrow (Hesterberg 1995; Owen and Zhou 2000). value() is the
# log integrand at an S x G x d array of nodes.
defensive_qmc_ll <- function(value, modes, sd, n_points, d, df = 3, seed = 0L) {
  pts <- qmc_points(n_points, d, df, seed, length(modes))
  S <- nrow(sd)
  G <- dim(modes[[1]]$theta)[2]
  sl <- function(a, ...) matrix(a[, , ...], S, G)
  n_t <- sum(vapply(pts$t, nrow, 1L))
  n_p <- nrow(pts$prior)
  log_share_t <- log(n_t / (n_t + n_p))
  log_share_p <- log(n_p / (n_t + n_p))
  log_t_const <- lgamma((df + d) / 2) - lgamma(df / 2) - 0.5 * d * log(df * pi)
  comps <- lapply(modes, function(m) {
    L <- m$V
    for (i in seq_len(d)) for (j in seq_len(d)) L[, , i, j] <- sl(m$V, i, j) / sqrt(sl(m$lam, j))
    list(theta = m$theta, L = L, V = m$V, lam = m$lam,
         ldet = -0.5 * apply(log(m$lam), c(1, 2), sum))
  })
  log_prior_c <- -0.5 * d * log(2 * pi) - rowSums(log(sd))
  log_q <- function(node) {
    lp <- log_prior_c
    for (i in seq_len(d)) lp <- lp - 0.5 * (sl(node, i) / sd[, i])^2
    lt <- NULL
    for (cp in comps) {
      # u = diag(sqrt(lam)) V' (node - theta)
      q2 <- 0
      for (k in seq_len(d)) {
        acc <- 0
        for (i in seq_len(d)) acc <- acc + sl(cp$V, i, k) * (sl(node, i) - sl(cp$theta, i))
        q2 <- q2 + sl(cp$lam, k) * acc^2
      }
      v <- log_t_const - 0.5 * (df + d) * log1p(q2 / df) - cp$ldet
      lt <- if (is.null(lt)) v else log_add_exp(lt, v)
    }
    lt <- lt - log(length(comps))
    log_add_exp(lp + log_share_p, lt + log_share_t)
  }
  acc <- matrix(-Inf, S, G)
  add <- function(node) {
    v <- value(node) - log_q(node)
    v[is.nan(v)] <- -Inf
    acc <<- log_add_exp(acc, v)
  }
  for (c in seq_along(comps)) {
    cp <- comps[[c]]
    u_all <- pts$t[[c]]
    for (r in seq_len(nrow(u_all))) {
      u <- u_all[r, ]
      node <- cp$theta
      for (i in seq_len(d)) {
        acc_i <- sl(node, i)
        for (j in seq_len(d)) acc_i <- acc_i + sl(cp$L, i, j) * u[j]
        node[, , i] <- acc_i
      }
      add(node)
    }
  }
  for (r in seq_len(n_p)) {
    node <- array(0, c(S, G, d))
    for (i in seq_len(d)) node[, , i] <- pts$prior[r, i] * sd[, i]
    add(node)
  }
  acc - log(n_t + n_p)
}

# Largest concentration at which a node of the adaptive group integral is
# evaluated (unwrap.inference._KAPPA_MAX): beyond it k cos(.) and log I0(k)
# cancel to within rounding, so the sum is noise that can come out hugely
# positive, while the true log-likelihood there is far below anything that
# matters. Such nodes are dropped.
KAPPA_MAX_NODE <- 1e8

# Adaptive quadrature over d independent Normal concentration effects
# theta ~ N(0, diag(sd^2)) (an intercept and/or slopes, X[, j] the covariate
# of effect j), the R twin of unwrap.inference._adaptive_group_ll: Newton's
# method for each draw's and group's mode, then adaptive Gauss-Hermite with
# n_nodes per dimension (rule = "gauss_hermite") or the sinh-mapped
# trapezoid rule (rule = "sinh") on theta = mode + L u, L from the curvature
# at the mode, or defensive importance sampling with n_qmc randomized
# quasi-Monte Carlo points (rule = "qmc", defensive_qmc_ll), whose cost does
# not grow with d. The first effect is scanned for a second mode, as in
# adaptive_concentration_ll.
adaptive_effects_ll <- function(cos_r, sin_r, eta, X, codes, sd, kb, kappa_link,
                                gsum, rule, n_nodes, step, reach, max_iter = 60,
                                n_qmc = 1024L) {
  S <- nrow(eta)
  G <- max(codes)
  d <- ncol(X)
  SG <- S * G
  sl <- function(a, ...) matrix(a[, , ...], S, G)     # one S x G slice
  ld <- link_derivs(kappa_link)
  prec <- 1 / sd^2                                     # S x d
  log_prior_norm <- -0.5 * rowSums(log(2 * pi * sd^2))  # length S
  Xr <- lapply(seq_len(d), function(j) matrix(X[, j], S, nrow(X), byrow = TRUE))
  XX <- lapply(seq_len(d), function(i) lapply(seq_len(d), function(j) Xr[[i]] * Xr[[j]]))
  # theta: S x G x d array; returns the S x n linear predictor
  lin <- function(theta) {
    x <- eta
    for (j in seq_len(d)) x <- x + sl(theta, j)[, codes, drop = FALSE] * Xr[[j]]
    x
  }
  value <- function(theta) {
    k <- ld(lin(theta))$k
    norm <- -gsum(log(2 * pi) + log_i0(k))
    ll <- if (is.null(kb)) norm + gsum(k * cos_r) else {
      C <- gsum(k * cos_r) + kb
      norm + log_i0(sqrt(C^2 + gsum(k * sin_r)^2)) - log_i0(kb)
    }
    for (j in seq_len(d)) ll <- ll - 0.5 * sl(theta, j)^2 * prec[, j]
    ll <- ll + log_prior_norm
    ll[!is.finite(ll) | gsum(1 * (k > KAPPA_MAX_NODE)) > 0] <- -Inf
    ll
  }
  ratio <- function(k) {
    A <- besselI(k, 1, expon.scaled = TRUE) / besselI(k, 0, expon.scaled = TRUE)
    list(A = A, dA = ifelse(k > 1e-6, 1 - A / k - A^2, 0.5))
  }
  # gradient (S x G x d) and Hessian (S x G x d x d) of the log integrand
  derivs <- function(theta) {
    l <- ld(lin(theta))
    r <- ratio(l$k)
    g <- array(0, c(S, G, d))
    H <- array(0, c(S, G, d, d))
    if (is.null(kb)) {
      gu <- (cos_r - r$A) * l$d1
      hu <- (cos_r - r$A) * l$d2 - r$dA * l$d1^2
      for (i in seq_len(d)) {
        g[, , i] <- gsum(gu * Xr[[i]])
        for (j in seq_len(i)) H[, , i, j] <- H[, , j, i] <- gsum(hu * XX[[i]][[j]])
      }
    } else {
      C <- gsum(l$k * cos_r) + kb
      Sn <- gsum(l$k * sin_r)
      R <- pmax(sqrt(C^2 + Sn^2), 1e-300)
      rR <- ratio(R)
      gu <- r$A * l$d1
      hu <- r$A * l$d2 + r$dA * l$d1^2
      c1 <- l$d1 * cos_r; s1 <- l$d1 * sin_r
      c2 <- l$d2 * cos_r; s2 <- l$d2 * sin_r
      dC <- lapply(seq_len(d), function(i) gsum(c1 * Xr[[i]]))
      dS <- lapply(seq_len(d), function(i) gsum(s1 * Xr[[i]]))
      dR <- lapply(seq_len(d), function(i) (C * dC[[i]] + Sn * dS[[i]]) / R)
      for (i in seq_len(d)) {
        g[, , i] <- -gsum(gu * Xr[[i]]) + rR$A * dR[[i]]
        for (j in seq_len(i)) {
          d2C <- gsum(c2 * XX[[i]][[j]])
          d2S <- gsum(s2 * XX[[i]][[j]])
          d2R <- (dC[[i]] * dC[[j]] + C * d2C + dS[[i]] * dS[[j]] + Sn * d2S -
                  dR[[i]] * dR[[j]]) / R
          H[, , i, j] <- H[, , j, i] <- -gsum(hu * XX[[i]][[j]]) +
            rR$dA * dR[[i]] * dR[[j]] + rR$A * d2R
        }
      }
    }
    for (i in seq_len(d)) {
      g[, , i] <- sl(g, i) - sl(theta, i) * prec[, i]
      H[, , i, i] <- sl(H, i, i) - prec[, i]
    }
    # Far from the mode the sums can overflow; fall back on the prior there.
    bad <- !(apply(is.finite(g), c(1, 2), all) & apply(is.finite(H), c(1, 2), all))
    if (any(bad)) {
      for (i in seq_len(d)) {
        g[, , i][bad] <- (-sl(theta, i) * prec[, i])[bad]
        for (j in seq_len(d)) {
          H[, , i, j][bad] <- if (i == j) matrix(-prec[, i], S, G)[bad] else 0
        }
      }
    }
    list(g = g, H = H)
  }
  floor <- matrix(1e-3 * apply(prec, 1, min), S, G)
  # eigenvalues (clipped below) and eigenvectors of -H for every cell
  precision <- function(H) {
    Hm <- array(H, c(SG, d, d))
    fl <- as.vector(floor)
    lam <- matrix(0, SG, d)
    V <- array(0, c(SG, d, d))
    for (c in seq_len(SG)) {
      e <- eigen(-Hm[c, , ], symmetric = TRUE)
      lam[c, ] <- pmax(e$values, fl[c])
      V[c, , ] <- e$vectors
    }
    list(lam = array(lam, c(S, G, d)), V = array(V, c(S, G, d, d)))
  }
  newton <- function(theta) {
    f <- value(theta)
    t <- matrix(1, S, G)
    active <- matrix(TRUE, S, G)
    for (it in seq_len(max_iter)) {
      dv <- derivs(theta)
      p <- precision(dv$H)
      # dirn = V diag(1 / lam) V' g, clipped to 4 prior SDs per effect
      w <- array(0, c(S, G, d))
      for (k in seq_len(d)) {
        acc <- 0
        for (i in seq_len(d)) acc <- acc + sl(p$V, i, k) * sl(dv$g, i)
        w[, , k] <- acc / sl(p$lam, k)
      }
      dirn <- array(0, c(S, G, d))
      decrement <- 0
      for (i in seq_len(d)) {
        acc <- 0
        for (k in seq_len(d)) acc <- acc + sl(p$V, i, k) * sl(w, k)
        lim <- matrix(4 * sd[, i], S, G)
        dirn[, , i] <- pmax(pmin(acc, lim), -lim)
        decrement <- decrement + sl(dv$g, i) * sl(dirn, i)
      }
      active <- active & (decrement > 1e-10)
      if (!any(active)) break
      prop <- theta + as.vector(ifelse(active, t, 0)) * dirn
      f_new <- value(prop)
      ok <- active & (f_new >= f - 1e-9 * (1 + abs(f)))
      theta[rep(ok, d)] <- prop[rep(ok, d)]
      f <- ifelse(ok, f_new, f)
      t <- ifelse(ok, pmin(1, 2 * t), ifelse(active, 0.25 * t, t))
      active <- active & (t > 1e-12)
    }
    c(list(theta = theta), precision(derivs(theta)$H))
  }
  at_first <- function(a1) {
    th <- array(0, c(S, G, d))
    th[, , 1] <- a1
    th
  }
  # Scan the first effect for a second mode (see adaptive_concentration_ll).
  zs <- seq(-7, 7, length.out = 57)
  pk <- scan_two_modes(lapply(zs, function(z) value(at_first(matrix(sd[, 1] * z, S, G)))))
  modes <- list(newton(at_first(matrix(sd[, 1] * zs[pk$first], S, G))),
                newton(at_first(matrix(sd[, 1] * zs[pk$second], S, G))))
  a1 <- sl(modes[[1]]$theta, 1)
  a2 <- sl(modes[[2]]$theta, 1)
  valley <- matrix(sd[, 1] * zs[pk$valley], S, G)
  two <- pk$has_second & pk$any_between & ((a1 - valley) * (a2 - valley) < 0)
  width <- pmax(pmin(abs(a1 - valley), abs(a2 - valley)) / 20, 1e-12)
  if (rule == "qmc") return(defensive_qmc_ll(value, modes, sd, n_qmc, d))
  lae <- log_add_exp
  contribution <- function(m, first_mode) {
    if (rule == "sinh") {
      r <- max((reach * apply(sd, 1, max) + apply(abs(m$theta), c(1, 2), max)) *
                 sqrt(apply(m$lam, c(1, 2), max)))
      h <- step * (if (any(two)) 0.4 else 1)
      tmax <- asinh(min(max(r, 4), 1e5))
      i_max <- ceiling(tmax / h)
      tt <- h * seq(-i_max, i_max)
      u1 <- sinh(tt)
      lw1 <- log(h * cosh(tt))
    } else if (rule == "gauss_hermite") {
      gh <- gauss_hermite_normal(n_nodes + (if (any(two)) 4 else 0))
      u1 <- gh$z
      lw1 <- gh$logw + 0.5 * gh$z^2 + 0.5 * log(2 * pi)
    } else stop("unknown rule ", rule)
    # theta = mode + L u with L = V diag(1 / sqrt(lam))
    L <- m$V
    for (i in seq_len(d)) for (j in seq_len(d)) L[, , i, j] <- sl(m$V, i, j) / sqrt(sl(m$lam, j))
    log_det_L <- -0.5 * apply(log(m$lam), c(1, 2), sum)
    sgn <- ifelse(sl(m$theta, 1) < valley, 1, -1)
    grid <- as.matrix(expand.grid(rep(list(seq_along(u1)), d)))
    acc <- matrix(-Inf, S, G)
    for (q in seq_len(nrow(grid))) {
      u <- u1[grid[q, ]]
      node <- m$theta
      for (i in seq_len(d)) for (j in seq_len(d)) node[, , i] <- sl(node, i) + sl(L, i, j) * u[j]
      v <- value(node) + sum(lw1[grid[q, ]])
      z <- -sgn * (valley - sl(node, 1)) / width
      part <- ifelse(z > 0, -z - log1p(exp(-z)), -log1p(exp(z)))
      acc <- lae(acc, ifelse(two, v + part, if (first_mode) v else -Inf))
    }
    log_det_L + acc
  }
  c1 <- contribution(modes[[1]], TRUE)
  c2 <- contribution(modes[[2]], FALSE)
  lae(c1, c2)
}

# S x G log-likelihood of each group with its own offsets integrated out.
# y, group: length n. mu, eta: S x n matrices (or length-n vectors) of the
# mean direction and the concentration linear predictor *without* the
# group's offsets, e.g. posterior_linpred(fit, dpar = "mu",
# re_formula = NA) and posterior_linpred(fit, dpar = "kappa",
# re_formula = NA). direction_kappa: von Mises direction offset
# b ~ VonMises(0, direction_kappa), integrated in closed form.
# direction_sigma: Normal direction offset, b ~ Normal(0, direction_sigma).
# concentration_sigma: Normal offset on eta (brms's sd_<group>__kappa_Intercept).
# concentration_slopes: list of independent Normal group slopes on eta, each
# list(sigma = <length-S SDs>, x = <length-n covariate>) (or an unnamed
# pair), adding c * x with c ~ Normal(0, sigma) (brms's
# sd_<group>__kappa_<x>), integrated jointly with concentration_sigma.
# method = "adaptive" (default) integrates the concentration effects around
# the mode of each draw's and group's integrand, on the scale of the
# curvature there (adaptive quadrature; Liu and Pierce 1994): Newton's
# method finds the mode, then with one effect a trapezoid rule on
# a = mode + scale * sinh(t) with spacing `step` in t reaching `reach` prior
# SDs, and with slopes adaptive Gauss-Hermite with n_nodes per dimension
# (5 to 7 suffice). method = "gauss_hermite" is the earlier rule, n_nodes
# Gauss-Hermite nodes per dimension spread over the prior, which needs many
# nodes for groups with many observations. A Normal direction offset always
# uses n_nodes-point Gauss-Hermite. Each scale is a length-S vector (or a
# scalar). Draws are processed `chunk` at a time, on `cores` forked
# processes (Unix only). When mu and eta are constant within each group and
# there are no slopes, each group is reduced to its count and its sums of
# cos y and sin y first, which is exact and makes the integral cost depend
# on the number of groups, not observations. Columns are the sorted unique
# groups.
#' Leave-one-group-out cross-validation with group effects integrated out
#'
#' Scores each group (animal, track, recording) as a new group: its
#' direction and concentration offsets are integrated over their
#' population distributions, and Pareto smoothed importance sampling
#' reweights the full-data posterior towards the fit without it. The R
#' twin of `unwrap.inference.loo_group_marginal` and friends.
#'
#' `group_marginal_log_lik()` returns the draws-by-groups log-likelihood.
#' `loo_group_marginal()` runs PSIS on it and lists the groups whose
#' Pareto k is above `threshold` in `needs_refit`. `compare_group_loo()`
#' ranks named `loo_group_marginal()` results, best first, with paired
#' differences across groups.
#'
#' @param y Response angles (radians), length n.
#' @param group Group labels, length n.
#' @param mu Mean direction without the group's offsets, an S x n matrix
#'   (or a length-n vector), e.g. `posterior_linpred(fit, dpar = "mu",
#'   re_formula = NA)`.
#' @param eta Concentration linear predictor without the group's offsets,
#'   S x n. For `loo_group_marginal()` give either `eta` or `kappa`.
#' @param kappa Concentration, converted to `eta` with the inverse
#'   softplus.
#' @param direction_kappa Concentration of a von Mises direction offset,
#'   integrated in closed form (length S or scalar).
#' @param direction_sigma SD of a Normal direction offset.
#' @param concentration_sigma SD of a Normal offset on `eta`
#'   (brms's `sd_<group>__kappa_Intercept`).
#' @param concentration_slopes List of group slopes on `eta`, each
#'   `list(sigma = <length-S SDs>, x = <length-n covariate>)`.
#' @param kappa_link Inverse link for `kappa`.
#' @param n_nodes Gauss-Hermite nodes per dimension.
#' @param method `"adaptive"` (default) or `"gauss_hermite"`.
#' @param step,reach Spacing and reach (in prior SDs) of the adaptive
#'   trapezoid rule.
#' @param chunk Draws processed at a time. When `mu` and `eta` are constant
#'   within each group (and there are no slopes), each group is reduced to
#'   its count and its sums of `cos(y)` and `sin(y)`, which is exact, and
#'   the chunk is enlarged to match.
#' @param cores Number of forked processes the chunks run on
#'   ([parallel::mclapply()], Unix only; 1 runs them in this process).
#' @param rule Rule of the adaptive method with several concentration
#'   effects: `NULL` (the default) uses the sinh-mapped trapezoid rule for
#'   one effect and adaptive Gauss-Hermite (`n_nodes` per dimension) for
#'   more; `"qmc"` uses defensive importance sampling with `n_qmc`
#'   randomized quasi-Monte Carlo points (Student-t around each mode, plus
#'   the population distribution), whose cost does not grow with the number
#'   of effects.
#' @param n_qmc Points of the `"qmc"` rule (rounded up to a power of 2).
#' @param chain_id Chain of each draw, for [loo::relative_eff()].
#' @param threshold Pareto k above which a group is flagged.
#' @param results Named list of `loo_group_marginal()` results over the
#'   same groups.
#' @return `group_marginal_log_lik()`: an S x G matrix.
#'   `loo_group_marginal()`: a list with `elpd`, `se`, `elpd_i`,
#'   `pareto_k`, `groups`, `needs_refit`, `threshold`, `log_lik` and
#'   `loo`. `compare_group_loo()`: a data frame.
#' @export
group_marginal_log_lik <- function(y, group, mu, eta, direction_kappa = NULL,
                                   direction_sigma = NULL,
                                   concentration_sigma = NULL,
                                   concentration_slopes = NULL,
                                   kappa_link = softplus, n_nodes = 40,
                                   method = c("adaptive", "gauss_hermite"),
                                   step = 0.25, reach = 10, chunk = 256,
                                   cores = 1L, rule = NULL, n_qmc = 1024L) {
  method <- match.arg(method)
  if (!is.null(rule)) rule <- match.arg(rule, c("sinh", "gauss_hermite", "qmc"))
  if (!is.null(direction_kappa) && !is.null(direction_sigma)) {
    stop("give at most one of direction_kappa and direction_sigma")
  }
  n <- length(y)
  stopifnot(length(group) == n)
  labels <- sort(unique(group))
  codes <- match(group, labels)
  G <- length(labels)
  as_mat <- function(a) if (is.matrix(a)) a else matrix(a, nrow = 1)
  mu <- as_mat(mu)
  eta <- as_mat(eta)
  S <- max(nrow(mu), nrow(eta))
  stopifnot(ncol(mu) == n, ncol(eta) == n, nrow(mu) %in% c(1L, S),
            nrow(eta) %in% c(1L, S))
  per_draw <- function(v) if (is.null(v)) NULL else rep_len(as.numeric(v), S)
  kb <- per_draw(direction_kappa)
  sd_b <- per_draw(direction_sigma)
  sd_a <- per_draw(concentration_sigma)
  slopes <- lapply(concentration_slopes, function(sl) {
    sig <- if (!is.null(sl$sigma)) sl$sigma else sl[[1]]
    x <- as.numeric(if (!is.null(sl$x)) sl$x else sl[[2]])
    if (length(x) != n) stop("each slope covariate needs one value per observation")
    list(sigma = per_draw(sig), x = x)
  })
  # Concentration effects: S x d SDs and n x d covariates (1 for the intercept).
  sds <- c(if (!is.null(sd_a)) list(sd_a), lapply(slopes, `[[`, "sigma"))
  X <- do.call(cbind, c(if (!is.null(sd_a)) list(rep(1, n)), lapply(slopes, `[[`, "x")))
  d <- length(sds)
  gh <- gauss_hermite_normal(n_nodes)
  log_2pi <- log(2 * pi)

  # When mu and eta are constant within each group (group-level covariates
  # only, equal to 1e-12 to allow for rounding) and there are no slopes, a
  # group's sums over its observations reduce exactly to its count and its
  # sums of cos y and sin y, so every step below works on S x G matrices
  # instead of S x n (53 times fewer cells on the locust data). Checked a
  # block of draws at a time to bound memory.
  first_obs <- match(seq_len(G), codes)
  constant <- length(slopes) == 0 && all(vapply(list(mu, eta), function(a) {
    rep_obs <- first_obs[codes]
    for (r0 in seq(1, nrow(a), by = 256)) {
      rr <- r0:min(nrow(a), r0 + 255)
      ref <- a[rr, rep_obs, drop = FALSE]
      if (any(abs(a[rr, , drop = FALSE] - ref) > 1e-12 + 1e-12 * abs(ref))) return(FALSE)
    }
    TRUE
  }, TRUE))
  if (constant) {
    w_u <- tabulate(codes, G)
    cy <- as.vector(rowsum(cos(y), codes, reorder = TRUE))
    sy <- as.vector(rowsum(sin(y), codes, reorder = TRUE))
    mu <- mu[, first_obs, drop = FALSE]
    eta <- eta[, first_obs, drop = FALSE]
    X <- X[first_obs, , drop = FALSE]
    unit_codes <- seq_len(G)
    U <- G
    gsum <- function(m) m
    # The same cells per chunk as the per-observation path, within a bound
    # on the S x G x 57 scan of the adaptive rule.
    chunk <- max(chunk, min(floor(chunk * n / G), floor(5e5 / G)))
  } else {
    w_u <- rep(1, n)
    unit_codes <- codes
    U <- n
    # group sums of each row: (S x n) -> (S x G)
    gsum <- function(m) t(rowsum(t(m), codes, reorder = TRUE))
  }
  one_chunk <- function(rows) {
    s <- length(rows)
    m <- mu[if (nrow(mu) == 1L) rep(1L, s) else rows, , drop = FALSE]
    e <- eta[if (nrow(eta) == 1L) rep(1L, s) else rows, , drop = FALSE]
    if (constant) {
      cm <- cos(m); sm <- sin(m)
      Cy <- rep(cy, each = s); Sy <- rep(sy, each = s)
      cos_r <- Cy * cm + Sy * sm
      sin_r <- Sy * cm - Cy * sm
    } else {
      r <- matrix(y, s, n, byrow = TRUE) - m
      cos_r <- cos(r)
      sin_r <- sin(r)
    }
    kb_s <- kb[rows]
    if (method == "adaptive" && d > 0 && is.null(sd_b)) {
      sd_s <- matrix(vapply(sds, function(v) v[rows], numeric(s)), s, d)
      if (d == 1 && length(slopes) == 0) {
        return(adaptive_concentration_ll(cos_r, sin_r, e, unit_codes, sd_s[, 1], kb_s,
                                         kappa_link, gsum, step, reach, w = w_u))
      }
      return(adaptive_effects_ll(cos_r, sin_r, e, X, codes, sd_s, kb_s, kappa_link,
                                 gsum, rule = if (!is.null(rule)) rule else
                                   if (d == 1) "sinh" else "gauss_hermite",
                                 n_nodes = n_nodes, step = step, reach = reach,
                                 n_qmc = n_qmc))
    }
    W <- rep(w_u, each = s)
    # Tensor Gauss-Hermite grid over the concentration effects.
    grid <- if (d > 0) as.matrix(expand.grid(rep(list(seq_along(gh$z)), d))) else
      matrix(integer(0), 1, 0)
    acc <- matrix(-Inf, s, G)
    for (q in seq_len(nrow(grid))) {
      ee <- e
      lw <- 0
      for (j in seq_len(d)) {
        ee <- ee + outer(sds[[j]][rows] * gh$z[grid[q, j]], X[, j])
        lw <- lw + gh$logw[grid[q, j]]
      }
      k <- kappa_link(ee)
      C <- gsum(k * cos_r)
      Sn <- gsum(k * sin_r)
      norm <- -gsum(W * (log_2pi + log_i0(k)))
      ll <- if (!is.null(kb)) {
        norm + log_i0(sqrt((C + kb_s)^2 + Sn^2)) - log_i0(kb_s)
      } else if (!is.null(sd_b)) {
        inner <- matrix(-Inf, s, G)
        for (j in seq_along(gh$z)) {
          b <- sd_b[rows] * gh$z[j]
          inner <- log_add_exp(inner, C * cos(b) + Sn * sin(b) + gh$logw[j])
        }
        norm + inner
      } else {
        norm + C
      }
      acc <- log_add_exp(acc, ll + lw)
    }
    acc
  }
  starts <- seq(1, S, by = chunk)
  run <- function(c0) one_chunk(c0:min(S, c0 + chunk - 1))
  parts <- if (cores > 1L && .Platform$OS.type == "unix" && length(starts) > 1L) {
    parallel::mclapply(starts, run, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    lapply(starts, run)
  }
  failed <- vapply(parts, inherits, TRUE, "try-error")
  if (any(failed)) stop(parts[[which(failed)[1]]])
  # A worker that dies (for example killed for memory) returns NULL with
  # only a warning from mclapply; rbind would then drop its rows silently.
  lost <- vapply(parts, is.null, TRUE)
  if (any(lost)) {
    stop(sum(lost), " of ", length(parts), " blocks of draws returned no result ",
         "(a parallel worker died, often for lack of memory); rerun with fewer cores")
  }
  out <- do.call(rbind, parts)
  out <- matrix(out, S, G)
  colnames(out) <- as.character(labels)
  out
}

# PSIS leave-one-group-out. Arguments as group_marginal_log_lik, with either
# eta or kappa (converted with the inverse softplus), and chain_id (length S) for
# loo's relative efficiency. Returns a list with elpd, se, elpd_i, pareto_k,
# groups, needs_refit (groups with pareto_k > threshold, whose PSIS scores
# are unreliable: treat them with caution and refit without such a group if
# its score matters), threshold, log_lik (S x G) and loo (the loo object).
#' @rdname group_marginal_log_lik
#' @export
loo_group_marginal <- function(y, group, mu, eta = NULL, kappa = NULL,
                               chain_id = NULL, direction_kappa = NULL,
                               direction_sigma = NULL,
                               concentration_sigma = NULL,
                               concentration_slopes = NULL,
                               kappa_link = softplus, n_nodes = 40,
                               threshold = 0.7,
                               method = c("adaptive", "gauss_hermite"),
                               step = 0.25, reach = 10, chunk = 256,
                               cores = 1L, rule = NULL, n_qmc = 1024L) {
  method <- match.arg(method)
  if (is.null(eta) == is.null(kappa)) stop("give exactly one of eta and kappa")
  if (is.null(eta)) eta <- kappa + log(-expm1(-kappa))   # inverse softplus
  ll <- group_marginal_log_lik(y, group, mu, eta,
                               direction_kappa = direction_kappa,
                               direction_sigma = direction_sigma,
                               concentration_sigma = concentration_sigma,
                               concentration_slopes = concentration_slopes,
                               kappa_link = kappa_link,
                               n_nodes = n_nodes, method = method,
                               step = step, reach = reach, chunk = chunk,
                               cores = cores, rule = rule, n_qmc = n_qmc)
  if (is.null(chain_id)) chain_id <- rep(1L, nrow(ll))
  r_eff <- loo::relative_eff(exp(ll), chain_id = chain_id)
  fit <- loo::loo(ll, r_eff = r_eff)
  res <- list(elpd_i = fit$pointwise[, "elpd_loo"],
              pareto_k = fit$diagnostics$pareto_k,
              groups = colnames(ll),
              threshold = threshold, log_lik = ll, loo = fit)
  group_loo_totals(res)
}

# Evaluate a leave-one-group-out comparison without loo's per-call notes:
# the warning that some Pareto k values are high (the comparison tables
# report Pareto k per model and per group) and the note that undefined
# relative efficiencies are replaced by 1. Other warnings pass through.
#' @noRd
quiet_group_loo <- function(expr) {
  withCallingHandlers(expr,
    warning = function(w) {
      if (grepl("Pareto k diagnostic values", conditionMessage(w), fixed = TRUE))
        invokeRestart("muffleWarning")
    },
    message = function(m) {
      if (grepl("Replacing NAs in `r_eff` with 1s", conditionMessage(m), fixed = TRUE))
        invokeRestart("muffleMessage")
    })
}

group_loo_totals <- function(res) {
  names(res$elpd_i) <- res$groups
  res$elpd <- sum(res$elpd_i)
  res$se <- sqrt(length(res$elpd_i) * stats::var(res$elpd_i))
  res$needs_refit <- res$groups[res$pareto_k > res$threshold]
  res
}

# Rank named loo_group_marginal results (same groups), best first, with
# paired differences across groups.
#' @rdname group_marginal_log_lik
#' @export
compare_group_loo <- function(results) {
  best <- names(results)[which.max(vapply(results, function(r) r$elpd, 0))]
  out <- do.call(rbind, lapply(names(results), function(nm) {
    r <- results[[nm]]
    stopifnot(identical(r$groups, results[[best]]$groups))
    d <- r$elpd_i - results[[best]]$elpd_i
    data.frame(model = nm, elpd = r$elpd, se = r$se, delta_elpd = sum(d),
               se_delta = if (nm == best) 0 else sqrt(length(d) * stats::var(d)),
               pareto_k_max = max(r$pareto_k),
               n_k_over_threshold = sum(r$pareto_k > r$threshold))
  }))
  out[order(-out$elpd), , drop = FALSE]
}
