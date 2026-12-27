# Maps of the 5 m steps, one per drone flight.
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb. R twin of
# notebooks/zebra_group_escape/map_plots.py. Positions are UTM 37N meters.

# The zebra drawn with arrows on the map of each flight (Python FOCAL_INDIVIDUALS):
# in flight 088, that of the paper figure, and in the others, the zebra with the
# most steps in the period in which it has fewer.
ZEBRA_FOCAL_INDIVIDUALS <- c(observation066 = "observation066-3",
                             observation074 = "observation074-7",
                             observation083 = "observation083-8",
                             observation088 = "observation088-5")
# Ground covered by one inch of a map (m), the same for every flight.
ZEBRA_MAP_METERS_PER_INCH <- 52
# Window of the map of flight 088, the only one with an aerial image.
ZEBRA_MAP_XLIM <- c(267525, 267680)
ZEBRA_MAP_YLIM <- c(37300, 37770)
# Where the key, and the scale bar with the north arrow above it, fit beside the
# steps of each flight: the key's position and justification (fractions of the
# panel), and the right end of the scale bar.
ZEBRA_MAP_LAYOUT <- list(
  observation066 = list(key = c(0.01, 0.99), scale = c(0.97, 0.07)),
  observation074 = list(key = c(0.01, 0.97), scale = c(0.70, 0.16)),
  observation083 = list(key = c(0.99, 0.01), scale = c(0.97, 0.45)),
  observation088 = list(key = c(0.01, 0.5), scale = c(0.97, 0.05)))

# The aerial image of flight 088 (data_dir: the zebra_bearings folder of
# unwrap-data), averaged over blocks of `block` x `block` pixels of 2.7 cm. A list
# with the RGB array `image` and its `extent` (left, right, bottom, top).
zebra_map_image <- function(data_dir, block = 6L) {
  folder <- file.path(data_dir, "mosaic")
  manifest <- jsonlite::read_json(file.path(folder, "manifest.json"))
  stopifnot(manifest$n_cols %% block == 0)
  tiles <- lapply(manifest$tiles, function(tile) {
    # Pixels as one integer each (red in the lowest byte), row after row.
    pixels <- png::readPNG(file.path(folder, tile$file), native = TRUE)
    n <- dim(pixels) / block
    pixels <- as.integer(pixels)
    channel <- function(shift) {
      value <- array(bitwAnd(bitwShiftR(pixels, shift), 255L), c(block, n[2], block, n[1]))
      # Mean over the columns of each block, then over its rows.
      t(colMeans(aperm(colMeans(value), c(2, 1, 3)))) / 255
    }
    vapply(c(0L, 8L, 16L), channel, matrix(0, n[1], n[2]))
  })
  image <- array(0, c(manifest$n_rows / block, manifest$n_cols / block, 3))
  row <- 0
  for (tile in tiles) {
    image[row + seq_len(nrow(tile)), , ] <- tile
    row <- row + nrow(tile)
  }
  list(image = image, extent = unlist(manifest$extent)[c("left", "right", "bottom", "top")])
}

# Start (x, y) and end (xend, yend) of every step: the end is X, Y, and the start
# is one step length back along Heading (compass radians).
zebra_step_ends <- function(steps, step_length = ZEBRA_STEP_LENGTH_M) {
  data.frame(x = steps$X - step_length * sin(steps$Heading),
             y = steps$Y - step_length * cos(steps$Heading),
             xend = steps$X, yend = steps$Y,
             Track = as.character(steps$Track), Condition = steps$Condition)
}

# Limits of the map of one flight: the published window for flight 088, else
# `margin` m around its steps.
zebra_map_window <- function(steps, observation, margin = 12) {
  if (observation == ZEBRA_OBSERVATION) return(list(x = ZEBRA_MAP_XLIM, y = ZEBRA_MAP_YLIM))
  list(x = range(steps$X) + c(-margin, margin), y = range(steps$Y) + c(-margin, margin))
}

# Width and height (inches) of the map of one flight, for save_figure().
zebra_map_size <- function(df_steps, observation) {
  window <- zebra_map_window(df_steps[df_steps$Observation == observation, ], observation)
  c(width = diff(window$x), height = diff(window$y)) / ZEBRA_MAP_METERS_PER_INCH +
    c(0, 0.25)
}

# Map of the steps of one flight. The steps of the focal zebra are arrows from the
# start to the end of each step, in the color of the period, and those of the other
# zebras are thin lines. `image` is the result of zebra_map_image(), if any.
zebra_step_map <- function(df_steps, observation, image = NULL) {
  steps <- df_steps[df_steps$Observation == observation, ]
  ends <- zebra_step_ends(steps)
  is_focal <- ends$Track == ZEBRA_FOCAL_INDIVIDUALS[[observation]]
  focal <- ends[is_focal, ]
  window <- zebra_map_window(steps, observation)
  layout <- ZEBRA_MAP_LAYOUT[[observation]]
  neighbor <- if (is.null(image)) "grey60" else "white"
  head <- function(pt) grid::arrow(angle = 27, length = grid::unit(pt, "pt"), type = "closed")
  step <- aes(x, y, xend = xend, yend = yend)

  # Scale bar (20 m, right end at layout$scale) and north arrow above its middle.
  right <- window$x[1] + layout$scale[1] * diff(window$x)
  base <- window$y[1] + layout$scale[2] * diff(window$y)
  bar <- data.frame(xmin = right - c(20, 10), xmax = right - c(10, 0),
                    ymin = base, ymax = base + 3)
  label <- function(y, text) annotate("text", x = right - 10, y = y, label = text,
                                      size = 8 / .pt, family = "Arial")
  key <- c(setNames(c(ZEBRA_PRE, ZEBRA_POST), c("pre-approach", "post-approach")),
           neighbor = neighbor)
  labels <- c("Focal, pre-approach", "Focal, post-approach", "Neighbors")
  # The key: a filled triangle for each period and a square for the neighbors.
  key_rows <- data.frame(x = NA_real_, y = NA_real_, kind = factor(names(key), names(key)))

  p <- ggplot()
  if (!is.null(image))
    p <- p + annotation_raster(image$image, image$extent[["left"]], image$extent[["right"]],
                               image$extent[["bottom"]], image$extent[["top"]],
                               interpolate = TRUE)
  p +
    geom_segment(data = ends[!is_focal, ], step, colour = neighbor, linewidth = 0.35,
                 alpha = 0.8, lineend = "round") +
    # A slightly larger black arrow under each arrow is its outline.
    geom_segment(data = focal, step, colour = "black", linewidth = 0.75, linejoin = "mitre",
                 arrow = head(5)) +
    geom_segment(data = focal, step, colour = key[as.character(focal$Condition)],
                 linewidth = 0.35, linejoin = "mitre", arrow = head(5)) +
    geom_point(data = key_rows, aes(x, y, fill = kind), shape = 24, na.rm = TRUE) +
    scale_fill_manual(values = key, labels = labels, name = NULL, drop = FALSE,
                      guide = guide_legend(override.aes = list(
                        shape = c(24, 24, 22), size = c(2.2, 2.2, 2.2), stroke = 0.3,
                        colour = c("black", "black", neighbor)))) +
    geom_rect(data = bar, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = c("white", "black"), colour = "black", linewidth = 0.2) +
    label(base - 5, "20 m") +
    annotate("segment", x = right - 10, xend = right - 10, y = base + 8, yend = base + 22,
             linewidth = 0.7, linejoin = "mitre", arrow = head(8)) +
    label(base + 27, "N") +
    coord_fixed(xlim = window$x, ylim = window$y, expand = FALSE) +
    ggtitle(paste("Flight", sub("observation", "", observation))) +
    theme_void(base_size = 8, base_family = "Arial") +
    theme(plot.title = element_text(hjust = 0.5, size = 10, margin = margin(b = 3)),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "grey96", colour = NA),
          legend.key = element_blank(),
          legend.position = "inside", legend.position.inside = layout$key,
          legend.justification.inside = layout$key,
          legend.background = element_rect(fill = if (is.null(image)) "white" else "grey85",
                                           colour = "grey75", linewidth = 0.3),
          legend.margin = margin(3, 5, 3, 4), legend.key.size = grid::unit(10, "pt"),
          legend.text = element_text(size = 8))
}

# Shows the map of one flight and saves it as zebra_step_map_<flight>. In Jupyter,
# the map with the aerial image is shown as a JPEG at twice the screen resolution
# (`res`), because show_figure() reduces large figures to 256 colors.
zebra_save_step_map <- function(df_steps, observation, image = NULL, res = 110) {
  map <- zebra_step_map(df_steps, observation, image)
  name <- paste0("zebra_step_map_", sub("observation", "", observation))
  width <- zebra_map_size(df_steps, observation)[["width"]]
  height <- zebra_map_size(df_steps, observation)[["height"]]
  if (is.null(image) || !isTRUE(getOption("jupyter.in_kernel")))
    return(save_figure(map, name, width, height))
  use_arial()
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), map, width = width, height = height,
         device = arial_pdf)
  file <- file.path(FIG_DIR, paste0(name, ".jpg"))
  ggsave(file, map, width = width, height = height, dpi = 2 * res,
         device = ragg::agg_jpeg, quality = 85)
  IRdisplay::display_jpeg(file = file, width = round(width * res),
                          height = round(height * res))
}
