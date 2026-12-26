# Bats (Goldshtein): the figures of notebooks_r/bat_homing/bat_homing.ipynb,
# which sources this file. They use notebooks_r/paper_style.R and, from the
# notebook, df_track, treatment_names and treatment_colors.

elpd_individual_plot <- function(delta_individual) {
  delta_individual$tlabel <- factor(treatment_names[as.character(delta_individual$treatment)],
    levels = treatment_names[levels(df_track$treatment)])
  di_grid <- range(c(delta_individual$delta_elpd - delta_individual$se_delta_elpd,
    delta_individual$delta_elpd + delta_individual$se_delta_elpd))
  di_pad <- 0.06 * diff(di_grid)
  ggplot(delta_individual,
    aes(delta_elpd, reorder(tag, delta_elpd), colour = treatment)) +
    geom_errorbar(aes(xmin = delta_elpd - se_delta_elpd, xmax = delta_elpd + se_delta_elpd),
      orientation = "y", width = 0.15, linewidth = 0.3) +
    geom_point(size = 1.4) +
    facet_wrap(~ tlabel, ncol = 4, scales = "free_y") +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
    scale_colour_manual(values = treatment_colors[levels(df_track$treatment)], guide = "none") +
    scale_x_continuous(limits = di_grid - c(di_pad, -di_pad), expand = c(0, 0)) +
    labs(x = "ELPD difference (mixture \u2212 single von Mises)", y = "") +
    theme_paper(base_size = 8) + theme(strip.background = element_blank(),
      strip.text = element_text(size = 9))
}

polar_ring360 <- function(r) {
  a <- seq(0, 2 * pi, length.out = 361L)
  data.frame(x = a, y = r)
}

# Polar population PPC, one panel per treatment: 0 deg
# at top, clockwise; edge ring at r = 0.55 (density 0); observed headings
# black dashed with a 90% HDI band; posterior-predictive headings in the
# treatment's colour with a band; Data/Model legend at the
# bottom. The histogram rows stay in the table; the figure shows KDE
# bands only, as in the Python twin.
population_ppc_plot <- function(population_ppc) {
  ppc_plot <- population_ppc[population_ppc$kind == "KDE", , drop = FALSE]
  ppc_plot$key <- ifelse(ppc_plot$source == "observed bootstrap", "Data", "Model")
  tlabel_vec <- treatment_names[levels(df_track$treatment)]
  ppc_plot$tlabel <- factor(tlabel_vec[as.character(ppc_plot$treatment)],
    levels = tlabel_vec)
  edge_ppc <- 0.55
  amp_ppc <- 0.5
  rmax_ppc <- edge_ppc + amp_ppc * 1.15
  ppc_plot$ymed <- pmin(edge_ppc + ppc_plot$median, rmax_ppc)
  ppc_plot$ylow <- pmin(edge_ppc + ppc_plot$low, rmax_ppc)
  ppc_plot$yhi <- pmin(edge_ppc + ppc_plot$high, rmax_ppc)
  # The model rows carry their treatment's colour through the
  # treatment code; the data rows carry "Data" (black). The colour and
  # fill maps are therefore named identically to the data, stay hidden
  # from the legend, and the legend shows the Data/Model line styles.
  ppc_plot$cmap <- ifelse(ppc_plot$key == "Data", "Data",
    as.character(ppc_plot$treatment))
  tcol_pop <- c(Data = "black", setNames(treatment_colors[
    levels(df_track$treatment)], as.character(levels(df_track$treatment))))
  ppc_obs <- ppc_plot[ppc_plot$source == "observed bootstrap", , drop = FALSE]
  ppc_mod <- ppc_plot[ppc_plot$source == "posterior predictive", , drop = FALSE]
  ggplot(ppc_plot, aes(x, ymed)) +
    geom_ribbon(aes(ymin = ylow, ymax = yhi, group = interaction(key, tlabel),
      fill = cmap), alpha = 0.25, colour = NA) +
    geom_line(data = ppc_obs, aes(group = interaction(key, tlabel),
      linetype = key), colour = "black", linewidth = 0.3) +
    geom_line(data = ppc_mod, aes(group = interaction(key, tlabel),
      linetype = key, colour = cmap), linewidth = 0.3) +
    geom_path(data = polar_ring360(edge_ppc), inherit.aes = FALSE, aes(x, y),
      colour = "#595959", linewidth = 0.25) +
    geom_path(data = polar_ring360(edge_ppc + amp_ppc), inherit.aes = FALSE, aes(x, y),
      colour = "#d9d9d9", linewidth = 0.25) +
    geom_path(data = data.frame(x = c(0, 0), y = c(edge_ppc, edge_ppc + amp_ppc)),
      inherit.aes = FALSE, aes(x, y), colour = "#d9d9d9", linewidth = 0.3) +
    annotate("text", x = 0, y = edge_ppc + amp_ppc + 0.035,
      label = "0\u00b0", size = 2.0) +
    facet_wrap(~ tlabel, ncol = 4) +
    scale_x_continuous(limits = c(0, 2 * pi), expand = c(0, 0),
      breaks = 0, labels = "0°") +
    coord_polar() +
    scale_y_continuous(limits = c(0, rmax_ppc), expand = c(0, 0)) +
    scale_colour_manual(values = tcol_pop, name = NULL, guide = "none") +
    scale_fill_manual(values = tcol_pop, name = NULL, guide = "none") +
    scale_linetype_manual(values = c(Data = "dashed", Model = "solid"), name = NULL) +
    theme_minimal(base_size = 9) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_text(size = 6, colour = "grey25"),
      panel.grid = element_blank(), panel.border = element_blank(),
      panel.spacing = grid::unit(-10, "pt"), strip.clip = "off",
      strip.background = element_blank(), strip.text = element_text(size = 9),
      legend.position = "bottom", legend.background = element_blank(),
      legend.key = element_blank(), legend.text = element_text(size = 8)) +
    labs(x = "", y = "")
}

# Per-tag polar PPC grid: 8 columns, 0 deg at top and
# clockwise, only the 0-deg label, two grey rings and a 0-deg spoke;
# observed bootstrap black dashed + grey band, posterior-predictive in the
# tag's treatment colour (colorblind) + band; bold tag titles; legend with
# Data/Model plus the named treatments.
individual_ppc_plot <- function(individual_ppc) {
  ind_edge <- 0.55
  ind_rmax <- ind_edge + 1.01
  ind <- individual_ppc
  # Twin panel order: treatment blocks (sorted treatment code), tags
  # ascending within each block; the stable-sorted twin order is the one the
  # grid reads off.
  ind$taglabel <- as.character(ind$tag)
  tags_by_treatment <- unlist(Map(
    function(t) {
      z <- as.character(tag_grid$tag[as.character(tag_grid$treatment) == t])
      z[order(as.numeric(z))]
    },
    levels(df_track$treatment)))
  ind$taglabel <- factor(ind$taglabel,
    levels = intersect(unique(tags_by_treatment), unique(ind$taglabel)))
  # The factor level names double as the display labels: manual scales
  # match the data by level name, so the values and the scale keys must
  # be byte-identical.
  key_treat <- treatment_names[levels(df_track$treatment)]
  ind$key <- ifelse(ind$source == "observed bootstrap", "Data",
    key_treat[match(as.character(ind$treatment), levels(df_track$treatment))])
  ind$key <- factor(ind$key, levels = c("Data", "Model", key_treat))
  ind$fcol <- ifelse(ind$source == "observed bootstrap", "grey20",
    treatment_colors[as.character(ind$treatment)])
  # Peak normalization follows the Python twin: radius = 0.55 + 1 *
  # d/peak_max, where peak_max is the maximum of all per-tag 90% band
  # peaks, so the twin's 1.56 outer limit is preserved.
  peak_max_ind <- max(ind$high)
  ind$ymed <- pmin(ind_edge + ind$median / peak_max_ind, ind_rmax)
  ind$ylow <- pmin(ind_edge + ind$low / peak_max_ind, ind_rmax)
  ind$yhi <- pmin(ind_edge + ind$high / peak_max_ind, ind_rmax)
  ind_obs <- ind[ind$source == "observed bootstrap", , drop = FALSE]
  ind_ppc <- ind[ind$source == "posterior predictive", , drop = FALSE]
  p_individual_ppc <- ggplot(ind, aes(x, ymed)) +
    geom_ribbon(data = ind_obs, aes(ymin = ylow, ymax = yhi, group = tag),
      fill = "grey20", alpha = 0.18, colour = NA) +
    geom_ribbon(data = ind_ppc, aes(ymin = ylow, ymax = yhi, group = tag),
      fill = ind_ppc$fcol, alpha = 0.28, colour = NA) +
    geom_line(data = ind_obs, aes(group = tag), colour = "grey5",
      linetype = "dashed", linewidth = 0.3) +
    geom_line(data = ind_ppc, aes(group = tag, colour = key, linetype = key),
      linewidth = 0.4) +
    geom_path(data = polar_ring360(ind_edge), inherit.aes = FALSE, aes(x, y),
      colour = "#cccccc", linewidth = 0.2) +
    geom_path(data = polar_ring360(ind_edge + 0.5), inherit.aes = FALSE, aes(x, y),
      colour = "#dbdbdb", linewidth = 0.2) +
    geom_path(data = data.frame(x = c(0, 0), y = c(ind_edge, ind_rmax)),
      inherit.aes = FALSE, aes(x, y), colour = "#d9d9d9", linewidth = 0.3) +
    facet_wrap(~ taglabel, ncol = 8) +
    scale_x_continuous(limits = c(0, 2 * pi), expand = c(0, 0),
      breaks = 0, labels = "0°") +
    coord_polar() +
    scale_y_continuous(limits = c(0, ind_rmax), expand = c(0, 0)) +
    scale_colour_manual(values = c(Data = "black", Model = "black",
      setNames(treatment_colors[levels(df_track$treatment)], key_treat)), name = NULL) +
    scale_linetype_manual(values = c(Data = "dashed", Model = "solid",
      setNames(rep("solid", length(key_treat)), key_treat))) +
    theme_minimal(base_size = 9) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_text(size = 6, colour = "grey25"),
      panel.grid = element_blank(), panel.border = element_blank(),
      panel.spacing = grid::unit(-10, "pt"), strip.clip = "off",
      strip.background = element_blank(),
      strip.text = element_text(size = 7, face = "bold"),
      legend.position = "none") +
    labs(x = "", y = "")

  # One framed legend row under the grid (the twin of the shared Python
  # fig.legend): Data (dashed), Model (solid) and the named treatments in
  # one row, sized against the 6.9 in page width.
  leg_items <- data.frame(
    label = c("Data", "Model", key_treat),
    colour = c("black", "black",
      as.character(treatment_colors[levels(df_track$treatment)])),
    dashed = c(TRUE, FALSE, rep(FALSE, length(key_treat))),
    stringsAsFactors = FALSE)
  # Hand-drawn one-row legend (the Python twin's fig.legend: six framed
  # keys). A one-row gtable with explicit inch units has a deterministic
  # width that centres itself in the full-width legend row; a gTree of
  # absolute-inch children does not (its extent is viewport-dependent),
  # which clipped the last key on the narrower 67-tag grid.
  tw_in <- strwidth(leg_items$label, units = "inches") * (8 / 12)  # 8 pt glyphs
  lbl_pad <- 0.04  # room for glyph anti-aliasing past the measured width
  key_in <- 0.18; gkt_in <- 0.05; gi_in <- 0.10; leg_pad <- 0.08
  row_in <- sum(tw_in) + nrow(leg_items) * (key_in + gkt_in) +
    (nrow(leg_items) - 1) * gi_in + nrow(leg_items) * lbl_pad
  if (2 * leg_pad + row_in > 5.7) {
    key_in <- 0.14; gi_in <- 0.06
    row_in <- sum(tw_in) + nrow(leg_items) * (key_in + gkt_in) +
      (nrow(leg_items) - 1) * gi_in + nrow(leg_items) * lbl_pad
  }
  ws <- leg_pad
  for (i in seq_len(nrow(leg_items))) {
    ws <- c(ws, key_in, gkt_in, tw_in[i] + lbl_pad)
    if (i < nrow(leg_items)) ws <- c(ws, gi_in)
  }
  ws <- c(ws, leg_pad)
  leg_gtable <- gtable::gtable(widths = unit(ws, "in"), heights = unit(0.34, "in"))
  leg_gtable <- gtable::gtable_add_grob(leg_gtable,
    grid::rectGrob(gp = grid::gpar(fill = "white", col = "grey60", lwd = 0.3)),
    t = 1, l = 1, r = length(ws))
  for (i in seq_len(nrow(leg_items))) {
    it <- leg_items[i, ]
    ckey <- 1 + (i - 1) * 4 + 1  # columns: pad + per item (key, gap, label, gap)
    leg_gtable <- gtable::gtable_add_grob(leg_gtable,
      grid::segmentsGrob(x0 = unit(0, "npc"), x1 = unit(1, "npc"),
        y0 = unit(0.5, "npc"), y1 = unit(0.5, "npc"), default.units = "npc",
        gp = grid::gpar(col = it$colour, lwd = 1.1,
          lty = if (it$dashed) "dashed" else "solid")), t = 1, l = ckey)
    leg_gtable <- gtable::gtable_add_grob(leg_gtable,
      grid::textGrob(it$label, x = unit(0, "npc"), y = unit(0.5, "npc"),
        just = "left", gp = grid::gpar(fontsize = 8)), t = 1, l = ckey + 2)
  }
  base_ppc_grob <- ggplotGrob(p_individual_ppc)
  base_rows <- max(base_ppc_grob$layout$b)
  gt_ind <- gtable::gtable_add_rows(base_ppc_grob,
    heights = unit(0.5, "in"), pos = base_rows + 1)
  gt_ind <- gtable::gtable_add_grob(gt_ind, leg_gtable, t = base_rows + 1,
    l = 1, r = max(base_ppc_grob$layout$r))
  gt_ind
}

# Population curves at full size: colorblind-safe bands and lines, dashed
# 0.5 reference, boxed right legend with formatted treatment names, y on [0,
# 1].
curve_plot_full <- function(curves, reverse = FALSE) {
  x <- curves$population
  x$treatment <- factor(x$treatment, levels = 1:4)
  lv <- levels(x$treatment)
  p <- ggplot(x, aes(x, mean, colour = treatment, fill = treatment,
    group = treatment)) +
    geom_ribbon(aes(ymin = low, ymax = high),
      alpha = 0.20, colour = NA, linewidth = 0) +
    geom_line(linewidth = 0.5) +
    geom_hline(yintercept = 0.5, colour = "grey90", linetype = "dashed", linewidth = 0.3) +
    scale_colour_manual(values = treatment_colors[lv],
      labels = treatment_names[lv], name = NULL) +
    scale_fill_manual(values = treatment_colors[lv], name = NULL) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2),
      labels = function(v) sprintf("%.1f", v), expand = c(0, 0.02)) +
    guides(fill = "none") +
    labs(x = if (reverse) "Distance to destination (m)" else "Cumulative path distance from end (m)",
      y = "Mean posterior directedness") +
    theme_paper(base_size = 9) +
    theme(legend.position = "right",
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 8, colour = "black"),
      legend.margin = margin(2, 2, 2, 2, "mm"),
      legend.spacing.y = unit(1.3, "lines"))
  if (reverse) {
    p <- p + scale_x_reverse(labels = function(v) format(v, trim = TRUE, scientific = FALSE))
  } else {
    p <- p + scale_x_continuous(limits = c(-LAST_N_STEPS * STEP_LENGTH_M, 0),
      labels = function(v) format(abs(v), big.mark = ","))
  }
  p
}

# Per-animal 2x2 grid (Python plot_tag_curves_faceted_4panel): one panel
# per treatment, animals drawn in the treatment color, 0.5 reference,
# absolute comma-formatted ticks, y label only on the left column.
tag_curve_plot <- function(curves, reverse = FALSE) {
  x <- curves$individual
  x$treatment <- factor(x$treatment, levels = 1:4)
  lv <- levels(x$treatment)
  xlabs <- function(v) format(abs(v), big.mark = ",")
  panels <- lapply(seq_along(lv), function(k) {
    t <- lv[k]
    sub <- x[x$treatment == t, ]
    p <- ggplot(sub, aes(x, mean, group = tag)) +
      geom_ribbon(aes(ymin = low, ymax = high),
        fill = treatment_colors[t], alpha = 0.10, colour = NA, linewidth = 0) +
      geom_line(colour = treatment_colors[t], alpha = 0.75, linewidth = 0.35) +
      geom_hline(yintercept = 0.5, colour = "grey90", linetype = "dashed", linewidth = 0.3) +
      scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2),
        labels = function(v) sprintf("%.1f", v), expand = c(0, 0)) +
      labs(title = treatment_names[[t]],
        x = if (reverse) "Distance to destination (m)" else "Cumulative path distance from end (m)",
        y = if (k == 1L || k == 3L) "Directedness" else "") +
      theme_paper(base_size = 8) +
      theme(plot.title = element_text(size = 9, hjust = 0.5),
        axis.text.y = if (k %% 2L == 0L) element_blank() else element_text())
    if (reverse) {
      p <- p + scale_x_reverse(labels = function(v) format(v, trim = TRUE, scientific = FALSE))
    } else {
      p <- p + scale_x_continuous(limits = c(-LAST_N_STEPS * STEP_LENGTH_M, 0), labels = xlabs)
    }
    p
  })
  patchwork::wrap_plots(panels[[1]], panels[[2]], panels[[3]], panels[[4]],
    ncol = 2)
}


# The local goal direction every bearing is measured against: straight at
# the roost and down the lake field, as arrows on a 550 m grid over the
# pinned OpenStreetMap vector extract that the Python route maps use.
goal_direction_panels <- function(track_w_treat, lake_m, lake_field, roost_xy, trans_3857,
                                  repo_root) {
  osm <- sf::st_read(paste0("/vsigzip/", file.path(repo_root, "notebooks", "assets",
    "goldshtein_bats_figure", "basemap_osm.geojson.gz")), quiet = TRUE)
  osm <- sf::st_transform(osm, 32636)
  map_xy <- rbind(cbind(track_w_treat$x_m, track_w_treat$y_m),
    sf::st_coordinates(sf::st_transform(trans_3857, 32636))[, 1:2],
    roost_xy, matrix(sf::st_bbox(lake_m), ncol = 2, byrow = TRUE))
  xlim_goal <- range(map_xy[, 1], na.rm = TRUE) + c(-225, 225)
  ylim_goal <- range(map_xy[, 2], na.rm = TRUE) + c(-300, 300)
  extent_goal <- sf::st_as_sfc(sf::st_bbox(c(xmin = xlim_goal[1], ymin = ylim_goal[1],
    xmax = xlim_goal[2], ymax = ylim_goal[2]), crs = sf::st_crs(32636)))
  osm <- suppressWarnings(sf::st_intersection(sf::st_make_valid(osm), extent_goal))
  spacing <- 550
  track_x <- range(track_w_treat$x_m, na.rm = TRUE)
  track_y <- range(track_w_treat$y_m, na.rm = TRUE)
  grid_goal <- expand.grid(x = seq(track_x[1] + spacing / 2, track_x[2], by = spacing),
                           y = seq(track_y[1] + spacing / 2, track_y[2], by = spacing))
  to_lake <- direction_to_area(grid_goal$x, grid_goal$y, lake_field, distance = FALSE)
  lake_filled <- sf::st_buffer(sf::st_union(sf::st_sfc(lapply(
    sf::st_geometry(sf::st_cast(sf::st_sf(geometry = lake_m), "POLYGON")),
    function(p) sf::st_polygon(list(p[[1]]))), crs = 32636)), 0.2 * spacing)
  inside_lake <- lengths(sf::st_intersects(sf::st_as_sf(grid_goal, coords = c("x", "y"),
    crs = 32636), lake_filled)) > 0L
  to_roost <- direction_to_point(grid_goal$x, grid_goal$y, roost_xy)
  half <- 0.25 * spacing
  arrows_goal <- rbind(
    data.frame(goal = "Roost", x = grid_goal$x, y = grid_goal$y,
               u = to_roost$dx, v = to_roost$dy),
    data.frame(goal = "Agamon Hula Lake", x = grid_goal$x, y = grid_goal$y,
               u = ifelse(inside_lake, NA_real_, to_lake$dx),
               v = ifelse(inside_lake, NA_real_, to_lake$dy)))
  arrows_goal <- arrows_goal[is.finite(arrows_goal$u) & is.finite(arrows_goal$v), ]
  sites_goal <- as.data.frame(sf::st_coordinates(sf::st_transform(trans_3857, 32636))[, 1:2])
  goal_panel <- function(which_goal) {
    a <- arrows_goal[arrows_goal$goal == which_goal, ]
    ggplot() +
      geom_sf(data = osm[osm$kind == "water", ], fill = "#d9e9ed", colour = "#a3bcc3", linewidth = 0.15) +
      geom_sf(data = osm[osm$kind == "road", ], colour = "#cfcdca", linewidth = 0.2) +
      geom_sf(data = osm[osm$kind == "building", ], fill = "#dcdcdc", colour = NA) +
      geom_sf(data = sf::st_sf(geometry = lake_m), fill = "#7fd3e0", colour = "#3f97a5", linewidth = 0.2) +
      geom_segment(data = a, aes(x = x - half * u, y = y - half * v, xend = x + half * u, yend = y + half * v),
                   colour = "#4a4a4a", linewidth = 0.35,
                   arrow = grid::arrow(length = grid::unit(0.06, "inches"), type = "closed")) +
      geom_point(data = sites_goal, aes(X, Y), shape = 4, size = 1.6, stroke = 0.9) +
      geom_point(aes(x = roost_xy[1], y = roost_xy[2]), shape = 8, size = 1.8, stroke = 0.6) +
      coord_sf(crs = 32636, xlim = xlim_goal, ylim = ylim_goal, expand = FALSE, datum = NA) +
      labs(title = which_goal, x = NULL, y = NULL) +
      theme_void(base_size = 9) +
      theme(panel.background = element_rect(fill = "#f5f6f5", colour = "#222222", linewidth = 0.4),
            plot.title = element_text(face = "bold", hjust = 0.5))
  }
  goal_panel("Roost") + goal_panel("Agamon Hula Lake")
}

# --- what each model predicts -------------------------------------------
PREDICTION_BIN_DEG <- 20

# The posterior predictive density of a new bat under each treatment, for any
# of the four models: its bearings (top) and its mean direction (bottom),
# relative to the goal at the top of each ring. `density` is
# bat_new_individual_density(). The curves are drawn outward from the inner ring
# (posterior mean and pointwise 90% HDI), and the dashed ring is the density of
# uniform directions. The two rows have different scales. Open circles are the
# observed values: the density of the bearings in bins of 20 degrees, averaged
# over bats, and the mean direction of each bat.
new_individual_plot <- function(density, df_track) {
  base <- 0.34
  scale <- (1 - base) / c("Bearings" = 0.56, "Mean direction\nof a bat" = 1.15)
  kinds <- names(scale)
  density$kind <- factor(kinds[density$kind], levels = kinds)
  density$theta <- density$theta %% (2 * pi)
  density <- density[order(density$kind, density$treatment, density$theta), ]
  first <- density[!duplicated(density[c("kind", "treatment")]), ]
  density <- rbind(density, transform(first, theta = theta + 2 * pi))
  radius <- function(d, kind) base + unname(scale[as.character(kind)]) * d
  for (column in c("mean", "low", "high")) density[[column]] <- radius(density[[column]], density$kind)
  observed <- bat_observed_density(df_track, seq(-180, 180, PREDICTION_BIN_DEG) * pi / 180)
  bats <- df_track[!duplicated(df_track$tag), ]
  directions <- vapply(as.character(bats$tag), function(tag)
    circular_mean(df_track$HeadingRadians[df_track$tag == tag]), numeric(1))
  points <- rbind(
    data.frame(theta = observed$theta, r = radius(observed$density, kinds[1]),
               treatment = observed$treatment, kind = kinds[1]),
    data.frame(theta = directions, r = 1, treatment = bats$treatment, kind = kinds[2]))
  points$theta <- points$theta %% (2 * pi)
  points$kind <- factor(points$kind, levels = kinds)
  circle <- seq(0, 2 * pi, length.out = 361)
  ring <- function(r, kind) data.frame(theta = circle, r = r, kind = factor(kind, levels = kinds))
  uniform <- do.call(rbind, lapply(kinds, function(k) ring(radius(1 / (2 * pi), k), k)))
  labels <- setNames(paste0(treatment_names, "\n", table(bats$treatment), " bats"),
                     names(treatment_names))
  text <- data.frame(theta = c(0, pi), r = 1.17, label = c("goal", "180\u00b0"))
  ggplot(density, aes(theta, colour = treatment, fill = treatment)) +
    paper_ring(ring = base, rmax = 1.2, crosshair = FALSE) +
    geom_path(data = ring(1, kinds[2]), aes(theta, r), inherit.aes = FALSE,
              colour = PAPER_RING, linewidth = pt(0.7)) +
    geom_path(data = uniform, aes(theta, r, linetype = "Uniform"), inherit.aes = FALSE,
              colour = PAPER_MUTED, linewidth = pt(0.7)) +
    geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.3, colour = NA) +
    geom_path(aes(y = mean, linetype = "New bat (mean, 90% HDI)"), linewidth = pt(1.6)) +
    geom_point(data = points, aes(y = r, shape = "Observed"), fill = "white", stroke = 0.8,
               size = 1.5) +
    geom_text(data = text, aes(theta, r, label = label), inherit.aes = FALSE,
              colour = PAPER_MUTED, size = 7 / .pt, family = "Arial") +
    facet_grid(kind ~ treatment, switch = "y", labeller = labeller(treatment = labels)) +
    scale_colour_manual(values = treatment_colors, aesthetics = c("colour", "fill"),
                        guide = "none") +
    scale_linetype_manual(values = c("New bat (mean, 90% HDI)" = "solid", "Uniform" = "42"),
                          name = NULL) +
    scale_shape_manual(values = c("Observed" = 21), name = NULL) +
    theme(legend.position = "bottom", legend.text = element_text(size = 8),
          strip.text = element_text(size = 9, colour = PAPER_INK, lineheight = 1),
          strip.text.y.left = element_text(size = 8.5, angle = 90),
          # coord_polar leaves a margin inside each panel.
          panel.spacing = grid::unit(-20, "pt"), strip.clip = "off")
}

# The bearings of a few observed bats and the density that each model gives
# them. `densities` is a named list of bat_individual_density(), one per model.
# Open circles are the observed density in bins of 20 degrees, and the dotted
# line is the uniform density. The last model has the color of the treatment.
individual_bearings_plot <- function(densities, df_track) {
  models <- names(densities)
  curves <- do.call(rbind, Map(function(d, model) cbind(d, model = model), densities, models))
  curves$model <- factor(curves$model, levels = models)
  tags <- unique(densities[[1]]$tag)
  treatment <- df_track$treatment[match(tags, df_track$tag)]
  breaks <- seq(-180, 180, PREDICTION_BIN_DEG)
  observed <- do.call(rbind, lapply(tags, function(tag) {
    h <- hist(df_track$HeadingRadians[df_track$tag == tag] * 180 / pi, breaks = breaks,
              plot = FALSE)
    data.frame(tag = tag, angle = h$mids, density = h$density * 180 / pi)
  }))
  titles <- setNames(paste0("Bat ", tags, "\n", treatment_names[as.character(treatment)]), tags)
  curves$tag <- factor(curves$tag, levels = tags)
  observed$tag <- factor(observed$tag, levels = tags)
  last <- if (length(models) > 1L) curves$model == models[length(models)] else FALSE
  curves$colour <- ifelse(last, treatment_colors[as.character(treatment[match(curves$tag, tags)])],
                          "#6e6e6e")
  ggplot(curves, aes(theta * 180 / pi)) +
    geom_hline(aes(yintercept = 1 / (2 * pi), linetype = "Uniform"), colour = PAPER_MUTED,
               linewidth = pt(0.7), key_glyph = "path") +
    geom_ribbon(aes(ymin = low, ymax = high, group = model, fill = I(colour)), alpha = 0.25) +
    geom_line(aes(y = mean, linetype = model, colour = I(colour)), linewidth = pt(1.5)) +
    geom_point(data = observed, aes(angle, density, shape = "Observed"), fill = "white",
               stroke = 0.7, size = 1.4) +
    facet_wrap(~ tag, nrow = 1, labeller = as_labeller(titles)) +
    scale_linetype_manual(values = c(setNames(c(rep("42", length(models) - 1L), "solid"), models),
                                     Uniform = "12"),
                          breaks = c(models, "Uniform"), name = NULL) +
    scale_shape_manual(values = c("Observed" = 21), name = NULL) +
    scale_x_continuous(breaks = seq(-180, 180, 90),
                       labels = c("", "\u221290\u00b0", "goal", "90\u00b0", ""), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "Density (1/rad)") + theme_paper() +
    theme(legend.position = "bottom", panel.spacing = grid::unit(10, "pt"))
}

# --- comparisons of the models ------------------------------------------
# Differences in ELPD as points with one standard error, first row on top.
# `rows` has columns label, delta_elpd, se_delta_elpd and colour.
elpd_difference_plot <- function(rows, xlab) {
  rows$label <- factor(rows$label, levels = rev(rows$label))
  ggplot(rows, aes(delta_elpd, label, colour = I(colour))) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = PAPER_INK, linewidth = pt(0.7)) +
    geom_errorbar(aes(xmin = delta_elpd - se_delta_elpd, xmax = delta_elpd + se_delta_elpd),
                  orientation = "y", width = 0.25, linewidth = pt(1.1)) +
    geom_point(size = 2) +
    scale_x_continuous(labels = function(v) sub("-", "\u2212", v)) +
    labs(x = xlab, y = NULL) + theme_paper_rows()
}

# --- the mixture with all treatments ------------------------------------
# The von Mises component of a typical bat (top, with the control as a
# dashed line), and the difference from the control in the density at the goal
# (bottom). `directed` is bat_directed_density().
directed_density_plot <- function(directed) {
  x <- directed$density
  x$theta <- x$theta %% (2 * pi)
  x <- x[order(x$treatment, x$theta), ]
  x <- rbind(x, transform(x[!duplicated(x$treatment), ], theta = theta + 2 * pi))
  control <- do.call(rbind, lapply(names(treatment_names)[-1], function(t)
    transform(x[x$treatment == "1", ], treatment = factor(t, levels = names(treatment_names)))))
  base <- 0.5
  radius <- function(d) base + d
  top <- ggplot(x, aes(theta, colour = treatment, fill = treatment)) +
    paper_ring(ring = base, rmax = base + 1.12 * max(x$high), crosshair = FALSE) +
    geom_ribbon(aes(ymin = radius(low), ymax = radius(high)), alpha = 0.3, colour = NA) +
    geom_path(aes(y = radius(mean)), linewidth = pt(1.6)) +
    geom_path(data = control, aes(y = radius(mean)), colour = treatment_colors[["1"]],
              linetype = "42", linewidth = pt(1)) +
    facet_wrap(~ treatment, nrow = 1, labeller = as_labeller(treatment_names)) +
    scale_colour_manual(values = treatment_colors, aesthetics = c("colour", "fill")) +
    theme(strip.text = element_text(size = 9, colour = PAPER_INK), strip.clip = "off",
          panel.spacing = grid::unit(-20, "pt"))
  bottom <- ggplot(directed$difference, aes(treatment, mean, colour = treatment)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = PAPER_MUTED, linewidth = pt(0.7)) +
    geom_errorbar(aes(ymin = low, ymax = high), width = 0.06, linewidth = pt(1.1)) +
    geom_point(size = 2) +
    scale_colour_manual(values = treatment_colors, guide = "none") +
    scale_x_discrete(labels = treatment_names) +
    scale_y_continuous(labels = function(v) sub("-", "\u2212", v)) +
    labs(x = NULL, y = "Density difference\nvs. control (1/rad)") + theme_paper()
  patchwork::wrap_plots(top, bottom, ncol = 1, heights = c(1.6, 1))
}

# One panel of the summaries below: the posterior mean and 90% HDI of a
# quantity in each treatment and, with `individuals`, the posterior mean of each
# bat as a small point. A dashed line marks `reference`.
treatment_row_panel <- function(table, quantity, label, reference = NULL, limits = NULL,
                                individuals = NULL) {
  pick <- function(x) {
    x <- x[x$quantity == quantity, ]
    x$y <- as.integer(x$treatment)
    x
  }
  rows <- pick(table)
  shift <- if (is.null(individuals)) 0 else 0.14
  p <- ggplot(rows, aes(mean, y - shift, colour = treatment))
  if (!is.null(reference))
    p <- p + geom_vline(xintercept = reference, linetype = "dashed", colour = PAPER_MUTED,
                        linewidth = pt(0.8))
  if (!is.null(individuals)) {
    set.seed(1)
    points <- pick(individuals)
    points$y <- points$y + 0.18 + runif(nrow(points), -0.1, 0.1)
    p <- p + geom_point(data = points, aes(mean, y), size = 0.8, alpha = 0.75)
  }
  p + geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", width = 0.22,
                    linewidth = pt(1.1)) +
    geom_point(size = 1.9) +
    scale_colour_manual(values = treatment_colors, guide = "none") +
    scale_y_reverse(breaks = 1:4, labels = treatment_names, limits = c(4.5, 0.5),
                    expand = c(0, 0)) +
    scale_x_continuous(limits = limits,
                       breaks = if (identical(limits, c(0, 1))) c(0, 0.5, 1) else waiver()) +
    labs(x = label, y = NULL) + theme_paper_rows()
}

# The six quantities that describe a typical bat of each treatment.
typical_individual_plot <- function(table, density_limits) {
  panel <- function(...) treatment_row_panel(table, ...)
  panels <- list(
    panel("p", "Mixture weight, p(directed)", 0.5, c(0, 1)),
    panel("kappa", "Concentration (\u03ba)"),
    panel("dens0_dir", "Density at the goal (von Mises)", 1 / (2 * pi), density_limits),
    panel("goal30", "Goalward probability (\u00b130\u00b0)", 30 / 180, c(0, 1)),
    panel("goal90", "Goalward probability (\u00b190\u00b0)", 90 / 180, c(0, 1)),
    panel("align0", "Mean cosine to the goal", NULL, c(0, 1)))
  for (i in c(2, 3, 5, 6)) panels[[i]] <- panels[[i]] + theme(axis.text.y = element_blank())
  patchwork::wrap_plots(panels, ncol = 3)
}

# Four of these quantities for every bat, with their expected value for a new
# bat of the treatment.
individual_summary_plot <- function(new_individuals, individuals, density_limits) {
  panel <- function(...) treatment_row_panel(new_individuals, ..., individuals = individuals)
  patchwork::wrap_plots(
    panel("p", "Mixture weight, p(directed)", 0.5, c(0, 1)),
    panel("kappa", "Concentration (\u03ba)"),
    panel("dens0_mix", "Predictive density (1/rad)", 1 / (2 * pi), density_limits),
    panel("align0", "Mean cosine to the goal", NULL, c(0, 1)), ncol = 1)
}
