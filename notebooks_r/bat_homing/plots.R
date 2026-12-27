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

# Ring plots of a bat_ppc() table: the observed density as a dark line, the simulated
# ones as a colored line and band, and a line toward the goal at 0 degrees. The densities
# are drawn outward from the ring at 1.
ppc_ring_plot <- function(check, line) {
  ggplot(check, aes(theta, colour = treatment, fill = treatment)) +
    geom_line(aes(y = 1), colour = "grey78", linewidth = 0.25) +
    geom_line(aes(y = 2), colour = "grey78", linewidth = 0.25) +
    geom_segment(data = function(d) d[abs(d$theta) < 1e-9, ], aes(xend = theta, y = 1, yend = 2),
                 colour = "grey78", linewidth = 0.25) +
    geom_ribbon(aes(ymin = 1 + low, ymax = 1 + high), alpha = 0.3, colour = NA) +
    geom_line(aes(y = 1 + median, linetype = "Model"), linewidth = line) +
    geom_line(aes(y = 1 + observed, linetype = "Data"), colour = PAPER_INK, linewidth = 0.7 * line) +
    scale_x_continuous(limits = c(-pi, pi), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, NA), expand = c(0, 0)) +
    scale_colour_manual(values = treatment_colors, aesthetics = c("colour", "fill"), guide = "none") +
    scale_linetype_manual(values = c("Data" = "solid", "Model" = "solid"),
                          name = NULL) +
    guides(linetype = guide_legend(override.aes = list(colour = c(PAPER_INK, "grey45")))) +
    coord_polar(start = pi, clip = "off") + theme_void(base_size = 8, base_family = "Arial") +
    theme(legend.position = "bottom", legend.text = element_text(size = 8),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(7, 7, 7, 7))
}

# Densities as shares of `top`, at which they reach the outer ring.
scale_densities <- function(check, top) {
  columns <- c("observed", "median", "low", "high")
  check[columns] <- 0.9 * check[columns] / top
  check
}

# The check at the population level, one ring per treatment on one scale.
population_ppc_plot <- function(check, tag_grid) {
  labels <- setNames(paste0(treatment_names, "\n", table(tag_grid$treatment), " individuals"),
                     names(treatment_names))
  ppc_ring_plot(scale_densities(check, max(check$high, check$observed)), line = 0.6) +
    facet_wrap(~ treatment, nrow = 1, labeller = labeller(treatment = labels))
}

# The check of each bat, with the bats of each treatment together. Each panel has its
# own scale.
individual_ppc_plot <- function(check) {
  check <- scale_densities(check, ave(pmax(check$high, check$observed), check$tag, FUN = max))
  tags <- check[!duplicated(check$tag), ]
  place <- ave(seq_along(tags$tag), tags$treatment, FUN = seq_along) - 1L
  rows <- cumsum(c(0, head(ceiling(table(tags$treatment) / 10), -1)))
  row <- rows[as.integer(tags$treatment)] + place %/% 10
  check$column <- (place %% 10)[match(check$tag, tags$tag)]
  check$row <- row[match(check$tag, tags$tag)]
  names_by_row <- setNames(rep("", max(row) + 1), 0:max(row))
  names_by_row[as.character(rows)] <- treatment_names
  ppc_ring_plot(check, line = 0.4) +
    facet_grid(row ~ column, switch = "y", labeller = labeller(row = names_by_row)) +
    theme(strip.text.x = element_blank(), strip.text.y.left = element_text(size = 8, hjust = 0),
          strip.clip = "off", panel.spacing = grid::unit(1, "pt"))
}

# The directedness of each bat over the distance to its destination
# (individual_curves in posthoc.R): one panel per treatment, and one line with its
# HDI per bat. A line has a gap where the bat has no steps.
individual_curve_plot <- function(curves) {
  panels <- lapply(1:4, function(t) {
    ggplot(curves[curves$treatment == t, ], aes(distance, mean, group = tag)) +
      geom_hline(yintercept = 0.5, colour = "grey90", linetype = "dashed", linewidth = 0.3) +
      geom_ribbon(aes(ymin = low, ymax = high), fill = treatment_colors[[t]], alpha = 0.10,
        na.rm = TRUE) +
      geom_line(colour = treatment_colors[[t]], alpha = 0.75, linewidth = 0.35) +
      scale_x_reverse() +
      scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2), expand = c(0, 0)) +
      labs(title = treatment_names[[t]], x = "Distance to destination (m)",
        y = if (t %in% c(1, 3)) "Directedness") +
      theme_paper(base_size = 8) +
      theme(plot.title = element_text(size = 9, hjust = 0.5, colour = treatment_colors[[t]]),
        axis.text.y = if (t %in% c(2, 4)) element_blank() else element_text())
  })
  patchwork::wrap_plots(panels, ncol = 2)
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
# The population-level posterior predictive density under each treatment, for any
# of the four models: of the bearings (top) and of the mean directions (bottom). The
# line marks the direction to the goal. `density` is
# bat_new_individual_density(). The curves are drawn outward from the ring
# (posterior mean and pointwise 90% HDI), and the two rows have different
# scales. In the top row, the dark line is the kernel density of the observed
# bearings, averaged over bats, and `density` is smoothed with the same kernel
# (KAPPA_KDE_POPULATION). In the bottom row, each circle inside the ring is the
# mean direction of one bat.
# The density of the bearings is an average over bats from the fitted population,
# and its band the uncertainty of this average.
new_individual_plot <- function(density, df_track) {
  ring <- 0.5
  scale <- (1 - ring) / c("Bearings" = 0.60, "Mean direction" = 1.15)
  kinds <- names(scale)
  density$kind <- factor(kinds[density$kind], levels = kinds)
  density$theta <- density$theta %% (2 * pi)
  density <- density[order(density$kind, density$treatment, density$theta), ]
  first <- density[!duplicated(density[c("kind", "treatment")]), ]
  density <- rbind(density, transform(first, theta = theta + 2 * pi))
  radius <- function(d, kind) ring + unname(scale[as.character(kind)]) * d
  for (column in c("mean", "low", "high")) density[[column]] <- radius(density[[column]], density$kind)
  bats <- df_track[!duplicated(df_track$tag), ]
  directions <- vapply(as.character(bats$tag), function(tag)
    circular_mean(df_track$HeadingRadians[df_track$tag == tag]), numeric(1))
  points <- data.frame(theta = directions %% (2 * pi), r = 0.41, treatment = bats$treatment,
                       kind = factor(kinds[2], levels = kinds))
  circle <- seq(0, 2 * pi, length.out = 181)
  by_bat <- vapply(as.character(bats$tag), function(tag)
    vonmises_kde(df_track$HeadingRadians[df_track$tag == tag], circle, KAPPA_KDE_POPULATION),
    numeric(length(circle)))
  observed <- do.call(rbind, lapply(levels(factor(bats$treatment)), function(t) data.frame(
    theta = circle, r = radius(rowMeans(by_bat[, bats$treatment == t, drop = FALSE]), kinds[1]),
    treatment = factor(t, levels = levels(factor(bats$treatment))),
    kind = factor(kinds[1], levels = kinds))))
  labels <- setNames(paste0(treatment_names, "\n", table(bats$treatment), " individuals"),
                     names(treatment_names))
  ggplot(density, aes(theta, colour = treatment, fill = treatment)) +
    paper_ring(ring = ring, rmax = 1.06, crosshair = FALSE) +
    annotate("segment", x = 0, xend = 0, y = ring, yend = 1.06, colour = "#9a9a9a",
             linewidth = pt(0.7)) +
    geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.3, colour = NA) +
    geom_path(aes(y = mean, linetype = "Model"), linewidth = pt(1.5)) +
    geom_path(data = observed, aes(y = r, linetype = "Data"), colour = PAPER_INK,
              linewidth = pt(1)) +
    geom_point(data = points, aes(y = r, shape = "Data"), fill = "white",
               colour = PAPER_INK, stroke = 0.6, size = 1.3) +
    facet_grid(kind ~ treatment, switch = "y", labeller = labeller(treatment = labels)) +
    scale_colour_manual(values = treatment_colors, aesthetics = c("colour", "fill"),
                        guide = "none") +
    scale_linetype_manual(values = c("Data" = "solid", "Model" = "solid"),
                          name = NULL) +
    # The same limits as the lines, so that the curve and the circles share one key.
    scale_shape_manual(values = c("Data" = 21, "Model" = NA),
                       limits = c("Data", "Model"), name = NULL) +
    guides(linetype = guide_legend(override.aes = list(
             colour = c(PAPER_INK, "grey45"), linewidth = pt(c(1, 1.5)))),
           shape = guide_legend()) +
    theme(legend.position = "bottom", legend.text = element_text(size = 8),
          strip.text = element_text(size = 9, colour = PAPER_INK, lineheight = 1),
          strip.text.y.left = element_text(size = 8.5, angle = 90),
          # coord_polar leaves a margin inside each panel.
          panel.spacing = grid::unit(-20, "pt"), strip.clip = "off",
          plot.margin = margin(4, 4, 4, 8))
}

# The bearings of a few observed bats and the density that each model gives
# them. `densities` is a named list of bat_individual_density(), one per model.
# The dark line is the kernel density of the bearings, and `densities` are smoothed
# with the same kernel (kde_concentration()). The dotted line is the uniform density. The last model has the color of the treatment.
# `title` says how the bats were chosen.
individual_bearings_plot <- function(densities, df_track, title = NULL) {
  models <- names(densities)
  curves <- do.call(rbind, Map(function(d, model) cbind(d, model = model), densities, models))
  curves$model <- factor(curves$model, levels = models)
  tags <- unique(densities[[1]]$tag)
  treatment <- df_track$treatment[match(tags, df_track$tag)]
  angles <- seq(-pi, pi, length.out = 361)
  observed <- do.call(rbind, lapply(tags, function(tag) data.frame(tag = tag, theta = angles,
    density = vonmises_kde(df_track$HeadingRadians[df_track$tag == tag], angles,
                           kde_concentration(sum(df_track$tag == tag))))))
  titles <- setNames(paste0(treatment_names[as.character(treatment)], " (individual ", tags, ")"), tags)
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
    geom_line(data = observed, aes(y = density, linetype = "Data"), colour = PAPER_INK,
              linewidth = pt(1)) +
    facet_wrap(~ tag, nrow = 1, labeller = as_labeller(titles)) +
    scale_linetype_manual(values = c(Data = "solid",
                                     setNames(c(rep("42", length(models) - 1L), "solid"), models),
                                     Uniform = "12"),
                          breaks = c("Data", models, "Uniform"), name = NULL) +
    guides(linetype = guide_legend(override.aes = list(
      colour = c(PAPER_INK, rep("#6e6e6e", length(models)), PAPER_MUTED),
      linewidth = pt(c(1, rep(1.5, length(models)), 0.7))))) +
    scale_x_continuous(breaks = seq(-180, 180, 90),
                       labels = c("", "\u221290\u00b0", "goal", "90\u00b0", ""), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = density_label("Density"), title = title) + theme_paper() +
    theme(legend.position = "bottom", panel.spacing = grid::unit(10, "pt"),
          plot.title = element_text(size = 9, hjust = 0.5, face = "plain"))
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
    labs(x = NULL, y = density_label("Density difference\nvs. control")) + theme_paper()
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
    panel("align0", "Alignment with the goal", NULL, c(0, 1)))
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
    panel("dens0_mix", density_label("Predictive density"), 1 / (2 * pi), density_limits),
    panel("align0", "Alignment with the goal", NULL, c(0, 1)), ncol = 1)
}
