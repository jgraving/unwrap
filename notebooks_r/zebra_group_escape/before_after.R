# Zebra headings before and after the approach, without the neighbors: the
# saved fit, its checks, table and figure. The notebook writes the model in
# brms with the package's family marginal_von_mises(). R version of
# notebooks/zebra_group_escape/before_after.py and before_after_plots.py.
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb after
# the package (R/) and plots.R.

ZEBRA_BA_GATES <- list(max_rhat = 1.01, min_ess = 400, max_divergences = 0)
ZEBRA_BA_FLIGHTS <- c("066", "074", "083", "088")
# Every flight before (0) and after (1) the approach, the order of the columns of the draws below.
ZEBRA_FLIGHT_APPROACH <- data.frame(
  Flight = rep(paste0("observation", ZEBRA_BA_FLIGHTS), each = 2),
  Approach = rep(0:1, 4))
# Bump the version when the model changes.
ZEBRA_BA_CACHE <- "zebra_before_after_by_flight_v3"

# Divergences and the worst R-hat and ESS over every parameter. The mean
# directions are centred on their circular mean first, so the diagnostics do
# not depend on where the angle wraps.
zebra_before_after_checks <- function(fit) {
  d <- posterior::as_draws_array(fit)
  variables <- posterior::variables(d)
  directions <- grep("^b_Flight", variables, value = TRUE)
  d <- posterior::subset_draws(d, grep("^(b|sd|r)_", variables, value = TRUE))
  for (v in directions) {
    x <- d[, , v]
    d[, , v] <- wrap_pi(x - circular_mean(as.numeric(x)))
  }
  s <- posterior::summarise_draws(d, "rhat", "ess_bulk", "ess_tail")
  ess <- pmin(s$ess_bulk, s$ess_tail)
  divergences <- count_divergences(fit)
  data.frame(parameters = nrow(s), divergences = divergences,
    max_rhat = max(s$rhat), max_rhat_parameter = s$variable[which.max(s$rhat)],
    min_ess_bulk = min(s$ess_bulk), min_ess_tail = min(s$ess_tail),
    min_ess = min(ess), min_ess_parameter = s$variable[which.min(ess)],
    passed = divergences <= ZEBRA_BA_GATES$max_divergences &&
      max(s$rhat) <= ZEBRA_BA_GATES$max_rhat && min(ess) >= ZEBRA_BA_GATES$min_ess)
}

# Von Mises density at the mean direction, exp(kappa) / (2 pi I0(kappa)).
zebra_peak_density <- function(kappa) exp(kappa - log_i0(kappa)) / (2 * pi)

# What was observed, before any model: one row per flight, before and after the approach, with the
# number of zebras and steps, how consistent the headings of one zebra are (mean
# resultant length of each zebra, averaged with its number of steps as weight)
# and how closely the zebras agree (mean resultant length of their mean
# directions).
zebra_observed_table <- function(individuals) {
  do.call(rbind, lapply(ZEBRA_BA_FLIGHTS, function(flight) {
    do.call(rbind, lapply(0:1, function(x) {
      d <- individuals[as.character(individuals$Flight) == paste0("observation", flight) &
                         individuals$Approach == x, ]
      data.frame(flight = flight, approach = c("before", "after")[x + 1],
                 zebras = nrow(d), steps = sum(d$n),
                 "within individuals" = sum(sqrt(d$C^2 + d$S^2)) / sum(d$n),
                 "between individuals" = resultant_length(atan2(d$S, d$C)), check.names = FALSE)
    }))
  }))
}

# Draws (draw x rows of ZEBRA_FLIGHT_APPROACH) of the mean directions, the two
# concentrations (between individuals, kappa_mu, and within an individual with average
# effects, kappa) and the density at the mean direction for each. direction
# holds the draws of each zebra's mean direction, one column per row of the
# model's data.
zebra_before_after_quantities <- function(fit) {
  population <- cbind(ZEBRA_FLIGHT_APPROACH, n = 1, C = 0, S = 0, Individual = NA)
  draws <- function(dpar, ...) unname(brms::posterior_linpred(fit, dpar = dpar,
                                                              transform = TRUE, ...))
  average <- function(dpar) draws(dpar, newdata = population, re_formula = NA)
  kappa_mu <- average("kappamu")
  kappa <- average("kappa")
  set.seed(42)
  list(mu = wrap_pi(average("mu")), kappa_mu = kappa_mu, kappa = kappa,
       between = zebra_peak_density(kappa_mu), within = zebra_peak_density(kappa),
       direction = draw_group_directions(draws("mu"), draws("kappa"), draws("kappamu"),
                                         fit$data$C, fit$data$S))
}

# 90% HDI of log(x), on the scale of x, for a concentration whose posterior has
# a long upper tail.
zebra_log_hdi <- function(x) exp(linear_hdi(log(x), 0.9))

# One row per flight, before and after the approach: the concentrations between (kappa_mu) and
# within individuals (kappa), each with its mean resultant length, and the rotation of
# mean direction with the approach (degrees, clockwise). Posterior mean and 90%
# HDI, and for the concentrations the median and the 90% HDI on the log scale.
zebra_before_after_table <- function(fit) {
  q <- zebra_before_after_quantities(fit)
  interval_text <- function(v, digits) {
    f <- formatC(round(v, digits) + 0, format = "f", digits = digits)  # + 0: no "-0"
    sprintf("%s [%s, %s]", f[1], f[2], f[3])
  }
  concentration <- function(x) interval_text(c(median(x), zebra_log_hdi(x)), 1)
  resultant <- function(x)
    interval_text(interval_row(resultant_length_from_concentration(x), prob = 0.9), 2)
  do.call(rbind, lapply(seq_len(nrow(ZEBRA_FLIGHT_APPROACH)), function(k) {
    post <- k %% 2 == 0
    data.frame(flight = ZEBRA_BA_FLIGHTS[(k + 1) %/% 2],
      approach = if (post) "after" else "before",
      "kappa_mu (between)" = concentration(q$kappa_mu[, k]),
      "resultant length (between)" = resultant(q$kappa_mu[, k]),
      "kappa (within)" = concentration(q$kappa[, k]),
      "resultant length (within)" = resultant(q$kappa[, k]),
      "rotation (deg)" = if (post) interval_text(180 / pi *
        interval_row(wrap_pi(q$mu[, k] - q$mu[, k - 1]), TRUE, 0.9), 0) else "",
      check.names = FALSE)
  }))
}

# kappa_mu (between individuals, left) and kappa (within a typical individual, right)
# before and after the approach in each flight, on log axes (posterior median,
# 90% HDI on the log scale), and below them their mean resultant lengths
# (posterior mean, 90% HDI). Intervals are cut at 0.1.
zebra_concentrations_plot <- function(fit) {
  q <- zebra_before_after_quantities(fit)
  labels <- c(before = "Before the approach", after = "After the approach")
  panel <- function(x, log, title = NULL, xlab = NULL, ylab = NULL) {
    d <- do.call(rbind, lapply(seq_len(ncol(x)), function(k) {
      v <- if (log) c(mean = median(x[, k]), zebra_log_hdi(x[, k])) else
        interval_row(resultant_length_from_concentration(x[, k]), prob = 0.9)
      data.frame(flight = (k + 1) %/% 2, approach = c("before", "after")[(k - 1) %% 2 + 1],
                 value = v[[1]], low = v[[2]], high = v[[3]])
    }))
    d$approach <- factor(d$approach, levels = c("before", "after"))
    d$x <- d$flight + ifelse(d$approach == "before", -0.17, 0.17)
    if (log) d$low <- pmax(d$low, 0.1)
    ggplot(d, aes(x, value)) +
      geom_line(aes(group = flight), colour = "grey60", linewidth = 0.3) +
      geom_linerange(aes(ymin = low, ymax = high, colour = approach), linewidth = 0.6) +
      geom_point(aes(colour = approach, shape = approach), size = 1.7) +
      scale_colour_manual(values = zebra_approach_colors, breaks = names(labels),
                          labels = labels, name = NULL) +
      scale_shape_manual(values = zebra_approach_shapes, breaks = names(labels),
                         labels = labels, name = NULL) +
      scale_x_continuous(breaks = 1:4, labels = ZEBRA_BA_FLIGHTS, limits = c(0.5, 4.5)) +
      (if (log) scale_y_log10(breaks = 10^(-1:3), labels = c("0.1", "1", "10", "100", "1000"),
                              limits = c(0.1, 4000), expand = c(0, 0)) else
        scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1.0"),
                           limits = c(0, 1.05), expand = c(0, 0))) +
      labs(x = xlab, y = ylab, title = title) + zebra_theme()
  }
  patchwork::wrap_plots(
    panel(q$kappa_mu, TRUE, title = expression("Between individuals (" * kappa[mu] * ")"),
          ylab = "Concentration"),
    panel(q$kappa, TRUE, title = expression("Within individuals (" * kappa * ")")),
    panel(q$kappa_mu, FALSE, xlab = "Flight", ylab = "Mean resultant length"),
    panel(q$kappa, FALSE, xlab = "Flight"),
    ncol = 2, guides = "collect") & theme(legend.position = "bottom")
}

# Each flight in compass directions (north at the top, clockwise). Outside the
# ring, the population distribution of the zebras' mean directions (height is
# the square root of the density, averaged over the draws of kappa_mu); inside,
# each zebra's mean direction. Right, the predictive densities.
zebra_before_after_plot <- function(fit) {
  q <- zebra_before_after_quantities(fit)
  approach <- function(j) factor(c("before", "after")[j], levels = c("before", "after"))
  at <- function(theta, r) data.frame(x = r * sin(theta), y = r * cos(theta))
  t <- seq(-pi, pi, length.out = 721)
  circle <- at(t, 1)
  ring <- function(i) {
    curves <- do.call(rbind, lapply(1:2, function(j) {
      k <- 2 * (i - 1) + j
      # exp(kappa (cos t - 1)) times the density at the mean, averaged over draws
      p <- vapply(t, function(a) mean(exp(q$kappa_mu[, k] * (cos(a) - 1)) * q$between[, k]),
                  numeric(1))
      cbind(at(t + circular_mean(q$mu[, k]), 1 + 0.32 * sqrt(p)), approach = approach(j))
    }))
    # The band between the curve and the ring: the curve, then the ring back.
    bands <- do.call(rbind, lapply(split(curves, curves$approach), function(d) {
      back <- atan2(d$x, d$y)[nrow(d):1]
      rbind(d, cbind(at(back, 1), approach = d$approach[1]))
    }))
    dots <- do.call(rbind, lapply(1:2, function(j) {
      this <- ZEBRA_FLIGHT_APPROACH[2 * (i - 1) + j, ]
      rows <- which(fit$data$Flight == this$Flight &
                      fit$data$Approach == this$Approach)
      theta <- vapply(rows, function(r) circular_mean(q$direction[, r]), numeric(1))
      cbind(at(theta, 0.87 - 0.13 * (j - 1)), approach = approach(j))
    }))
    ticks <- data.frame(at((0:3) * pi / 2, 0.93), end = at((0:3) * pi / 2, 1))
    ggplot(mapping = aes(x, y)) +
      geom_path(data = circle, colour = "grey60", linewidth = 0.3) +
      geom_segment(data = ticks, aes(xend = end.x, yend = end.y), colour = "grey35",
                   linewidth = 0.3) +
      annotate("text", x = 0, y = 0.6, label = "N", size = 5.5 / .pt, family = "Arial",
               colour = "grey35") +
      geom_polygon(data = bands, aes(fill = approach), alpha = 0.3) +
      geom_path(data = curves, aes(colour = approach), linewidth = 0.4) +
      geom_point(data = dots, aes(colour = approach, shape = approach), size = 1, alpha = 0.75) +
      scale_colour_manual(values = zebra_approach_colors, guide = "none") +
      scale_fill_manual(values = zebra_approach_colors, guide = "none") +
      scale_shape_manual(values = zebra_approach_shapes, guide = "none") +
      coord_fixed(xlim = c(-2.1, 2.1), ylim = c(-2.1, 2.1), expand = FALSE) +
      ggtitle(paste("Flight", ZEBRA_BA_FLIGHTS[i])) + theme_void(base_family = "Arial") +
      theme(plot.title = element_text(hjust = 0.5, size = 7))
  }
  density_panel <- function(x, title, ylab, y_scale) {
    d <- do.call(rbind, lapply(seq_len(ncol(x)), function(k) {
      j <- (k - 1) %% 2 + 1
      data.frame(flight = (k + 1) %/% 2, approach = approach(j),
                 as.list(interval_row(x[, k], prob = 0.9)))
    }))
    d$x <- d$flight + ifelse(d$approach == "before", -0.17, 0.17)
    ggplot(d, aes(x, mean)) +
      geom_hline(yintercept = 1 / (2 * pi), colour = "grey50", linewidth = 0.3,
                 linetype = "dashed") +
      geom_line(aes(group = flight), colour = "grey60", linewidth = 0.3) +
      geom_linerange(aes(ymin = low, ymax = high, colour = approach), linewidth = 0.6) +
      geom_point(aes(colour = approach, shape = approach), size = 1.7) +
      scale_colour_manual(values = zebra_approach_colors, guide = "none") +
      scale_shape_manual(values = zebra_approach_shapes, guide = "none") +
      scale_x_continuous(breaks = 1:4, labels = ZEBRA_BA_FLIGHTS, limits = c(0.5, 4.5)) +
      y_scale + labs(x = "Flight", y = ylab, title = title) + zebra_theme()
  }
  between <- density_panel(q$between, "Between\nindividuals",
    density_label("Predictive density"),
    scale_y_log10(breaks = c(0.3, 1, 3, 10), labels = c("0.3", "1", "3", "10"),
                  limits = c(0.13, 25)))
  within <- density_panel(q$within, "Within\nindividuals", NULL,
    scale_y_continuous(breaks = c(0, 0.5, 1, 1.5), labels = c("0", "0.5", "1.0", "1.5"),
                       limits = c(0, 1.5), expand = c(0, 0)))
  patchwork::wrap_plots(c(lapply(1:4, ring), list(between, within)), nrow = 1,
                        widths = c(1.35, 1.35, 1.35, 1.35, 1, 1))
}
