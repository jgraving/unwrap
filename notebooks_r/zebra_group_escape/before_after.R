# Zebra headings before and after the approach, without the neighbors: the
# model (before_after.stan, this folder), its checks, table and figure. R
# version of notebooks/zebra_group_escape/before_after.py and
# before_after_plots.py.
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb after
# the package (R/) and plots.R.

# Seed and sampling settings of the Python version.
ZEBRA_BA <- list(seed = 42L, chains = 4L, warmup = 2000L, sampling = 2000L,
                 adapt_delta = 0.95)
ZEBRA_BA_GATES <- list(max_rhat = 1.01, min_ess = 400, max_divergences = 0)
ZEBRA_BA_FLIGHTS <- c("066", "074", "083", "088")
# Flight and period pairs: pre and post of each flight in turn.
ZEBRA_BA_CELLS <- paste(rep(ZEBRA_BA_FLIGHTS, each = 2), c("pre", "post"), sep = "_")
ZEBRA_BA_CACHE <- "zebra_before_after_by_flight_v1"

# One row per zebra and period: its flight and period (cell), number of steps
# n and the sums C and S of the cosines and sines of their compass headings.
zebra_before_after_data <- function(df) {
  key <- interaction(as.character(df$Track), df$Approach, drop = TRUE, sep = "|",
                     lex.order = TRUE)
  first <- df[match(levels(key), key), ]
  track <- as.character(first$Track)
  cell <- paste(sub(".*(\\d{3})$", "\\1", as.character(first$Observation)),
                ifelse(first$Approach == 1, "post", "pre"), sep = "_")
  zebras <- sort(unique(track))
  list(N = nlevels(key), J = length(ZEBRA_BA_CELLS), I = length(zebras),
       cell = match(cell, ZEBRA_BA_CELLS), zebra = match(track, zebras),
       post = as.numeric(first$Approach), n = as.numeric(table(key)),
       C = as.vector(rowsum(cos(df$Heading), key)[levels(key), ]),
       S = as.vector(rowsum(sin(df$Heading), key)[levels(key), ]),
       track = track)
}

# Reads the saved fit, or samples it. Returns the draws (iteration x chain x
# variable), the sampler diagnostics and the data.
fit_zebra_before_after <- function(df, stan_file, settings = ZEBRA_BA) {
  data <- zebra_before_after_data(df)
  iter <- settings$warmup + settings$sampling
  # Quiet: the fit holds its data, which is compared with the current data here.
  fit <- suppressMessages(unwrap_load_fit_cache(ZEBRA_BA_CACHE, settings$seed, iter,
                                                settings$warmup))
  if (!is.null(fit) && isTRUE(all.equal(fit$data, data))) return(fit)
  model <- cmdstanr::cmdstan_model(stan_file, dir = tempdir())
  s <- model$sample(data = data[names(data) != "track"], seed = settings$seed,
    chains = settings$chains, parallel_chains = settings$chains,
    iter_warmup = settings$warmup, iter_sampling = settings$sampling,
    adapt_delta = settings$adapt_delta, refresh = 1000)
  keep <- c("mu", "kappa_mu", "log_kappa", "sd_zebra", "sd_zebra_approach",
            "z_u", "z_v", "u", "v", "direction")
  fit <- list(draws = s$draws(keep), sampler = s$sampler_diagnostics(), data = data,
              settings = settings, cmdstan = as.character(cmdstanr::cmdstan_version()))
  unwrap_save_fit_cache(ZEBRA_BA_CACHE, fit, settings$seed, iter, settings$warmup)
  fit
}

# Divergences and the worst R-hat and ESS over every parameter. Directions are
# centred on their circular mean first, so the diagnostics do not depend on
# where the angle wraps.
zebra_before_after_checks <- function(fit) {
  d <- fit$draws
  for (v in grep("^(mu|direction)\\[", posterior::variables(d), value = TRUE)) {
    x <- d[, , v]
    d[, , v] <- wrap_pi(x - circular_mean(as.numeric(x)))
  }
  s <- posterior::summarise_draws(d, "rhat", "ess_bulk", "ess_tail")
  ess <- pmin(s$ess_bulk, s$ess_tail)
  divergences <- sum(fit$sampler[, , "divergent__"])
  data.frame(parameters = nrow(s), divergences = divergences,
    max_rhat = max(s$rhat), max_rhat_parameter = s$variable[which.max(s$rhat)],
    min_ess = min(ess), min_ess_parameter = s$variable[which.min(ess)],
    passed = divergences <= ZEBRA_BA_GATES$max_divergences &&
      max(s$rhat) <= ZEBRA_BA_GATES$max_rhat && min(ess) >= ZEBRA_BA_GATES$min_ess)
}

# Von Mises density at the mean direction, exp(kappa) / (2 pi I0(kappa)).
zebra_peak_density <- function(kappa) 1 / (2 * pi * besselI(kappa, 0, expon.scaled = TRUE))

# Draws (draw x cell) of the mean directions and of the two densities: between
# zebras (from kappa_mu) and within a zebra with average effects (from kappa).
zebra_before_after_quantities <- function(fit) {
  m <- unclass(posterior::as_draws_matrix(fit$draws))
  pick <- function(name, n) m[, sprintf("%s[%d]", name, seq_len(n)), drop = FALSE]
  J <- fit$data$J
  list(mu = pick("mu", J), kappa_mu = pick("kappa_mu", J),
       between = zebra_peak_density(pick("kappa_mu", J)),
       within = zebra_peak_density(exp(pick("log_kappa", J))),
       direction = pick("direction", fit$data$N))
}

# One row per flight, posterior mean and 90% HDI: the shift in mean direction
# (degrees, clockwise) and the two densities (per radian; uniform is 0.16).
zebra_before_after_table <- function(fit) {
  q <- zebra_before_after_quantities(fit)
  cell_text <- function(x, digits, angular = FALSE, scale = 1) {
    v <- scale * interval_row(as.numeric(x), angular, 0.9)
    f <- formatC(round(v, digits) + 0, format = "f", digits = digits)  # + 0: no "-0"
    sprintf("%s [%s, %s]", f[1], f[2], f[3])
  }
  do.call(rbind, lapply(seq_along(ZEBRA_BA_FLIGHTS), function(i) {
    pre <- 2 * i - 1; post <- 2 * i
    data.frame(flight = ZEBRA_BA_FLIGHTS[i],
      "shift (deg)" = cell_text(wrap_pi(q$mu[, post] - q$mu[, pre]), 0, TRUE, 180 / pi),
      "between, pre-approach" = cell_text(q$between[, pre], 2),
      "between, post-approach" = cell_text(q$between[, post], 2),
      "within, pre-approach" = cell_text(q$within[, pre], 2),
      "within, post-approach" = cell_text(q$within[, post], 2),
      check.names = FALSE)
  }))
}

# Each flight in compass directions (north at the top, clockwise). Outside the
# ring, the population distribution of the zebras' mean directions (height is
# the square root of the density, averaged over the draws of kappa_mu); inside,
# each zebra's mean direction. Right, the predictive densities.
zebra_before_after_plot <- function(fit) {
  q <- zebra_before_after_quantities(fit)
  period <- function(j) factor(c("pre", "post")[j], levels = c("pre", "post"))
  at <- function(theta, r) data.frame(x = r * sin(theta), y = r * cos(theta))
  t <- seq(-pi, pi, length.out = 721)
  circle <- at(t, 1)
  ring <- function(i) {
    curves <- do.call(rbind, lapply(1:2, function(j) {
      k <- 2 * (i - 1) + j
      # exp(kappa (cos t - 1)) times the density at the mean, averaged over draws
      p <- vapply(t, function(a) mean(exp(q$kappa_mu[, k] * (cos(a) - 1)) * q$between[, k]),
                  numeric(1))
      cbind(at(t + circular_mean(q$mu[, k]), 1 + 0.32 * sqrt(p)), period = period(j))
    }))
    # The band between the curve and the ring: the curve, then the ring back.
    bands <- do.call(rbind, lapply(split(curves, curves$period), function(d) {
      back <- atan2(d$x, d$y)[nrow(d):1]
      rbind(d, cbind(at(back, 1), period = d$period[1]))
    }))
    dots <- do.call(rbind, lapply(1:2, function(j) {
      rows <- which(fit$data$cell == 2 * (i - 1) + j)
      theta <- vapply(rows, function(r) circular_mean(q$direction[, r]), numeric(1))
      cbind(at(theta, 0.87 - 0.13 * (j - 1)), period = period(j))
    }))
    ticks <- data.frame(at((0:3) * pi / 2, 0.93), end = at((0:3) * pi / 2, 1))
    ggplot(mapping = aes(x, y)) +
      geom_path(data = circle, colour = "grey60", linewidth = 0.3) +
      geom_segment(data = ticks, aes(xend = end.x, yend = end.y), colour = "grey35",
                   linewidth = 0.3) +
      annotate("text", x = 0, y = 0.6, label = "N", size = 5.5 / .pt, family = "Arial",
               colour = "grey35") +
      geom_polygon(data = bands, aes(fill = period), alpha = 0.3) +
      geom_path(data = curves, aes(colour = period), linewidth = 0.4) +
      geom_point(data = dots, aes(colour = period, shape = period), size = 1, alpha = 0.75) +
      scale_colour_manual(values = zebra_condition_colors, guide = "none") +
      scale_fill_manual(values = zebra_condition_colors, guide = "none") +
      scale_shape_manual(values = zebra_condition_shapes, guide = "none") +
      coord_fixed(xlim = c(-2.1, 2.1), ylim = c(-2.1, 2.1), expand = FALSE) +
      ggtitle(paste("Flight", ZEBRA_BA_FLIGHTS[i])) + theme_void(base_family = "Arial") +
      theme(plot.title = element_text(hjust = 0.5, size = 7))
  }
  density_panel <- function(x, title, ylab, y_scale) {
    d <- do.call(rbind, lapply(seq_len(ncol(x)), function(k) {
      j <- (k - 1) %% 2 + 1
      data.frame(flight = (k + 1) %/% 2, period = period(j),
                 as.list(interval_row(x[, k], prob = 0.9)))
    }))
    d$x <- d$flight + ifelse(d$period == "pre", -0.17, 0.17)
    ggplot(d, aes(x, mean)) +
      geom_hline(yintercept = 1 / (2 * pi), colour = "grey50", linewidth = 0.3,
                 linetype = "dashed") +
      geom_line(aes(group = flight), colour = "grey60", linewidth = 0.3) +
      geom_linerange(aes(ymin = low, ymax = high, colour = period), linewidth = 0.6) +
      geom_point(aes(colour = period, shape = period), size = 1.7) +
      scale_colour_manual(values = zebra_condition_colors, guide = "none") +
      scale_shape_manual(values = zebra_condition_shapes, guide = "none") +
      scale_x_continuous(breaks = 1:4, labels = ZEBRA_BA_FLIGHTS, limits = c(0.5, 4.5)) +
      y_scale + labs(x = "Flight", y = ylab, title = title) + zebra_theme()
  }
  between <- density_panel(q$between, "Between\nindividuals",
    expression("Predictive density (" * rad^-1 * ")"),
    scale_y_log10(breaks = c(0.3, 1, 3, 10), labels = c("0.3", "1", "3", "10"),
                  limits = c(0.13, 25)))
  within <- density_panel(q$within, "Within\nindividuals", NULL,
    scale_y_continuous(breaks = c(0, 0.5, 1, 1.5), labels = c("0", "0.5", "1.0", "1.5"),
                       limits = c(0, 1.5), expand = c(0, 0)))
  patchwork::wrap_plots(c(lapply(1:4, ring), list(between, within)), nrow = 1,
                        widths = c(1.35, 1.35, 1.35, 1.35, 1, 1))
}
