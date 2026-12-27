# Periodic predictors: predictions, summaries and checks of the black bear models.
#
# Sourced by notebooks_r/bear_activity/bear_activity.ipynb after
# data.R. R version of
# notebooks/bear_activity/posthoc.py.

SEASONS <- c("Spring", "Fall")

# Hours with a detection per 1,000 camera-hours, for each season and hour, over all
# sites.
bear_observed_activity <- function(occasions) {
  out <- aggregate(cbind(success, trials) ~ Time + Season, data = occasions, FUN = sum)
  out$rate <- 1000 * out$success / out$trials
  out[c("Season", "Time", "success", "trials", "rate")]
}

# Posterior draws of the detections per 1,000 camera-hours over the day, averaged
# over the sites of the study with their camera-hours as weights, so the values can be
# compared with bear_observed_activity(). A list with one matrix (draws x hours) per
# season.
bear_activity_draws <- function(fit, occasions, hours) {
  effects <- brms::ranef(fit, summary = FALSE)$Site[, , "Intercept"]   # draws x sites
  lapply(setNames(nm = SEASONS), function(season) {
    grid <- data.frame(Time = hours, Season = factor(season, levels = SEASONS), trials = 1)
    grid <- cbind(grid, bear_hour_predictors(hours))
    log_odds <- brms::posterior_linpred(fit, newdata = grid, re_formula = NA)
    rows <- occasions[occasions$Season == season, ]
    w <- tapply(rows$trials, rows$Site, sum)[colnames(effects)]
    total <- 0
    for (j in seq_along(w)) total <- total + w[[j]] * plogis(log_odds + effects[, j])
    1000 * total / sum(w)
  })
}

# Mean and HDI of bear_activity_draws(), one row per season and hour.
bear_activity_curves <- function(fit, occasions, hours = seq(0, 24, by = 0.25), prob = 0.9) {
  draws <- bear_activity_draws(fit, occasions, hours)
  do.call(rbind, lapply(SEASONS, function(season) {
    bounds <- t(apply(draws[[season]], 2, linear_hdi, prob = prob))
    data.frame(Season = factor(season, levels = SEASONS), Time = hours,
               mean = colMeans(draws[[season]]), low = bounds[, "low"], high = bounds[, "high"])
  }))
}

# 7.75 as "07:45", for any hour, also below 0 or above 24.
clock_time <- function(hour) {
  minutes <- round((hour %% 24) * 60) %% (24 * 60)
  sprintf("%02d:%02d", as.integer(minutes %/% 60), as.integer(minutes %% 60))
}

bear_number_text <- function(x, prob = 0.9) {
  h <- linear_hdi(x, prob)
  sprintf("%.2f [%.2f, %.2f]", mean(x), h[["low"]], h[["high"]])
}

# Mean and HDI of a time of day, on the circle. The interval is the shortest one of the
# deviations from the circular mean.
bear_time_text <- function(hours, prob = 0.9, period = 24) {
  angle <- 2 * pi * hours / period
  center <- circular_mean(angle)
  h <- linear_hdi(wrap_pi(angle - center), prob)
  time <- ((center + c(0, h[["low"]], h[["high"]])) * period / (2 * pi)) %% period
  sprintf("%s [%s, %s]", clock_time(time[1]), clock_time(time[2]), clock_time(time[3]))
}

# The estimates of a model in words, for each season (mean and HDI).
bear_estimate_table <- function(fit, prob = 0.9) {
  draws <- as.data.frame(posterior::as_draws_df(fit))
  columns <- lapply(SEASONS, function(season) {
    # spring is the reference season, and autumn (Fall) also has the interaction
    coefficient <- function(name) {
      value <- draws[[paste0("b_", name)]]
      if (season == "Spring") return(value)
      value + draws[[if (name == "Intercept") "b_SeasonFall" else paste0("b_", name, ":SeasonFall")]]
    }
    out <- c("Detections per 1,000 hours, average log-odds" =
               bear_number_text(1000 * plogis(coefficient("Intercept")), prob))
    if ("b_hour" %in% names(draws)) {
      out["Hour"] <- bear_number_text(coefficient("hour"), prob)
      out["Hour squared"] <- bear_number_text(coefficient("hour_squared"), prob)
    }
    for (period in c(24, 12)) if (paste0("b_cos", period) %in% names(draws)) {
      a <- coefficient(paste0("cos", period))
      b <- coefficient(paste0("sin", period))
      out[paste0(period, "-hour cycle: amplitude")] <- bear_number_text(sqrt(a^2 + b^2), prob)
      out[paste0(period, "-hour cycle: time of the peak")] <-
        bear_time_text(atan2(b, a) * period / (2 * pi), prob, period)
    }
    out["Differences between sites (SD)"] <- bear_number_text(draws$sd_Site__Intercept, prob)
    out
  })
  data.frame(parameter = names(columns[[1]]), Spring = unname(columns[[1]]),
             Autumn = unname(columns[[2]]))
}

# Hours in which bear_peak_table() looks for the highest value.
BEAR_PEAK_WINDOWS <- list(morning = c(3, 13), evening = c(13, 27))

# Time and height of the morning and the evening peak in each season, and the height
# relative to the lowest value between them (mean and HDI).
bear_peak_table <- function(fit, occasions, prob = 0.9) {
  hours <- seq(0, 23.9, by = 0.1)
  draws <- bear_activity_draws(fit, occasions, hours)
  do.call(rbind, lapply(SEASONS, function(season) {
    d <- draws[[season]]
    best <- lapply(BEAR_PEAK_WINDOWS, function(w) {
      inside <- which((hours - w[1]) %% 24 < w[2] - w[1])
      inside[max.col(d[, inside, drop = FALSE], ties.method = "first")]
    })
    between <- vapply(seq_len(nrow(d)), function(s) {
      inside <- hours > hours[best$morning[s]] & hours < hours[best$evening[s]]
      min(Inf, d[s, inside])
    }, numeric(1))
    do.call(rbind, lapply(names(best), function(name) {
      height <- d[cbind(seq_len(nrow(d)), best[[name]])]
      data.frame(Season = SEASON_NAMES[[season]], "highest value in the" = name,
                 time = bear_time_text(hours[best[[name]]], prob),
                 "detections per 1,000 hours" = bear_number_text(height, prob),
                 "relative to the lowest value between them" =
                   bear_number_text(height / between, prob), check.names = FALSE)
    }))
  }))
}

# Detections in every season and hour, observed and simulated from the model for the
# same sites and camera-hours (mean and interval of the simulated totals).
bear_simulated_detections <- function(fit, occasions, prob = 0.9, seed = 42) {
  set.seed(seed)
  simulated <- brms::posterior_predict(fit)   # draws x rows
  cells <- split(seq_len(nrow(occasions)), list(occasions$Time, occasions$Season))
  do.call(rbind, lapply(cells, function(rows) {
    total <- rowSums(simulated[, rows])
    q <- quantile(total, c((1 - prob) / 2, (1 + prob) / 2), names = FALSE)
    data.frame(Season = occasions$Season[rows[1]], Time = occasions$Time[rows[1]],
               mean = mean(total), low = q[1], high = q[2],
               observed = sum(occasions$success[rows]))
  }))
}

# PSIS-LOO of each model (a named list of fits) against the best one, with the
# standard error of each difference across sites.
bear_compare_models <- function(fits, site) {
  scores <- lapply(fits, function(fit) loo::loo(fit))
  elpd <- vapply(scores, function(s) s$estimates["elpd_loo", "Estimate"], numeric(1))
  best <- scores[[which.max(elpd)]]$pointwise[, "elpd_loo"]
  rows <- lapply(names(fits)[order(-elpd)], function(name) {
    s <- scores[[name]]
    difference <- tapply(s$pointwise[, "elpd_loo"] - best, site, sum)
    data.frame(model = name, elpd = elpd[[name]], delta_elpd = sum(difference),
               se_delta_group = sqrt(length(difference) * var(as.vector(difference))),
               pareto_k_max = max(s$diagnostics$pareto_k))
  })
  do.call(rbind, rows)
}
