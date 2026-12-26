# Periodic predictors: the fitted activity curves.
#
# Sourced by notebooks_r/periodic_not_circular.ipynb after
# periodic_not_circular_data.R.

# Posterior detection probability per one-hour occasion for a typical site
# (random intercept zero: re_formula = NA), median and HDI per hour.
black_bear_activity <- function(fit, hours = seq(0, 24, by = 0.1), prob = 0.9) {
  grid <- expand.grid(Time = hours, Season = c("Spring", "Fall"))
  grid$Season <- factor(grid$Season, levels = c("Spring", "Fall"))
  grid <- cbind(grid, bear_harmonics(grid$Time))
  grid$trials <- 1
  p <- brms::posterior_epred(fit, newdata = grid, re_formula = NA)  # draws x rows
  bounds <- t(apply(p, 2, linear_hdi, prob = prob))
  data.frame(grid[c("Season", "Time")], median = apply(p, 2, median),
             low = bounds[, "low"], high = bounds[, "high"])
}
