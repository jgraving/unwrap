# Simulations of the normative_mechanistic example notebook.
#
# Nothing here is fitted to data. The file holds the five small models of the
# page and the tables that summarize them: a policy that steers toward a goal,
# a belief about the current heading, a ring attractor that carries the same
# belief, a spin model that chooses between goals, and headings toward one of
# two goals. The figures are in normative_mechanistic_plots.R, and the Python
# version is notebooks/normative_mechanistic_models.py. Angles are in radians,
# 0 to the right and counterclockwise, unless a name or a column says otherwise.

# Unit vectors (cos angle, sin angle), one row per angle.
unit <- function(angle) cbind(cos(angle), sin(angle))

# n draws from a von Mises distribution around 0, as plain numbers.
draw_turns <- function(n, kappa) {
  wrap_pi(as.numeric(circular::rvonmises(n, mu = vmu(0), kappa = kappa,
                                         control.circular = vm_ctrl)))
}

# --- Steering toward a goal -------------------------------------------------------

# Direction from one or more positions (one per row) to the target.
goal_direction <- function(position, target) {
  atan2(target[2] - position[, 2], target[1] - position[, 1])
}

# Von Mises densities drawn outward from a ring, each scaled to the same
# maximum: the angles and one vector of radii per concentration.
policy_outlines <- function(kappas, mu, ring_radius = 1.75, height = 1) {
  angles <- (0:1023) * (2 * pi / 1024)
  radii <- lapply(kappas, function(kappa) {
    density <- vonmises_pdf(angles, mu, kappa)
    ring_radius + height * (density - min(density)) / (max(density) - min(density) + 1e-12)
  })
  list(angles = angles, radii = radii)
}

# Paths of an animal that aims at the target again before every step. Each
# heading is a draw from a von Mises distribution around the direction of the
# target. Returns positions[step, path, coordinate].
simulate_paths <- function(kappa, seed, start, target, n_paths = 10L, n_steps = 300L,
                           step_length = 0.15) {
  set.seed(seed)
  positions <- array(0, dim = c(n_steps + 1L, n_paths, 2L))
  positions[1, , 1] <- start[1]
  positions[1, , 2] <- start[2]
  for (t in seq_len(n_steps)) {
    here <- matrix(positions[t, , ], ncol = 2)
    heading <- goal_direction(here, target) + draw_turns(n_paths, kappa)
    positions[t + 1L, , ] <- here + step_length * unit(heading)
  }
  positions
}

# How directly the paths of each concentration reach the target.
path_table <- function(paths, kappas, target, radius = 1) {
  rows <- lapply(seq_along(kappas), function(i) {
    p <- paths[[i]]
    near <- sqrt((p[, , 1] - target[1])^2 + (p[, , 2] - target[2])^2) <= radius
    arrival <- apply(near, 2, function(x) if (any(x)) which(x)[1] - 1 else Inf)
    middle <- median(arrival)
    data.frame("κ" = kappas[i],
      "Mean resultant length" = round(resultant_length_from_concentration(kappas[i]), 2),
      "Paths that reach the target" = sprintf("%d of %d", sum(is.finite(arrival)),
                                              length(arrival)),
      "Median number of steps" = if (is.finite(middle)) sprintf("%.0f", middle) else "–",
      check.names = FALSE)
  })
  do.call(rbind, rows)
}

# --- A belief about the current heading -------------------------------------------

# Time step of the simulation, and the reliability of the two cues.
DT <- 0.1
N_STEPS <- 600L
KAPPA_SELF_MOTION <- 20   # the error of self-motion grows by DT / KAPPA_SELF_MOTION per step
KAPPA_LANDMARK <- 5       # reliability of the landmark, per unit of time
START_HEADING <- pi / 2
START_KAPPA <- 5

# Concentration for each mean resultant length, interpolated from a fine table.
# For many values this is much faster than concentration_from_resultant_length().
.table_kappa <- exp(seq(log(1e-8), log(1e4), length.out = 20001L))
.table_length <- resultant_length_from_concentration(.table_kappa)
concentration_lookup <- function(length) {
  exp(approx(.table_length, log(.table_kappa), xout = length, rule = 2,
             ties = "ordered")$y)
}

# Whether the landmark is visible at each step: until 15 and from 35 to 45.
landmark_visible <- function() seq_len(N_STEPS) %in% c(1:150, 351:450)

# A heading that turns smoothly at random, and the two cues to it. A list with
# the true heading, the noisy turning speed from self-motion and the direction
# of the landmark, each a matrix with one row per run and one column per step.
simulate_cues <- function(seed, n_runs = 1L) {
  set.seed(seed)
  turning <- matrix(0, n_runs, N_STEPS)
  for (i in 2:N_STEPS) {
    turning[, i] <- turning[, i - 1] * (1 - 0.5 * DT) + 0.3 * sqrt(DT) * rnorm(n_runs)
  }
  heading <- START_HEADING +
    matrix(t(apply(turning * DT, 1, cumsum)), n_runs, N_STEPS)
  noise <- matrix(rnorm(n_runs * N_STEPS), n_runs) / sqrt(KAPPA_SELF_MOTION * DT)
  landmark <- heading + matrix(draw_turns(n_runs * N_STEPS, KAPPA_LANDMARK * DT), n_runs)
  list(heading = heading, self_motion = turning + noise, landmark = landmark)
}

# The belief about the heading after each step: its mean direction mu and its
# concentration kappa, with one row per run and one column per step.
circular_kalman <- function(cues, visible) {
  n_runs <- nrow(cues$self_motion)
  mu <- rep(START_HEADING, n_runs)
  kappa <- rep(START_KAPPA, n_runs)
  shrink <- exp(-DT / (2 * KAPPA_SELF_MOTION))
  mus <- kappas <- matrix(0, n_runs, N_STEPS)
  for (i in seq_len(N_STEPS)) {
    # Predict: turn with the self-motion signal and lose some certainty.
    mu <- mu + cues$self_motion[, i] * DT
    kappa <- concentration_lookup(resultant_length_from_concentration(kappa) * shrink)
    # Update: add the vector of the landmark to the vector of the belief.
    if (visible[i]) {
      belief <- kappa * unit(mu) + KAPPA_LANDMARK * DT * unit(cues$landmark[, i])
      mu <- atan2(belief[, 2], belief[, 1])
      kappa <- sqrt(rowSums(belief^2))
    }
    mus[, i] <- mu
    kappas[, i] <- kappa
  }
  list(mu = mus, kappa = kappas)
}

# The certainty of the belief and the actual errors over all runs.
certainty_table <- function(cues, belief, visible, times = c(15, 25, 35, 45)) {
  i <- round(times / DT)
  error <- wrap_pi(belief$mu[, i] - cues$heading[, i])
  data.frame("Time" = times,
    "Landmark" = ifelse(visible[i], "visible", "not visible"),
    "Certainty of the belief, κ" = round(apply(belief$kappa[, i], 2, median), 1),
    "Concentration of the errors, κ" = round(apply(error, 2, function(e)
      concentration_from_resultant_length(resultant_length(e))), 1),
    "Median absolute error (°)" = round(apply(abs(error), 2, median) * 180 / pi, 1),
    check.names = FALSE)
}

# --- A ring attractor -------------------------------------------------------------

N_NEURONS <- 64L
PREFERRED <- (seq_len(N_NEURONS) - 1) * 2 * pi / N_NEURONS
TONIC_INPUT <- 10
BASELINE_RATE <- 20

# First trigonometric moment of the activity: its angle is the position of the
# bump, and its length the amplitude of the bump.
population_vector <- function(rates) (2 / N_NEURONS) * rates %*% unit(PREFERRED)

# Firing rates (one row per step, one column per neuron) of a ring of neurons
# that receives the same two cues as the filter, and their population vectors.
ring_attractor <- function(self_motion, landmark, visible, substeps = 10L) {
  difference <- outer(PREFERRED, PREFERRED, "-")
  excitation <- 0.5 / N_NEURONS + (2 / N_NEURONS) * cos(difference)
  rotation <- (2 / N_NEURONS) * sin(difference)
  rate <- BASELINE_RATE + START_KAPPA * cos(PREFERRED - START_HEADING)
  rates <- matrix(0, length(self_motion), N_NEURONS)
  for (i in seq_along(self_motion)) {
    cue <- if (visible[i]) KAPPA_LANDMARK * cos(PREFERRED - landmark[i]) else 0
    for (s in seq_len(substeps)) {
      amplitude <- sqrt(sum(population_vector(rate)^2))
      change <- -rate + as.numeric(excitation %*% rate) +
        self_motion[i] * as.numeric(rotation %*% rate) -
        amplitude / KAPPA_SELF_MOTION * (rate - mean(rate)) + cue + TONIC_INPUT
      rate <- rate + DT / substeps * change
    }
    rates[i, ] <- rate
  }
  list(rates = rates, vectors = population_vector(rates))
}

# The belief of the filter next to the bump of the ring attractor.
ring_table <- function(mu, kappa, vectors, visible, times = c(15, 25, 35, 45)) {
  i <- round(times / DT)
  data.frame("Time" = times,
    "Landmark" = ifelse(visible[i], "visible", "not visible"),
    "Mean direction of the filter (°)" = round(wrap_pi(mu[i]) * 180 / pi, 1),
    "Position of the bump (°)" =
      round(atan2(vectors[i, 2], vectors[i, 1]) * 180 / pi, 1),
    "Certainty of the filter, κ" = round(kappa[i], 1),
    "Amplitude of the bump" = round(sqrt(rowSums(vectors[i, ]^2)), 1),
    check.names = FALSE)
}

# --- A spin model with two targets ------------------------------------------------

TARGETS <- rbind(c(-1, 5), c(1, 5))
SPIN_START <- c(0, 2)

# How strongly two units support each other (positive) or inhibit each other
# (negative), by the angle between the directions they point in.
coupling <- function(angle, nu) cos(pi * (abs(angle) / pi)^nu)

# One path of an agent whose units vote for one of the targets. Before each
# step, every unit is updated once on average (Metropolis updates). The agent
# then moves along the sum of the active units.
spin_agent <- function(nu, temperature = 0.25, units_per_target = 30L, speed = 0.01,
                       max_steps = 4000L, stop_distance = 0.1) {
  k <- nrow(TARGETS)
  n <- k * units_per_target
  pool <- rep(seq_len(k), each = units_per_target)
  active <- as.numeric(runif(n) < 0.5)
  position <- SPIN_START
  path <- matrix(NA_real_, max_steps + 1L, 2L)
  path[1, ] <- position
  for (step in seq_len(max_steps)) {
    to_target <- sweep(TARGETS, 2, position)
    if (min(sqrt(rowSums(to_target^2))) < stop_distance) break
    bearing <- atan2(to_target[, 2], to_target[, 1])
    J <- coupling(wrap_pi(outer(bearing, bearing, "-")), nu)[pool, pool]
    diag(J) <- 0
    for (i in sample.int(n, n, replace = TRUE)) {
      energy_change <- -(1 - 2 * active[i]) * (2 * k / n) * sum(J[i, ] * active)
      if (energy_change <= 0 || runif(1) < exp(-energy_change / temperature)) {
        active[i] <- 1 - active[i]
      }
    }
    position <- position + (speed / n) * colSums(active * unit(bearing)[pool, ])
    path[step + 1L, ] <- position
  }
  path[!is.na(path[, 1]), , drop = FALSE]
}

# Angle between the targets (degrees), seen from the point where the path first
# leaves the midline by `distance`.
split_angle <- function(path, distance = 0.1) {
  off <- which(abs(path[, 1]) > distance)
  if (!length(off)) return(NA_real_)
  d <- sweep(TARGETS, 2, path[off[1], ])
  acos(sum(d[1, ] * d[2, ]) / prod(sqrt(rowSums(d^2)))) * 180 / pi
}

# Paths of the spin model for one exponent `nu`, and where they split.
simulate_spin <- function(nu, seed, n_paths = 20L) {
  set.seed(seed)
  paths <- lapply(seq_len(n_paths), function(i) spin_agent(nu))
  splits <- vapply(paths, split_angle, numeric(1))
  list(nu = nu, paths = paths, splits = splits, split = median(splits, na.rm = TRUE),
       kernel_zero = 180 * 2^(-1 / nu))
}

# Where the paths split, for each exponent.
split_table <- function(results) {
  do.call(rbind, lapply(results, function(r) data.frame(
    "ν" = r$nu,
    "Units inhibit each other above (°)" = round(r$kernel_zero),
    "Median angle at the split (°)" = round(r$split),
    "Range (°)" = sprintf("%.0f to %.0f", min(r$splits, na.rm = TRUE),
                          max(r$splits, na.rm = TRUE)),
    "Paths to the right target" = sprintf("%d of %d",
      sum(vapply(r$paths, function(p) p[nrow(p), 1] > 0, logical(1))), length(r$paths)),
    check.names = FALSE)))
}

# --- Headings toward one of two goals ---------------------------------------------

ANGLES <- seq(-pi, pi, length.out = 4097L)[-4097L]

# Density of headings at ANGLES toward two equally likely goals that are
# `separation` apart.
goal_mixture <- function(separation, kappa) {
  0.5 * (vonmises_pdf(ANGLES, -separation / 2, kappa) +
           vonmises_pdf(ANGLES, separation / 2, kappa))
}

# Mean direction and concentration of the single von Mises distribution that
# fits a density at ANGLES best (maximum likelihood).
fit_von_mises <- function(density) {
  moment <- sum(density * exp(1i * ANGLES)) * (ANGLES[2] - ANGLES[1])
  c(Arg(moment), concentration_from_resultant_length(Mod(moment)))
}

# Separation of two goals above which the mixture has two peaks.
two_peak_separation <- function(kappa) {
  2 * uniroot(function(a) kappa * sin(a)^2 - cos(a), c(1e-9, pi / 2), tol = 1e-12)$root
}

# The single von Mises distribution fitted to the mixture, next to the
# combination of two cues about one heading.
mixture_table <- function(separations, fits, kappa) {
  data.frame("Angle between the goals (°)" = round(separations * 180 / pi),
    "Peaks" = ifelse(separations > two_peak_separation(kappa), 2, 1),
    "Fitted mean direction (°)" =
      abs(round(vapply(fits, `[`, numeric(1), 1) * 180 / pi)),
    "Fitted κ" = round(vapply(fits, `[`, numeric(1), 2), 2),
    "κ of two combined cues" = round(2 * kappa * cos(separations / 2), 2),
    check.names = FALSE)
}
