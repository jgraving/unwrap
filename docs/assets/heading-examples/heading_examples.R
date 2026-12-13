# Simulated bearings, predicted density and sector probability. Base R only.
# Run from the repository root to use the local exports, or download from GitHub.
revision <- "ee333f577fa5cb3350d242963b694b5ad10d3bb6"
base_url <- paste0("https://raw.githubusercontent.com/jgraving/unwrap/",
                   revision, "/Matlab/circular_datasets/")
rad <- function(x) x * pi / 180

read_data <- function(name) {
  file <- paste0(name, ".csv")
  path <- file.path("Matlab", "circular_datasets", file)
  if (file.exists(path)) read.csv(path) else read.csv(paste0(base_url, file))
}

sample_summary <- function(angles) {
  x <- mean(cos(angles))
  y <- mean(sin(angles))
  c(mu = atan2(y, x), length = sqrt(x^2 + y^2))
}

# The density has units of inverse radians. The integral is a probability.
prediction <- function(mu, kappa, target = 0, half = rad(5), uniform = 0) {
  stopifnot(length(mu) == 1, length(kappa) == 1, is.finite(mu),
            is.finite(kappa), kappa >= 0, is.finite(target), length(target) == 1,
            length(half) == 1, half >= 0, half <= pi, length(uniform) == 1,
            uniform >= 0, uniform <= 1)
  denom <- 2 * pi * besselI(kappa, 0, expon.scaled = TRUE)
  density <- function(offset) {
    vm <- exp(kappa * (cos(target + offset - mu) - 1)) / denom
    (1 - uniform) * vm + uniform / (2 * pi)
  }
  # The local limits work even if the sector crosses the angular seam.
  mass <- integrate(density, -half, half, rel.tol = 1e-10, abs.tol = 1e-12)$value
  c(density = density(0), mass = mass)
}

# Include the individual's offsets in all four terms at the same joint draw.
at_draw <- function(x, mu0, turn, eta0, slope, target = 0, half = rad(5), uniform = 0) {
  eta <- eta0 + slope * x
  kappa <- max(eta, 0) + log1p(exp(-abs(eta)))  # softplus
  prediction(mu0 + turn * x, kappa, target, half, uniform)
}

# Pass one row per animal at one joint draw. All terms include its offsets.
paired_predictions <- function(rows, target = 0, half = rad(5)) {
  weights <- c("uniform_control", "uniform_treatment")
  stopifnot(nrow(rows) > 0, all(c("mu0", "turn", "eta0", "slope") %in% names(rows)),
            sum(weights %in% names(rows)) %in% c(0, 2))
  average <- function(x) {
    w <- rows[[weights[x + 1]]]
    if (is.null(w)) w <- numeric(nrow(rows))
    rowMeans(vapply(seq_len(nrow(rows)), function(i) {
      at_draw(x, rows$mu0[i], rows$turn[i], rows$eta0[i], rows$slope[i], target, half, w[i])
    }, numeric(2)))
  }
  control <- average(0)
  treatment <- average(1)
  c(control, treatment, treatment[2] - control[2])
}

bird_predictions <- function(birds) {
  # mu_delta is the treated heading in degrees. The simulation rounded kappa.
  t(vapply(seq_len(nrow(birds)), function(i) {
    k <- round(birds$kappa[i], 2)
    c(prediction(rad(birds$mu[i]), k), prediction(rad(birds$mu_delta[i]), k))
  }, numeric(4)))
}

main <- function() {
  cat("Sample summaries: mean bearing in degrees and resultant length\n")
  for (name in c("divergence", "delta", "conc", "hd")) {
    d <- read_data(name)
    if (!"ID" %in% names(d)) d$ID <- 0
    if (!"x" %in% names(d)) d$x <- 0
    for (bird in sort(unique(d$ID))) {
      for (x in sort(unique(d$x))) {
        y <- d$y[d$ID == bird & d$x == x]
        stopifnot(length(y) == 20)
        s <- sample_summary(y)
        cat(sprintf("%s bird=%d x=%d %7.2f %.4f\n", name, bird, x, s[1] * 180/pi, s[2]))
      }
    }
  }

  cat("Reference kappa, expected length, circular SD (degrees), density at the mean, mass within 5 degrees\n")
  for (k in c(0, 0.1, 0.3, 0.5, 1, 3, 5, 10, 30, 50, 100)) {
    rho <- besselI(k, 1, TRUE) / besselI(k, 0, TRUE)
    sd_deg <- if (k == 0) Inf else sqrt(-2 * log(rho)) * 180 / pi
    cat(k, round(rho, 5), round(sd_deg, 2), round(prediction(0, k), 6), "\n")
  }

  cat("Heading (degrees), kappa, density at zero, mass within 5 degrees of zero\n")
  settings <- data.frame(angle = c(-15, 0, 30, 0, 30), k = c(10, 3, 3, 0.5, 0.5))
  for (i in seq_len(nrow(settings))) {
    a <- settings$angle[i]
    k <- settings$k[i]
    cat(a, k, round(prediction(rad(a), k), 6), "\n")
  }

  birds <- read_data("hd_true")
  values <- bird_predictions(birds)
  cat("Bird, control density, control mass, treatment density, treatment mass\n")
  for (i in seq_len(nrow(birds))) cat(birds$ID[i], round(values[i, ], 6), "\n")
  means <- colMeans(values)
  cat("Equal-weight mean", round(means, 6), "\n")
  cat("Paired change in probability", round(means[4] - means[2], 6), "\n")

  # Map positive kappa back to the linear predictor for the joint example.
  eta0 <- 3 + log1p(-exp(-3))
  slope <- 0.5 + log1p(-exp(-0.5)) - eta0
  joint <- at_draw(1, 0, rad(30), eta0, slope)
  rows <- data.frame(mu0 = 0, turn = rad(30), eta0 = eta0, slope = slope)
  example <- paired_predictions(rows)
  cat("Combined change in probability", round(example[5], 6), "\n")
  rows$uniform_control <- 0
  rows$uniform_treatment <- 0.2
  mixture <- paired_predictions(rows)
  cat("Change with 20% uniform in treatment", round(mixture[5], 6), "\n")
  stopifnot(nrow(birds) == 5,
            abs(mixture[4] - (0.8 * joint[2] + 0.2 / 36)) < 1e-10,
            abs(means[2] - 0.114371) < 5e-7,
            abs(means[4] - 0.033722) < 5e-7,
            abs(example[5] + 0.07362326243161815) < 1e-10,
            abs(joint[2] - prediction(rad(30), 0.5)[2]) < 1e-10,
            abs(prediction(pi, 3, -pi)[2] - prediction(0, 3)[2]) < 1e-10,
            abs(prediction(0, 0)[2] - 1/36) < 1e-10,
            abs(prediction(1, 10, uniform = 1)[2] - 1/36) < 1e-10,
            abs(prediction(0, 10, half = pi)[2] - 1) < 1e-10,
            prediction(0, 10, half = 0)[2] == 0,
            prediction(0, 10)[1] > 1)
}

if (sys.nframe() == 0L) main()
