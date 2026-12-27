# The von Mises distribution: densities, probabilities, simulation, and conversion between
# concentration and mean resultant length.

#' Density of the von Mises distribution
#'
#' `vonmises_pdf()` is the density per radian and `vonmises_logpdf()` its
#' logarithm. Both work for large concentrations.
#'
#' @param theta Angles in radians.
#' @param mu Mean direction in radians.
#' @param kappa Concentration.
#' @return The density or log density, with the shape of the arguments.
#' @seealso [sector_probability()] for the probability of a range of directions.
#' @examples
#' vonmises_pdf(0, mu = 0, kappa = 10)
#' theta <- seq(-pi, pi, length.out = 361)
#' plot(theta, vonmises_pdf(theta, 0, 2), type = "l")
#' @export
vonmises_logpdf <- function(theta, mu, kappa) {
  kappa * (cos(theta - mu) - 1) - log(2 * pi) - (log_i0(kappa) - kappa)
}

#' @rdname vonmises_logpdf
#' @export
vonmises_pdf <- function(theta, mu, kappa) exp(vonmises_logpdf(theta, mu, kappa))

#' Probability that a heading falls in a sector
#'
#' The probability that a heading lies within `half_width` of the direction
#' `center`, for a von Mises distribution or a mixture of a von Mises and a uniform
#' distribution.
#'
#' The arguments are recycled to a common length. For posterior draws, pass them all
#' and compute differences between treatments within each draw before you summarize
#' them. The density is integrated with Simpson's rule on a grid that is fine enough
#' for the largest `kappa`: at least 16 nodes per standard deviation of the headings.
#'
#' @param mu Mean direction in radians.
#' @param kappa Concentration.
#' @param half_width Half the width of the sector, in radians. The sector can
#'   cross `pi`. A value of `pi` or more gives 1.
#' @param center Direction of the middle of the sector, in radians.
#' @param uniform_weight Mixture weight of the uniform component, from 0 to 1.
#' @param n Smallest number of nodes of the integral.
#' @return Probabilities, with the dimensions of `mu`, such as a matrix of draws by
#'   individuals. Uniform headings give `half_width / pi`.
#' @seealso [Heading toward a goal](https://circularstats.org/unwrap/heading-toward-a-goal/)
#'   explains the analysis.
#' @examples
#' sector_probability(mu = 0, kappa = 10, half_width = 5 * pi / 180)
#' # the direction 180 degrees, for a mean direction of 210 degrees
#' sector_probability(210 * pi / 180, 3, 5 * pi / 180, center = pi)
#' @export
sector_probability <- function(mu, kappa, half_width, center = 0,
                               uniform_weight = 0, n = 401L) {
  len <- max(length(mu), length(kappa), length(half_width),
             length(center), length(uniform_weight))
  m <- rep_len(as.numeric(wrap_pi(mu - center)), len)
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
    mass <- mass + simpson[j] * exp(vonmises_logpdf(h * u[j], m, k))
  }
  vm <- pmin(pmax(h * mass, 0), 1)
  vm[h >= pi] <- 1
  out <- (1 - w) * vm + w * h / pi
  if (!is.null(dim(mu)) && length(mu) == len) dim(out) <- dim(mu)
  out
}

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

# Scaled Bessel functions avoid overflow when concentrations are large.
#' Convert between concentration and mean resultant length
#'
#' For a von Mises distribution with the concentration `k`, the mean resultant length is
#' `I1(k) / I0(k)`, a ratio of Bessel functions.
#' `resultant_length_from_concentration()` computes it, also for large
#' concentrations, and `concentration_from_resultant_length()` is the inverse.
#'
#' @param k Concentration, as a number, vector or matrix.
#' @param r Mean resultant length, one number from 0 to 1.
#' @return The mean resultant length in the shape of `k`, or the concentration. A mean
#'   resultant length of 1 gives `Inf`.
#' @seealso [resultant_length()] for the value of a sample.
#' @examples
#' resultant_length_from_concentration(c(0, 1, 5, 50))
#' concentration_from_resultant_length(0.9)
#' @export
resultant_length_from_concentration <- function(k) {
  large <- !is.na(k) & k > 1e4      # besselI() returns 0 above 1e5
  out <- k
  out[!large] <- besselI(k[!large], 1, expon.scaled = TRUE) /
    besselI(k[!large], 0, expon.scaled = TRUE)
  y <- 1 / k[large]
  out[large] <- 1 - y * (1 / 2 + y * (1 / 8 + y / 8))
  out
}

#' @rdname resultant_length_from_concentration
#' @export
concentration_from_resultant_length <- function(r) {
  if (r <= 0) {
    return(0)
  }
  if (r >= 1) {
    return(Inf)
  }
  upper <- max(2, 1 / (1 - r))
  uniroot(function(k) resultant_length_from_concentration(k) - r, c(0, upper), tol = 1e-9)$root
}

# Exact tutorial sampler convention: scalar mu/kappa, then wrap the draw.
#' Settings for the functions of the circular package
#'
#' `vmu()` makes a `circular` object from an angle in radians, and `vm_ctrl` is the
#' matching `control.circular` argument. [simulate_angles()] uses both.
#'
#' @param m Mean direction in radians.
#' @return `vmu()` returns a `circular` object in radians, counterclockwise from 0.
#' @examples
#' circular::rvonmises(3, mu = vmu(0), kappa = 2, control.circular = vm_ctrl)
#' @export
vmu <- function(m) circular::circular(
    m, units = "radians", template = "none", modulo = "2pi")

#' @rdname vmu
#' @format NULL
#' @export
vm_ctrl <- list(units = "radians", template = "none", modulo = "2pi")

#' Simulate one von Mises angle per posterior draw and observation
#'
#' Use it for posterior predictive draws. A brms fit with the family
#' [unwrap_von_mises] simulates its own: `brms::posterior_predict(fit)`.
#'
#' @param mu Mean directions in radians, as a matrix of draws by observations.
#' @param kappa Concentrations, as a matrix of the same shape.
#' @return A matrix of angles of the same shape, in radians, in `[-pi, pi)`.
#' @seealso [posterior_predict_unwrap_von_mises()]
#' @examples
#' set.seed(1)
#' simulate_angles(mu = matrix(0, 2, 3), kappa = matrix(4, 2, 3))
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
  wrap_pi(replicated)
}

#' Concentration of the kernel of a density estimate
#'
#' The concentration of a von Mises kernel for the density of `n` angles,
#' `scale * n^0.4`, so that fewer angles are smoothed more. To compare data with
#' simulations, use the same concentration for both.
#'
#' The width of the best kernel decreases with the number of data points as `n^-0.2`
#' (Silverman 1986), and the concentration of a narrow von Mises distribution is the
#' inverse of its squared width. The default `scale` had the highest leave-one-out
#' log-likelihood of the values we tried for the headings of 51 individuals with one or
#' two preferred directions (2 to 144 headings each).
#'
#' @param n Number of angles.
#' @param scale Concentration of the kernel for one angle. A higher value smooths less.
#' @return The concentration of the kernel.
#' @references Silverman, B. W. (1986). Density Estimation for Statistics and Data
#'   Analysis. Chapman and Hall.
#' @examples
#' kde_concentration(c(10, 100, 1000))
#' @export
kde_concentration <- function(n, scale = 1.5) scale * n^0.4
