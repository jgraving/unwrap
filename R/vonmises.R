# The von Mises distribution: densities, probabilities, simulation, and
# concentration to mean resultant length and back.

#' Von Mises density and simulation
#'
#' `vonmises_pdf()` is the von Mises density per radian and
#' `vonmises_logpdf()` its logarithm, stable for large `kappa`.
#' `simulate_angles()` draws one angle for each element of the matrices
#' `mu` and `kappa` (e.g. posterior predictive draws) and wraps it to
#' `[-pi, pi)`. `vmu()` and `vm_ctrl` are the `circular` settings it uses.
#'
#' @param theta Angles in radians.
#' @param mu,kappa Mean direction and concentration (matrices of the same
#'   shape for `simulate_angles()`).
#' @param m Mean direction for [circular::rvonmises()].
#' @return Log densities, a matrix of angles, or a `circular` object.
#' @examples
#' vonmises_logpdf(0, 0, 2)
#' vonmises_pdf(0, 0, 10)                      # 1.245 per radian
#' @export
vonmises_logpdf <- function(theta, mu, kappa) {
  kappa * (cos(theta - mu) - 1) - log(2 * pi) - (log_i0(kappa) - kappa)
}

#' @rdname vonmises_logpdf
#' @export
vonmises_pdf <- function(theta, mu, kappa) exp(vonmises_logpdf(theta, mu, kappa))

#' Probability that a heading falls in a sector
#'
#' The probability that a heading falls within `half_width` of `center`,
#' for a von Mises heading with mean direction `mu` and concentration
#' `kappa`, mixed with a uniform component whose mixture weight is
#' `uniform_weight`.
#' Angles are in radians, and a sector that crosses `+-pi` needs no special
#' handling. Uniform headings give `half_width / pi`, and a `half_width` of
#' `pi` or more gives 1.
#'
#' Arguments are recycled to a common length, and the result keeps the
#' dimensions of `mu` (for example a draws x individuals matrix), so pass
#' posterior draws and take treatment contrasts within draws before
#' summarizing. The density is integrated with composite Simpson's rule on
#' a grid fine enough for the largest `kappa` (at least `n` nodes and at
#' least 16 per standard deviation of the heading), so the error is far
#' below Monte Carlo error.
#'
#' @param mu,kappa Mean direction (radians) and concentration.
#' @param half_width Half-width of the sector, in radians.
#' @param center Direction of the sector's centre.
#' @param uniform_weight Mixture weight of the uniform component, between 0 and 1.
#' @param n Minimum number of quadrature nodes.
#' @return Numeric values with the dimensions of `mu`.
#' @examples
#' sector_probability(0, 10, 5 * pi / 180)     # 0.2146
#' sector_probability(210 * pi / 180, 3, 5 * pi / 180,
#'                    center = pi)             # 0.0764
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
#' @rdname circular_mean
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

#' @rdname circular_mean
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
#' @rdname vonmises_logpdf
#' @export
vmu <- function(m) circular::circular(
    m, units = "radians", template = "none", modulo = "2pi")

#' @rdname vonmises_logpdf
#' @format NULL
#' @export
vm_ctrl <- list(units = "radians", template = "none", modulo = "2pi")

#' @rdname vonmises_logpdf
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
