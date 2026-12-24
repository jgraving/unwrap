# The von Mises distribution: densities, probabilities, simulation, and
# concentration to mean resultant length and back.

#' Von Mises log density and simulation
#'
#' `vm_logpdf()` is the von Mises log density, stable for large `kappa`.
#' `simulate_angles()` draws one angle for each element of the matrices
#' `mu` and `kappa` (e.g. posterior predictive draws) and wraps it to
#' `(-pi, pi]`. `vmu()` and `vm_ctrl` are the `circular` settings it uses.
#'
#' @param y Angles in radians.
#' @param mu,kappa Mean direction and concentration (matrices of the same
#'   shape for `simulate_angles()`).
#' @param m Mean direction for [circular::rvonmises()].
#' @return Log densities, a matrix of angles, or a `circular` object.
#' @examples
#' vm_logpdf(0, 0, 2)
#' @export
vm_logpdf <- function(y, mu, kappa) {
  kappa * (cos(y - mu) - 1) - log(2 * pi) -
    log(besselI(kappa, 0, expon.scaled = TRUE))
}

#' Goal-directed summaries: target density and sector probability
#'
#' `target_density()` is the predictive density (per radian) of a heading
#' at `target`, and `sector_probability()` the probability that a heading
#' falls within `half_width` of `center`, for a von Mises heading with mean
#' direction `mu` and concentration `kappa` mixed with a uniform component
#' of weight `uniform_weight`. Angles are in radians, and a sector that
#' crosses `+-pi` needs no special handling. Uniform headings give
#' `1 / (2 * pi)` and `half_width / pi`; a `half_width` of `pi` or more
#' gives 1. These are the twins of `unwrap.vonmises.target_density` and
#' `unwrap.vonmises.sector_probability` in Python.
#'
#' Arguments are recycled to a common length, and the result keeps the
#' dimensions of `mu` (for example a draws x individuals matrix), so pass
#' posterior draws and take treatment contrasts within draws before
#' summarizing. `sector_probability()` integrates the density with
#' composite Simpson's rule on a grid fine enough for the largest `kappa`
#' (at least `n` nodes and at least 16 per standard deviation of the
#' heading), so its error is far below Monte Carlo error.
#'
#' @param mu,kappa Mean direction (radians) and concentration.
#' @param target,center Direction of the target or the sector's centre.
#' @param half_width Half-width of the sector, in radians.
#' @param uniform_weight Weight of a uniform component, between 0 and 1.
#' @param n Minimum number of quadrature nodes.
#' @return Numeric values with the dimensions of `mu`.
#' @examples
#' target_density(0, 10)                       # 1.245 per radian
#' sector_probability(0, 10, 5 * pi / 180)     # 0.2146
#' sector_probability(210 * pi / 180, 3, 5 * pi / 180,
#'                    center = pi)             # 0.0764
#' @export
target_density <- function(mu, kappa, target = 0, uniform_weight = 0) {
  dens <- exp(vm_logpdf(target, mu, kappa))
  out <- (1 - uniform_weight) * dens + uniform_weight / (2 * pi)
  if (!is.null(dim(mu))) dim(out) <- dim(mu)
  out
}

#' @rdname target_density
#' @export
sector_probability <- function(mu, kappa, half_width, center = 0,
                               uniform_weight = 0, n = 401L) {
  len <- max(length(mu), length(kappa), length(half_width),
             length(center), length(uniform_weight))
  m <- rep_len(as.numeric(wrap(mu - center)), len)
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
    mass <- mass + simpson[j] * exp(vm_logpdf(h * u[j], m, k))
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
#' @rdname circ_mean
#' @export
A1_safe <- function(k) {
  out <- besselI(k, 1, expon.scaled = TRUE) /
    besselI(k, 0, expon.scaled = TRUE)
  if (is.matrix(k)) dim(out) <- dim(k)
  out
}

#' @rdname circ_mean
#' @export
inverse_A1 <- function(r) {
  if (r <= 0) {
    return(0)
  }
  if (r >= 1) {
    return(Inf)
  }
  upper <- max(2, 1 / (1 - r))
  uniroot(function(k) A1_safe(k) - r, c(0, upper), tol = 1e-9)$root
}

# Exact tutorial sampler convention: scalar mu/kappa, then wrap the draw.
#' @rdname vm_logpdf
#' @export
vmu <- function(m) circular::circular(
    m, units = "radians", template = "none", modulo = "2pi")

#' @rdname vm_logpdf
#' @format NULL
#' @export
vm_ctrl <- list(units = "radians", template = "none", modulo = "2pi")

#' @rdname vm_logpdf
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
  mod_circular(replicated)
}
