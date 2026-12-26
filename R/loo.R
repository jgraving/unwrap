# Leave-one-group-out cross-validation. A group, such as an individual or a recording, is
# scored as a new group, with its own effects integrated over their population
# distributions.

# Gauss-Hermite nodes and log weights for E[f(z)], z ~ Normal(0, 1)
# (Golub-Welsch on the probabilists' Hermite recurrence).
gauss_hermite_normal <- function(n_nodes) {
  n <- as.integer(n_nodes)
  if (n == 1L) return(list(z = 0, logw = 0))
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  J[cbind(seq_len(n - 1L), 2:n)] <- off
  J[cbind(2:n, seq_len(n - 1L))] <- off
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(z = e$values[o], logw = log(e$vectors[1, o]^2))
}

log_sum_exp_rows <- function(m) {
  mx <- apply(m, 1, max)
  mx + log(rowSums(exp(m - mx)))
}

# Log density of Normal(0, sd) wrapped onto the circle, b in [-pi, pi]. An sd
# of 10 or more is uniform on the circle to double precision.
wrapped_normal_logpdf <- function(b, sd) {
  sd <- pmin(sd, 10)
  out <- 0 * b - Inf
  turns <- if (length(sd)) ceiling(10 * max(sd) / (2 * pi)) else 0
  for (turn in seq(-turns, turns)) {
    out <- log_add_exp(out, -0.5 * ((b + 2 * pi * turn) / sd)^2)
  }
  out - log(sd) - 0.5 * log(2 * pi)
}

# log int exp(C cos b + S sin b) Normal(b | 0, sd) db: a Normal direction
# offset, integrated over the circle on equally spaced angles, as many as the
# integrand needs (unwrap.integrals.direction, which explains the
# rule). C and Sn are S x G matrices and sd one value per row; -Inf where they
# are not finite. With `moments`, also the derivatives by C and Sn: the means
# of cos b and sin b and their variances and covariance.
normal_direction_integral <- function(C, Sn, sd, moments = FALSE) {
  sd <- pmin(matrix(sd, nrow(C), ncol(C)), 10)
  value <- C * 0 - Inf
  value[] <- -Inf
  m <- lapply(1:5, function(i) value * NaN)
  R <- sqrt(C^2 + Sn^2)
  pull <- R * sd^2
  narrow <- which(is.finite(R) & R > 2e4 & R / (1 + pull)^4 < 2.5e-7)
  if (length(narrow)) {
    r <- R[narrow]
    x <- C[narrow] / r
    y <- Sn[narrow] / r
    value[narrow] <- log_i0(r) + log(2 * pi) +
      wrapped_normal_logpdf(atan2(y, x), sqrt(sd[narrow]^2 + 1 / r))
    len <- resultant_length_from_concentration(r)
    along <- 1 - len / r - len^2
    across <- len / r
    new <- list(len * x, len * y, along * x^2 + across * y^2,
                (along - across) * x * y, along * y^2 + across * x^2)
    for (i in 1:5) m[[i]][narrow] <- new[[i]]
  }
  grid <- setdiff(which(is.finite(R)), narrow)
  half <- pmin(pi, 10 * sd + pi * pull / (1 + pull))
  size <- pmax(5, ceiling(log2(2 * half[grid] * sqrt(R[grid] + 1 / sd[grid]^2) + 1)))
  for (power in unique(size)) {
    n <- 2^power
    steps <- 2 * (seq_len(n) - 0.5) / n - 1
    cells <- grid[size == power]
    blocks <- split(cells, ceiling(seq_along(cells) / max(1, floor(2e6 / n))))
    for (rows in blocks) {
      b <- outer(half[rows], steps)
      cos_b <- cos(b)
      sin_b <- sin(b)
      h <- C[rows] * cos_b + Sn[rows] * sin_b + wrapped_normal_logpdf(b, sd[rows])
      top <- h[cbind(seq_along(rows), max.col(h, "first"))]
      p <- exp(h - top)
      total <- rowSums(p)
      value[rows] <- top + log(total) + log(2 * half[rows] / n)
      if (moments) {
        p <- p / total
        x <- rowSums(p * cos_b)
        y <- rowSums(p * sin_b)
        new <- list(x, y, rowSums(p * (cos_b - x)^2),
                    rowSums(p * (cos_b - x) * (sin_b - y)), rowSums(p * (sin_b - y)^2))
        for (i in 1:5) m[[i]][rows] <- new[[i]]
      }
    }
  }
  if (moments) c(list(value), m) else value
}

# k = link(x) with its first and second derivatives, analytic for softplus
# and exp, numerical for any other link.
link_derivs <- function(kappa_link) {
  if (identical(kappa_link, softplus)) {
    function(x) { s <- plogis(x); list(k = softplus(x), d1 = s, d2 = s * (1 - s)) }
  } else if (identical(kappa_link, exp)) {
    function(x) { k <- exp(pmin(x, 700)); list(k = k, d1 = k, d2 = k) }
  } else {
    function(x, h = 1e-4) {
      k <- kappa_link(x); kp <- kappa_link(x + h); km <- kappa_link(x - h)
      list(k = k, d1 = (kp - km) / (2 * h), d2 = (kp - 2 * k + km) / h^2)
    }
  }
}

# Elementwise log(exp(a) + exp(b)), with -Inf on both sides giving -Inf.
log_add_exp <- function(a, b) {
  m <- pmax(a, b)
  out <- m + log1p(exp(-abs(a - b)))
  bad <- !is.finite(m)
  out[bad] <- m[bad]
  out
}

# The two highest local maxima of a coarse scan (a list of S x G matrices,
# one per scan point) and the lowest point between them, per cell, with
# which.max / which.min tie-breaking (first index). Streams over the scan
# points, so no cell-by-cell apply().
scan_two_modes <- function(scan) {
  Z <- length(scan)
  dims <- dim(scan[[1]])
  ranked <- vector("list", Z)
  first <- matrix(1L, dims[1], dims[2])
  best <- matrix(-Inf, dims[1], dims[2])
  for (i in seq_len(Z)) {
    v <- scan[[i]]
    pk <- if (Z == 1L) TRUE else if (i == 1L) v >= scan[[2]] else if (i == Z)
      v >= scan[[Z - 1L]] else v >= scan[[i - 1L]] & v >= scan[[i + 1L]]
    r <- v
    r[!pk] <- -Inf
    ranked[[i]] <- r
    up <- r > best
    best[up] <- r[up]
    first[up] <- i
  }
  second <- matrix(1L, dims[1], dims[2])
  best2 <- matrix(-Inf, dims[1], dims[2])
  for (i in seq_len(Z)) {
    r <- ranked[[i]]
    r[first == i] <- -Inf
    up <- r > best2
    best2[up] <- r[up]
    second[up] <- i
  }
  has_second <- is.finite(best2)
  second[!has_second] <- first[!has_second]
  lo <- pmin(first, second)
  hi <- pmax(first, second)
  valley <- matrix(1L, dims[1], dims[2])
  low <- matrix(Inf, dims[1], dims[2])
  for (i in seq_len(Z)) {
    v <- scan[[i]]
    v[!(i > lo & i < hi)] <- Inf
    dn <- v < low
    low[dn] <- v[dn]
    valley[dn] <- i
  }
  list(first = first, second = second, has_second = has_second,
       any_between = hi - lo > 1L, valley = valley)
}

# Adaptive quadrature over a Normal concentration offset a ~ N(0, sd_a^2)
# (as adaptive_group_ll in unwrap/integrals/adaptive/__init__.py for one
# dimension). Units u are observations (w = 1, the default) or whole groups
# with their sufficient statistics: cos_r, sin_r (S x U) are the unit's sums
# of cos(y - mu) and sin(y - mu), eta (S x U) its linear predictor and w
# (length U) its number of observations, so a unit contributes k cos_r - w
# (log 2 pi + log I0(k)). codes maps units to groups and gsum sums an S x U
# matrix into S x G.
adaptive_concentration_ll <- function(cos_r, sin_r, eta, codes, sd_a, kb,
                                      kappa_link, gsum, step, reach,
                                      max_iter = 60, w = NULL) {
  S <- nrow(eta)
  G <- max(codes)
  ld <- link_derivs(kappa_link)
  identity_codes <- length(codes) == G && all(codes == seq_len(G))
  expand <- if (identity_codes) function(a) a else function(a) a[, codes, drop = FALSE]
  wmul <- if (is.null(w) || all(w == 1)) function(m) m else {
    W <- rep(as.numeric(w), each = S)
    function(m) m * W
  }
  log_2pi <- log(2 * pi)
  prec <- 1 / sd_a^2                                   # length S
  value <- function(a) {
    k <- ld(eta + expand(a))$k
    norm <- -gsum(wmul(log_2pi + log_i0(k)))
    ll <- if (is.null(kb)) norm + gsum(k * cos_r) else {
      C <- gsum(k * cos_r) + kb
      norm + log_i0(sqrt(C^2 + gsum(k * sin_r)^2)) - log_i0(kb)
    }
    ll <- ll - 0.5 * a^2 * prec - 0.5 * log(2 * pi / prec)
    ll[!is.finite(ll)] <- -Inf
    ll
  }
  ratio <- function(k) {
    A <- besselI(k, 1, expon.scaled = TRUE) / besselI(k, 0, expon.scaled = TRUE)
    dA <- 1 - A / k - A^2
    small <- !(k > 1e-6)
    dA[small] <- 0.5
    list(A = A, dA = dA)
  }
  derivs <- function(a) {
    l <- ld(eta + expand(a))
    r <- ratio(l$k)
    if (is.null(kb)) {
      res <- cos_r - wmul(r$A)
      g <- gsum(res * l$d1)
      h <- gsum(res * l$d2 - wmul(r$dA * l$d1^2))
    } else {
      g <- -gsum(wmul(r$A * l$d1))
      h <- -gsum(wmul(r$A * l$d2 + r$dA * l$d1^2))
      C <- gsum(l$k * cos_r) + kb
      Sn <- gsum(l$k * sin_r)
      R <- pmax(sqrt(C^2 + Sn^2), 1e-300)
      dC <- gsum(l$d1 * cos_r); dS <- gsum(l$d1 * sin_r)
      d2C <- gsum(l$d2 * cos_r); d2S <- gsum(l$d2 * sin_r)
      dR <- (C * dC + Sn * dS) / R
      d2R <- (dC^2 + C * d2C + dS^2 + Sn * d2S - dR^2) / R
      rR <- ratio(R)
      g <- g + rR$A * dR
      h <- h + rR$dA * dR^2 + rR$A * d2R
    }
    g <- g - a * prec
    h <- h - prec
    # Far from the mode the sums can overflow; fall back on the prior there.
    bad <- !is.finite(g) | !is.finite(h)
    if (any(bad)) {
      g[bad] <- (-a * prec)[bad]
      h[bad] <- matrix(-prec, nrow(a), ncol(a))[bad]
    }
    list(g = g, h = h)
  }
  floor <- 1e-3 * prec
  # Damped Newton's method for a mode of every (draw, group), from a: a cell
  # whose step does not increase the integrand retries with a quarter of the
  # step.
  newton <- function(a) {
    f <- value(a)
    t <- matrix(1, S, G)
    active <- matrix(TRUE, S, G)
    for (it in seq_len(max_iter)) {
      d <- derivs(a)
      lam <- pmax(-d$h, floor)
      dirn <- d$g / lam
      # Trust region: no step longer than 4 prior SDs.
      dirn <- pmax(pmin(dirn, 4 * sd_a), -4 * sd_a)
      active <- active & (d$g * dirn > 1e-10)
      if (!any(active)) break
      prop <- a + active * t * dirn
      f_new <- value(prop)
      ok <- active & (f_new >= f - 1e-9 * (1 + abs(f)))
      a[ok] <- prop[ok]
      f[ok] <- f_new[ok]
      t <- ifelse(ok, pmin(1, 2 * t), ifelse(active, 0.25 * t, t))
      active <- active & (t > 1e-12)
    }
    list(a = a, lam = pmax(-derivs(a)$h, floor))
  }
  # The integrand can have two modes: a group heading against its predicted
  # direction is explained either by kappa -> 0 or, with a direction offset,
  # by a high kappa about the flipped direction. A coarse scan over +-7
  # prior SDs finds the two highest peaks, Newton's method refines each, and
  # each mode integrates its share under a smooth split at the valley.
  zs <- seq(-7, 7, length.out = 57)
  pk <- scan_two_modes(lapply(zs, function(z) value(matrix(sd_a * z, S, G))))
  m1 <- newton(matrix(sd_a * zs[pk$first], S, G))
  candidates <- pk$has_second & pk$any_between
  valley <- matrix(sd_a * zs[pk$valley], S, G)
  if (any(candidates)) {
    m2 <- newton(matrix(sd_a * zs[pk$second], S, G))
    two <- candidates & ((m1$a - valley) * (m2$a - valley) < 0)
  } else {
    two <- matrix(FALSE, S, G)
  }
  # The weight must be ~1 at each mode, so the split is sharp next to the
  # distances to the valley; a finer step resolves it where needed.
  h <- step * (if (any(two)) 0.4 else 1)
  contribution <- function(m, first_mode) {
    tau <- 1 / sqrt(m$lam)
    r <- max((reach * sd_a + abs(m$a)) / tau)
    r <- min(max(r, 4), 1e5)
    i_max <- ceiling(asinh(r) / h)
    tt <- h * seq(-i_max, i_max)
    sgn <- ifelse(m$a < valley, 1, -1)
    width <- if (any(two)) pmax(pmin(abs(m1$a - valley), abs(m2$a - valley)) / 20, 1e-12)
    acc <- matrix(-Inf, S, G)
    for (ti in tt) {
      node <- m$a + tau * sinh(ti)
      v <- value(node) + log(h * cosh(ti))
      if (any(two)) {
        part <- -softplus(-sgn * (valley - node) / width)
        v <- if (first_mode) ifelse(two, v + part, v) else ifelse(two, v + part, -Inf)
      }
      acc <- log_add_exp(acc, v)
    }
    log(tau) + acc
  }
  c1 <- contribution(m1, TRUE)
  if (!any(two)) return(c1)
  log_add_exp(c1, contribution(m2, FALSE))
}

# Scrambled Sobol points (n x d, n a power of 2, d <= 8): Joe and Kuo's
# direction numbers (new-joe-kuo-6.21201), a random linear matrix scramble
# and a random digital shift (Matousek 1998), 30 bits. The R twin of the
# points scipy.stats.qmc.Sobol(scramble = TRUE) gives the Python QMC rule;
# the two use different random scrambles, so they agree in distribution, not
# point for point. The global random number stream is left untouched.
sobol_points <- function(n, d, seed) {
  B <- 30L
  # (s, a, m_1..m_s) of dimensions 2 to 8
  jk <- list(c(1, 0, 1), c(2, 1, 1, 3), c(3, 1, 1, 3, 1), c(3, 2, 1, 1, 1),
             c(4, 1, 1, 1, 3, 3), c(4, 4, 1, 3, 5, 13), c(5, 2, 1, 1, 5, 5, 17))
  if (d > length(jk) + 1L) stop("sobol_points supports up to 8 dimensions")
  m_bits <- as.integer(ceiling(log2(max(n, 2))))
  if (2^m_bits != n) stop("n must be a power of 2")
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  to_bits <- function(v) as.integer(rev(intToBits(v)[seq_len(B)]))   # MSB first
  from_bits <- function(b) sum(b * 2^(rev(seq_len(B)) - 1))
  out <- matrix(0, n, d)
  for (j in seq_len(d)) {
    m <- numeric(B)
    if (j == 1L) {
      m[] <- 1
    } else {
      p <- jk[[j - 1L]]
      sdeg <- p[1]; a <- p[2]
      m[seq_len(sdeg)] <- p[-(1:2)]
      if (B > sdeg) for (k in (sdeg + 1):B) {
        v <- bitwXor(as.integer(m[k - sdeg] * 2^sdeg), as.integer(m[k - sdeg]))
        if (sdeg > 1) for (i in seq_len(sdeg - 1)) {
          if (bitwAnd(bitwShiftR(as.integer(a), sdeg - 1 - i), 1L))
            v <- bitwXor(v, as.integer(m[k - i] * 2^i))
        }
        m[k] <- v
      }
    }
    v <- as.integer(m * 2^(B - seq_len(B)))       # direction numbers
    # Linear matrix scramble: a random lower-triangular binary matrix with
    # a unit diagonal applied to each direction number's bits.
    L <- matrix(0L, B, B)
    L[lower.tri(L)] <- sample(0:1, B * (B - 1) / 2, replace = TRUE)
    diag(L) <- 1L
    v <- vapply(v, function(x) as.integer(from_bits((L %*% to_bits(x)) %% 2)), 1L)
    shift <- as.integer(from_bits(sample(0:1, B, replace = TRUE)))
    x <- integer(n)
    cur <- 0L
    for (i in seq_len(n - 1L)) {
      c <- 1L                                        # lowest zero bit of i - 1
      k <- i - 1L
      while (bitwAnd(k, 1L) == 1L) { k <- bitwShiftR(k, 1L); c <- c + 1L }
      cur <- bitwXor(cur, v[c])
      x[i + 1L] <- cur
    }
    out[, j] <- bitwXor(x, shift) / 2^B
  }
  out
}

# Points of the defensive QMC rule (as qmc_points in
# unwrap/integrals/adaptive/__init__.py): Student-t (df) points for each of
# n_modes modes, each from its own scrambled Sobol sequence, and standard
# normal points for the prior part.
qmc_points <- function(n_points, d, df, seed, n_modes) {
  m <- as.integer(ceiling(log2(max(n_points, 8))))
  m_t <- m - as.integer(ceiling(log2(n_modes)))
  clip <- function(q) pmin(pmax(q, 1e-12), 1 - 1e-12)
  t_parts <- lapply(seq_len(n_modes), function(i) {
    q <- clip(sobol_points(2^m_t, d + 1L, seed + 1L + i))
    qnorm(q[, seq_len(d), drop = FALSE]) * sqrt(df / qchisq(q[, d + 1L], df))
  })
  list(t = t_parts, prior = qnorm(clip(sobol_points(2^(m - 2L), d, seed + 1L))))
}

# log of the group integral by defensive importance sampling (as
# defensive_qmc in unwrap/integrals/adaptive/__init__.py): the proposal mixes a
# Student-t on each mode (theta = mode + L u, from the curvature there) with
# n_points points and the population distribution N(0, diag(sd^2)) with a
# quarter as many, so the prior part keeps the estimate sound when the
# integrand has mass away from the modes found and the modes keep it precise
# when the likelihood is narrow (Hesterberg 1995; Owen and Zhou 2000).
# value() is the log integrand at an S x G x d array of nodes.
defensive_qmc_ll <- function(value, modes, sd, n_points, d, df = 3, seed = 0L) {
  pts <- qmc_points(n_points, d, df, seed, length(modes))
  S <- nrow(sd)
  G <- dim(modes[[1]]$theta)[2]
  sl <- function(a, ...) matrix(a[, , ...], S, G)
  n_t <- sum(vapply(pts$t, nrow, 1L))
  n_p <- nrow(pts$prior)
  log_share_t <- log(n_t / (n_t + n_p))
  log_share_p <- log(n_p / (n_t + n_p))
  log_t_const <- lgamma((df + d) / 2) - lgamma(df / 2) - 0.5 * d * log(df * pi)
  comps <- lapply(modes, function(m) {
    L <- m$V
    for (i in seq_len(d)) for (j in seq_len(d)) L[, , i, j] <- sl(m$V, i, j) / sqrt(sl(m$lam, j))
    list(theta = m$theta, L = L, V = m$V, lam = m$lam,
         ldet = -0.5 * apply(log(m$lam), c(1, 2), sum))
  })
  log_prior_c <- -0.5 * d * log(2 * pi) - rowSums(log(sd))
  log_q <- function(node) {
    lp <- log_prior_c
    for (i in seq_len(d)) lp <- lp - 0.5 * (sl(node, i) / sd[, i])^2
    lt <- NULL
    for (cp in comps) {
      # u = diag(sqrt(lam)) V' (node - theta)
      q2 <- 0
      for (k in seq_len(d)) {
        acc <- 0
        for (i in seq_len(d)) acc <- acc + sl(cp$V, i, k) * (sl(node, i) - sl(cp$theta, i))
        q2 <- q2 + sl(cp$lam, k) * acc^2
      }
      v <- log_t_const - 0.5 * (df + d) * log1p(q2 / df) - cp$ldet
      lt <- if (is.null(lt)) v else log_add_exp(lt, v)
    }
    lt <- lt - log(length(comps))
    log_add_exp(lp + log_share_p, lt + log_share_t)
  }
  acc <- matrix(-Inf, S, G)
  add <- function(node) {
    v <- value(node) - log_q(node)
    v[is.nan(v)] <- -Inf
    acc <<- log_add_exp(acc, v)
  }
  for (c in seq_along(comps)) {
    cp <- comps[[c]]
    u_all <- pts$t[[c]]
    for (r in seq_len(nrow(u_all))) {
      u <- u_all[r, ]
      node <- cp$theta
      for (i in seq_len(d)) {
        acc_i <- sl(node, i)
        for (j in seq_len(d)) acc_i <- acc_i + sl(cp$L, i, j) * u[j]
        node[, , i] <- acc_i
      }
      add(node)
    }
  }
  for (r in seq_len(n_p)) {
    node <- array(0, c(S, G, d))
    for (i in seq_len(d)) node[, , i] <- pts$prior[r, i] * sd[, i]
    add(node)
  }
  acc - log(n_t + n_p)
}

# Largest concentration at which a node of the adaptive group integral is
# evaluated (KAPPA_MAX in unwrap/integrals/adaptive/__init__.py): beyond it k
# cos(.) and log I0(k) cancel to within rounding, so the sum is noise that
# can come out hugely positive, while the true log-likelihood there is far
# below anything that matters. Such nodes are dropped.
KAPPA_MAX_NODE <- 1e8

# Adaptive quadrature over d independent Normal concentration effects
# theta ~ N(0, diag(sd^2)) (an intercept and/or slopes, X[, j] the covariate
# of effect j), as adaptive_group_ll in unwrap/integrals/adaptive/__init__.py:
# Newton's method for each draw's and group's mode, then adaptive
# Gauss-Hermite with n_nodes per dimension (rule = "gauss_hermite") or the
# sinh-mapped trapezoid rule (rule = "sinh") on theta = mode + L u, L from
# the curvature at the mode, or defensive importance sampling with n_qmc
# randomized quasi-Monte Carlo points (rule = "qmc", defensive_qmc_ll),
# whose cost does not grow with d. The first effect is scanned for a second
# mode, as in adaptive_concentration_ll.
adaptive_effects_ll <- function(cos_r, sin_r, eta, X, codes, sd, kb, kappa_link,
                                gsum, rule, n_nodes, step, reach, max_iter = 60,
                                n_qmc = 1024L, w = rep(1, ncol(eta)), sd_b = NULL) {
  S <- nrow(eta)
  G <- max(codes)
  d <- ncol(X)
  W <- rep(w, each = S)
  SG <- S * G
  sl <- function(a, ...) matrix(a[, , ...], S, G)     # one S x G slice
  ld <- link_derivs(kappa_link)
  prec <- 1 / sd^2                                     # S x d
  log_prior_norm <- -0.5 * rowSums(log(2 * pi * sd^2))  # length S
  Xr <- lapply(seq_len(d), function(j) matrix(X[, j], S, nrow(X), byrow = TRUE))
  XX <- lapply(seq_len(d), function(i) lapply(seq_len(d), function(j) Xr[[i]] * Xr[[j]]))
  # theta: S x G x d array; returns the S x n linear predictor
  lin <- function(theta) {
    x <- eta
    for (j in seq_len(d)) x <- x + sl(theta, j)[, codes, drop = FALSE] * Xr[[j]]
    x
  }
  value <- function(theta) {
    k <- ld(lin(theta))$k
    norm <- -gsum(W * (log(2 * pi) + log_i0(k)))
    ll <- if (!is.null(sd_b)) {
      norm + normal_direction_integral(gsum(k * cos_r), gsum(k * sin_r), sd_b)
    } else if (is.null(kb)) norm + gsum(k * cos_r) else {
      C <- gsum(k * cos_r) + kb
      norm + log_i0(sqrt(C^2 + gsum(k * sin_r)^2)) - log_i0(kb)
    }
    for (j in seq_len(d)) ll <- ll - 0.5 * sl(theta, j)^2 * prec[, j]
    ll <- ll + log_prior_norm
    ll[!is.finite(ll) | gsum(1 * (k > KAPPA_MAX_NODE)) > 0] <- -Inf
    ll
  }
  ratio <- function(k) {
    A <- besselI(k, 1, expon.scaled = TRUE) / besselI(k, 0, expon.scaled = TRUE)
    list(A = A, dA = ifelse(k > 1e-6, 1 - A / k - A^2, 0.5))
  }
  # gradient (S x G x d) and Hessian (S x G x d x d) of the log integrand
  derivs <- function(theta) {
    l <- ld(lin(theta))
    r <- ratio(l$k)
    g <- array(0, c(S, G, d))
    H <- array(0, c(S, G, d, d))
    if (is.null(kb) && is.null(sd_b)) {
      gu <- (cos_r - W * r$A) * l$d1
      hu <- (cos_r - W * r$A) * l$d2 - W * r$dA * l$d1^2
      for (i in seq_len(d)) {
        g[, , i] <- gsum(gu * Xr[[i]])
        for (j in seq_len(i)) H[, , i, j] <- H[, , j, i] <- gsum(hu * XX[[i]][[j]])
      }
    } else {
      C <- gsum(l$k * cos_r) + if (is.null(kb)) 0 else kb
      Sn <- gsum(l$k * sin_r)
      if (is.null(sd_b)) {
        # The derivatives of log I0(R) by C and Sn, R = |(C, Sn)|
        R <- pmax(sqrt(C^2 + Sn^2), 1e-300)
        rR <- ratio(R)
        x <- C / R
        y <- Sn / R
        across <- rR$A / R
        m <- list(NULL, rR$A * x, rR$A * y, rR$dA * x^2 + across * y^2,
                  (rR$dA - across) * x * y, rR$dA * y^2 + across * x^2)
      } else {
        m <- normal_direction_integral(C, Sn, sd_b, moments = TRUE)
      }
      gu <- W * r$A * l$d1
      hu <- W * (r$A * l$d2 + r$dA * l$d1^2)
      c1 <- l$d1 * cos_r; s1 <- l$d1 * sin_r
      c2 <- l$d2 * cos_r; s2 <- l$d2 * sin_r
      dC <- lapply(seq_len(d), function(i) gsum(c1 * Xr[[i]]))
      dS <- lapply(seq_len(d), function(i) gsum(s1 * Xr[[i]]))
      for (i in seq_len(d)) {
        g[, , i] <- -gsum(gu * Xr[[i]]) + m[[2]] * dC[[i]] + m[[3]] * dS[[i]]
        for (j in seq_len(i)) {
          d2C <- gsum(c2 * XX[[i]][[j]])
          d2S <- gsum(s2 * XX[[i]][[j]])
          H[, , i, j] <- H[, , j, i] <- -gsum(hu * XX[[i]][[j]]) +
            m[[2]] * d2C + m[[3]] * d2S + m[[4]] * dC[[i]] * dC[[j]] +
            m[[5]] * (dC[[i]] * dS[[j]] + dS[[i]] * dC[[j]]) + m[[6]] * dS[[i]] * dS[[j]]
        }
      }
    }
    for (i in seq_len(d)) {
      g[, , i] <- sl(g, i) - sl(theta, i) * prec[, i]
      H[, , i, i] <- sl(H, i, i) - prec[, i]
    }
    # Far from the mode the sums can overflow; fall back on the prior there.
    bad <- !(apply(is.finite(g), c(1, 2), all) & apply(is.finite(H), c(1, 2), all))
    if (any(bad)) {
      for (i in seq_len(d)) {
        g[, , i][bad] <- (-sl(theta, i) * prec[, i])[bad]
        for (j in seq_len(d)) {
          H[, , i, j][bad] <- if (i == j) matrix(-prec[, i], S, G)[bad] else 0
        }
      }
    }
    list(g = g, H = H)
  }
  floor <- matrix(1e-3 * apply(prec, 1, min), S, G)
  # eigenvalues (clipped below) and eigenvectors of -H for every cell
  precision <- function(H) {
    Hm <- array(H, c(SG, d, d))
    fl <- as.vector(floor)
    lam <- matrix(0, SG, d)
    V <- array(0, c(SG, d, d))
    for (c in seq_len(SG)) {
      e <- eigen(-Hm[c, , ], symmetric = TRUE)
      lam[c, ] <- pmax(e$values, fl[c])
      V[c, , ] <- e$vectors
    }
    list(lam = array(lam, c(S, G, d)), V = array(V, c(S, G, d, d)))
  }
  newton <- function(theta) {
    f <- value(theta)
    t <- matrix(1, S, G)
    active <- matrix(TRUE, S, G)
    for (it in seq_len(max_iter)) {
      dv <- derivs(theta)
      p <- precision(dv$H)
      # dirn = V diag(1 / lam) V' g, clipped to 4 prior SDs per effect
      w <- array(0, c(S, G, d))
      for (k in seq_len(d)) {
        acc <- 0
        for (i in seq_len(d)) acc <- acc + sl(p$V, i, k) * sl(dv$g, i)
        w[, , k] <- acc / sl(p$lam, k)
      }
      dirn <- array(0, c(S, G, d))
      decrement <- 0
      for (i in seq_len(d)) {
        acc <- 0
        for (k in seq_len(d)) acc <- acc + sl(p$V, i, k) * sl(w, k)
        lim <- matrix(4 * sd[, i], S, G)
        dirn[, , i] <- pmax(pmin(acc, lim), -lim)
        decrement <- decrement + sl(dv$g, i) * sl(dirn, i)
      }
      active <- active & (decrement > 1e-10)
      if (!any(active)) break
      prop <- theta + as.vector(ifelse(active, t, 0)) * dirn
      f_new <- value(prop)
      ok <- active & (f_new >= f - 1e-9 * (1 + abs(f)))
      theta[rep(ok, d)] <- prop[rep(ok, d)]
      f <- ifelse(ok, f_new, f)
      t <- ifelse(ok, pmin(1, 2 * t), ifelse(active, 0.25 * t, t))
      active <- active & (t > 1e-12)
    }
    c(list(theta = theta), precision(derivs(theta)$H))
  }
  at_first <- function(a1) {
    th <- array(0, c(S, G, d))
    th[, , 1] <- a1
    th
  }
  # Scan the first effect for a second mode (see adaptive_concentration_ll).
  zs <- seq(-7, 7, length.out = 57)
  pk <- scan_two_modes(lapply(zs, function(z) value(at_first(matrix(sd[, 1] * z, S, G)))))
  modes <- list(newton(at_first(matrix(sd[, 1] * zs[pk$first], S, G))),
                newton(at_first(matrix(sd[, 1] * zs[pk$second], S, G))))
  a1 <- sl(modes[[1]]$theta, 1)
  a2 <- sl(modes[[2]]$theta, 1)
  valley <- matrix(sd[, 1] * zs[pk$valley], S, G)
  two <- pk$has_second & pk$any_between & ((a1 - valley) * (a2 - valley) < 0)
  width <- pmax(pmin(abs(a1 - valley), abs(a2 - valley)) / 20, 1e-12)
  if (rule == "qmc") return(defensive_qmc_ll(value, modes, sd, n_qmc, d))
  lae <- log_add_exp
  contribution <- function(m, first_mode) {
    if (rule == "sinh") {
      r <- max((reach * apply(sd, 1, max) + apply(abs(m$theta), c(1, 2), max)) *
                 sqrt(apply(m$lam, c(1, 2), max)))
      h <- step * (if (any(two)) 0.4 else 1)
      tmax <- asinh(min(max(r, 4), 1e5))
      i_max <- ceiling(tmax / h)
      tt <- h * seq(-i_max, i_max)
      u1 <- sinh(tt)
      lw1 <- log(h * cosh(tt))
    } else if (rule == "gauss_hermite") {
      gh <- gauss_hermite_normal(n_nodes + (if (any(two)) 4 else 0))
      u1 <- gh$z
      lw1 <- gh$logw + 0.5 * gh$z^2 + 0.5 * log(2 * pi)
    } else stop("unknown rule ", rule)
    # theta = mode + L u with L = V diag(1 / sqrt(lam))
    L <- m$V
    for (i in seq_len(d)) for (j in seq_len(d)) L[, , i, j] <- sl(m$V, i, j) / sqrt(sl(m$lam, j))
    log_det_L <- -0.5 * apply(log(m$lam), c(1, 2), sum)
    sgn <- ifelse(sl(m$theta, 1) < valley, 1, -1)
    grid <- as.matrix(expand.grid(rep(list(seq_along(u1)), d)))
    acc <- matrix(-Inf, S, G)
    for (q in seq_len(nrow(grid))) {
      u <- u1[grid[q, ]]
      node <- m$theta
      for (i in seq_len(d)) for (j in seq_len(d)) node[, , i] <- sl(node, i) + sl(L, i, j) * u[j]
      v <- value(node) + sum(lw1[grid[q, ]])
      z <- -sgn * (valley - sl(node, 1)) / width
      part <- ifelse(z > 0, -z - log1p(exp(-z)), -log1p(exp(z)))
      acc <- lae(acc, ifelse(two, v + part, if (first_mode) v else -Inf))
    }
    log_det_L + acc
  }
  c1 <- contribution(modes[[1]], TRUE)
  c2 <- contribution(modes[[2]], FALSE)
  lae(c1, c2)
}

# S x G log-likelihood of each group with its own offsets integrated out.
# y, group: length n. mu, eta: S x n matrices (or length-n vectors) of the
# mean direction and the concentration linear predictor *without* the
# group's offsets, e.g. posterior_linpred(fit, dpar = "mu",
# re_formula = NA) and posterior_linpred(fit, dpar = "kappa",
# re_formula = NA). direction_kappa: von Mises direction offset
# b ~ VonMises(0, direction_kappa), integrated in closed form.
# direction_sigma: Normal direction offset, b ~ Normal(0, direction_sigma).
# concentration_sigma: Normal offset on eta (brms's sd_<group>__kappa_Intercept).
# concentration_slopes: list of independent Normal group slopes on eta, each
# list(sigma = <length-S SDs>, x = <length-n covariate>) (or an unnamed
# pair), adding c * x with c ~ Normal(0, sigma) (brms's
# sd_<group>__kappa_<x>), integrated jointly with concentration_sigma.
# method = "adaptive" (default) integrates the concentration effects around
# the mode of each draw's and group's integrand, on the scale of the
# curvature there (adaptive quadrature; Liu and Pierce 1994): Newton's
# method finds the mode, then with one effect a trapezoid rule on
# a = mode + scale * sinh(t) with spacing `step` in t reaching `reach` prior
# SDs, and with slopes adaptive Gauss-Hermite with n_nodes per dimension
# (5 to 7 suffice). method = "gauss_hermite" is the earlier rule, n_nodes
# Gauss-Hermite nodes per dimension spread over the prior, which needs many
# nodes for groups with many observations. A Normal direction offset is
# integrated over the circle (normal_direction_integral). Each scale is a length-S vector (or a
# scalar). Draws are processed `chunk` at a time, on `cores` forked
# processes (Unix only). When mu and eta are constant within each group and
# there are no slopes, each group is reduced to its count and its sums of
# cos y and sin y first, which is exact and makes the integral cost depend
# on the number of groups, not observations. Columns are the sorted unique
# groups.
#' Log-likelihood of each group, with the group's own effects integrated out
#'
#' For every posterior draw and group, the log density of all observations of the group when
#' its direction offset and its concentration offset are unknown and follow their population
#' distributions. This is the predictive density of the data as a new group, which
#' leave-one-group-out cross-validation scores. [loo_group_marginal()] calls it.
#'
#' @param y Observed headings in radians, one per observation.
#' @param group Group of each observation.
#' @param mu Mean direction of each observation in each draw without the offsets of its group,
#'   as a matrix of draws by observations, such as
#'   `brms::posterior_linpred(fit, dpar = "mu", re_formula = NA)`. A vector with one value per
#'   observation works too.
#' @param eta Linear predictor of the concentration without the offsets of the group, in the
#'   same shape.
#' @param direction_kappa Concentration of a von Mises distribution of direction offsets, one
#'   value per draw or one number.
#' @param direction_sigma Standard deviation of a Normal distribution of direction offsets.
#'   Give at most one of the two.
#' @param concentration_sigma Standard deviation of Normal offsets on `eta`
#'   (`sd_<group>__kappa_Intercept` in brms).
#' @param concentration_slopes List of the slopes of the groups on `eta`, each as
#'   `list(sigma = , x = )` with one standard deviation per draw and one value of the predictor
#'   per observation.
#' @param kappa_link Inverse link from `eta` to the concentration, as a function.
#' @param n_nodes Nodes per dimension of the Gauss-Hermite rule.
#' @param method `"adaptive"` places the nodes around the mode of each integrand, and
#'   `"gauss_hermite"` spreads them over the population distribution.
#' @param step,reach Spacing of the nodes of the rule for one concentration effect, and how far
#'   they reach, in standard deviations of the population distribution.
#' @param chunk Number of draws to compute at once.
#' @param cores Number of parallel processes (not on Windows).
#' @param rule Rule of the adaptive method: `"sinh"`, a trapezoid rule and the default for one
#'   concentration effect, `"gauss_hermite"`, the default for several, or `"qmc"`, importance
#'   sampling with quasi-Monte Carlo points, for many effects.
#' @param n_qmc Number of points of the `"qmc"` rule.
#' @return A matrix of draws by groups. The names of the columns are the sorted labels of the
#'   groups.
#' @details
#' A von Mises offset of the direction has an exact integral, a ratio of Bessel functions. A
#' Normal offset is integrated over equally spaced angles. The effects on the concentration are
#' integrated numerically.
#'
#' If `mu` and `eta` are constant within each group, and there are no slopes, the headings of a
#' group enter as their number and the sums of their cosines and sines. This is exact and much
#' faster.
#' @seealso [loo_group_marginal()]
#' @examples
#' y <- c(0.2, 0.4, 0.3, -0.7, -1.0)
#' group <- c("a", "a", "a", "b", "b")
#' group_marginal_log_likelihood(y, group, mu = matrix(0, 2, 5), eta = matrix(4, 2, 5),
#'                               direction_kappa = c(5, 6), concentration_sigma = c(1, 0.8))
#' @export
group_marginal_log_likelihood <- function(y, group, mu, eta, direction_kappa = NULL,
                                   direction_sigma = NULL,
                                   concentration_sigma = NULL,
                                   concentration_slopes = NULL,
                                   kappa_link = softplus, n_nodes = 40,
                                   method = c("adaptive", "gauss_hermite"),
                                   step = 0.25, reach = 10, chunk = 256,
                                   cores = 1L, rule = NULL, n_qmc = 1024L) {
  method <- match.arg(method)
  if (!is.null(rule)) rule <- match.arg(rule, c("sinh", "gauss_hermite", "qmc"))
  if (!is.null(direction_kappa) && !is.null(direction_sigma)) {
    stop("give at most one of direction_kappa and direction_sigma")
  }
  n <- length(y)
  stopifnot(length(group) == n)
  labels <- sort(unique(group))
  codes <- match(group, labels)
  G <- length(labels)
  as_mat <- function(a) if (is.matrix(a)) a else matrix(a, nrow = 1)
  mu <- as_mat(mu)
  eta <- as_mat(eta)
  S <- max(nrow(mu), nrow(eta))
  stopifnot(ncol(mu) == n, ncol(eta) == n, nrow(mu) %in% c(1L, S),
            nrow(eta) %in% c(1L, S))
  per_draw <- function(v) if (is.null(v)) NULL else rep_len(as.numeric(v), S)
  kb <- per_draw(direction_kappa)
  sd_b <- per_draw(direction_sigma)
  sd_a <- per_draw(concentration_sigma)
  slopes <- lapply(concentration_slopes, function(sl) {
    sig <- if (!is.null(sl$sigma)) sl$sigma else sl[[1]]
    x <- as.numeric(if (!is.null(sl$x)) sl$x else sl[[2]])
    if (length(x) != n) stop("each slope covariate needs one value per observation")
    list(sigma = per_draw(sig), x = x)
  })
  # Concentration effects: S x d SDs and n x d covariates (1 for the intercept).
  sds <- c(if (!is.null(sd_a)) list(sd_a), lapply(slopes, `[[`, "sigma"))
  X <- do.call(cbind, c(if (!is.null(sd_a)) list(rep(1, n)), lapply(slopes, `[[`, "x")))
  d <- length(sds)
  gh <- gauss_hermite_normal(n_nodes)
  log_2pi <- log(2 * pi)

  # When mu and eta are constant within each group (group-level covariates
  # only, equal to 1e-12 to allow for rounding) and there are no slopes, a
  # group's sums over its observations reduce exactly to its count and its
  # sums of cos y and sin y, so every step below works on S x G matrices
  # instead of S x n (53 times fewer cells on the locust data). Checked a
  # block of draws at a time to bound memory.
  first_obs <- match(seq_len(G), codes)
  constant <- length(slopes) == 0 && all(vapply(list(mu, eta), function(a) {
    rep_obs <- first_obs[codes]
    for (r0 in seq(1, nrow(a), by = 256)) {
      rr <- r0:min(nrow(a), r0 + 255)
      ref <- a[rr, rep_obs, drop = FALSE]
      if (any(abs(a[rr, , drop = FALSE] - ref) > 1e-12 + 1e-12 * abs(ref))) return(FALSE)
    }
    TRUE
  }, TRUE))
  if (constant) {
    w_u <- tabulate(codes, G)
    cy <- as.vector(rowsum(cos(y), codes, reorder = TRUE))
    sy <- as.vector(rowsum(sin(y), codes, reorder = TRUE))
    mu <- mu[, first_obs, drop = FALSE]
    eta <- eta[, first_obs, drop = FALSE]
    X <- X[first_obs, , drop = FALSE]
    unit_codes <- seq_len(G)
    U <- G
    gsum <- function(m) m
    # The same cells per chunk as the per-observation path, within a bound
    # on the S x G x 57 scan of the adaptive rule.
    chunk <- max(chunk, min(floor(chunk * n / G), floor(5e5 / G)))
  } else {
    w_u <- rep(1, n)
    unit_codes <- codes
    U <- n
    # group sums of each row: (S x n) -> (S x G)
    gsum <- function(m) t(rowsum(t(m), codes, reorder = TRUE))
  }
  one_chunk <- function(rows) {
    s <- length(rows)
    m <- mu[if (nrow(mu) == 1L) rep(1L, s) else rows, , drop = FALSE]
    e <- eta[if (nrow(eta) == 1L) rep(1L, s) else rows, , drop = FALSE]
    if (constant) {
      cm <- cos(m); sm <- sin(m)
      Cy <- rep(cy, each = s); Sy <- rep(sy, each = s)
      cos_r <- Cy * cm + Sy * sm
      sin_r <- Sy * cm - Cy * sm
    } else {
      r <- matrix(y, s, n, byrow = TRUE) - m
      cos_r <- cos(r)
      sin_r <- sin(r)
    }
    kb_s <- kb[rows]
    if (method == "adaptive" && d > 0) {
      sd_s <- matrix(vapply(sds, function(v) v[rows], numeric(s)), s, d)
      if (d == 1 && length(slopes) == 0 && is.null(sd_b)) {
        return(adaptive_concentration_ll(cos_r, sin_r, e, unit_codes, sd_s[, 1], kb_s,
                                         kappa_link, gsum, step, reach, w = w_u))
      }
      return(adaptive_effects_ll(cos_r, sin_r, e, X, unit_codes, sd_s, kb_s, kappa_link,
                                 gsum, rule = if (!is.null(rule)) rule else
                                   if (d == 1) "sinh" else "gauss_hermite",
                                 n_nodes = n_nodes, step = step, reach = reach,
                                 n_qmc = n_qmc, w = w_u, sd_b = sd_b[rows]))
    }
    W <- rep(w_u, each = s)
    # Tensor Gauss-Hermite grid over the concentration effects.
    grid <- if (d > 0) as.matrix(expand.grid(rep(list(seq_along(gh$z)), d))) else
      matrix(integer(0), 1, 0)
    acc <- matrix(-Inf, s, G)
    for (q in seq_len(nrow(grid))) {
      ee <- e
      lw <- 0
      for (j in seq_len(d)) {
        ee <- ee + outer(sds[[j]][rows] * gh$z[grid[q, j]], X[, j])
        lw <- lw + gh$logw[grid[q, j]]
      }
      k <- kappa_link(ee)
      C <- gsum(k * cos_r)
      Sn <- gsum(k * sin_r)
      norm <- -gsum(W * (log_2pi + log_i0(k)))
      ll <- if (!is.null(kb)) {
        norm + log_i0(sqrt((C + kb_s)^2 + Sn^2)) - log_i0(kb_s)
      } else if (!is.null(sd_b)) {
        norm + normal_direction_integral(C, Sn, sd_b[rows])
      } else {
        norm + C
      }
      acc <- log_add_exp(acc, ll + lw)
    }
    acc
  }
  starts <- seq(1, S, by = chunk)
  run <- function(c0) one_chunk(c0:min(S, c0 + chunk - 1))
  parts <- if (cores > 1L && .Platform$OS.type == "unix" && length(starts) > 1L) {
    parallel::mclapply(starts, run, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    lapply(starts, run)
  }
  failed <- vapply(parts, inherits, TRUE, "try-error")
  if (any(failed)) stop(parts[[which(failed)[1]]])
  # A worker that dies (for example killed for memory) returns NULL with
  # only a warning from mclapply; rbind would then drop its rows silently.
  lost <- vapply(parts, is.null, TRUE)
  if (any(lost)) {
    stop(sum(lost), " of ", length(parts), " blocks of draws returned no result ",
         "(a parallel worker died, often for lack of memory); rerun with fewer cores")
  }
  out <- do.call(rbind, parts)
  out <- matrix(out, S, G)
  colnames(out) <- as.character(labels)
  out
}

# PSIS leave-one-group-out. Arguments as group_marginal_log_likelihood, with either
# eta or kappa (converted with the inverse softplus), and chain_id (length S) for
# loo's relative efficiency. Returns a list with elpd, se, elpd_i, pareto_k,
# groups, needs_refit (groups with pareto_k > threshold, whose PSIS scores
# are unreliable: treat them with caution and refit without such a group if
# its score matters), threshold, log_lik (S x G) and loo (the loo object).
#' Leave-one-group-out cross-validation
#'
#' Scores every group, such as an individual or a recording, as if it had been left out of the
#' fit and predicted as a new group. The offsets of the group are integrated over their
#' population distributions ([group_marginal_log_likelihood()]), and Pareto smoothed importance
#' sampling (PSIS) reweights the posterior of the full fit. One fit then replaces one refit per
#' group.
#'
#' @inheritParams group_marginal_log_likelihood
#' @param eta Linear predictor of the concentration without the offsets of the group. Give
#'   either `eta` or `kappa`.
#' @param kappa The concentration instead of its linear predictor, for the links [softplus()]
#'   and `exp`.
#' @param chain_id Chain of each draw, for the effective sample size of the scores
#'   ([loo::relative_eff()]).
#' @param threshold Pareto k above which a score is unreliable.
#' @return A list with
#'
#'   - `elpd`, `se`: the expected log predictive density summed over the groups, and its
#'     standard error;
#'   - `elpd_i`, `pareto_k`: the score and the Pareto k of each group;
#'   - `groups`: the labels of the groups;
#'   - `needs_refit`: the groups above the `threshold`. Their scores need a refit without the
#'     group;
#'   - `threshold`, `log_lik` and `loo`: the threshold, the log-likelihood and the result of
#'     [loo::loo()].
#' @seealso [compare_group_loo()] to compare models
#' @examples
#' set.seed(1)
#' group <- rep(1:8, each = 5)
#' y <- wrap_pi(rnorm(8, 0, 0.4)[group] + rnorm(40, 0, 0.5))
#' draws <- 200
#' result <- loo_group_marginal(y, group, mu = matrix(0, draws, 40),
#'                              kappa = matrix(rnorm(draws, 4, 0.2), draws, 40),
#'                              direction_kappa = rnorm(draws, 6, 0.5))
#' result$elpd
#' result$needs_refit
#' @export
loo_group_marginal <- function(y, group, mu, eta = NULL, kappa = NULL,
                               chain_id = NULL, direction_kappa = NULL,
                               direction_sigma = NULL,
                               concentration_sigma = NULL,
                               concentration_slopes = NULL,
                               kappa_link = softplus, n_nodes = 40,
                               threshold = 0.7,
                               method = c("adaptive", "gauss_hermite"),
                               step = 0.25, reach = 10, chunk = 256,
                               cores = 1L, rule = NULL, n_qmc = 1024L) {
  method <- match.arg(method)
  if (is.null(eta) == is.null(kappa)) stop("give exactly one of eta and kappa")
  if (is.null(eta)) {
    eta <- if (identical(kappa_link, softplus)) kappa + log(-expm1(-kappa)) else
      if (identical(kappa_link, exp)) log(kappa) else
        stop("give eta, not kappa, with a kappa_link other than softplus or exp")
  }
  ll <- group_marginal_log_likelihood(y, group, mu, eta,
                               direction_kappa = direction_kappa,
                               direction_sigma = direction_sigma,
                               concentration_sigma = concentration_sigma,
                               concentration_slopes = concentration_slopes,
                               kappa_link = kappa_link,
                               n_nodes = n_nodes, method = method,
                               step = step, reach = reach, chunk = chunk,
                               cores = cores, rule = rule, n_qmc = n_qmc)
  if (is.null(chain_id)) chain_id <- rep(1L, nrow(ll))
  r_eff <- loo::relative_eff(exp(ll), chain_id = chain_id)
  fit <- loo::loo(ll, r_eff = r_eff)
  res <- list(elpd_i = fit$pointwise[, "elpd_loo"],
              pareto_k = fit$diagnostics$pareto_k,
              groups = colnames(ll),
              threshold = threshold, log_lik = ll, loo = fit)
  group_loo_totals(res)
}

# Evaluate a leave-one-group-out comparison without loo's per-call notes:
# the warning that some Pareto k values are high (the comparison tables
# report Pareto k per model and per group) and the note that undefined
# relative efficiencies are replaced by 1. Other warnings pass through.
#' @noRd
quiet_group_loo <- function(expr) {
  withCallingHandlers(expr,
    warning = function(w) {
      if (grepl("Pareto k diagnostic values", conditionMessage(w), fixed = TRUE))
        invokeRestart("muffleWarning")
    },
    message = function(m) {
      if (grepl("Replacing NAs in `r_eff` with 1s", conditionMessage(m), fixed = TRUE))
        invokeRestart("muffleMessage")
    })
}

group_loo_totals <- function(res) {
  names(res$elpd_i) <- res$groups
  res$elpd <- sum(res$elpd_i)
  res$se <- sqrt(length(res$elpd_i) * stats::var(res$elpd_i))
  res$needs_refit <- res$groups[res$pareto_k > res$threshold]
  res
}

# Rank named loo_group_marginal results (same groups), best first, with
# paired differences across groups.
#' Compare models by leave-one-group-out cross-validation
#'
#' @param results A named list of results of [loo_group_marginal()], for the same groups.
#' @return A data frame with one row per model, the best first: `model`, `elpd` and its standard
#'   error `se`, `delta_elpd`, the difference from the best model, with the standard error
#'   `se_delta` of the paired differences between groups, `pareto_k_max`, the largest Pareto k,
#'   and `n_k_over_threshold`, how many are above the threshold.
#' @seealso [loo_group_marginal()]
#' @examples
#' \dontrun{
#' compare_group_loo(list(constant = loo_constant, treatment = loo_treatment))
#' }
#' @export
compare_group_loo <- function(results) {
  best <- names(results)[which.max(vapply(results, function(r) r$elpd, 0))]
  out <- do.call(rbind, lapply(names(results), function(nm) {
    r <- results[[nm]]
    stopifnot(identical(r$groups, results[[best]]$groups))
    d <- r$elpd_i - results[[best]]$elpd_i
    data.frame(model = nm, elpd = r$elpd, se = r$se, delta_elpd = sum(d),
               se_delta = if (nm == best) 0 else sqrt(length(d) * stats::var(d)),
               pareto_k_max = max(r$pareto_k),
               n_k_over_threshold = sum(r$pareto_k > r$threshold))
  }))
  out[order(-out$elpd), , drop = FALSE]
}
