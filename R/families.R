# The unwrap von Mises family for brms and the Stan functions it needs.
#
# Part of the unwrap R package (library(unwrap)). The file can also be
# source()d on its own after library(brms), as the example notebooks do.

#' Stan function `modulo_circular()`
#'
#' A [brms::stanvar()] that defines the Stan function
#' `real modulo_circular(real y)`, which wraps any angle to `[-pi, pi)`:
#' `y - 2*pi()*floor((y + pi())/(2*pi()))`. It is for reporting and for
#' ordering mixture components; the likelihood does not need it. Add it to
#' `stanvars` only if your Stan code calls `modulo_circular`.
#'
#' @format A `stanvars` object for the `functions` block.
#' @seealso [stan_unwrap_fun], [unwrap_von_mises], [wrap_pi()] for
#'   the R equivalent.
#' @export
modulo_circular_fun = brms::stanvar(scode = "
  real modulo_circular(real y) {
    return y - 2*pi()*floor((y + pi())/(2*pi()));
  }
",
                           block = 'functions')

#' Stan functions for the unwrap von Mises family
#'
#' A [brms::stanvar()] that defines `unwrap_von_mises_lpdf(y | mu, kappa)`
#' and `unwrap_von_mises_rng(mu, kappa)`: the von Mises density and sampler
#' with the identity link for `mu`. The von Mises density depends on `mu`
#' only through `cos(y - mu)`, so `mu` needs no wrapping. Pass it to every
#' [brms::brm()] call that uses [unwrap_von_mises].
#'
#' @format A `stanvars` object for the `functions` block.
#' @seealso [unwrap_von_mises], [modulo_circular_fun]
#' @export
stan_unwrap_fun = brms::stanvar(scode = "
  real unwrap_von_mises_lpdf(real y, real mu, real kappa) {
    return von_mises_lpdf(y | mu, kappa);
  }
  real unwrap_von_mises_rng(real mu, real kappa) {
    return von_mises_rng(mu, kappa);
  }
",
                          block = 'functions')

#' The unwrap von Mises family for brms
#'
#' A [brms::custom_family()] with distributional parameters `mu` (mean
#' direction, `identity` link, unbounded) and `kappa` (concentration,
#' `softplus` link, positive). Use it with `stanvars = stan_unwrap_fun`.
#' Concentration coefficients are on the pre-softplus scale. Wrap reported
#' mean directions to `[-pi, pi)` with [wrap_pi()].
#' [log_lik_unwrap_von_mises()] gives brms the pointwise log-likelihood, so
#' `loo()` works on a fit, and [posterior_predict_unwrap_von_mises()] and
#' [posterior_epred_unwrap_von_mises()] give it predictions, so
#' `posterior_predict()`, `pp_check()` and `posterior_epred()` work.
#'
#' @format A `customfamily` object.
#' @seealso [stan_unwrap_fun], [log_lik_unwrap_von_mises()],
#'   [posterior_predict_unwrap_von_mises()], [diagnose_fit()]
#' @examples
#' form <- brms::bf(y ~ x, kappa ~ x, family = unwrap_von_mises)
#' @export
unwrap_von_mises = brms::custom_family(
  name = "unwrap_von_mises",
  dpars = c("mu",
            "kappa"),
  links = c('identity',#identity link: the periodic likelihood wraps mu
            "softplus"),
  lb = c(NA,#mu is unbounded on the real line
         0),
  ub = c(NA,#mu is unbounded on the real line
         NA),
  type = "real",#takes continuous response data
)

#copy of log_lik_von_mises, with helper functions included & removal of circular formatting
#' Pointwise log-likelihood of the unwrap von Mises family
#'
#' brms calls this for [unwrap_von_mises] fits, so `loo(fit)` and
#' `log_lik(fit)` work. Censoring, truncation and weights are handled as
#' for brms's own von Mises family. You do not call it yourself.
#'
#' @param i Observation index.
#' @param prep A `brmsprep` object.
#' @return Log-likelihood draws for observation `i`.
#' @export
log_lik_unwrap_von_mises <- function(i, prep) {
  #remove circular formatting?
  prep$data$Y = as.numeric(prep$data$Y)
  
  args <- list(
    mu = get_dpar(prep, "mu", i),
    kappa = get_dpar(prep, "kappa", i = i)
  )
  
  # ----------- log_lik helper-functions -----------
  # compute (possibly censored) log_lik values
  # @param dist name of a distribution for which the functions
  #   d<dist> (pdf) and p<dist> (cdf) are available
  # @param args additional arguments passed to pdf and cdf
  # @param prep a brmsprep object
  # @return vector of log_lik values
  log_lik_censor <- function(dist, args, i, prep) {
    pdf <- get(paste0("d", dist), mode = "function")
    cdf <- get(paste0("p", dist), mode = "function")
    y <- prep$data$Y[i]
    cens <- prep$data$cens[i]
    if (is.null(cens) || cens == 0) {
      x <- do_call(pdf, c(y, args, log = TRUE))
    } else if (cens == 1) {
      x <- do_call(cdf, c(y, args, lower.tail = FALSE, log.p = TRUE))
    } else if (cens == -1) {
      x <- do_call(cdf, c(y, args, log.p = TRUE))
    } else if (cens == 2) {
      rcens <- prep$data$rcens[i]
      x <- log(do_call(cdf, c(rcens, args)) - do_call(cdf, c(y, args)))
    }
    x
  }
  
  # adjust log_lik in truncated models
  # @param x vector of log_lik values
  # @param cdf a cumulative distribution function
  # @param args arguments passed to cdf
  # @param i observation number
  # @param prep a brmsprep object
  # @return vector of log_lik values
  log_lik_truncate <- function(x, cdf, args, i, prep) {
    lb <- prep$data[["lb"]][i]
    ub <- prep$data[["ub"]][i]
    if (is.null(lb) && is.null(ub)) {
      return(x)
    }
    if (!is.null(lb)) {
      log_cdf_lb <- do_call(cdf, c(lb, args, log.p = TRUE))
    } else {
      log_cdf_lb <- rep(-Inf, length(x))
    }
    if (!is.null(ub)) {
      log_cdf_ub <- do_call(cdf, c(ub, args, log.p = TRUE))
    } else {
      log_cdf_ub <- rep(0, length(x))
    }
    # log(exp(x) - exp(y)), as brms's internal log_diff_exp
    log_diff_exp <- function(x, y) {
      ifelse(x > y, x + log(-expm1(y - x)), NaN)
    }
    x - log_diff_exp(log_cdf_ub, log_cdf_lb)
  }
  
  # weight log_lik values according to defined weights
  # @param x vector of log_lik values
  # @param i observation number
  # @param prep a brmsprep object
  # @return vector of log_lik values
  log_lik_weight <- function(x, i, prep) {
    weight <- prep$data$weights[i]
    if (!is.null(weight)) {
      x <- x * weight
    }
    x
  }
  
  
  out <- log_lik_censor(
    dist = "von_mises", args = args, i = i, prep = prep
  )
  out <- log_lik_truncate(
    out, cdf = pvon_mises, args = args, i = i, prep = prep
  )
  log_lik_weight(out, i = i, prep = prep)
}

#' Posterior predictions of the unwrap von Mises family
#'
#' brms calls these for [unwrap_von_mises] fits, so
#' `posterior_predict(fit)`, `predict(fit)`, `pp_check(fit)`,
#' `posterior_epred(fit)` and `fitted(fit)` work. You do not call them
#' yourself.
#'
#' `posterior_predict_unwrap_von_mises()` draws one heading per posterior
#' draw from a von Mises distribution with that draw's `mu` and `kappa`,
#' wrapped to `[-pi, pi)`, as brms does for its own von Mises family and
#' as Bambi's `predict(kind = "response")` does in Python. With truncation
#' bounds (`y | trunc(lb, ub)`), each draw is the first of `ntrys`
#' candidates that falls within the bounds; a draw with none in bounds is
#' `NA`, with a warning.
#'
#' `posterior_epred_unwrap_von_mises()` returns the mean direction `mu`
#' wrapped to `[-pi, pi)` with [wrap_pi()]. Summarise these draws on the
#' circle ([circular_mean()], `interval_row(x, angular = TRUE)`), not with a
#' linear mean: `fitted(fit)` and `predict(fit)` average them linearly, so
#' their `Estimate` columns are not circular means.
#'
#' @param i Observation index.
#' @param prep A `brmsprep` object.
#' @param ntrys Candidates per draw for truncated models.
#' @param ... Unused.
#' @return Draws for observation `i` (`posterior_predict`), or a draws by
#'   observations matrix (`posterior_epred`), in radians.
#' @seealso [log_lik_unwrap_von_mises()], [simulate_angles()]
#' @export
posterior_predict_unwrap_von_mises <- function(i, prep, ntrys = 5, ...) {
  mu <- brms::get_dpar(prep, "mu", i = i)
  kappa <- brms::get_dpar(prep, "kappa", i = i)
  n <- prep$ndraws
  lb <- prep$data[["lb"]][i]
  ub <- prep$data[["ub"]][i]
  if (is.null(lb) && is.null(ub)) {
    return(wrap_pi(brms::rvon_mises(n, mu = mu, kappa = kappa)))
  }
  if (is.null(lb)) lb <- -Inf
  if (is.null(ub)) ub <- Inf
  # brms has no von Mises quantile function, so sample by rejection, as
  # brms does for distributions without one. Column t holds try t.
  draws <- matrix(wrap_pi(brms::rvon_mises(n * ntrys, mu = rep(mu, ntrys),
                                        kappa = rep(kappa, ntrys))),
                  nrow = n)
  inside <- draws >= lb & draws <= ub
  first <- max.col(inside, ties.method = "first")
  out <- draws[cbind(seq_len(n), first)]
  none <- !inside[cbind(seq_len(n), first)]
  if (any(none)) {
    warning(sum(none), " posterior predictive draw(s) for observation ", i,
            " had no candidate within the truncation bounds and are NA. ",
            "Increase 'ntrys'.", call. = FALSE)
    out[none] <- NA_real_
  }
  out
}

#' @rdname posterior_predict_unwrap_von_mises
#' @export
posterior_epred_unwrap_von_mises <- function(prep) {
  wrap_pi(prep$dpars$mu)
}

#' The marginal von Mises family for brms
#'
#' A [brms::custom_family()] for all headings of a group, such as one
#' individual in one condition, with the group's mean direction integrated
#' out. The headings of a group are von Mises with concentration `kappa`
#' around the group's own mean direction. The mean directions of the groups
#' are von Mises with concentration `kappamu` around `mu`. (brms does not
#' allow an underscore in the name, which is `kappa_mu` in Python.)
#'
#' Each row of the data is one group: the number of headings `n`, and the
#' sums `C` and `S` of their cosines and sines. [resultant_vectors()] makes this
#' table from one row per angle. The formula is
#' `n | vreal(C, S) ~ ...`, with formulas for `kappa` and `kappamu` as for
#' any parameter. The predictors can differ between groups, but not between
#' the headings of one group. Use it with
#' `stanvars = stan_marginal_von_mises`.
#'
#' `mu` has the `identity` link and is unbounded: the likelihood is periodic.
#' [log_lik_marginal_von_mises()] gives brms the log-likelihood of each group,
#' and [draw_group_directions()] draws the mean directions after sampling.
#'
#' @param link_kappa,link_kappamu Links of the two concentrations.
#' @return A `customfamily` object.
#' @seealso [stan_marginal_von_mises], [unwrap_von_mises]
#' @examples
#' form <- brms::bf(n | vreal(C, S) ~ treatment,
#'                  kappa ~ treatment + (1 | animal), kappamu ~ treatment,
#'                  family = marginal_von_mises())
#' @export
marginal_von_mises <- function(link_kappa = "softplus", link_kappamu = "softplus") {
  brms::custom_family("marginal_von_mises",
    dpars = c("mu", "kappa", "kappamu"),
    links = c("identity", link_kappa, link_kappamu),
    lb = c(NA, 0, 0), ub = c(NA, NA, NA),
    type = "int", vars = c("vreal1[n]", "vreal2[n]"),
    log_lik = log_lik_marginal_von_mises)
}

#' Stan function for the marginal von Mises family
#'
#' A [brms::stanvar()] that defines
#' `marginal_von_mises_lpmf(n | mu, kappa, kappamu, C, S)`, the log density of
#' the `n` headings of a group with its mean direction integrated out. Pass it
#' to every [brms::brm()] call that uses [marginal_von_mises()].
#'
#' @format A `stanvars` object for the `functions` block.
#' @seealso [marginal_von_mises()]
#' @export
stan_marginal_von_mises <- brms::stanvar(scode = "
  // log I0(x): direct below 500, else the asymptotic series, because Stan's
  // log_modified_bessel_first_kind overflows for large x.
  real marginal_log_i0(real x) {
    if (x < 500) return log(modified_bessel_first_kind(0, x));
    return x - 0.5 * log(2 * pi() * x)
      + log1p(1 / (8 * x) + 9 / (128 * square(x)) + 225 / (3072 * x^3));
  }
  real marginal_von_mises_lpmf(int n, real mu, real kappa, real kappamu,
                              real C, real S) {
    // the small constant keeps the gradient finite when the length is 0
    real len = sqrt(square(kappa * C + kappamu * cos(mu))
                    + square(kappa * S + kappamu * sin(mu)) + 1e-12);
    return marginal_log_i0(len) - marginal_log_i0(kappamu)
      - n * (marginal_log_i0(kappa) + log(2 * pi()));
  }
", block = "functions")

#' Log-likelihood of the marginal von Mises family
#'
#' brms calls this for [marginal_von_mises()] fits, so `log_lik(fit)` works,
#' and `loo(fit)` leaves out one group at a time. You do not call it yourself.
#'
#' @param i Observation index.
#' @param prep A `brmsprep` object.
#' @return Log-likelihood draws for group `i`.
#' @export
log_lik_marginal_von_mises <- function(i, prep) {
  mu <- brms::get_dpar(prep, "mu", i = i)
  kappa <- brms::get_dpar(prep, "kappa", i = i)
  kappamu <- brms::get_dpar(prep, "kappamu", i = i)
  x <- kappa * prep$data$vreal1[i] + kappamu * cos(mu)
  y <- kappa * prep$data$vreal2[i] + kappamu * sin(mu)
  log_i0(sqrt(x^2 + y^2)) - log_i0(kappamu) -
    prep$data$Y[i] * (log_i0(kappa) + log(2 * pi))
}

#' Resultant vector of each group of angles
#'
#' Makes the table that [marginal_von_mises()] is fitted to. A group is all
#' angles that share a mean direction, such as one individual in one
#' condition. Every predictor of the model has to be in `by`, because it needs
#' one value per group.
#'
#' @param data A data frame with one row per angle.
#' @param angle Name of the column of angles, in radians.
#' @param by Names of the columns that define a group.
#' @return A data frame with one row per group: the columns of `by`, the number
#'   of angles `n`, and the resultant vector `C` and `S`, the sums of the
#'   cosines and sines of the angles. The rows are sorted as by
#'   [stats::aggregate()], with the first column of `by` varying fastest.
#'   A missing angle or label is an error.
#' @seealso [marginal_von_mises()], [draw_group_directions()]
#' @examples
#' data <- data.frame(individual = c("a", "a", "b", "b", "b"),
#'                    heading = c(0.1, 0.4, 2.9, -3.1, 3.0))
#' resultant_vectors(data, "heading", by = "individual")
#' @export
resultant_vectors <- function(data, angle, by) {
  absent <- setdiff(c(angle, by), names(data))
  if (length(absent)) stop("no column ", paste(absent, collapse = ", "), " in the data")
  reserved <- intersect(c("n", "C", "S"), by)
  if (length(reserved)) {
    stop("rename the columns ", paste(reserved, collapse = ", "), ": the result uses these names")
  }
  angles <- data[[angle]]
  if (any(!is.finite(angles))) {
    stop(sum(!is.finite(angles)), " angles are missing or infinite; leave them out first")
  }
  labels <- as.data.frame(data)[by]
  if (anyNA(labels)) {
    stop(sum(!stats::complete.cases(labels)), " angles have no label in ",
         paste(by, collapse = ", "), "; leave them out first")
  }
  stats::aggregate(data.frame(n = 1L, C = cos(angles), S = sin(angles)), by = labels, FUN = sum)
}

#' Mean direction of each group of a marginal von Mises model
#'
#' Draws the mean directions that [marginal_von_mises()] integrates out, given
#' the other parameters.
#'
#' @param mu,kappa,kappamu Posterior draws, as matrices of draws by groups
#'   (for example `posterior_linpred(fit, dpar = "kappa", transform = TRUE)`).
#' @param C,S Sums of the cosines and sines of each group's headings.
#' @return A matrix of draws by groups, in radians in `[-pi, pi)`.
#' @export
draw_group_directions <- function(mu, kappa, kappamu, C, S) {
  stopifnot(is.matrix(mu), identical(dim(mu), dim(kappa)), identical(dim(mu), dim(kappamu)),
            length(C) == ncol(mu), length(S) == ncol(mu))
  x <- sweep(kappa, 2, C, `*`) + kappamu * cos(mu)
  y <- sweep(kappa, 2, S, `*`) + kappamu * sin(mu)
  matrix(wrap_pi(brms::rvon_mises(length(mu), as.vector(atan2(y, x)),
                                  as.vector(sqrt(x^2 + y^2)))), nrow(mu))
}
