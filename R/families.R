# The von Mises and marginal von Mises families for brms, and the Stan functions that they
# need.
#
# Part of the unwrap R package (library(unwrap)). The file can also be
# source()d on its own after library(brms), as the example notebooks do.

#' Stan function that wraps an angle
#'
#' A [brms::stanvar()] that defines `real modulo_circular(real y)`, which wraps an angle to
#' `[-pi, pi)`. Add it to `stanvars` if your own Stan code needs it, for example to order the
#' components of a mixture. The likelihood does not need it.
#'
#' @format A `stanvars` object for the `functions` block.
#' @seealso [wrap_pi()] for the same in R, [stan_unwrap_fun]
#' @examples
#' modulo_circular_fun
#' @export
modulo_circular_fun = brms::stanvar(scode = "
  real modulo_circular(real y) {
    return y - 2*pi()*floor((y + pi())/(2*pi()));
  }
",
                           block = 'functions')

#' Stan functions of the von Mises family
#'
#' A [brms::stanvar()] that defines `unwrap_von_mises_lpdf(y | mu, kappa)` and
#' `unwrap_von_mises_rng(mu, kappa)`. Pass it as `stanvars` to every [brms::brm()] call that
#' uses [unwrap_von_mises].
#'
#' @format A `stanvars` object for the `functions` block.
#' @seealso [unwrap_von_mises]
#' @examples
#' stan_unwrap_fun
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

#' Von Mises family for brms
#'
#' A [brms::custom_family()] for headings in radians. It has a formula for the mean direction
#' `mu`, with the identity link, and one for the concentration `kappa`, with the softplus link.
#' Pass [stan_unwrap_fun] as `stanvars`.
#'
#' @format A `customfamily` object.
#' @details
#' The von Mises distribution is periodic, so `mu` needs no link that wraps it, and it can take
#' any value. Wrap mean directions with [wrap_pi()] before you report them. The coefficients of
#' `kappa` are on the scale before [softplus()].
#'
#' A brms fit with this family works with `posterior_predict()`, `pp_check()`,
#' `posterior_epred()`, `log_lik()` and `loo()`.
#' @seealso [vm_target_prior()] for a prior on a direction, [diagnose_fit()],
#'   [marginal_von_mises()] for groups of headings,
#'   [Links and wrapping](https://circularstats.org/unwrap/links/)
#' @examples
#' form <- brms::bf(heading ~ treatment, kappa ~ treatment, family = unwrap_von_mises)
#' \dontrun{
#' fit <- brms::brm(form, data = data, stanvars = stan_unwrap_fun)
#' }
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
#' Pointwise log-likelihood of the von Mises family
#'
#' brms calls it for `log_lik(fit)` and `loo(fit)` of a fit with [unwrap_von_mises]. You do not
#' call it yourself. Censoring, truncation and weights work as in the von Mises family of brms.
#'
#' @param i Number of the observation.
#' @param prep The object that brms makes with `brms::prepare_predictions()`.
#' @return One log-likelihood per posterior draw.
#' @seealso [unwrap_von_mises]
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

#' Posterior predictions of the von Mises family
#'
#' brms calls these for `posterior_predict(fit)`, `pp_check(fit)` and `posterior_epred(fit)` of
#' a fit with [unwrap_von_mises]. You do not call them yourself.
#'
#' @param i Number of the observation.
#' @param prep The object that brms makes with `brms::prepare_predictions()`.
#' @param ntrys Number of candidates per draw in a truncated model.
#' @param ... Not used.
#' @return Angles in radians, in `[-pi, pi)`: for `posterior_predict_unwrap_von_mises()` one
#'   simulated heading per posterior draw, for `posterior_epred_unwrap_von_mises()` the mean
#'   directions as a matrix of draws by observations.
#' @details
#' Summarize the draws with [circular_mean()] or `interval_row(x, angular = TRUE)`.
#' `fitted(fit)` and `predict(fit)` average them as ordinary numbers, so their `Estimate` is not
#' a circular mean.
#'
#' In a model with truncation, `y | trunc(lb, ub)`, each draw is the first of `ntrys` candidates
#' within the bounds. If there is none, it is `NA`, with a warning.
#' @seealso [unwrap_von_mises], [simulate_angles()]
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

#' Marginal von Mises family for brms
#'
#' A [brms::custom_family()] for groups of headings, such as those of one individual in one
#' condition, with the mean direction of each group integrated out of the likelihood. The
#' headings of a group are von Mises with the concentration `kappa` around the mean direction of
#' the group. The mean directions of the groups are von Mises with the concentration `kappamu`
#' around `mu`. Pass [stan_marginal_von_mises] as `stanvars`.
#'
#' @param link_kappa,link_kappamu Links of the two concentrations.
#' @return A `customfamily` object.
#' @details
#' The data have one row per group: the number of headings `n` and the sums `C` and `S` of their
#' cosines and sines. [resultant_vectors()] makes this table. The formula of the response is
#' `n | vreal(C, S) ~ ...`, and `kappa` and `kappamu` can have formulas too. Predictors can
#' differ between groups, but not between the headings of one group.
#'
#' brms does not allow an underscore in the name of a parameter. In Python, `kappamu` is
#' `kappa_mu`.
#' @seealso [draw_group_directions()] for the mean direction of each group,
#'   [Marginal von Mises models](https://circularstats.org/unwrap/math/marginal-von-mises/)
#' @examples
#' form <- brms::bf(n | vreal(C, S) ~ treatment,
#'                  kappa ~ treatment + (1 | individual), kappamu ~ treatment,
#'                  family = marginal_von_mises())
#' \dontrun{
#' groups <- resultant_vectors(data, "heading", by = c("individual", "treatment"))
#' fit <- brms::brm(form, data = groups, stanvars = stan_marginal_von_mises)
#' }
#' @export
marginal_von_mises <- function(link_kappa = "softplus", link_kappamu = "softplus") {
  brms::custom_family("marginal_von_mises",
    dpars = c("mu", "kappa", "kappamu"),
    links = c("identity", link_kappa, link_kappamu),
    lb = c(NA, 0, 0), ub = c(NA, NA, NA),
    type = "int", vars = c("vreal1[n]", "vreal2[n]"),
    log_lik = log_lik_marginal_von_mises)
}

#' Stan function of the marginal von Mises family
#'
#' A [brms::stanvar()] that defines `marginal_von_mises_lpmf(n | mu, kappa, kappamu, C, S)`, the
#' log density of the `n` headings of a group with its mean direction integrated out. Pass it as
#' `stanvars` to every [brms::brm()] call that uses [marginal_von_mises()].
#'
#' @format A `stanvars` object for the `functions` block.
#' @seealso [marginal_von_mises()]
#' @examples
#' stan_marginal_von_mises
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
#' brms calls it for `log_lik(fit)` and `loo(fit)` of a fit with [marginal_von_mises()]. You do
#' not call it yourself. Each value belongs to a group of headings, so `loo(fit)` leaves out one
#' group at a time.
#'
#' @param i Number of the group.
#' @param prep The object that brms makes with `brms::prepare_predictions()`.
#' @return One log-likelihood per posterior draw.
#' @seealso [marginal_von_mises()]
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

#' Mean direction of each group in a marginal von Mises model
#'
#' [marginal_von_mises()] integrates the mean directions of the groups out. This function draws
#' them after the fit, given the other parameters and the headings of each group.
#'
#' @param mu,kappa,kappamu Posterior draws, as matrices of draws by groups, such as
#'   `brms::posterior_linpred(fit, dpar = "kappa", transform = TRUE)`.
#' @param C,S Sums of the cosines and sines of the headings of each group.
#' @return A matrix of draws by groups, in radians, in `[-pi, pi)`.
#' @seealso [marginal_von_mises()], [resultant_vectors()]
#' @examples
#' # 1000 draws for a group of 10 headings around 0.5
#' set.seed(1)
#' heading <- rnorm(10, 0.5, 0.3)
#' draws <- draw_group_directions(mu = matrix(0, 1000, 1), kappa = matrix(8, 1000, 1),
#'                                kappamu = matrix(1, 1000, 1),
#'                                C = sum(cos(heading)), S = sum(sin(heading)))
#' interval_row(draws, angular = TRUE)
#' @export
draw_group_directions <- function(mu, kappa, kappamu, C, S) {
  stopifnot(is.matrix(mu), identical(dim(mu), dim(kappa)), identical(dim(mu), dim(kappamu)),
            length(C) == ncol(mu), length(S) == ncol(mu))
  x <- sweep(kappa, 2, C, `*`) + kappamu * cos(mu)
  y <- sweep(kappa, 2, S, `*`) + kappamu * sin(mu)
  matrix(wrap_pi(brms::rvon_mises(length(mu), as.vector(atan2(y, x)),
                                  as.vector(sqrt(x^2 + y^2)))), nrow(mu))
}
