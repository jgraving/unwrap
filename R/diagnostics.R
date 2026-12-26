# Convergence checks, with angles summarized on the circle.

# R-hat for an angular parameter, measured on the circle. x holds the draws
# shaped [iteration, chain]. The default "mean" centres the draws on the
# circular mean of all chains pooled, wraps them to (-pi, pi] and computes
# posterior::rhat on those deviations, the same as
# unwrap.diagnostics.circular_rhat in Python and
# arviz_stats.rhat(..., circular = TRUE). One centre for every chain:
# centring each chain on its own mean would hide disagreement between
# chains. The von Mises likelihood is periodic in mu, so chains can agree
# on a direction while their values differ by a multiple of 2*pi, and a
# posterior near +-pi is split at the seam; linear R-hat on the raw draws
# reads both as non-convergence, the circular R-hat does not. Use it for
# intercepts, contrasts on the mean direction (e.g. angular differences
# between treatment groups), group-level direction offsets (e.g. an
# animal's angular deviation from the population mean direction) and
# mixture means; continuous slopes and kappa coefficients keep
# posterior::rhat. "median" centres on the circular median instead.
#' R-hat of an angle
#'
#' R-hat compares the variance between chains with the variance within them. The von Mises
#' likelihood is periodic, so two chains can sample the same direction and still differ by a
#' whole turn, and the draws around `pi` are split between `pi` and `-pi`. The ordinary R-hat
#' reads both as chains that disagree. These functions compute it from the deviations of all
#' chains from one common circular mean.
#'
#' `circular_rhat(x)` is `Rhat_unwrap(x, "mean")`.
#'
#' @param x Draws of one angle in radians, as a matrix with one row per iteration and one
#'   column per chain.
#' @param method Center of the deviations: `"mean"` for the circular mean or `"median"` for the
#'   circular median.
#' @return R-hat. Values below 1.01 mean that the chains agree.
#' @details
#' Use it for intercepts of the mean direction, differences between directions, direction
#' offsets of groups and mean directions of a mixture. Slopes of continuous predictors and
#' coefficients of the concentration are not angles and keep [posterior::rhat()].
#' @seealso [diagnose_fit()] for all parameters of a fit, [circular_mcse()],
#'   [Circular diagnostics](https://circularstats.org/unwrap/math/diagnostics/)
#' @examples
#' # two chains with the same direction, a whole turn apart
#' set.seed(1)
#' x <- matrix(c(rnorm(500, pi, 0.1), rnorm(500, -pi, 0.1)), ncol = 2)
#' circular_rhat(x)
#' posterior::rhat(x)
#' @export
Rhat_unwrap = function(x,
                       method = 'mean')
{
  m <- atan2(mean(sin(x)), mean(cos(x)))  # circular mean, all chains pooled
  switch(EXPR = method,
         mean = posterior::rhat(atan2(sin(x - m), cos(x - m))),
         median = posterior::rhat(unwrap_circular_median(x)),
         stop("method must be 'mean' or 'median'") )

}

# Clearer name for the circular R-hat, matching Python's circular_rhat.
#' @rdname Rhat_unwrap
#' @export
circular_rhat <- function(x) Rhat_unwrap(x, method = "mean")

# Monte Carlo standard error of the circular mean of an angle, for draws
# shaped [iteration, chain]: the circular SD of the deviations from the
# circular mean of all chains pooled, divided by the square root of their
# posterior::ess_mean. Same as unwrap.diagnostics.circular_mcse and
# arviz_stats.mcse(..., circular = TRUE).
#' Monte Carlo standard error of a circular mean
#'
#' The circular standard deviation of the draws divided by the square root of their effective
#' sample size.
#'
#' @param x Draws of one angle in radians, as a matrix with one row per iteration and one
#'   column per chain.
#' @return The standard error in radians.
#' @seealso [circular_rhat()]
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(2000, pi, 0.1), ncol = 4)
#' circular_mcse(x)
#' @export
circular_mcse <- function(x) {
  m <- atan2(mean(sin(x)), mean(cos(x)))
  d <- atan2(sin(x - m), cos(x - m))
  sqrt(-2 * log(Mod(mean(exp(1i * d))))) / sqrt(posterior::ess_mean(d))
}

# NUTS divergences. Stan keeps the per-iteration divergent__ flag among
# the sampler parameters (an attribute of each chain in the stanfit, for
# the rstan and cmdstanr backends alike), not as a draw column, so read it
# with brms::nuts_params(), which excludes warmup.
#' Count the divergent transitions of a fit
#'
#' @param fit A brms fit, or the data frame of [brms::nuts_params()].
#' @return The number of divergent transitions after warmup in all chains, or `NA` if the fit
#'   has no sampler parameters.
#' @seealso [diagnose_fit()], which reports it too
#' @examples
#' params <- data.frame(Parameter = "divergent__", Value = c(0, 0, 1))
#' count_divergences(params)
#' @export
count_divergences <- function(fit) {
  params <- if (is.data.frame(fit)) fit else
    tryCatch(brms::nuts_params(fit), error = function(e) NULL)
  if (is.null(params) || !all(c("Parameter", "Value") %in% names(params))) {
    return(NA_real_)
  }
  flags <- params$Value[as.character(params$Parameter) == "divergent__"]
  if (!length(flags)) return(NA_real_)
  sum(flags)
}

# Convergence diagnostic gate shared by the examples. The R-hat and ESS
# values are the primary convergence checks; divergences are reported
# alongside them and kept as the "divergences" attribute of the result.
#' Convergence table of a brms fit
#'
#' Computes R-hat and the bulk and tail effective sample size (ESS) of the parameters, prints
#' the number of divergent transitions and, with `gate = TRUE`, stops if the fit has not
#' converged.
#'
#' @param fit A brms fit.
#' @param circular_parameters Names of the parameters that are angles, such as
#'   `"b_Intercept"`. They are summarized on the circle, with [circular_rhat()].
#' @param parameters Names of the parameters to check. The default is every parameter that
#'   starts with `b_`, `sd_`, `r_` or `kmu_`, and those in `circular_parameters`.
#' @param gate Stop if there is a divergent transition, an R-hat of 1.01 or more, or an ESS of
#'   400 or less.
#' @return A data frame with one row per parameter and the columns `parameter`, `mean`, `sd`,
#'   `rhat`, `ess_bulk` and `ess_tail`. The attribute `"divergences"` has the number of
#'   divergent transitions.
#' @seealso [count_divergences()], [trace_plot()],
#'   [Circular diagnostics](https://circularstats.org/unwrap/math/diagnostics/)
#' @examples
#' \dontrun{
#' diagnose_fit(fit, circular_parameters = "b_Intercept", gate = TRUE)
#' }
#' @export
diagnose_fit <- function(fit, circular_parameters = character(), parameters = NULL,
                         gate = FALSE) {
  divergences <- count_divergences(fit)
  if (is.na(divergences)) {
      cat("Divergences: no sampler parameters in this fit object.\n")
  } else {
      cat("Divergences:", divergences, "\n")
  }
  draws_array <- posterior::as_draws_array(fit)
  if (is.null(parameters)) {
    available <- posterior::variables(draws_array)
    parameters <- union(available[grepl("^(b_|sd_|r_|kmu_)", available)], circular_parameters)
  }
  stopifnot(length(parameters) > 0L)
  # Preserve iteration x chain shape: flattening loses between-chain
  # information and would make the R-hat/ESS checks misleading.
  out <- do.call(rbind, lapply(parameters, function(p) parameter_diagnostics(
    p, posterior::extract_variable_matrix(draws_array, p), p %in% circular_parameters)))
  out$rhat <- round(out$rhat, 4)
  out$ess_bulk <- round(out$ess_bulk, 1)
  out$ess_tail <- round(out$ess_tail, 1)
  if (gate) {
    stopifnot(is.na(divergences) || divergences == 0,
      all(is.finite(out$rhat)), all(out$rhat < 1.01),
      all(is.finite(out$ess_bulk)), all(out$ess_bulk > 400),
      all(is.finite(out$ess_tail)), all(out$ess_tail > 400))
  }
  attr(out, "divergences") <- divergences
  out
}

# Mean, SD, R-hat, and bulk and tail ESS of one parameter's iteration x chain matrix,
# on the circle when `angular`.
parameter_diagnostics <- function(name, x, angular = FALSE) {
  stopifnot(is.matrix(x), all(is.finite(x)))
  centred <- if (angular) wrap_pi(x - circular_mean(x)) else x
  data.frame(parameter = name,
    mean = if (angular) circular_mean(x) else mean(x),
    sd = if (angular) circular_sd(x) else sd(as.numeric(x)),
    rhat = if (angular) circular_rhat(x) else posterior::rhat(x),
    ess_bulk = posterior::ess_bulk(centred), ess_tail = posterior::ess_tail(centred),
    row.names = NULL, check.names = FALSE)
}

#' Trace plot of posterior draws
#'
#' One panel per parameter and one line per chain, against the iteration.
#'
#' @param draws A fit, or any object that [posterior::as_draws_df()] reads, such as a data
#'   frame with the columns `.chain`, `.iteration` and one per parameter.
#' @param parameters Names of the parameters to draw.
#' @param angular Names of those that are angles in radians. They are drawn as deviations from
#'   their circular mean, so a chain around `pi` does not jump.
#' @return A ggplot.
#' @seealso [diagnose_fit()]
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' set.seed(1)
#' draws <- data.frame(.chain = rep(1:2, each = 200), .iteration = rep(1:200, 2),
#'                     b_Intercept = wrap_pi(rnorm(400, pi, 0.2)))
#' trace_plot(draws, "b_Intercept", angular = "b_Intercept")
#' @export
trace_plot <- function(draws, parameters, angular = character()) {
  if (!is.data.frame(draws)) {
    draws <- posterior::as_draws_df(posterior::subset_draws(
      posterior::as_draws_array(draws), variable = parameters))
  }
  traces <- do.call(rbind, lapply(parameters, function(p) {
    value <- as.numeric(draws[[p]])
    if (p %in% angular) value <- wrap_pi(value - circular_mean(value))
    data.frame(parameter = p, value = value, iteration = draws[[".iteration"]],
               chain = factor(draws[[".chain"]]))
  }))
  ylab <- if (any(parameters %in% angular)) "Draw (angular traces centered)" else "Draw"
  ggplot2::ggplot(traces, ggplot2::aes(iteration, value, colour = chain, group = chain)) +
    ggplot2::geom_line(alpha = 0.6, linewidth = 0.25) +
    ggplot2::facet_wrap(~ parameter, scales = "free_y", ncol = 2) +
    ggplot2::labs(x = "Retained iteration", y = ylab, colour = "Chain") +
    ggplot2::theme(legend.position = "bottom")
}
