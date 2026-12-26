# Convergence checks, with directions on the circle.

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
#' Circular R-hat and Monte Carlo standard error
#'
#' R-hat for an angular parameter, measured on the circle: the draws are
#' centred on the circular mean of all chains pooled, wrapped to
#' `(-pi, pi]` and passed to [posterior::rhat()]. Chains that agree on a
#' direction but whose raw values differ by a multiple of `2*pi` therefore
#' count as agreeing. The same as `unwrap.diagnostics.circular_rhat` in
#' Python. `circular_rhat()` is `Rhat_unwrap(x, "mean")`.
#' `circular_mcse()` is the Monte Carlo standard error of the circular
#' mean.
#'
#' Use these for intercepts, contrasts on the mean direction, group-level
#' direction offsets and mixture means; continuous slopes and kappa
#' coefficients keep [posterior::rhat()].
#'
#' @param x Draws of one angle, shaped `[iteration, chain]`.
#' @param method `"mean"` (default) or `"median"`, the centre used.
#' @return A number.
#' @seealso [diagnose_fit()], [UnwrapRhats()]
#' @examples
#' x <- matrix(c(rnorm(500, pi, 0.1), rnorm(500, -pi, 0.1)), ncol = 2)
#' circular_rhat(x)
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
#' @rdname Rhat_unwrap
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
#' Count NUTS divergences in a brms fit
#'
#' Sums the post-warmup `divergent__` sampler flag over all chains.
#'
#' @param fit A brms fit, or a data frame in the long format returned by
#'   [brms::nuts_params()] (columns `Parameter` and `Value`).
#' @return The number of divergent transitions, or `NA` when the fit
#'   carries no sampler parameters (for example a fit with no draws).
#' @seealso [diagnose_fit()]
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
#' Convergence diagnostics for a brms fit
#'
#' Prints the number of NUTS divergences and returns mean, SD, R-hat, and
#' bulk and tail ESS for every `b_`, `sd_`, `r_` and `kmu_` parameter, and for
#' every parameter named in `circular_parameters`. The latter are summarised on
#' the circle, with [circular_rhat()] and the ESS of the deviations from their
#' circular mean.
#' With `gate = TRUE` it stops when there is a divergence, an R-hat of 1.01
#' or more, or a bulk or tail ESS of 400 or less.
#'
#' @param fit A brms fit.
#' @param circular_parameters Names of angular parameters, such as
#'   `"b_Intercept"`.
#' @param parameters Names of the parameters to check, instead of all of
#'   the ones above.
#' @param gate Stop when the fit has not converged.
#' @return A data frame with one row per parameter, with the divergence
#'   count from [count_divergences()] in its `"divergences"` attribute.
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
#' One panel per parameter and one line per chain, against the retained
#' iteration.
#'
#' @param draws A fit, or any object that [posterior::as_draws_df()] reads,
#'   such as a data frame with the columns `.chain`, `.iteration` and one
#'   per parameter.
#' @param parameters Names of the parameters to draw.
#' @param angular Those that are angles in radians: they are drawn as
#'   deviations from their circular mean, so a chain at the seam does not
#'   jump.
#' @return A ggplot.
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
