# R reference

This page lists every function of the R package by task. Each name links to its entry, with the
arguments, the returned values, examples and the source code. The entries are the help pages of the
package, such as `?diagnose_fit`.

Models are written with [brms](https://paulbuerkner.com/brms/). `unwrap` adds what circular data need
around it: a von Mises family, priors, convergence checks and summaries of angles. [R
setup](getting-started-r.md) installs both.

Angles are in **radians**, unless the name or the entry of a function says degrees.

## Model formulas with brms

A von Mises GLM has two regressions, one for the mean direction and one for the concentration
`kappa`. Both are fitted together to the same headings:

```r
library(unwrap)  # also attaches brms

form <- bf(heading ~ cue, kappa ~ cue, family = unwrap_von_mises)

priors <-
  # every direction is equally likely
  prior("unwrap_von_mises(0, 2.220446049250313e-16)",
        class = "Intercept", dpar = "mu") +
  prior("normal(0, pi()/2)", class = "b", dpar = "mu") +
  prior("normal(2.0, 0.5)", class = "Intercept", dpar = "kappa") +
  prior("normal(0.0, 1.0)", class = "b", dpar = "kappa")

fit <- brm(form, data = data, prior = priors, stanvars = stan_unwrap_fun,
           chains = 4, cores = 4, seed = 1, backend = "cmdstanr")
diagnose_fit(fit, circular_parameters = "b_Intercept")
```

`heading` is a column of angles in radians and `cue` a treatment. The coefficients of `kappa` are
on the scale before softplus. [Choosing priors](priors.md) explains the values, and
`source(system.file("examples", "brms_example.R", package = "unwrap"))` runs a complete example with
simulated data. If each individual is measured several times, add effects of the individual, such as
`(1 + cue | individual)`.

### Predictions

`posterior_linpred()` gives a matrix of draws by rows of `newdata`. The mean direction can be any
number, so wrap it, or compute a band that is continuous along a predictor with
[`circular_band()`](reference/r/intervals.md#circular_band):

```r
mu <- posterior_linpred(fit, newdata = grid, dpar = "mu")
kappa <- posterior_linpred(fit, newdata = grid, dpar = "kappa",
                           transform = TRUE)
wrap_pi(mu)
band <- circular_band(mu, prob = 0.9)
```

`posterior_predict()` simulates headings, for `pp_check(fit)` or a check of your own:

```r
# one value per draw
simulated <- apply(posterior_predict(fit), 1, resultant_length)
mean(simulated >= resultant_length(data$heading))
```

`predict(fit)` and `fitted(fit)` average the draws as ordinary numbers, which is wrong for angles.
Summarize the draws with [`interval_row(x, angular = TRUE)`](reference/r/intervals.md#interval_row).

## Angles and distributions

<!-- functions: circular vonmises intervals -->

## Prepare the data

<!-- functions: trajectory autocorrelation targets datasets -->

## Write the model

<!-- functions: families link prior -->

## Check and compare models

<!-- functions: diagnostics loo -->

## Find segments

<!-- functions: segmentation -->

## Figures and saved fits

<!-- functions: plots cache -->

## Circular plots in base R

These functions draw with the [circular](https://cran.r-project.org/package=circular) package, for
[`Circular Dataset Structures.Rmd`](https://github.com/jgraving/unwrap/blob/main/docs/Circular%20Dataset%20Structures.Rmd).
Several take angles in degrees.

<!-- functions: base_plots -->
