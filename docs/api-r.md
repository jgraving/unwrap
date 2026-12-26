# R API guide

The `unwrap` R package fits the same circular GLMs and multilevel GLMs as
the Python package, with [brms](https://paulbuerkner.com/brms/) on
CmdStan through **cmdstanr**. It provides a von Mises family for brms
and the circular functions you need around it: summaries, convergence
checks, priors and model comparison. Every study in the
[examples](examples.md) has an R notebook under `notebooks_r/` that uses
it.

## Installing

Install the package from GitHub (it is not on CRAN), and CmdStan once:

```r
install.packages("remotes")
remotes::install_github("jgraving/unwrap")

install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev",
                                       getOption("repos")))
cmdstanr::install_cmdstan()
```

Then load it:

```r
library(unwrap)  # also attaches brms
```

The package imports **brms**, **circular**, **posterior** and **loo**.
`show_figure` and `save_figure` also need **ragg** and **ggplot2**, and
`Draws2Cont` needs **MASS**. Each function has a help page
(`?diagnose_fit`, `help(package = "unwrap")`). All angles are in radians
unless a name says degrees.

To run the example notebooks, set up the pinned R environment described
on the [R setup page](getting-started-r.md).

## The von Mises family

| Object | What it is |
| --- | --- |
| `unwrap_von_mises` | `brms::custom_family` with distributional parameters `mu` and `kappa`. The `mu` link is `identity`: the von Mises likelihood is periodic, so `mu` needs no wrapping. The `kappa` link is `softplus` |
| `modulo_circular_fun` | `stanvar` defining the Stan function `modulo_circular(y) = y - 2*pi()*floor((y + pi())/(2*pi()))`, which wraps any angle to `[-pi, pi)` for reporting and for ordering mixture components |
| `stan_unwrap_fun` | `stanvar` defining `unwrap_von_mises_lpdf(y | mu, kappa)` and `unwrap_von_mises_rng(mu, kappa)`, the von Mises density and sampler with the identity link for `mu` |

Pass `stan_unwrap_fun` to every `brm()` call that uses the family. Add
`modulo_circular_fun` only if your Stan code calls `modulo_circular`, for
example to order mixture components. The direction coefficients are
unbounded reals. The mean direction uses the identity link, as in the Python
models, because the von Mises likelihood is periodic. Concentration coefficients are on the pre-softplus scale,
as in Python.
Raw draws of a mean-direction intercept can sit $2\pi$ apart between chains
that agree on the direction. `Rhat_unwrap` treats them as the same
direction, and wrapping the draws with `wrap_pi()` puts them back in
`[-pi, pi)` for reporting.

```r
form <- bf(y ~ x, kappa ~ x, family = unwrap_von_mises)

priors <-
  # near-uniform circular prior on the mean-direction intercept
  prior("unwrap_von_mises(0, 2.220446049250313e-16)", class = "Intercept", dpar = "mu") +
  prior("normal(0, pi()/2)", class = "b", dpar = "mu") +
  prior("normal(2.0, 0.5)", class = "Intercept", dpar = "kappa") +
  prior("normal(0.0, 1.0)", class = "b", dpar = "kappa")

fit <- brm(form, data = data, prior = priors,
           stanvars = stan_unwrap_fun + modulo_circular_fun,
           chains = 4, cores = 4, seed = 1, backend = "cmdstanr")
```

The intercept prior is a von Mises distribution with a concentration so
close to zero (machine epsilon, about $2.2\times10^{-16}$) that every
direction is equally likely. It is the same prior
that `CircularUniformPrior()` gives in Python. [Choosing priors](priors.md)
covers the other values. A one-predictor version of this model, with
example data, is
[`inst/examples/brms_example.R`](https://github.com/jgraving/unwrap/blob/main/inst/examples/brms_example.R).
Run it with
`source(system.file("examples", "brms_example.R", package = "unwrap"))`.

### Predictions

`posterior_linpred()` returns draws-by-observations matrices for new
data. Read the mean direction untransformed and wrap it yourself (or keep
it continuous for a band, below). Read the concentration with the
softplus applied:

```r
mu_draws <- posterior_linpred(fit, newdata = grid, dpar = "mu", transform = FALSE)
kappa_draws <- posterior_linpred(fit, newdata = grid, dpar = "kappa", transform = TRUE)
mu_wrapped <- wrap_pi(mu_draws)
```

### Posterior predictions

`posterior_predict(fit)` draws replicate headings, one von Mises draw per
posterior draw and observation, wrapped to `[-pi, pi)` as Bambi's
`predict(kind="response")` does in Python. Use them for posterior
predictive checks, with `pp_check(fit)` or with circular statistics of
each replicate:

```r
yrep <- posterior_predict(fit)            # draws by observations
rep_R <- apply(yrep, 1, resultant_length)        # one mean resultant length per draw
mean(rep_R >= resultant_length(data$y))          # predictive p-value
```

`posterior_epred(fit)` returns the mean direction `mu` wrapped to
`[-pi, pi)`. `posterior_predict_unwrap_von_mises()` and
`posterior_epred_unwrap_von_mises()` supply both to brms, which calls them
for you. `predict(fit)` and `fitted(fit)` summarise the same draws with a
linear mean, which is wrong for angles, so summarise the draws yourself
with `circular_mean` or `interval_row(x, angular = TRUE)`.

### LOO

`log_lik_unwrap_von_mises(i, prep)` gives brms the pointwise
log-likelihood of the custom family (with censoring, truncation and
weights handled as for brms's own von Mises family), so `loo(fit)` works
once the package is loaded.

### Groups of headings with their mean direction integrated out

`marginal_von_mises(link_kappa = "softplus", link_kappamu = "softplus")` is a
second family, for groups of headings such as all headings of one individual
in one condition. Each row of the data is one group: the number of headings
`n`, and the sums `C` and `S` of their cosines and sines. The group's mean
direction is integrated out of the likelihood. `mu` is the mean direction of
the population, `kappa` the concentration of the headings within a group, and
`kappamu` the concentration of the mean directions between groups (`kappa_mu`
in Python; brms does not allow an underscore). The predictors can differ
between groups, but not between the headings of one group.

```r
groups <- resultant_vectors(data, "heading", by = c("animal", "treatment"))
fit <- brm(bf(n | vreal(C, S) ~ treatment,
              kappa ~ treatment + (1 | animal),
              kappamu ~ treatment,
              family = marginal_von_mises()),
           data = groups, stanvars = stan_marginal_von_mises)
```

`resultant_vectors(data, angle, by)` makes the table of groups from a table with
one row per angle in radians. `by` names the columns that define a group,
and every predictor of the model has to be among them.

`draw_group_directions(mu, kappa, kappamu, C, S)` draws the mean direction of
each group after sampling, and `log_lik_marginal_von_mises(i, prep)` gives brms
the log-likelihood of each group. The
[zebra example](notebooks_r/zebra_group_escape.ipynb) uses the family.

### Leave-one-individual-out

These functions match the Python package's leave-one-individual-out
functions and give the same numbers (see the
[Python API guide](api.md#leave-one-individual-out)):

| Function | Result |
| --- | --- |
| `loo_group_marginal(y, group, mu, eta = NULL, kappa = NULL, chain_id = NULL, direction_kappa = NULL, direction_sigma = NULL, concentration_sigma = NULL, concentration_slopes = NULL, kappa_link = softplus, n_nodes = 40, threshold = 0.7, method = "adaptive", step = 0.25, reach = 10, chunk = 256)` | List with `elpd`, `se`, `elpd_i`, `pareto_k`, `groups`, `needs_refit` (groups with `pareto_k > threshold`), `log_lik` (draws by groups) and `loo` |
| `group_marginal_log_likelihood(y, group, mu, eta, ...)` | Draws by groups log-likelihood with each group's offsets integrated out |
| `compare_group_loo(list(name = res, ...))` | Models ranked by ELPD with differences and SEs across groups |

`mu` and `eta` are draws by observations matrices without the group's own
terms. The scales are draws vectors:

```r
mu <- posterior_linpred(fit, dpar = "mu", re_formula = NA)
eta <- posterior_linpred(fit, dpar = "kappa", re_formula = NA)
sigma <- as_draws_matrix(fit, variable = "sd_animal_id__kappa_Intercept")[, 1]
chain <- rep(seq_len(nchains(fit)), each = ndraws(fit) / nchains(fit))
res <- loo_group_marginal(data$y, data$animal_id, mu, eta = eta,
                          chain_id = chain, concentration_sigma = sigma)
res$needs_refit   # k > 0.7: treat with caution, refit without it if it matters
```

Group slopes on the concentration (`(1 + x || g)` in the `kappa` formula)
go in `concentration_slopes`, one `list(sigma = <draws>, x = <covariate per
observation>)` per slope, with `sigma` from `sd_g__kappa_x`, and are
integrated jointly with the intercept offset. `eta` then leaves out the
slopes' group terms too (`re_formula = NA`). The concentration effects are
integrated by adaptive quadrature around each draw's and group's mode
(`method = "adaptive"`, the default): with slopes, adaptive Gauss–Hermite
with `n_nodes` per dimension, where 5 to 7 suffice, so set `n_nodes = 7`
rather than the default 40 (the grid has `n_nodes^d` nodes). Draws are
processed `chunk` at a time to bound memory. `method = "gauss_hermite"` is
the earlier rule, nodes spread over the prior, which needs many more nodes
for groups with many observations. Correlated group effects (`(1 + x | g)`)
are not covered: the integral assumes independent Normal effects.

## Circular statistics

| Function | Result |
| --- | --- |
| `wrap_pi(x)` | Wrap to `[-pi, pi)` |
| `unwrap_angles(theta)` | A sequence of angles without jumps at ±π: every step is the shorter way around |
| `circular_mean(a)` | Circular mean, in `[-pi, pi]` |
| `circular_sd(a, m = circular_mean(a))` | Circular standard deviation `sqrt(-2 log R)` about `m` |
| `resultant_length(a)` | Mean resultant length `R` |
| `resultant_vectors(data, angle, by)` | A data frame with one row per group of angles: the columns in `by`, the number of angles `n`, and the sums `C` and `S` of their cosines and sines |
| `resultant_length_from_concentration(k)` | `I1(k) / I0(k)`, the mean resultant length of a von Mises distribution, finite for large `k`. Keeps matrix dimensions |
| `concentration_from_resultant_length(r)` | Concentration with mean resultant length `r` (0 for `r <= 0`, `Inf` for `r >= 1`) |
| `vonmises_pdf(theta, mu, kappa)` | Von Mises density per radian. Keeps the dimensions of `mu` |
| `vonmises_logpdf(theta, mu, kappa)` | Its logarithm, stable for large `kappa` |
| `vmu(m)`, `vm_ctrl` | A mean direction as the `circular` package takes it (radians, `[0, 2pi)`), and the matching `control.circular` list, for calls to that package |
| `sector_probability(mu, kappa, half_width, center = 0, uniform_weight = 0)` | Probability that a heading falls within `half_width` of `center`, with an optional uniform component. Handles sectors across ±π and keeps the dimensions of `mu` (draws x individuals). See [Probability of heading toward a goal](heading-toward-a-goal.md) |
| `softplus(x)` | Stable `log(1 + exp(x))`, the concentration inverse link |
| `simulate_angles(mu, kappa)` | One von Mises draw per cell of the matrices `mu` and `kappa` (same dimensions), wrapped to `[-pi, pi)`. For posterior predictive checks |
| `linear_hdi(x, prob = 0.95)` | Shortest interval of linear draws, as `c(low, high)` |
| `interval_row(x, angular = FALSE, prob = 0.95)` | `c(mean, low, high)`. With `angular = TRUE`, the circular mean and the shortest interval of the draws unwrapped around it |
| `unwrap_circular(x)`, `unwrap_circular_median(x)` | Draws re-centred on their circular mean (or median) so they have no jump at ±pi |
| `circular_rhat(x)` | R-hat for an angular parameter: `posterior::rhat` of the draws centred on the circular mean of all chains pooled, on an iteration by chain matrix. Same as `Rhat_unwrap(x)` and Python's `circular_rhat` |
| `Rhat_unwrap(x, method = "mean")` | R-hat for an angular parameter: `"mean"` (default) as `circular_rhat`; `"median"` centres on the circular median |
| `circular_mcse(x)` | Monte Carlo standard error of the circular mean, on an iteration by chain matrix: circular SD of the deviations from the pooled circular mean over the square root of their `posterior::ess_mean`. Same as Python's `circular_mcse` |

The docs and examples report **90% HDIs**, so pass `prob = 0.9` to `linear_hdi()`
and `interval_row()`.

## Trajectories

`rediscretize_trajectory(x, y, step_length, tolerance = step_length / 1000, return_index = FALSE)`
returns a data frame with the points `X` and `Y` of a trajectory resampled into
steps of `step_length`. Each step ends where the path first gets one step length
away from the last point, as in the
[Python function](api.md#trajectory-rediscretization-unwraptrajectory). With
`return_index = TRUE`, `index` is the recorded position nearest to each point.

`step_length_correlation(trajectories, step_lengths, n_starts = 10, min_pairs = 10,
block_steps = 4, n_draws = 1000, prob = 0.9, seed = 0)` returns the correlation
between successive turns at each step length, averaged over starting points, with
its interval and the range for shuffled turns. `trajectories` is a list with one matrix
of positions per individual, or a list of matrices for a track with gaps.
[Checking a step length](rediscretization.md#checking-a-step-length) explains
how to read it.

## Segments of a trajectory

`find_segments()`, `first_segment()`, `summarize_first_segment()` and `smooth_scores()`
find runs of steps that a model supports, and average scores over the recent
steps. They work as the
[Python functions](api.md#segments-of-a-trajectory-unwrapsegmentation), with positions from 1, and `NA`
in draws without a segment.

## Direction to a target

`direction_to_point()`, `direction_field()` and `direction_to_area()` give the
direction and distance to a point, or to an area with an edge such as a lake or
a coast. They work as the
[Python functions](api.md#direction-to-a-target-unwraptargets), with the area as
an `sf` polygon in projected coordinates. Areas need the package `sf`, and the
harmonic field also needs `Matrix`.

## Convergence checks

`trace_plot(draws, parameters, angular = character())` draws one panel per
parameter and one line per chain. The parameters named in `angular` are drawn
as deviations from their circular mean, so a chain at the ±π seam does not
jump.

`diagnose_fit(fit, circular_parameters = character(), parameters = NULL,
gate = FALSE)` prints the number
of post-warmup divergent transitions and returns a
data frame of `parameter`, `mean`, `sd`, `rhat`, `ess_bulk` and `ess_tail` for every
population-level, group-level and `kmu_` parameter. Parameters named in
`circular_parameters` get the circular mean and SD, `circular_rhat`
and ESS of the deviations from their circular mean, so
chains that agree on a direction are not reported as unconverged because
their values differ by a multiple of 2π or sit on either side of ±π. Name
every angle: mean-direction intercepts, contrasts on the mean direction
(e.g. angular differences between treatment groups), group-level direction
offsets (e.g. an animal's angular deviation from the population mean
direction) and mixture means. Python's `circular_summary` uses the same
convention. [Circular diagnostics](math/diagnostics.md) explains
why. `parameters` checks only the named parameters, and `gate = TRUE` stops
when there is a divergence, an R-hat of 1.01 or more, or a bulk or tail ESS of
400 or less. The divergence count is also kept in the result's `"divergences"`
attribute, and `count_divergences(fit)` returns it on its own (`NA` when
the fit carries no sampler parameters).

```r
diagnose_fit(fit, circular_parameters = c("b_Intercept"))
```

`UnwrapRhats(uwmod, method = "mean", variable = "^b_betai", regex = TRUE,
digits = 5, ...)` applies `Rhat_unwrap` to every
matching variable of a fit, keeping the chains apart.

## Priors added to the Stan target

Some models need a circular prior on a coefficient that brms's `prior()`
cannot express directly. These functions return `set_prior(...,
check = FALSE)` terms that add the log density to the Stan `target`:

| Function | Prior |
| --- | --- |
| `vm_target_prior(coef, center, kappa)` | von Mises prior on one direction coefficient, for example `vm_target_prior("b_beta0[1]", "0", "1e-6")` |
| `vm_vector_target_prior(coef, center, kappa)` | von Mises prior on every element of a coefficient vector. Supply `stan_unwrap_vector_lpdf` in `stanvars` |
| `lognormal_target_prior(param, mu, sigma)` | LogNormal prior on a declared positive parameter |

`stan_unwrap_vector_lpdf` is the `stanvar` defining
`unwrap_von_mises_vect_lpdf`. Arguments are Stan expressions, passed as
strings. A von Mises prior keeps a direction coefficient unbounded and
periodic. A bounded uniform prior would pin chains against ±pi.

## Directions against a continuous predictor

Wrapping a predicted direction makes its line jump across the plot at
±180°. `circular_band()` and `wrapped_band()`, the twins of
`unwrap.intervals.circular_band` and `unwrap.plots.plot_wrapped_band`,
keep it continuous: the band is computed along the grid, and copies
shifted by whole turns are drawn for the axis limits to clip.

```r
# mu_draws: posterior_linpred(..., dpar = "mu", transform = FALSE),
# rows = draws, columns = an ordered grid of the predictor
band <- circular_band(mu_draws, prob = 0.9)
curve <- wrapped_band(x_grid, band$center, band$low, band$high)
ggplot(curve, aes(x, value, group = piece)) +
  geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.25) +
  geom_line() +
  coord_cartesian(ylim = c(-pi, pi), expand = FALSE)
```

## Fit cache and figures

| Function | Use |
| --- | --- |
| `unwrap_brms_fit(name, seed, iter, warmup, fit_call, data = NULL)` | Run `fit_call()` (a function wrapping `brm()`), or reuse a cached fit when the cache is on |
| `unwrap_load_fit_cache(name, seed, iter, warmup, data = NULL)`, `unwrap_save_fit_cache(name, fit, seed, iter, warmup, data = NULL)` | Read or write a cached fit. A cached fit is reused only if `name`, `seed`, `iter`, `warmup` and the number of population-level effects all match and, with `data`, the input data match too |
| `unwrap_data_hash(data)` | sha256 of a model's input data (a data frame or a list of vectors) |
| `unwrap_stamp_fit_cache_data_hash(name, data)` | Record the data hash on a cached fit saved before data hashing, so it is reused instead of refit |
| `unwrap_fit_cache_enabled()`, `unwrap_fit_cache_path(name)` | Whether the cache is on, and where a fit is stored |
| `ensure_data(subdir)` | Sparse-clone `jgraving/unwrap-data` into `data_root` and return the path of `subdir` |
| `show_figure(plot, name, width, height, res = 110)` | Render a plot to `FIG_DIR/<name>.png` and display it inline in Jupyter |
| `use_arial()` | Set the figures of the session in Arial. Stops if Arial is not installed |
| `arial_pdf(filename, ...)` | `cairo_pdf` in Arial, as the `device` of `ggsave()` |
| `save_figure(plot, name, width = 8, height = 4)` | Save `FIG_DIR/<name>.pdf` (with `cairo_pdf`) and show the PNG |

The cache is off unless the environment variable `UNWRAP_R_FIT_CACHE=1`
is set, and fits are then stored in `UNWRAP_R_FIT_CACHE_DIR` (default
`~/.unwrap_fit_cache`). Change `name` whenever the model changes, because
the cache does not compare formulas or priors. Pass the model's input data
as `data`: then a fit to different data (for example from an older
`unwrap-data` checkout) is refit instead of reused. A brms fit is still
reused if its data differ only by rounding, as they can between R versions:
non-integer numbers may differ by up to 1e-9 of their column's range. A
cached fit saved before data hashing is refit when `data` is passed, unless
`UNWRAP_R_FIT_CACHE_ADOPT_DATA_HASH=1` is set (reuse it and record the
current data hash) or `unwrap_stamp_fit_cache_data_hash()` was run on it.
Only do either when you know the fit used the current data. `ensure_data`,
`show_figure` and `save_figure` read the variables `data_root` and
`FIG_DIR`, which the notebooks define in their setup cell. Set
`UNWRAP_DATA_ROOT` to reuse an existing data checkout.

## Base-R circular plots

These functions draw base-R
circular plots with the **circular** package and are used by
[`Circular Dataset Structures.Rmd`](https://github.com/jgraving/unwrap/blob/main/docs/Circular%20Dataset%20Structures.Rmd).
Several take angles in **degrees**.

| Function | Use |
| --- | --- |
| `MardiaSD(k, method = "analytical", n = 1e4)` | Circular SD implied by concentration `k`, analytically or by simulation |
| `NormalSD(k, n = 1e4)` | Linear SD of simulated von Mises angles |
| `Mod360.180(x)` | Wrap degrees to `(-180, 180]` |
| `unwrap_circular_deg(x)` | `unwrap_circular` with the result in degrees |
| `MeanRvm(n, mu = circular(0), kappa, au = "degrees", ar = "clock")` | Mean of `n` simulated von Mises angles |
| `CI_vM(angles, m1, k1, m2 = NA, k2 = NA, ...)` | Simulated interval for the mean of a unimodal or bimodal von Mises sample |
| `PlotCI_vM(ci_vec, col = "salmon", lwd = 2, radius = 0.95, ...)` | Draw an interval as an arc on a circular plot |
| `DescriptCplot(k, m = 0, ndata = 20, ...)` | Simulate a sample and draw it with its mean vector, SD and density |
| `PCfun(angles, col = "darkblue", shrink = 1.5, title = "", plot_rho = TRUE, side = 1, ...)` | Circular plot of angles (degrees, clockwise, zero at the top) with the mean vector |
| `VertHist(data, breaks = 1e2, ...)` | Histogram on a vertical axis |
| `Draws2Cont(draws, ...)` | Filled 2-D density contours of posterior mean vectors |
| `inv_softplus(x)` | `log(exp(x) - 1)`, the mathematical inverse of `softplus` (Python: `unwrap.link.inverse_softplus`, alias `inv_softplus`) |

[`docs/Export Circular Datasets.R`](https://github.com/jgraving/unwrap/blob/main/docs/Export%20Circular%20Datasets.R)
writes the simulated datasets of the `.Rmd` to the CSV files the
[MATLAB examples](api-matlab.md) read. Run it from `docs/` with the package
installed. The `.Rmd` itself still needs a
reproducibility pass for its dependencies and paths, so treat it as a
reference rather than a ready-to-run script.

## Running the R notebooks

Each R notebook fits the same model to the same data as the Python
notebook of the same name. Open the `.qmd` in RStudio or the `.ipynb` in
Jupyter with the **R (`ir`) kernel**, and run the cells in order. The
first code cell checks the environment and stops with a pointer to the
[R setup page](getting-started-r.md) if anything is missing. The study
fits are long, so the committed outputs come from a complete run of each
notebook (see the
[notebook test](development.md#notebook-execution-local-only)).

The notebooks load the package code with `source()` from the clone
instead of `library(unwrap)`, so edits to `R/` take effect without
reinstalling:

```r
repo_root <- "path/to/unwrap"
library(brms)
library(circular)
for (f in list.files(file.path(repo_root, "R"), "[.]R$", full.names = TRUE)) source(f)
```

Load **brms** and **circular** first, as above.

## Checking that two implementations agree

When porting an analysis between languages, first pin down what "the
same model" means: the same observations, angular units, reference
direction, design matrices, centring, likelihood, links and priors.
Compare log densities and predictions at fixed parameter values, and
only then compare posterior summaries, within Monte Carlo error. Matching
names or similar plots do not show that two implementations fit the same
model.
