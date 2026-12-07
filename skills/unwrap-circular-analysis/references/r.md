# R: brms, CmdStan and the unwrap family

There is no R package to install. The R workflow uses brms with the
custom family and Stan functions in the unwrap repository's `R/` folder.
Check patterns against `notebooks_r/*.qmd` before use.

## Setup

- Clone the repository, which pins the R environment in `renv.lock`:
  `git clone https://github.com/jgraving/unwrap`. Follow
  https://jgraving.github.io/unwrap/getting-started-r/ for the system
  libraries, `renv` restore, and CmdStan (R 4.5.3 is the recorded
  version). Do not install unpinned packages into that environment.
- In the analysis script, source the family and helpers from the clone:

```r
library(brms)
repo_root <- "path/to/unwrap"
source(file.path(repo_root, "R", "unwrap_family.R"))     # unwrap_von_mises, stan_unwrap_fun, modulo_circular_fun
source(file.path(repo_root, "R", "unwrap_functions.R"))
source(file.path(repo_root, "R", "unwrap_helpers.R"))    # circ_mean, mod_circular, diagnose_fit, ...
```

## Angles

Radians: `heading <- (deg * pi / 180 + pi) %% (2 * pi) - pi`. Keep one
zero direction and one sense of rotation.

## Circular GLM

From `notebooks_r/circular_regression.qmd`:

```r
form <- bf(y ~ x, kappa ~ x, family = unwrap_von_mises)
priors <- (
  prior("unwrap_von_mises(0, 2.220446049250313e-16)", class = "Intercept", dpar = "mu") +
  prior("normal(0, pi()/2)", class = "b", dpar = "mu") +   # rate; scale to x's range
  prior("normal(2.0, 0.5)", class = "Intercept", dpar = "kappa") +
  prior("normal(0.0, 1.0)", class = "b", dpar = "kappa")
)
fit <- brm(form, data = d,
  stanvars = stan_unwrap_fun + modulo_circular_fun,
  prior = priors, backend = "cmdstanr",
  chains = 4, iter = 2000, warmup = 1000, cores = 4,
  seed = SEED, control = list(adapt_delta = 0.9))
```

The `kappa` link is softplus, so its coefficients are on the
pre-softplus scale: `log(exp(k) - 1)` centres the intercept on `kappa = k`.

## Multilevel circular GLM

brms's ordinary `(1 + treat | animal)` term on `mu` would give Gaussian
angular effects. To match the Python von Mises group effects, the
notebooks write `mu` as a nonlinear formula with per-animal coefficient
vectors that get von Mises priors with a pooled concentration. The full
pattern is in `notebooks_r/beetles.qmd`:

```r
form <- bf(heading ~ mu,
  nlf(mu ~ beta0 + bias0 + treat * bias1),
  beta0 ~ 1 + treat,
  bias0 ~ 0 + animal,
  bias1 ~ 0 + animal,
  kappa ~ 0 + Intercept + treat + (1 + treat || animal),
  family = unwrap_von_mises)
```

It also needs a `stanvar` declaring `kmu_intercept` / `kmu_slope`, an
`unwrap_von_mises_vect_lpdf` function, and `set_prior("target += ...",
check = FALSE)` terms for every angular coefficient. Copy those from the
notebook rather than rewriting them, and inspect `make_stancode(...)`
before sampling: no `uniform_lpdf` on angles, no default Gaussian on
the direction coefficients.

Angular coefficients are unbounded reals, so chains can settle in
different 2*pi-equivalent modes and fail circular R-hat even though each
converged. The notebook initialises every chain from data-derived anchors
(circular means per condition and per animal) with small jitter. Do the
same when the posterior straddles the +-pi seam.

## Diagnostics

```r
diagnose_fit(fit, circular_parameters = c("b_beta0_Intercept", "b_beta0_treat"))
```

It reports divergences, circular R-hat (centred on the circular mean) for the named angular
parameters, linear R-hat for the rest, and bulk ESS. Gates: zero
divergences, R-hat below 1.01, bulk and tail ESS at least 400.

## Predictions and checks

- `posterior_linpred(fit, dpar = "mu")` and
  `posterior_linpred(fit, dpar = "kappa")` give linear-predictor draws
  per observation (draws by observations). Wrap the mean with
  `mod_circular` and pass the concentration through `softplus`
  yourself, then check a few values against the Stan fit. brms
  handles the centring of design columns here. Do not rebuild
  predictions from the coefficients by hand.
- `simulate_angles(mu, kappa)` in `unwrap_helpers.R` draws replicate
  headings for predictive checks of `circ_mean` and `resultant`.
- `loo(fit)` for PSIS-LOO. The custom family's `log_lik` is defined in
  `unwrap_functions.R`.

## Saved fits

The repository's own study fits are published in `jgraving/unwrap-data`
under `fit_cache/`. See "Skip the refit with the saved fits" on the R
setup page. Use them to reproduce the worked examples, not for new data.
