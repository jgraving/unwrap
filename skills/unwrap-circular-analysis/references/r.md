# R: brms, CmdStan and the unwrap family

The R workflow uses brms with the custom family, Stan functions and
circular functions of the unwrap R package. Check patterns against `notebooks_r/*.qmd` before use.

## Setup

- Install the package from GitHub (not CRAN) and CmdStan once:

```r
install.packages("remotes")
remotes::install_github("jgraving/unwrap")
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev",
                                       getOption("repos")))
cmdstanr::install_cmdstan()
```

- In the analysis script:

```r
library(unwrap)  # unwrap_von_mises, stan_unwrap_fun, circular_mean, wrap_pi, diagnose_fit, ...; attaches brms
```

- To reproduce the example notebooks exactly, clone the repository
  instead (`git clone https://github.com/jgraving/unwrap`), which pins
  the R environment in `renv.lock`, and follow
  https://circularstats.org/unwrap/getting-started-r/ for the system libraries,
  `renv` restore, and CmdStan (R 4.5.3 is the recorded version). Do not
  install unpinned packages into that environment. The notebooks
  `source()` the files in `R/` from the clone after `library(brms)` and
  `library(circular)`.

## Angles

Radians: `heading <- (deg * pi / 180 + pi) %% (2 * pi) - pi`. Keep one
zero direction and one sense of rotation.

## Circular GLM

From `notebooks_r/circular_regression/circular_regression.qmd`:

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
pattern is the second model (`formula_turn`) in
`notebooks_r/beetle_light_pollution/beetle_light_pollution.qmd`. With `treat`
coded 0 and 1:

```r
form <- bf(heading ~ mu,
  nlf(mu ~ beta0 + bias0 + treat * (beta1 + turn)),
  beta0 ~ 1,             # population direction without the treatment
  bias0 ~ 0 + animal,    # each animal's offset from it
  beta1 ~ 1,             # population turn with the treatment
  turn ~ 0 + animal,     # each animal's offset from that turn
  kappa ~ 0 + Intercept + treat + (1 + treat || animal),
  family = unwrap_von_mises)
```

It also needs the between-animal concentrations `kmu_intercept` and `kmu_turn`
as parameters, the Stan function `unwrap_von_mises_vect_lpdf`, and
`set_prior("target += ...", check = FALSE)` terms for every angular
coefficient. Copy them rather than rewriting them:
`beetle_direction_stanvars()` in `notebooks_r/beetle_light_pollution/models.R`,
and `uniform_direction()`, `direction_offsets()` and `turn_prior` in the
notebook. The notebook's prior on the between-animal concentrations is
LogNormal(log 30, 0.5). Start your own analysis from LogNormal(log 10, 1).
Inspect `make_stancode(...)` before sampling: no `uniform_lpdf` on angles, no
default Gaussian on the direction coefficients.

Angular coefficients are unbounded reals, so chains can settle in
different 2*pi-equivalent modes and fail circular R-hat even though each
converged. The notebook initialises every chain from data-derived anchors
(circular means per condition and per animal, `beetle_inits()`) with small jitter. Do the
same when the posterior straddles the +-pi seam.

When a von Mises offset per individual samples slowly, or the between-individual
concentration needs a predictor, use `marginal_von_mises()` with
`stanvars = stan_marginal_von_mises` and one row per individual and condition
(`n | vreal(C, S) ~ ...`, `kappa ~ ...`, `kappamu ~ ...`). Make that table with
`resultant_vectors(data, "heading", by = c("animal", "treatment"))`, with every
predictor in `by`. The family integrates the
individual mean directions out, and `draw_group_directions()` draws them
afterwards. Predictors must be constant within a row.

## Diagnostics

```r
diagnose_fit(fit, circular_parameters = c("b_beta0_Intercept", "b_beta1_Intercept"))
```

It reports divergences, circular R-hat (centred on the circular mean) for the named angular
parameters, linear R-hat for the rest, and bulk and tail ESS. Gates: zero
divergences, R-hat below 1.01, bulk and tail ESS at least 400.

## Predictions and checks

- `posterior_linpred(fit, dpar = "mu")` and
  `posterior_linpred(fit, dpar = "kappa")` give linear-predictor draws
  per observation (draws by observations). Wrap the mean with
  `wrap_pi` and pass the concentration through `softplus`
  yourself, then check a few values against the Stan fit. brms
  handles the centring of design columns here. Do not rebuild
  predictions from the coefficients by hand.
- `posterior_predict(fit)` draws replicate headings (draws by
  observations, wrapped to `[-pi, pi)`) for predictive checks of
  `circular_mean` and `resultant_length`, and `pp_check(fit)` works.
  `posterior_epred(fit)` is the wrapped mean direction. Summarise both
  on the circle: `predict(fit)` and `fitted(fit)` average linearly.
  `simulate_angles(mu, kappa)` draws replicates
  from `mu` and `kappa` matrices you built yourself.
- `loo(fit)` for PSIS-LOO. The custom family's `log_lik` is defined in
  `R/families.R`.

## Saved fits

The repository's own study fits are published in `jgraving/unwrap-fits`
under `fit_cache/`. See "Skip the refit with the saved fits" on the R
setup page. Use them to reproduce the worked examples, not for new data.
