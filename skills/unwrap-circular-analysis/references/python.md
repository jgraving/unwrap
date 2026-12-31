# Python: Bambi, PyMC and unwrap

Patterns from the repository's notebooks. Check them against the current
source before use: `unwrap/` for the package, `notebooks/` for full,
validated analyses.

## Install

Python 3.12 or newer.

```bash
uv venv --python 3.12
uv pip install unwrap-circular
# optional: plotting and parquet support used by the study notebooks
uv pip install seaborn pyarrow
```

Record the resolved versions (`uv pip freeze > requirements.lock`) and
the unwrap version (or commit, for a GitHub install) with the results.

## Prepare angles

```python
import numpy as np
from unwrap.link.numpy import circular_modulo

df["heading"] = circular_modulo(np.deg2rad(df["heading_deg"]))  # [-pi, pi)
# compass bearing (clockwise from north) to maths angle (counterclockwise from east)
# df["heading"] = circular_modulo(np.pi / 2 - np.deg2rad(df["bearing_deg"]))
# relative to a cue measured in the same convention
# df["rel"] = circular_modulo(df["heading"] - df["cue"])
```

Axial data: model `circular_modulo(2 * theta)`, then halve the
estimated directions.

## Headings from tracked positions

Needs `uv pip install "unwrap-circular[trajectory]"`. Cut each trajectory into
steps of equal length, in the unit of the coordinates:

```python
from unwrap.targets import direction_to_point
from unwrap.trajectory import rediscretize_trajectories

steps = rediscretize_trajectories(positions, step_length=0.5, trajectory="trajectory",
                                  keep=["animal", "treatment"])
steps["heading"] = steps["direction"]  # radians, counterclockwise from the x axis
# relative to a goal at (10, 0), seen from where the step starts
goal = direction_to_point(steps["x"] - steps["dx"], steps["y"] - steps["dy"], target=(10.0, 0.0))
steps["rel"] = circular_modulo(steps["heading"] - goal["direction"].to_numpy())
```

If a recording has gaps, give every unbroken stretch its own `trajectory`. For
latitude and longitude use `rediscretize_latlon`, which returns compass
bearings. Report the step length and why you chose it.

## Circular GLM

```python
import bambi as bmb
from unwrap.link.bambi import LINKS
from unwrap.link.numpy import inverse_softplus
from unwrap.prior import CircularUniformPrior

model = bmb.Model(
    bmb.Formula("heading ~ x", "kappa ~ x"),
    df,
    family="vonmises",
    link={"mu": "identity", "kappa": LINKS["softplus"]},
    priors={
        "Intercept": CircularUniformPrior(),
        "x": bmb.Prior("Normal", mu=0, sigma=0.5 * np.pi),  # rate; scale to x's range
        "kappa": {
            "Intercept": bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=1.0),
            "x": bmb.Prior("Normal", mu=0, sigma=1.0),
        },
    },
    center_predictors=False,  # keep the intercept at x = 0, as the priors assume
)
idata = model.fit(draws=1000, tune=1000, chains=4, random_seed=SEED)
```

For a binary or categorical treatment on `mu`, use a von Mises prior on
the shift, for example `bmb.Prior("VonMises", mu=0, kappa=2.0)`.

## Multilevel circular GLM (repeated measures)

The second of the four models in
`notebooks/beetle_light_pollution/beetle_light_pollution.ipynb` (treatment
within individuals), with the recommended starting prior on the between-animal
concentration. It is a good first model. If animals agree on a direction in one
condition but not in the other, continue with that notebook's third and fourth
models, which describe the directions of each condition separately:

```python
formula = bmb.Formula(
    "heading ~ treat + (1 + treat | animal)",
    "kappa ~ treat + (1 + treat | animal)",
)
priors = {
    "Intercept": bmb.Prior("VonMises", mu=0, kappa=1e-6),
    "treat": bmb.Prior("VonMises", mu=0, kappa=2.0),
    # angular group effects: von Mises with a pooled concentration kappa_mu
    "1|animal": bmb.Prior("VonMises", mu=0,
        kappa=bmb.Prior("LogNormal", mu=np.log(10), sigma=1.0)),
    "treat|animal": bmb.Prior("VonMises", mu=0,
        kappa=bmb.Prior("LogNormal", mu=np.log(10), sigma=1.0)),
    "kappa": {
        "Intercept": bmb.Prior("Normal", mu=inverse_softplus(5.0), sigma=1.0),
        "treat": bmb.Prior("Normal", mu=0, sigma=1.0),
        # Gaussian group effects on kappa: non-centred to avoid divergences
        "1|animal": bmb.Prior("Normal", mu=0,
            sigma=bmb.Prior("HalfNormal", sigma=1.0), noncentered=True),
        "treat|animal": bmb.Prior("Normal", mu=0,
            sigma=bmb.Prior("HalfNormal", sigma=1.0), noncentered=True),
    },
}
model = bmb.Model(formula, df, family="vonmises", priors=priors,
    link={"mu": "identity", "kappa": LINKS["softplus"]},
    noncentered=False, center_predictors=False, dropna=True)
idata = model.fit(tune=2000, draws=2000, target_accept=0.9, random_seed=SEED)
```

`noncentered=False` on the model keeps the von Mises effects centred.
The `kappa` effects opt in per prior. Requires Bambi 0.22 or newer.

## Diagnostics and summaries

```python
from unwrap.diagnostics import check_convergence, circular_summary

check = check_convergence(idata, angles=["Intercept", "treat"])  # name the angular parameters
print(check)                             # worst R-hat and ESS, divergences, and what fails
assert check.passed
print(circular_summary(
    idata,
    var_names=["Intercept", "treat", "kappa_Intercept", "kappa_treat"],
    circ_var_names=["Intercept", "treat"],  # angular parameters
    circ_diag="circular",                    # origin-invariant R-hat/ESS
))
```

ArviZ 1.x removed `circ_var_names` from `az.summary`. Use
`circular_summary`.

## Per-observation mu and kappa, and the log-likelihood

Bambi 0.22 or newer is required: older versions wrap `kappa` with the
mean link in `predict(kind="response_params")` (bambinos/bambi#1084).
The unwrap wrappers call Bambi without modifying the fit:

```python
from unwrap.posterior import graph_log_likelihood, graph_response_params

params = graph_response_params(idata, model, ["mu", "kappa"])
mu_draws, kappa_draws = params["mu"], params["kappa"]  # (chain, draw, obs)

# log-likelihood for LOO (Bambi's compute_log_likelihood)
idata = graph_log_likelihood(idata, model)
```

Do not call `pm.compute_log_likelihood` or `pm.compute_deterministics` on
the stored posterior: Bambi stores intercepts uncentred while the graph
uses centred predictors. For predictions at new predictor values, use
`model.predict(idata, data=new_df, kind="response_params")`, or the raw
(uncentred) predictors with the stored coefficients.

Then check the model against the observed mean direction and mean
resultant length at each of its levels, with
`unwrap.predictive.predictive_check`:

- Within animals: `y_rep = simulate_headings(mu_draws, kappa_draws, seed=SEED)`
  and `predictive_check(y, y_rep, by=df[["treatment", "animal"]])`.
- Between animals: draw a new direction and concentration for every animal
  from the population in each draw, simulate `y_new` from them, and use
  `predictive_check(y, y_new, by=df[["treatment"]], group=df["animal"])`,
  which compares the animals' mean directions.

Plot the observed value beside the mean and 90% HDI of the simulated ones.

For steps along trajectories, also check how much dependence between successive
steps the model leaves: `unwrap.autocorrelation.residual_autocorrelation(y,
expected_vector(mu_draws, kappa_draws), Steps(df["animal"], position=df["step"]))`.
Values above the null mean that the intervals are too narrow.

## Contrasts and model comparison

- Wrapped difference per draw: `circular_modulo(mu_b - mu_a)`. Summarise
  with `unwrap.intervals.circ_hdi`.
- Mean resultant length from `kappa`: `unwrap.vonmises.resultant_length_from_concentration`.
- Predictions for a new animal: `groups = unwrap.population.SimulatedGroups(model, idata)`,
  with `density`, `resultant_length` and `alignment` at the rows of a table
  of conditions.
- How much of a treatment's effect passes through measured mediators:
  `unwrap.mediation.split_effect(groups.alignment, data, "treatment",
  {"Speed": "speed"})`. State its causal assumptions in the report.
- Compare models with `unwrap.loo.compare_elpd({name: idata}, group=df["animal"])`
  and report `delta_elpd` with `se_delta_group`. `by=df[["treatment"]]` or
  `by=df[["animal"]]` compares them within each treatment or animal.

## Many groups with their own mean directions

When a model with a von Mises offset per individual is slow, or the
between-individual concentration (`kappa_mu`) is large or needs a predictor,
use the Bambi family `unwrap.families.MarginalVonMises()`. It integrates the
individual mean directions out. Give it one row per individual and condition
with the response `c(n, C, S)` (number of headings, sums of cosines and
sines), and formulas for `kappa` and `kappa_mu`. Make that table with
`unwrap.circular.resultant_vectors(data, "heading", by=["animal", "treatment"])`,
with every predictor in `by`. Predictors must be constant within a row. `unwrap.families.draw_group_directions` draws the individual
directions afterwards.

## Mixtures

When some headings are directed and the rest are uniform, use the Bambi
family `unwrap.families.VonMisesUniform()`, with formulas for the mean
direction, `kappa` and the mixture weight `w` of the von Mises component.
`docs/math/mixtures.md` has a full example.
`unwrap.mixture.summarize_directed` gives the posterior component probability
of the von Mises component for each heading (the probability that the heading
came from it, also called the responsibility). Without `w` it uses equal prior
odds. Do not write this mixture out by hand.

For headings around two directions, use the Bambi family
`unwrap.families.VonMisesMixture()`, with formulas for `mu1`, `mu2`, `kappa1`,
`kappa2` and `w`. The components can swap between chains, so call
`unwrap.mixture.sort_vonmises_mixture(fit)` before `check_convergence` and before
summarizing either component.

For more directions, or components that share parameters, write the model in
PyMC with
`unwrap.distributions.VonMisesMixture` (mixture weights sum to one, mean
directions in radians, concentrations positive), and use `unwrap.link.pymc` for links
inside the graph. Follow
`notebooks/bat_homing/bat_homing.ipynb` (von Mises plus uniform) or
`notebooks/locust_decision/locust_decision.ipynb` (two directions),
including their label-switching guards and LOO comparison against the
unimodal model.
