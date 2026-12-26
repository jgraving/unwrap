# Python API guide

`unwrap` supplies the circular pieces of a von Mises GLM or multilevel GLM
and leaves the model itself to **Bambi** (formulas) or **PyMC** (explicit
models). Write and fit the model with those libraries, and import the
`unwrap` helpers you need from their defining modules. The
[formula section](#model-formulas-with-bambi) shows how the pieces fit together, and the
[R API guide](api-r.md) and [MATLAB guide](api-matlab.md) cover the other two
languages.

| Model component | What it does | Python interface |
| --- | --- | --- |
| Regression formulas | Relate mean direction and concentration to treatments or continuous predictors. Add animal or group differences | `bmb.Formula` and `bmb.Model` from Bambi |
| Links and wrapping | Map linear predictors to a mean direction (identity) and a positive concentration (softplus); wrap reported angles to -pi to pi | `unwrap.link.bambi.LINKS` for Bambi, `unwrap.link.pymc` for PyMC |
| Priors | Express plausible parameter values before fitting | Bambi or PyMC priors, with helpers in `unwrap.prior` and `unwrap.distributions` |
| Fitting and checking | Sample the posterior, check convergence with circular R-hat and ESS for angles, read predictions, compare models | `model.fit()` or `pm.sample()`, then `unwrap.diagnostics`, `unwrap.predictive`, `unwrap.loo` and ArviZ |
| Figures | Draw directions without jumps at ±180° | `unwrap.intervals.circular_band`, `unwrap.plots` |

All angles are in **radians** unless a function name or argument says
degrees. The top-level package only re-exports `unwrap.link`. Import
everything else from its module, for example
`from unwrap.circular import circular_mean`.

## Model formulas with Bambi

A Bambi formula for a circular GLM holds two regressions fitted together to
the same headings:

```python
import bambi as bmb

formula = bmb.Formula("heading ~ cue", "kappa ~ cue")
```

`heading` and `cue` are columns in your data, holding headings in radians and
a treatment indicator or category. `heading ~ cue` estimates the effect of the
cue on the mean direction, and `kappa ~ cue` its effect on the concentration
(directional consistency). The formula only specifies the relationships. Pass
it to `bmb.Model` with `family="vonmises"`, the links below (`identity` for
the mean direction, `softplus` for concentration) and suitable priors, as in
the [circular regression tutorial](notebooks/circular_regression.ipynb).

When each animal is measured several times, add animal-specific effects to
make a multilevel GLM:

```python
formula = bmb.Formula(
    "heading ~ cue + (1 + cue | animal)",
    "kappa ~ cue + (1 | animal)",
)
```

`(1 + cue | animal)` lets baseline direction and the cue response vary
among animals, and `(1 | animal)` lets baseline concentration vary. This
design assumes the cue varies within animals, so that each animal's
response can be estimated. Choose the grouping to match the experiment.
These group effects act on the predictor scale. The
[multilevel GLM chapter](math/multilevel-circular-glms.md#circular-offsets-between-animal-concentration)
explains how they differ from circular offsets, which you specify
explicitly in PyMC.

See Bambi's
[model building guide](https://bambinos.github.io/bambi/notebooks/how_bambi_works.html)
for formula syntax and distributional models, and the
[PyMC documentation](https://www.pymc.io/projects/docs/en/stable/) for
explicit model construction.

## Links: `unwrap.link`

Each link is available in three backends with the same names:

| Import | Use it for |
| --- | --- |
| `unwrap.link` (`unwrap.link.numpy`) | NumPy functions such as `identity`, `circular_modulo` and `softplus`, for post-processing draws |
| `unwrap.link.pymc` | PyTensor versions of the same functions, for explicit PyMC models |
| `unwrap.link.bambi.LINKS` | `bambi.Link` objects to pass to `bmb.Model(link=...)` |

The mean direction uses the identity link: the linear predictor is used as
the mean direction without any transformation. `softplus` keeps the
concentration positive, and so does Bambi's own `"log"` link
([which one to use](links.md#which-one-to-use)). The von Mises likelihood
depends on `mu` only through `cos(theta - mu)`, so it can stay unwrapped on the
real line. Wrap draws and predictions of `mu` to
`[-pi, pi)` with `circular_modulo` when you report them:

```python
import bambi as bmb
from unwrap.link.bambi import LINKS

formula = bmb.Formula("y ~ x", "kappa ~ x")
model = bmb.Model(
    formula, data, family="vonmises",
    link={"mu": "identity", "kappa": LINKS["softplus"]},
)
```

In PyMC, apply the inverse links to the linear predictors directly:

```python
from unwrap.link.pymc import softplus

mu = alpha + beta * x  # identity link: the likelihood is periodic in mu
kappa = pm.Deterministic("kappa", softplus(alpha_k + beta_k * x))
```

To set a prior on the concentration's linear predictor, map a target
`kappa` to the predictor scale with `inverse_softplus` (alias
`inv_softplus`), the mathematical inverse of softplus:

```python
from unwrap.link import inverse_softplus

kappa_intercept_prior = bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=1.0)
```

For a mixture weight, `inverse_logit` (alias `inv_logit`) maps the linear
predictor to a value between 0 and 1, and `logit` maps a weight to the
predictor scale for a prior:

```python
from unwrap.link import logit
from unwrap.link.pymc import inverse_logit

eta_w = pm.Normal("eta_w", mu=logit(0.8), sigma=1.0)  # prior median weight 0.8
w = pm.Deterministic("w", inverse_logit(eta_w))
```

`NUMPY_LINKS`, `PYMC_LINKS` and `BAMBI_LINKS` are also available from
`unwrap.link`. Importing that package currently loads all three backends.

### Names and aliases

**Links for fitting:**

| Registry name | Inverse-link operation | Use for | Aliases |
| --- | --- | --- | --- |
| `identity` | `eta` unchanged | Mean direction | None |
| `softplus` | `log(1 + exp(eta))` | Concentration | `logexpm1`, `log1pexp` |
| `logit` | `1 / (1 + exp(-eta))` | Mixture weight | None |

**Wrap functions for reporting:**

| Registry name | Operation | Aliases |
| --- | --- | --- |
| `circular_modulo` | Wrap to `[-pi, pi)` | `circ_mod`, `shifted_modulo`, `shift_mod`, `rotated_modulo`, `rot_mod` |
| `modulo` | Wrap to `[0, 2*pi)` | `mod` |

`atan2` (`atan2(sin(eta), cos(eta))`), `rectifier` (floor at float64 machine
epsilon, alias `relu`) and the extra aliases remain in the registry for
compatibility. As a link for the mean direction, any wrap gives exactly the
same fit as `identity`.

These are registry keys, so pass any of them to the Bambi `LINKS` mapping or
to `generate_circular_regression_data`. Not every alias is exported as a
standalone NumPy function. Bambi exports `Link` objects under every registry
name. `shifted_modulo` and `rotated_modulo` are exact aliases of
`circular_modulo`, without any adjustable shift or rotation argument.

In a Bambi `Link`, `link` maps a response parameter to the predictor scale
and `linkinv` maps the linear predictor to the response-parameter scale.
For softplus, `linkinv` is `softplus` and `link` is `inverse_softplus`. For
logit, `linkinv` is `inverse_logit` and `link` is `logit`.
The circular wrappers and the rectifier have no global inverse, so their
registry entries use the same function in both slots by convention.

### Boundaries and numerical limits

- `circular_modulo` maps both `-pi` and `pi` to `-pi`. `atan2` may give
  either sign at the boundary because of floating-point rounding.
- `rectifier` floors at float64 machine epsilon rather than zero.
- `softplus` and `inverse_softplus` use stable formulas, but very negative
  inputs to `softplus` can still underflow to zero, and `inverse_softplus`
  needs a positive input for a finite result.
- `logit` needs an input strictly between 0 and 1 for a finite result, and
  `inverse_logit` rounds to exactly 1 for inputs above about 37.

[Links and wrapping](links.md) gives the mathematics of each link and why
smooth, bounded gradients matter for sampling.

## Prior helpers: `unwrap.prior`

`CircularUniformPrior()` returns a Bambi prior that is a von Mises
distribution with `mu=0` and a concentration so close to zero (machine
epsilon, about $2.2\times10^{-16}$) that it is uniform on the circle for
practical purposes. Use it for a mean-direction
intercept when any direction is plausible. Bambi's automatic prior scaling
is switched off for it.

```python
from unwrap.prior import CircularUniformPrior

priors = {"Intercept": CircularUniformPrior(), "x": bmb.Prior("Normal", mu=0, sigma=1)}
```

For the concentration, use an ordinary Normal prior on the linear predictor.
The softplus link keeps `kappa` positive. `inverse_softplus` gives the
location for a target concentration: `bmb.Prior("Normal",
mu=inverse_softplus(3.0), sigma=1)`.

See [Choosing priors](priors.md) for how to pick values.

## Distributions: `unwrap.distributions`

`CircularUniform(name, *args, dims=None, **kwargs)` creates a PyMC
`VonMises` variable with `mu=0` and the same near-zero concentration, which
is uniform on the circle for practical purposes, inside a model context. Extra arguments go to `pm.VonMises`.

`log_i0(kappa)` is a stable `log(I0(kappa))` of a tensor, for a von Mises
log-likelihood written as a `pm.Potential`.

`VonMisesMixture(name, w, mu, kappa, **kwargs)` creates a PyMC mixture of
von Mises components. `w` holds the weights (each in `[0, 1]`, summing to
one), `mu` the component means in radians and `kappa` the positive
concentrations. `VonMisesMixture.dist(w, mu, kappa, **kwargs)` returns the
unnamed distribution, for example to evaluate with `pm.logp` or draw
from with `pm.draw`.

```python
import numpy as np
import pymc as pm
from unwrap.distributions import CircularUniform, VonMisesMixture

with pm.Model():
    mu1 = CircularUniform("mu1")
    w = pm.Dirichlet("w", a=[1.0, 1.0])
    kappa = pm.Gamma("kappa", 2.0, 0.5, shape=2)
    VonMisesMixture("y", w=w, mu=pm.math.stack([mu1, mu1 + np.pi]),
                    kappa=kappa, observed=headings)
```

`VonMisesUniformMixture(name, w, mu, kappa, **kwargs)` creates the von
Mises–uniform mixture, for headings of which only some are directed. `mu` and
`kappa` are the mean direction and concentration of the von Mises component,
and `w` is its mixture weight. It also has a `.dist`. For a regression on any of the three
parameters, the Bambi family below needs less code.

`MarginalVonMises(name, mu, kappa, kappa_mu, **kwargs)` is the
distribution of `(n, C, S)`, the number of a group's headings and the sums of
their cosines and sines, with the group's mean direction integrated out. It
is behind the Bambi family `MarginalVonMises`.

## Bambi families: `unwrap.families`

`VonMisesUniform(link=None)` is the von Mises–uniform mixture as a Bambi
family. The mean direction `mu` (the response formula), the concentration
`kappa` and the mixture weight `w` of the von Mises component each take
predictors and group-specific terms. The links are identity, softplus and logit, and `link`
replaces any of them. `kappa` and `w` are single parameters when they have
no formula, with `HalfNormal(10)` and `Beta(2, 2)` priors. An example is in
[Mixture extensions](math/mixtures.md#implementation).

`VonMisesMixture(link=None)` is a mixture of two von Mises components, for
headings around two directions. Its parameters are the mean directions `mu1` (the
response formula) and `mu2`, the concentrations `kappa1` and `kappa2`, and
the mixture weight `w` of component 1. Each takes a formula. The links are
identity, softplus and logit. Without a formula, `mu2` has a uniform prior,
`kappa1` and `kappa2` `HalfNormal(10)`, and `w` `Beta(2, 2)`. Sort the
components of the fit with `sort_vonmises_mixture`. An example is in
[Mixture extensions](math/mixtures.md#implementation).

`MarginalVonMises(link=None)` is for groups of headings, such as all headings
of one individual in one condition, with each group's mean direction
integrated out of the likelihood. Each row of the data is one group, and the
response is `c(n, C, S)`: the number of headings and the sums of their
cosines and sines. `mu` (the response formula) is the mean direction of the
population, `kappa` the concentration of the headings within a group, and
`kappa_mu` the concentration of the mean directions between groups. Each
takes a formula. The predictors can differ between groups, but not between
the headings of one group. The links are identity, softplus and softplus.
Without a formula, `kappa` and `kappa_mu` have `HalfNormal(10)` priors. The
[zebra example](notebooks/zebra_group_escape.ipynb) uses it.

[`unwrap.circular.resultant_vectors`](#means-and-resultant-vectors) makes
that table from a table with one row per angle. Every predictor of the model
has to be among the columns that define a group:

```python
from unwrap.circular import resultant_vectors
from unwrap.families import MarginalVonMises

groups = resultant_vectors(data, "heading", by=["animal", "treatment"])
model = bmb.Model(
    bmb.Formula("c(n, C, S) ~ treatment",
                "kappa ~ treatment + (1 | animal)",
                "kappa_mu ~ treatment"),
    groups, family=MarginalVonMises())
```

`draw_group_directions(mu, kappa, kappa_mu, C, S, seed=None)` draws the mean
direction of each group after sampling, from posterior draws with the groups
on the last axis.

## Mixtures: `unwrap.mixture`

These functions take posterior draws or numbers as arrays.

| Function | Returns |
| --- | --- |
| `vonmises_uniform_logpdf(y, mu, kappa, w)` | Log density of the von Mises–uniform mixture. |
| `vonmises_mixture_logpdf(y, mu, kappa, w)` | Log density of a mixture of von Mises components, which are the last axis of `mu`, `kappa` and `w`. |
| `sort_components(fit, by, dim="component", *, start=-np.pi)` | The fit with its components in the same order in every draw, sorted counterclockwise from `start` by the direction `by` (or by a plain value with `start=None`). |
| `sort_vonmises_mixture(fit, by="Intercept", *, start=-np.pi)` | The same for a Bambi fit with the `VonMisesMixture` family. The result is a fit of the same model, so `model.predict` works on it. |
| `mixture_log_density(directions, mu, kappa, w)` | Log density of the mixture at one direction, or its average density over several. |
| `mixture_alignment(direction, mu, w, kappa=None, *, axial=False)` | Expected cosine between a direction (or an axis) and the headings, or the component means without `kappa`. |
| `compare_directions(log_densities, *, prob=0.90)` | A table that compares the directions which several hypotheses predict: density with its HDI, and the probability that it is above uniform and that it is the highest. |
| `directed_probability(y, mu, kappa, w=0.5)` | Posterior component probability of the von Mises component (its responsibility): the probability that a heading came from it, given its angle. Pass the fitted mixture weight as `w`. The default, `w=0.5`, gives the components equal prior odds. |
| `directed_log_ratio(y, mu, kappa)` | Log density of the von Mises component minus that of the uniform component. |
| `summarize_directed(y, mu, kappa, w=0.5, prob=0.90)` | A table with the posterior mean and HDI of this probability for each heading, and the posterior probability that the von Mises component explains it better than the uniform component, and the draws. |

A mixture of several von Mises components has the same likelihood when two of
them swap, so chains can have the components in a different order (label
switching). Sort the components before checking convergence or summarizing one
of them:

```python
from unwrap.diagnostics import check_convergence
from unwrap.mixture import compare_directions, mixture_log_density, sort_components
from unwrap.posterior import stack_draws

fit = sort_components(idata, by="mu_population")
print(check_convergence(fit, ["mu_population"]))

mu, kappa, w = (stack_draws(fit.posterior[name]) for name in ("mu", "kappa", "w"))
compare_directions({
    "ahead": mixture_log_density(0, mu, kappa, w),
    "left or right": mixture_log_density([-np.pi / 2, np.pi / 2], mu, kappa, w),
})
```

## Segments of a trajectory: `unwrap.segmentation`

A trajectory often mixes stretches of directed travel with exploration. These
functions turn a score per step, such as the probability that its heading is
directed, into runs of supported steps. They apply a rule to scores that a model
already gave. They do not model when an individual changes its behavior, and they
do not look for change points. (The column `segment_id` of `rediscretize_latlon`
is something else: it numbers the stretches between gaps in a recording.)

| Function | Returns |
| --- | --- |
| `find_segments(support, *, group=None, gap_before=None, threshold=0.5, min_length=5, average=None)` | One row per run of at least `min_length` consecutive steps with a support of at least `threshold`: `group`, `start`, `end`, `length`, `at_start`, `mean_support` and the values in `average`. |
| `first_segment(supported, min_length=5)` | The step where the first segment starts in every posterior draw, and -1 in draws without one. `supported` has the shape (steps, draws). |
| `summarize_first_segment(starts, prob=0.90)` | The share of draws with a segment, and the median and HDI of its start. |
| `smooth_scores(scores, valid=None, gap_before=None, window=10)` | The scores averaged over the last `window` steps, with more weight on the latest ones. |

The steps must be in the order they were recorded. A gap in the recording, a
missing score or the end of a trajectory ends a segment. This finds the stretches
where the headings are more likely directed than uniform, and how much of each
stretch points within 45° of the reference direction. `y`, `mu` and `kappa` are
the headings and the posterior draws of a
[mixture](#mixtures-unwrapmixture):

```python
import numpy as np

from unwrap.segmentation import find_segments, first_segment, smooth_scores, summarize_first_segment
from unwrap.mixture import summarize_directed

table, draws = summarize_directed(y, mu, kappa)   # draws: (draws, steps)
find_segments(table["favoured"], group=trajectory, min_length=5,
           average={"toward": np.abs(y) < np.pi / 4})

# when the first segment of one trajectory starts, with its uncertainty
scores = smooth_scores(draws[:, trajectory == "a"].T)
summarize_first_segment(first_segment(scores > 0.5, min_length=15))
```

## Direction to a target: `unwrap.targets`

A heading becomes informative when it is measured from the direction to
something: a nest, a roost, a shoreline. A point has one direction. An area with
an edge, such as a lake or a coast, has several, so its definition is a choice:

| Method | "Toward the area" means |
| --- | --- |
| `"harmonic"` | Downhill in a potential between the area and the edge of a grid around the data. Smooth, and drawn by the whole edge of the area. |
| `"smoothed_distance"` | Downhill in the smoothed distance to the area. Close to the nearest point, without its jumps. |
| `"average"` | The circular mean of the directions to all of the area. |
| `"nearest"` | Straight at the nearest point. |

| Function | Returns |
| --- | --- |
| `direction_to_point(x, y, target)` | Per position: the unit vector `dx`, `dy`, the angle as `direction` and `bearing`, and the `distance`. |
| `direction_field(area, x, y, *, method="harmonic", resolution=None, margin=None, smoothing=None, round_to=None)` | The definition of the direction to a shapely polygon, for positions around it. |
| `direction_to_area(x, y, target, *, distance=True)` | The same columns, measured to the area in such a field, and `distance_along`, the distance along that direction. |

`direction_field` returns a `DirectionField`, which holds the method, the area
and, for the methods that need one, the grid (`x`, `y`, `values`, `dx`, `dy`).

Positions are planar, so project latitude and longitude first. `direction` is
counterclockwise from the x axis and `bearing` is clockwise from north, both in
radians. Areas need shapely, which `pip install "unwrap-circular[trajectory]"`
adds:

```python
from shapely.geometry import Polygon

from unwrap.circular import wrap_pi
from unwrap.targets import direction_field, direction_to_area, direction_to_point

nest = direction_to_point(x, y, (120.0, 80.0))
y_nest = wrap_pi(heading - nest["direction"])        # 0 is toward the nest

lake = Polygon([(0, 0), (900, 0), (900, 400), (0, 400)])
field = direction_field(lake, x, y, method="harmonic", resolution=20)
shore = direction_to_area(x, y, field)
y_lake = wrap_pi(heading - shore["direction"])
```

Fit the model with more than one definition when the conclusion could depend on
it, as the [bat example](notebooks/bat_homing.ipynb) does.

## Angles: `unwrap.circular`

### Wrapping

| Function | Result |
| --- | --- |
| `wrap_pi(x)` | Wrap to `[-pi, pi)` |
| `wrap_0_2pi(x)` | Wrap to `[0, 2*pi)` |
| `circ_dist(a, b, axis=None)` | Absolute angular distance between `a` and `b`, in `[0, pi]` |

### Means and resultant vectors

| Function | Result |
| --- | --- |
| `circular_mean(theta, axis=None)` | Circular mean in `[-pi, pi)` |
| `resultant_length(theta, axis=-1)` | Mean resultant length in `[0, 1]` |
| `resultant_vectors(data, angle, by)` | A table with one row per group of angles: the columns in `by`, the number of angles `n`, and the sums `C` and `S` of their cosines and sines. `data` is a table with one row per angle in radians, and `angle` names its column |

Use `wrap_0_2pi` on a mean that goes on an axis from 0 to `2*pi`.

## Von Mises densities and concentration: `unwrap.vonmises`

| Function | Result |
| --- | --- |
| `resultant_length_from_concentration(kappa)` | Mean resultant length of a von Mises distribution, `I1(kappa) / I0(kappa)`, for a number or an array |
| `concentration_from_resultant_length(R, tolerance=1e-10, max_iterations=1000)` | The concentration that gives mean resultant length `R`, solved numerically |
| `vonmises_pdf(theta, mu, kappa)` | Von Mises density, for any concentration |
| `vonmises_logpdf(theta, mu, kappa)` | Von Mises log density, stable for any `kappa >= 0` |
| `vonmises_kde(data, points, kappa)` | Kernel density estimate (per radian) at `points`, with von Mises kernels of concentration `kappa` |
| `sector_probability(mu, kappa, half_width, center=0.0, *, uniform_weight=0.0)` | Probability that a heading falls within `half_width` of `center`, with an optional uniform component. Handles sectors across ±π and broadcasts over posterior draws. See [Probability of heading toward a goal](heading-toward-a-goal.md) |

The two conversions are exact inverses, not approximations. The first uses
exponentially scaled Bessel functions, so large values stay finite, and
infinity gives one. Negative inputs and NaN raise `ValueError`. The second
solves for `kappa` by bisection for `0 <= R < 1`, with `tolerance` relative to
`kappa`, and raises `RuntimeError` if it does not converge. Near `R = 1`,
floating-point precision limits how accurately `kappa` can be recovered.

`log_i0(kappa)` is a stable, vectorised `log(I0(kappa))` for
`kappa >= 0`.

## Intervals and bands: `unwrap.intervals`

| Function | Result |
| --- | --- |
| `circ_hdi(samples, prob=0.95)` | Shortest circular interval `(lo, hi)`, in `[-pi, pi)`. `lo > hi` when the interval crosses ±pi |
| `circ_hdi_centered(samples, prob=0.95)` | `(mean, lo, hi)`: the circular mean and the shortest interval of the wrapped deviations around it, all in `[-pi, pi)` |
| `linear_hdi(samples, prob=0.95, *, axis=None, skipna=False)` | Shortest interval `(lo, hi)` of linear samples, from `az.hdi` (the R `linear_hdi()` follows the same rule). With `axis`, two arrays: one interval at every other index |
| `linear_hdi_mean(x, hdi_prob=0.95)` | `(mean, lo, hi)` for linear samples |
| `circ_xerr_from_interval(m, lo, hi)` | Lower and upper half-widths, in degrees, for `ax.errorbar` around mean `m` |

Interval endpoints from `circ_hdi` and `circ_hdi_centered` are wrapped,
so when an interval crosses ±pi, `lo` is greater than `hi`. Use
`circular_band` for intervals you want to draw as continuous curves.

The docs and examples report **90% HDIs**. The defaults above are 0.95, so
pass the probability explicitly:

```python
from unwrap.intervals import circ_hdi_centered

mean, lo, hi = circ_hdi_centered(mu_draws, prob=0.9)
```

### Directions on a linear axis

Plotting a direction against a continuous predictor on ordinary axes
needs care at the ±180° seam: wrapping the values makes the line and its
interval jump from the top of the plot to the bottom.

`circular_band(draws, prob=0.9)` takes posterior draws of an angle with
shape `(n_draws, n_points)` along an ordered grid and returns
`(center, lo, hi)` in radians, each of length `n_points`. `center` is the
circular mean at each point, unwrapped along the grid so it is a
continuous curve that may leave `[-pi, pi)`. `lo` and `hi` are the
shortest `prob` interval of the wrapped deviations around it. The grid
must be fine enough that the centre moves less than pi between
neighbouring points. Draw the result with
[`plot_wrapped_band`](#figures-unwrapplots).

## Convergence checks and summaries: `unwrap.diagnostics`

`check_convergence(idata, angles=(), *, var_names=None, exclude=None,
max_rhat=1.01, min_ess=400, min_ess_tail=None, max_divergences=0)` runs the
check that every fit should pass: R-hat, bulk and tail ESS of every parameter,
and the number of divergent transitions. Name the parameters that are angles
in `angles`, and they are measured on the circle. Values per observation are
left out.

```python
from unwrap.diagnostics import check_convergence

check = check_convergence(idata, angles=["Intercept", "treatment", "1|animal"])
print(check)            # the worst values, and every parameter that fails
assert check.passed
```

The result is a `ConvergenceCheck`.
`check.table` has the values of every parameter, `check.failed` the rows
outside the limits, `check.by_variable()` the worst values of each variable,
and `check.as_dict()` plain numbers for a log or a JSON file.

`circular_summary(idata, var_names=None, circ_var_names=(), *,
hdi_prob=0.94, skipna=False, group="posterior", circ_diag="circular")`
returns an `az.summary` table (columns `mean, sd, hdi_<lo>%, hdi_<hi>%,
mcse_mean, mcse_sd, ess_bulk, ess_tail, r_hat`) in which the rows of the
variables in `circ_var_names` use circular versions: circular mean,
circular SD, circular HDI, circular Monte Carlo error, and circular R-hat
and ESS. ArviZ 1.x no longer accepts `circ_var_names`, so use this
function in its place.

Name every angle in `circ_var_names`: mean-direction intercepts,
categorical contrasts, group-level direction offsets and mixture component
means. Continuous slopes and concentration coefficients are not angles and
keep the ordinary columns. [Convergence checks for
angles](math/diagnostics.md) explains why.

`circ_diag` sets how R-hat and ESS are computed for those rows:

- `"circular"` (default) uses `circular_rhat`, `circular_ess` and
  `circular_mcse`, below. They work on the draws centred on the circular
  mean of all chains pooled, so chains that agree on a direction while
  their values differ by a multiple of 2π, or sit on either side of ±π,
  are not reported as unconverged, and chains that settle on different
  directions still are. Look at trace plots too
  ([details](math/diagnostics.md)). The R package (`diagnose_fit`,
  `circular_rhat`, `Rhat_unwrap`) use the same convention.
- `"linear"` computes R-hat and ESS on the raw angles and the batched
  circular MCSE, as ArviZ 0.23 did. Linear
  R-hat can exceed 1.5 for an angle whose chains agree. Use it only to
  compare with ArviZ 0.23.

```python
from unwrap.diagnostics import circular_summary

summary = circular_summary(
    idata, var_names=["Intercept", "x", "kappa_Intercept", "kappa_x"],
    circ_var_names=["Intercept"], hdi_prob=0.9)
summary[(summary["r_hat"] > 1.01) | (summary["ess_bulk"] < 400)]
```

| Function | Returns |
| --- | --- |
| `circular_rhat(x)` | Rank-normalised R-hat of the deviations from the circular mean of all chains pooled, `wrap_pi(x - circular_mean(x))`, for draws shaped `[chain, draw]` |
| `circular_ess(x, method="bulk")` | Bulk (or `"tail"`, `"mean"`) ESS of the same deviations |
| `circular_mcse(x)` | Monte Carlo standard error of the circular mean: circular SD of the same deviations over the square root of `circular_ess(x, "mean")`, as `arviz_stats.mcse(..., circular=True)` |

## Posterior draws: `unwrap.posterior`

| Function | Result |
| --- | --- |
| `stack_draws(da, idx=None)` | Posterior variable with the draws of all chains along the first axis. `idx` selects draws |
| `stack_posterior_1d(post, name)` | Variable `name` of `idata.posterior` flattened over chains and draws. Raises `KeyError` if it is missing |

### Response parameters and log-likelihood of a Bambi fit

Use Bambi 0.22 or newer. Earlier versions apply the mean-direction link to
every response parameter of the `vonmises` family in
`model.predict(kind="response_params")`, so the `kappa` they return is a
wrapped angle
([bambinos/bambi#1084](https://github.com/bambinos/bambi/issues/1084)).

- `graph_response_params(idata, model, var_names, *, chunk=None, progressbar=False)`
  takes the fitted `bmb.Model` and returns the named response parameters
  (for example `["mu", "kappa"]`) as `{name: DataArray}` with dimensions
  `(chain, draw, <observation dims>)`, through each parameter's actual
  link. It does not modify `idata`, and raises if any value is not
  finite.
- `graph_log_likelihood(idata, model, *, progressbar=False)` returns a
  copy of the fit with the pointwise `log_likelihood` group added, for
  `az.loo`. The posterior is left as stored.
- `graph_free_rvs(idata, model)` prepares a fit for evaluating its PyMC
  graph directly with `pm.compute_deterministics` or
  `pm.compute_log_likelihood`. Bambi stores intercepts on the uncentred
  scale while the graph uses centred predictors (the default
  `center_predictors=True`), and it drops the `*_offset` factors of
  non-centred group effects. This converts the intercepts and rebuilds
  the offsets. Its posterior is for graph evaluation only, so never
  summarise it or keep it as your fit.
- `crosscheck_vonmises_loglike(idata, mu, kappa, theta, *, response,
  rtol=1e-10, atol=1e-10)` checks that the von Mises log density of the
  observations `theta` under `mu` and `kappa` matches the log-likelihood
  stored in `idata.log_likelihood[response]`, and returns it.

```python
from unwrap.posterior import (
    crosscheck_vonmises_loglike, graph_log_likelihood, graph_response_params,
)

idata = graph_log_likelihood(idata, model)                       # model: the bmb.Model
params = graph_response_params(idata, model, ["mu", "kappa"])
crosscheck_vonmises_loglike(idata, params["mu"], params["kappa"],
                            data["y"].to_numpy(), response="y")
```

To predict at new predictor values from a stored posterior, use
`model.predict(idata, data=new_data, kind="response_params")`, or the raw
predictors with the stored coefficients. Do not subtract the predictor
means: the stored intercepts already account for them.

## Posterior predictive checks: `unwrap.predictive`

`predictive_check(y, y_rep, by=None, *, group=None,
statistic="resultant_length", ...)` compares the observed headings `y` with
headings `y_rep` simulated from the fitted model, one row of the table per
cell of `by` (such as a condition). Simulate with `model.predict(idata, kind="response")` in Bambi,
or with `simulate_headings(mu, kappa, w=1.0, *, seed=0)` from posterior draws
of the parameters, with the observations in the last dimension.

```python
from unwrap.posterior import graph_response_params
from unwrap.predictive import predictive_check, simulate_headings

params = graph_response_params(idata, model, ["mu", "kappa"])
y_rep = simulate_headings(params["mu"], params["kappa"])
check = predictive_check(data["heading"], y_rep, by=data[["treatment"]],
                         group=data["animal"])
```

| Column | Meaning |
| --- | --- |
| `observed` | The statistic of the observed headings |
| `boot_mean`, `boot_low`, `boot_high` | Its uncertainty, from resampling groups (the sampling unit, such as an individual) and then their headings, or without `group`, the headings of each cell |
| `ppc_mean`, `ppc_low`, `ppc_high` | The same statistic across the simulated data sets |
| `inside` | Whether the observed value lies in the simulated interval |

`statistic` is `"resultant_length"`, `"mean_direction"` (summarized on the
circle), `"alignment"` (the mean cosine) or your own function of
`(headings, axis)`. The named ones are in the dict `STATISTICS`. For a continuous predictor, use `by=quantile_bins(x, n_bins)`.
With 90% intervals, about one cell in ten falls outside even when the model
is right.

## Simulated groups: `unwrap.population`

`SimulatedGroups(model, idata, n=50, *, n_draws=1000, seed=0)` predicts
the headings of groups that were not in the data. A group is the sampling
unit, such as an individual. For each posterior draw the class simulates `n`
groups from the fitted distributions of the group-specific offsets, so the
result includes how much groups differ. It works with a fitted
`bmb.Model` that has the parameters `mu` and `kappa`, or `mu`, `kappa` and `w`
for the von Mises–uniform mixture.

| Method | Result |
| --- | --- |
| `density(data, theta)` | Predictive density of a heading at `theta`, `(draws, rows, len(theta))` |
| `resultant_length(data)` | Mean resultant length of all headings, within and between groups, `(draws, rows)` |
| `alignment(data, direction=0.0)` | Expected cosine between the headings and `direction`, `(draws, rows)` |
| `resultant(data)` | Mean resultant vector, as complex numbers `(draws, rows)` |
| `parameters(data)` | Each group's `mu`, `kappa` (and `w`), `(draws, groups, rows)` |

```python
import numpy as np
import pandas as pd
from unwrap.intervals import linear_hdi
from unwrap.population import SimulatedGroups

groups = SimulatedGroups(model, idata)
conditions = pd.DataFrame({"treatment": ["control", "treated"]})
length = groups.resultant_length(conditions)
low, high = linear_hdi(length[:, 1] - length[:, 0], 0.9)
```

`data` needs the model's predictors only. The same groups appear in every
row and every call, so differences between conditions compare like with like.

## Direct and mediated effects: `unwrap.mediation`

A treatment can change headings directly, and through other variables that it
also changes (its mediators). `split_effect(response, data, treatment,
mediators, ...)` splits the total effect into the direct part and one part per
mediator, for each posterior draw. The [zebra
example](examples.md) uses it to ask how much of the response to
an approach comes from faster movement and tighter groups.

`response` is any function that takes a table of predictor values and returns
posterior draws, such as a method of `SimulatedGroups`, so the model, its links
and its group effects are up to you:

```python
from unwrap.mediation import split_effect
from unwrap.population import SimulatedGroups

groups = SimulatedGroups(model, idata, n=20, n_draws=400)
split = split_effect(
    groups.alignment, data, "treatment",
    {"Speed": ["speed", "speed_squared"], "Neighbor distance": "distance"},
    levels=("control", "treated"),
)
split.table()       # mean, HDI and share of the total for each part
```

The result is an `EffectSplit`. A list of columns moves together as one mediator. `split.direct`,
`split.indirect`, `split.total` and `split.contributions` hold the draws. The
parts are causal Shapley values
([Heskes et al. 2020](https://arxiv.org/abs/2011.01625)): they add up to the
total in every draw, and a mediator without its own effect on the response
gets zero. `within="conditional"` lets correlated mediators share credit
instead. Reading the parts as causes assumes that nothing unmeasured drives
the treatment, the mediators and the headings together, and the order of the
mediators is treated as unknown.

`split_effect` is made of two parts that also work on their own.
`CounterfactualPairs(data, treatment, mediators, *, levels=(0, 1), n_pairs=800,
within="interventional", n_match=10, seed=0)` draws the pairs of control and
treated rows, and its `table()` sets some of the factors to their treated values.
`shapley_split(responses, mediators)` turns the response with every subset of
factors into the parts. The treatment's own part has the name in `DIRECT`
(`"Direct"`).

## Bootstrap: `unwrap.bootstrap`

| Function | Result |
| --- | --- |
| `bootstrap_statistic(values, statistic, n_boot=1000, seed=0)` | Bootstrap replicates of any `statistic` of one sample |
| `bootstrap_mean_vector(y, n_boot=1000, seed=0)` | `(direction, resultant_length)`: replicates of the circular mean and mean resultant length of one sample of headings |
| `bootstrap_mean(values, group=None, *, n_boot=1000, seed=0)` | Replicates of the mean of the rows of `values`. With `group`, groups are resampled first and every drawn group has the same weight |
| `bootstrap_histogram(y, bins=16, group=None, *, n_boot=1000, seed=0)` | `(centers, replicates)`: the histogram of the headings as a density per radian, over all headings or as the mean of the groups' histograms |
| `bootstrap_kde(y, points, kappa, group=None, *, n_boot=1000, seed=0)` | Replicates of a von Mises kernel density at `points`, over all headings or as the mean of the groups' densities |
| `hierarchical_bootstrap(y, group, condition=None, *, n_boot=1000, seed=0)` | Resamples groups, then the headings within them. Replicates of the mean direction of the groups and of how closely they agree, for each condition: `{condition: (direction, resultant_length)}` |
| `resample_groups(groups, rng)` | One replicate of the two-level resampling, for your own statistic: one array per drawn group |
| `sorted_groups(group)` | Group labels as strings, sorted as numbers where possible |

`group` is the sampling unit, such as an individual, in every function of the
package.

A kernel density of the headings with a 90% band, to compare with a fitted
model:

```python
import numpy as np

from unwrap.bootstrap import bootstrap_kde
from unwrap.intervals import linear_hdi

points = np.linspace(-np.pi, np.pi, 360)
densities = bootstrap_kde(df["heading"], points, kappa=15, group=df["individual"])
line = np.median(densities, axis=0)
lo, hi = linear_hdi(densities, 0.9, axis=0)
```

## Model comparison: `unwrap.loo`

### Comparing models

`compare_elpd(scores, by=None, *, group=None, reference="best",
threshold=None)` ranks models by their expected log predictive density (ELPD),
with differences paired over the same observations. It takes fits, the results
of `loo_group_marginal`, ArviZ LOO objects or pointwise scores, as
`{name: result}`:

```python
from unwrap.loo import compare_elpd

fits = {"treatment": idata_treatment, "no treatment": idata_baseline}
compare_elpd(fits, group=data["animal"])        # overall
compare_elpd(fits, by=data[["treatment"]])      # within each treatment
compare_elpd(fits, by=data[["animal"]])         # within each animal
```

`delta_elpd` is each model minus the reference, with its standard error
`se_delta`. Several headings from one animal are not independent, so with
repeated measures pass `group` and read `se_delta_group`, the standard error
over animals. `n_better` counts the animals (or scores) that a model predicts
better. `reference` is `"best"`, the name of a model, or `"previous"` for
a ladder in which each model extends the one before it. `n_k_over_threshold`
counts the scores that PSIS could not estimate reliably: a Pareto k̂ above
`threshold`, by default the one of the `loo_group_marginal` result and otherwise 0.7.

### PSIS-LOO bookkeeping

| Function | Result |
| --- | --- |
| `loo_pointwise(idata, *, var_name=None)` | `(elpd_i, pareto_k, loo)`: pointwise ELPD and Pareto-k as flat arrays, and the full ArviZ LOO object |
| `elpd_diff_from_pointwise(model_elpd_i, base_elpd_i)` | `(diff, se)`: summed ELPD difference (positive favours the first model) and its standard error |
| `se_of_sum(values)` | `sqrt(n * var(values))` over the finite values, `nan` with fewer than two |
| `pareto_k_report(pareto_k, threshold=0.7)` | Dict with `n`, `n_gt` (count above `threshold`), `max_k`, `mean_excess` and `max_excess` |
| `elpd_by_group(elpd_i, group)` | Pointwise ELPD summed within each individual or other group, a Series by label |

### Leave-one-individual-out

Pointwise PSIS-LOO leaves out one observation, and the rest of that
individual's data stays in the fit. To ask how well a model predicts a
**new individual** (or track, or recording), leave out the whole group and
replace its own offsets by their population distribution.
`loo_group_marginal` does this from one full-data fit. For each posterior
draw it integrates the group's direction and concentration offsets out of
the group's joint log-likelihood, and Pareto smoothed importance sampling
then reweights the posterior towards the fit without that group. The
mathematics is in
[Multilevel circular GLMs](math/multilevel-circular-glms.md#leave-one-individual-out).

| Function | Result |
| --- | --- |
| `loo_group_marginal(idata, group, *, mu, eta=None, kappa=None, y=None, var_name=None, direction_kappa=None, direction_sigma=None, concentration_sigma=None, concentration_slopes=None, kappa_link="softplus", weight_eta=None, effects=None, effect_cholesky=None, threshold=0.7, **options)` | A `GroupLOO` result: `elpd`, `se`, per-group `elpd_i` and `pareto_k`, `groups` (sorted labels), `needs_refit` (groups with `pareto_k > threshold`), `log_lik` (`(chain, draw, group)`) and the ArviZ `loo` object. `options` are the other arguments of `group_marginal_log_likelihood` |
| `psis_group_loo(log_lik, groups, *, threshold=0.7, info=None)` | The same `GroupLOO` result from a `(chain, draw, group)` array of log-likelihoods that already have the group's effects integrated out, for models scored with their own code |
| `group_marginal_log_likelihood(y, group, mu, eta, *, direction_kappa=None, direction_sigma=None, concentration_sigma=None, concentration_slopes=None, kappa_link="softplus", n_nodes=40, chunk=256, method="adaptive", backend="numpy", float32=False)` | `(ll, labels)`: the `(S, G)` log-likelihood of each group with its offsets integrated out, for a refit or a custom PSIS |

`mu` and `eta` (or `kappa`) are each observation's mean direction and
concentration **without** the group's own offsets, with dimensions
`(chain, draw, observation)`, or `(chain, draw)` for one without predictors. Population-level terms, and group terms of
other grouping factors that stay in the model, remain. The offsets'
population scales are posterior variable names or `(chain, draw)` arrays:

- `direction_kappa`: von Mises direction offset, `b ~ VonMises(0, direction_kappa)`. It is integrated in closed form.
- `direction_sigma`: Normal direction offset, `b ~ Normal(0, direction_sigma)`. It is integrated over the circle on equally spaced angles, as many as the group's headings need.
- `concentration_sigma`: Normal offset on the concentration predictor, `a ~ Normal(0, concentration_sigma)`. It is integrated by adaptive quadrature around each draw's and group's mode (`method="adaptive"`, the default). `method="gauss_hermite"` keeps the earlier rule, `n_nodes` Gauss–Hermite nodes spread over the prior, which needs many nodes for groups with many observations.
- `concentration_slopes`: a list of `(sigma, x)`, Normal group slopes on concentration covariates `x`, integrated jointly with `concentration_sigma` by adaptive Gauss–Hermite quadrature with `n_nodes` per dimension (5 to 7 suffice).

`backend="jax"` runs the adaptive rule in JAX, on a GPU when JAX has one.
Install JAX with `pip install "unwrap-circular[jax]"`, or install JAX's CUDA build for
a GPU (for example `pip install "jax[cuda12]"`). It is the same algorithm as
the NumPy code and agrees with it to rounding. `float32=True` computes in
single precision, which is several times faster on consumer GPUs at an
ELPD error of about 1e-3. The draws run on the device in batches of one
size, started from the device's free memory and the problem size. A batch
that runs out of memory is retried at half the size, and the size that fits
is kept for the rest of the session. Each batch size compiles once (10 to
45 s on a GPU), so the first call is the slow one. Without JAX, or with a callable
`kappa_link`, the computation warns and runs in NumPy.

```python
from unwrap.loo import loo_group_marginal

pred = model.predict(idata, kind="response_params", include_group_specific=False,
                     inplace=False)                  # mu, kappa without (1|animal_id)
res = loo_group_marginal(idata, data["animal_id"],
                         mu=pred.posterior["mu"], kappa=pred.posterior["kappa"],
                         concentration_sigma="kappa_1|animal_id_sigma")
res.pareto_k, res.needs_refit                        # groups with k > 0.7
```

The default of 40 nodes is accurate to about 1e-4 in each group's
log-likelihood for concentration offsets with SD up to about 1. Wider
offsets need more (60 to 100). This concerns `method="gauss_hermite"` and
concentration slopes. A direction offset does not depend on `n_nodes`.

#### General group effects

The arguments above cover one von Mises likelihood with a direction offset
and concentration intercept and slopes. For anything else, pass `effects`,
a list of `GroupEffect`s (from `unwrap.loo`), and for mixtures the
logits of the mixture weights as `weight_eta`. `group_marginal_log_likelihood`
then integrates every listed effect jointly, with the module
`unwrap.integrals`, and `loo_group_marginal` takes the same arguments.

```python
from unwrap.loo import GroupEffect, loo_group_marginal

# von Mises-uniform mixture with offsets on the mean direction,
# the concentration and the mixture weight
res = loo_group_marginal(
    idata, bat_id, mu=mu, eta=eta, weight_eta=logit,       # without the bat's own effects
    effects=[GroupEffect("mu", kappa="mu_bat_kappa"),         # b ~ VonMises(0, kappa)
             GroupEffect("kappa", sigma="kappa_bat_sigma"),   # a ~ Normal(0, sigma)
             GroupEffect("weight", sigma="w_bat_sigma")])     # c ~ Normal(0, sigma)
res.info                                                    # rule used and its diagnostics
```

| Element | Supported |
| --- | --- |
| Likelihood | von Mises; von Mises–uniform mixture (`weight_eta` with one component); mixtures of K von Mises components (`mu`, `eta`, `weight_eta` of shape `(chain, draw, observation, K)`), with a uniform component if `uniform=True` |
| Target (`GroupEffect.target`) | `"mu"` (mean direction), `"kappa"` (concentration predictor, before the inverse link), `"weight"` (the logit of a component's mixture weight), of any `component` |
| Form | intercept (`x=None`) or slope on a covariate `x` (one value per observation) |
| Population | Normal (`sigma`) for any effect; von Mises (`kappa`) for a direction intercept |
| Correlation | Normal effects of one factor may be correlated: `effect_cholesky`, the `(chain, draw, En, En)` Cholesky factor of their covariance in the order listed (an `lkj` prior) |
| Grouping factors | one at a time: integrate one factor's effects and pass the fitted effects of other, crossed factors inside `mu`, `eta` and `weight_eta` |

The rule is chosen from the number of effects (`info["rule"]`):

- a von Mises direction intercept with concentration intercept and slopes and nothing else: the closed-form direction integral of the original path, unchanged;
- up to 3 effects: a nested rule around each draw's and group's mode, a sinh-mapped trapezoid rule over the concentration and weight effects (`n_t` nodes per axis, out to `reach` population SDs), which covers the long tails where a weight goes to 0 or 1, and at each of those nodes a rule over the direction effects: points around the whole circle, closest together near the group's own direction, for an intercept, and adaptive Gauss–Hermite quadrature (`n_b` nodes) for a slope. On the bat homing model (three effects, up to 614 observations per bat) it agrees with a brute-force grid to about 1e-3 per draw;
- more than 3 effects: defensive importance sampling with randomized quasi-Monte Carlo points (`n_qmc`, default 4096) around the mode, on two independent point sets. It warns, and `info["qmc_max_diff"]` is the largest per-draw difference between the two sets. Raise `n_qmc` if it exceeds `qmc_tol` (default 0.01).

These run in JAX (on a GPU if JAX has one) when JAX is installed, and in
NumPy otherwise (much slower). `float32=True` integrates in single precision
after refining the mode in double precision, and redoes in double precision
any (draw, group) pair that comes out non-finite. Each call compiles its
functions once (seconds to a minute). The R package does not have these
general effects.

Report the Pareto k of every group. A group with `pareto_k > 0.7` has an
unreliable PSIS score: treat that individual's estimate with caution, and
if it matters to a conclusion, refit the model without that individual and
score it on the held-out data. The [locust marching notebook](../notebooks/locust_marching.ipynb) uses this to compare five models.

## Cells of a table: `unwrap.cells`

`label_cells(by, n)` reads the `by=` argument of `predictive_check` and
`compare_elpd`. `by` is one label per observation, or
several in a DataFrame or a dict. It returns `(labels, rows)` for every
combination, where `rows` are the positions of its observations.

## Synthetic data: `unwrap.simulate`

`generate_circular_regression_data(num_samples, x_range, mean_intercept,
mean_slope, conc_intercept, conc_slope, mean_link, conc_link, seed=42)`
simulates one predictor `x`, drawn uniformly from `x_range`, and a von
Mises response. `mean_link` and `conc_link` are registry names such as
`"identity"` and `"softplus"`. The returned DataFrame has columns
`x`, `y`, `mean` and `concentration`. The last two are the generating
values, for comparison with a fit.

```python
from unwrap.simulate import generate_circular_regression_data

data = generate_circular_regression_data(
    200, (-1, 1), mean_intercept=0.5, mean_slope=1.0,
    conc_intercept=1.0, conc_slope=0.5,
    mean_link="identity", conc_link="softplus",
)
```

## Study data: `unwrap.datasets`

The study datasets live in the separate
[`jgraving/unwrap-data`](https://github.com/jgraving/unwrap-data)
repository. The first loader call clones it (shallow) into
`~/.cache/unwrap-data/unwrap-data`, or into `$UNWRAP_DATA_ROOT/unwrap-data`
if that variable is set. Later calls read the local files. Every loader takes
`data_root=` to read from another location instead.

- `ensure_clone(repo="jgraving/unwrap-data", data_root=None, *,
  shallow=True, force=False, update=False)` makes or reuses the local
  clone and returns an `UnwrapDataRepo` (with `root`,
  `directional_dir` and `density_order_dir`). Pass `update=True` to pull
  newly published data, or `force=True` to delete and re-clone.

| Loader | Data |
| --- | --- |
| `load_beetle_light_pollution(data_root=None, *, sep="\t")` | Dung-beetle security-light trials: `Experiment`, `Beetle`, `Trial`, `Heading` (degrees) |
| `load_zebra_group_escape(data_root=None, *, columns_only=None)` | Zebra group-escape bearings in 10 s blocks: `Track`, `Observation`, `Condition`, `HeadingRadians`, `PostStimulus`. Copies downloaded before December 2026 have wrong conditions and give a warning: update them with `ensure_clone(update=True)` |
| `load_zebra_group_escape_raw(data_root=None, *, sort=True, tracks=None)` | Raw per-frame zebra bearings (about 3.9 million frames), with `pre_scare` true before each flight's own approach frame. Only needed to reproduce the block preprocessing |
| `load_zebra_group_escape_postures(data_root=None, *, observation="observation088", tracks=None)` | Zebra keypoint positions per frame, in UTM 37N metres |
| `load_zebra_group_escape_mosaic(data_root=None, *, xlim=None, ylim=None, max_side_px=4000)` | Aerial orthomosaic drawn under the trajectories of the zebra escape map, as `(img, extent)` for `ax.imshow` |
| `load_bat_homing_tracks(data_root=None, *, columns_only=None)` | Bat homing tracks, one row per tracking fix |
| `load_bat_homing_info(data_root=None, *, columns_only=None)` | Per-bat metadata. Join to the tracks on `tag` |
| `load_bat_homing_lake_outline(data_root=None)` | Agamon (Hula) lake shoreline as a `geopandas.GeoDataFrame` (needs `geopandas`) |
| `bat_homing_lake_outline_path(data_root=None)` | Path to the lake outline `.geojson` |
| `load_black_bear_activity(data_root=None, *, md5=...)` | Black bear camera-trap records in one-hour occasions: site, hour (`Time`), `Season`, and the occasions with (`success`) and without (`failure`) a bear. Checked against its MD5 |
| `load_locust_decision(data_root=None, *, subset=None)` | Raw locust trajectories from the virtual-reality directional experiment (`X`, `Y`, `fname`, `animal_id`, `source_table`) |
| `load_locust_marching(data_root=None, *, columns_only=None)` | Locust density and order tracking data (`X`, `Y`, `fname`, `loss`, `order`, `density`, `groups`) |

The former loader names (`load_directional`, `load_density_order`, `load_locust_alignment`) still work as aliases that
emit a `DeprecationWarning`; they are removed after 1.0.

### Pinned files: `unwrap.pinned`

Paper figures read their data and fits at a fixed unwrap-data commit, and
check every file against a SHA-256 checksum. The fits (`fit_cache/...`)
the notebooks pin are in `jgraving/unwrap-fits` (`FITS_REPO`). A missing
fit is tried there first, at `FITS_REVISION`, then in the read-only
`jgraving/unwrap-fits-archive` (`ARCHIVE_FITS_REPO`), which holds every
earlier fit, and last at the pinned repository and revision.

- `fetch(root, hashes, revision, *, download=False, revisions=None)` checks
  each `{relative path: sha256}` file under `root`. With `download=True`,
  missing files are fetched at `revision` (or at a per-file revision in
  `revisions`). A checksum mismatch raises, and existing files are never
  overwritten.
- `sha256(path)` and `raw_url(revision, relative)` are the helpers it uses.
- `find_root(hashes, revision, fallback, *, repo=DATA_REPO, include_data_root=False)`
  returns the first local checkout (`$UNWRAP_DATA_ROOT/unwrap-data`, then
  `~/.cache/unwrap-data/unwrap-data`) that already holds every pinned file,
  or `fallback`, the folder the study downloads them to.
- `check_files(root, hashes, label)` checks files that ship with the
  repository (fonts, artwork) and never downloads. A missing or changed
  file raises `SystemExit` listing every bad file.
- `load_fit(name, *, root, meta, hashes, revision, repo=DATA_REPO, data=None,
  data_sha256=None, ...)` fetches and loads one pinned fit. The settings it
  was sampled with must equal `meta`, and its input data must match when
  `data_sha256` is given. It never refits.
- `rows_relpath(data_sha256)` is the path of a table's stored rows within
  unwrap-fits.
- `check_same_model(model, reference, name)` raises unless a Bambi or PyMC
  model written out in a notebook is the model the pinned fit came from.
- `code_revision(repo)` and `code_changed(repo, *paths, untracked=True)` give
  the commit of a checkout and whether files differ from it, for the record
  written with a figure.

### Saved fits: `unwrap.cache`

The notebooks save each fit once and reload it on later runs. The cache is
off unless `UNWRAP_PY_FIT_CACHE=1`. `UNWRAP_PY_FIT_CACHE_DIR` points it at
a directory of snapshots, such as the `fit_cache/` folder of unwrap-fits.

- `load_or_fit(name, fit_fn, *, meta=None, data=None, pick=None, label=None)` returns
  the snapshot `<name>.nc` when its checksum, `meta` and input-data
  fingerprint all match. Otherwise it calls `fit_fn()` and saves the result.
- `enabled()` tells whether the cache is on, and `cache_dir()` where the fits are.
- `load_snapshot(name, *, expect=None)` and `save_snapshot(name, idata, *,
  meta=None)` read and write one snapshot directly.
- When `data` is a DataFrame, its rows are saved beside the snapshot as
  `<name>.rows.json.gz`. If the exact fingerprint differs, as it can between
  machines by last-bit floating-point drift, the current table is compared
  with those rows one row at a time (`compare_data_rows`): columns and row
  count must match, non-float values must be equal in every row and float
  values must agree to 1e-9 + 1e-9·|x| in every row. A table with moved,
  swapped or edited values is refit. A snapshot saved before rows were
  stored keeps needing the exact fingerprint until
  `stamp_data_rows(name, data)` is run with data that has that fingerprint;
  it writes only the rows file, so nothing is refit.
  `stamp_data_hash(name, data)` does the same for a snapshot saved without a
  data fingerprint.
- `save_data_rows(path, frame)` and `load_data_rows(path)` write and read such a
  rows file, and `data_rows_path(data_sha256, directory=None)` is where the rows
  of a table are kept.
- A saved fit that fails a check raises `CacheMismatch`, or its subclass
  `MissingDataHash` when it was saved without a data fingerprint.
- `enable_for_refit()` turns the cache on for a study's refit command
  (`notebooks/<study>/fit.py`) and stops with an error when
  `UNWRAP_PY_FIT_CACHE` is set to a value that turns it off.
- `data_fingerprint(data)` is the exact sha256 of a model's input data
  that the cache records. `check_data(data, data_sha256, rows_path=...)`
  checks a table against a pinned fit's: exactly, or, when floating-point
  drift between machines changed the hash, row by row against stored rows
  that reproduce it (`write_data_rows` stores them as
  `data_rows/<hash>.json.gz`). `unwrap.pinned.check_table` fetches those
  rows from unwrap-fits (or unwrap-data's history) first. The study notebooks check their pinned fits
  this way, because tables derived with trigonometry or interpolation (the
  headings of the [locust decision-making notebook](../notebooks/locust_decision.ipynb)
  and the bearings of the [zebra group escape notebook](../notebooks/zebra_group_escape.ipynb))
  hash differently on different CPUs. `data_summary(frame)` and
  `compare_data_summary(found, expected)` still give a coarse summary of
  a table (exact non-float columns and six moments per float column), but
  a table with values swapped between rows can match it, so it is no longer
  used to accept a pinned fit.

## Trajectory rediscretization: `unwrap.trajectory`

Headings from tracked trajectories depend on how often the track was
sampled. Rediscretizing resamples a track at a fixed step length, measured
as the straight-line distance between consecutive kept points, so every
heading comes from a step of the same length. [Rediscretizing
trajectories](rediscretization.md) explains why, with figures, and how to
choose the step length.

`rediscretize_trajectory(x, y, step_length, tolerance=None, return_index=False)`
returns `(new_x, new_y)`, starting at the first point. The trajectory is first
interpolated so dense points are at most `tolerance` apart
(`densely_interpolate`), then walked: each new point is the first dense point
at least `step_length` away from the previous one, so a step is at most
`tolerance` longer than `step_length`. The walk ends when the rest of the
trajectory stays within one step of the last point. Keep `tolerance` well
below `step_length`. The default is a thousandth of `step_length`.

Each step ends where the path first gets one step length away, so whatever a
step passes over happened within one step length of its start, and a larger
loop is always walked. With `return_index=True` the index of the recorded
position that each kept point comes from is returned too.

```python
from unwrap.trajectory import rediscretize_trajectory

xs, ys = rediscretize_trajectory(x, y, step_length=0.36)
headings = np.arctan2(np.diff(ys), np.diff(xs))
```

`rediscretize_trajectories(df, step_length, *, trajectory, x="x", y="y", keep=(), tolerance=None, n_jobs=-1)`
applies this to every trajectory of a table in parallel. `trajectory`, `x`
and `y` name the columns, and `keep` lists the columns to carry over, such
as the individual and its treatment. The result has one row per step: the
position where the step ends, the displacement and the heading in
`direction`. Trajectories shorter than one step are dropped. Give every
unbroken stretch its own trajectory name if a recording has gaps, so that no
step spans one.

```python
from unwrap.trajectory import rediscretize_trajectories

steps = rediscretize_trajectories(positions, step_length=0.36, trajectory="recording",
                                  x="x", y="y", keep=["individual", "treatment"])
```

`trajectory_steps(x, y, step_length)` gives the same table for one
trajectory.

`rediscretize_latlon(df, step_length, *, trajectory, time=None, lat="lat", lon="lon", keep=(), max_distance=None, max_time=None, tolerance=None, n_jobs=-1)`
does the same for GPS positions in degrees, with the step length in metres
on the WGS84 ellipsoid. It splits a recording where two positions are further
apart than `max_distance` (m) or `max_time` (in the unit of `time`), so no step
spans a gap. The result has one row per point, with the interpolated time, the
`keep` columns from the nearest recorded position, `segment_id`, `gap_before`,
and the length (m) and compass bearing (radians, clockwise from north) of the
step that ends there. The first point of each stretch has no step.

The module needs joblib and numba, and the GPS function also needs pyproj:
`pip install "unwrap-circular[trajectory]"`.

## Correlated steps: `unwrap.autocorrelation`

Most models of headings treat the steps of an individual as independent given
its parameters. These functions measure how far that is from true.
[Measuring the correlation between steps](rediscretization.md#measuring-the-correlation-between-steps)
explains when to use which.

`Steps(group, run=None, position=None)` says which steps follow each
other: `group` is the sampling unit, such as an individual, `run`
separates recordings of one group, and a jump in `position`
marks a gap. All functions but `step_length_correlation` take it.

| Function | Result |
| --- | --- |
| `residual_autocorrelation(y, expected, steps, lags=range(1, 11), *, n_draws=300, n_permutations=200, prob=0.90, seed=0)` | Autocorrelation that a fitted model leaves in the headings, per lag, with the interval of a null in which each group's steps are shuffled |
| `heading_autocorrelation(y, steps, lags=range(1, 11), *, n_boot=1000, prob=0.90, seed=0)` | Autocorrelation of the headings around each group's mean, with a bootstrap over groups. Needs no model |
| `step_length_correlation(trajectories, step_lengths, *, n_starts=10, min_pairs=10, block_steps=4, n_draws=1000, prob=0.90, seed=0)` | Correlation between successive turns at each step length, averaged over starting points, with its interval and the range for shuffled turns. Takes recorded tracks, not `Steps` ([Checking a step length](rediscretization.md#checking-a-step-length)) |
| `turning_angle_correlation(y, steps, *, n_boot=1000, prob=0.90, seed=0)` | `(r, lo, hi, n_pairs)`: the same correlation for one table of steps, pooled over groups |
| `turning_angle_nulls(y, steps, *, n_permutations=200, prob=0.90, seed=0)` | The same correlation for shuffled turns and for shuffled headings, as `(mean, lo, hi)` |
| `expected_vector(mu, kappa, w=1.0)` | The mean vector of each heading under the model, as complex numbers |
| `design_effect(rho)` | `(variance factor, width factor)` by which an interval that assumes independent steps is too narrow |
| `shuffle_headings(y, steps, rng)`, `shuffle_turns(y, steps, rng)` | The two kinds of shuffled path |

```python
from unwrap.autocorrelation import Steps, expected_vector, residual_autocorrelation
from unwrap.posterior import graph_response_params

steps = Steps(data["animal"], run=data["recording"], position=data["step"])
params = graph_response_params(idata, model, ["mu", "kappa"])
residual_autocorrelation(data["heading"], expected_vector(params["mu"], params["kappa"]), steps)
```

## Neighbors in a group: `unwrap.neighbors`

`neighbor_measures(positions, individual, start, stop, *, directions=None,
k=None, frame_rate=1.0, min_distance=0.0, speed_offset=0.0)` describes the
`k` nearest neighbors of an individual during a time window, or all of them.
`positions` has the shape `(individuals, frames, 2)` and `directions`, such as
body orientations in radians, `(individuals, frames)`, both with NaN where
an individual is not tracked. The result has one row per window:

| Column | Meaning |
| --- | --- |
| `direction` | Circular mean of the neighbors' directions |
| `alignment` | Mean resultant length of these directions, 0 to 1 |
| `distance` | Geometric mean distance to the neighbors |
| `speed` | Geometric mean speed of the neighbors over the window |
| `available` | Number of individuals the neighbors were chosen from |

```python
from unwrap.neighbors import neighbor_measures

group = neighbor_measures(positions, steps["individual"], steps["start"], steps["stop"],
                          directions=orientations, k=3, frame_rate=30)
```

`geometric_speed(distances, seconds, offset=0.0)` is the geometric mean
speed that `neighbor_measures` returns in its `speed` column.

## Figures: `unwrap.plots`

### Directions against a continuous predictor

`plot_wrapped_band(ax, x, center, lo=None, hi=None, *, lower=-180.0,
degrees=True, color="#2f64ad", alpha=0.22, lw=1.8, label=None,
band_label=None, **line_kw)` draws an angular curve and its band on an
axis showing one turn, `[lower, lower + 360)` degrees (or radians with
`degrees=False`). `center`, `lo` and `hi` are continuous angles in
radians, as returned by `circular_band`. Instead of wrapping the values,
it draws a copy shifted by a whole turn wherever the curve or band
leaves the window, so they leave at one edge and re-enter at the other
without a vertical jump. It returns `(line, band)` for a legend, and `band`
is `None` without `lo` and `hi`. Extra keyword arguments go to
`ax.plot`.

`wrap_into(y, lower=-180.0, period=360.0)` wraps observed angles (degrees
by default) into the same window.

```python
import numpy as np
from unwrap.intervals import circular_band
from unwrap.plots import plot_wrapped_band, wrap_into

center, lo, hi = circular_band(mu_draws, prob=0.9)   # mu_draws: (n_draws, len(x_grid))
ax.scatter(x_obs, wrap_into(np.rad2deg(y_obs)), s=8, color="#3a3a3a")
plot_wrapped_band(ax, x_grid, center, lo, hi, lower=-180)
```

Choose `lower` so the bulk of the data sits away from the window edges.
Polar ring plots suit distributions over direction. Ordinary axes with
`plot_wrapped_band` suit effects of continuous predictors. The
[agent plotting guide](https://github.com/jgraving/unwrap/blob/main/skills/unwrap-circular-analysis/references/plotting.md)
covers the full figure style.

### Distributions over direction

A ring plot draws a density outward from a circle, with the headings on an
outer circle. These functions work on any polar axis, with angles in radians:

| Function | Draws |
| --- | --- |
| `ring_axes(ax=None, *, zero="N", clockwise=True, base=1.0, rim=2.0, labels=("0°", "90°", "180°", "−90°"), label_size=9, ...)` | The two circles and four labels, on a given polar axis or a new one. Returns the axis |
| `ring_density(ax, theta, density, lo=None, hi=None, *, color="#2f64ad", scale=1.0, fill=True, ...)` | A density at radius `1 + scale * density`, with the band from `lo` to `hi` if given. Returns the line |
| `ring_points(ax, angles, *, radius=None, color="#3a3a3a", s=30, ...)` | Headings as dots on the outer circle, or at `radius` |
| `ring_interval(ax, lo, hi, *, radius, color="#2f64ad", lw=1.4, cap=0.06)` | An interval of directions as an arc with caps, also across the ±180° seam |

```python
import numpy as np
from unwrap.intervals import circ_hdi, linear_hdi
from unwrap.plots import ring_axes, ring_density, ring_interval, ring_points
from unwrap.vonmises import vonmises_pdf

theta = np.linspace(-np.pi, np.pi, 360, endpoint=False)
density = vonmises_pdf(theta, mu[:, None], kappa[:, None])   # mu, kappa: posterior draws
lo, hi = linear_hdi(density, 0.9, axis=0)

ax = ring_axes()
ring_density(ax, theta, np.median(density, axis=0), lo, hi)
ring_interval(ax, *circ_hdi(mu, 0.9), radius=1.8)
ring_points(ax, headings)
```

### Estimates with intervals

`plot_interval(ax, position, center, lo, hi, *, vertical=False,
color="#2f64ad", marker="o", ms=4, lw=1.0, capsize=0,
capthick=None, zorder=3, clip_on=True, **marker_kw)` draws an estimate and its interval on ordinary
axes: a marker at `center` and a bar from `lo` to `hi`, in the row
`position`, or at the x position `position` with `vertical=True`. The
estimate may lie outside the interval, as a mean can for the HDI of a skewed
posterior. Extra keyword arguments style the marker.

```python
from unwrap.intervals import linear_hdi_mean
from unwrap.plots import plot_interval

for row, draws in enumerate(kappa_draws):            # one array per condition
    plot_interval(ax, row, *linear_hdi_mean(draws, hdi_prob=0.9), capsize=3)
```

### Style and saving

| Function | Use |
| --- | --- |
| `set_style(figure_dir, extra_rc=None)` | Apply the shared style (`DEFAULT_RC`: Arial, white background, TrueType PDF fonts, 100 dpi display, 300 dpi files) plus `extra_rc`, and print where figures will be saved |
| `study_style(figure_dir, extra_rc=None)` | The `set_style()` and `_save(fig, save, save_path)` of one study's figure module, made from the two functions of this module |
| `use_vector_display(max_svg_bytes=None, raster_scale=None)` | Show figures in a notebook as SVG, or as a sharp PNG when the SVG would be too large. `set_style` calls it |
| `inline_figure(fig, max_svg_bytes=None, raster_scale=None)` | One figure as that SVG or PNG: `(mimetype, data, metadata)` |
| `ARIAL_MATHTEXT` | Matplotlib settings that draw `$...$` labels in Arial |
| `tick_style(ax, width=1.0, length=None)` | Outward ticks of consistent width |
| `despine(ax)`, `tight_layout(fig)` | Hide the top and right spines. Tighten the layout without the warning about inset axes |
| `bare_polar(ax, rings=(), ray=None)` | Remove the frame, grid and ticks of a polar axis and draw reference circles and a line at angle 0 |
| `Page(width, height, *, left=0, top=0, ...)` | A figure laid out in points from its top left corner. `axes(x, y, width, height)`, `text(x, y, text)` and `legend(x, y, handles)` place its parts, `canvas()` returns invisible axes in the page's points for lines and arrows, `point(x, y)` converts a point to figure fractions, and `bounds(x, y, width, height)` a box. `fig=` uses a figure of your own |
| `save_figure(fig, figure_dir, name, pdf=True, png=False, svg=False, transparent=False, dpi=300, pad_inches=0.01)` | Save `<name>.pdf` / `.png` / `.svg` into `figure_dir` and return the paths written |
| `save_by_path(fig, fig_dir, save_path, *, transparent=False, dpi=300)` | Save by suffix: SVG for `.svg`, otherwise PDF |
| `repo_rel(path)` | `path` relative to the repository root, for printing |
| `resolve_fonts(directory=None, family="Arial", *, italic=False)` | Register the fonts in `directory` and require `family` without fallback, in regular and bold (and italic). Returns the font files and their SHA-256 for a figure's provenance |
| `register_pinned_fonts(font_dir, font_hashes, family="Arial")` | Like `resolve_fonts`, but every font file must match its pinned SHA-256, and the faces matplotlib resolves must be those files |

The scripts that write the paper figures also use `unwrap.plots.export`:
`save_pdf(fig, path, metadata=None)` writes a PDF without a creation date,
`redirect_save(module, path)` sends one notebook figure to another file,
`check_pdf_fonts(path)` raises if a PDF holds a face other than Arial
(`pdf_fonts(path)` lists them), and `round_ticks(lo, hi)` picks round axis
ticks. For a figure written as SVG and converted with CairoSVG,
`stabilize_pdf(path)` removes the dates and the ID, so that the same figure
always gives the same file, and `restore_jpeg_images(pdf_path, svg)` puts the
SVG's original JPEG photographs back into the PDF.

## Google Colab: `unwrap.colab`

`install_colab(extras=(), scripts=(), ref="main")` installs the
`[notebook]` dependencies when running in Google Colab and does nothing
elsewhere, so the first cell of an example notebook is safe to run
anywhere. `extras` adds packages for one notebook, and `scripts` fetches the
notebook's helper scripts (for example `"beetle_light_pollution/plots.py"`) from the
repository at `ref` into `scripts_dir()`, the folder the notebooks add to
`sys.path`. `notebook_extra_requirements()` lists the `[notebook]`
requirements of the installed package.
