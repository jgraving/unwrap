# Python API guide

`unwrap` provides components for circular GLMs and multilevel GLMs in **PyMC**, and for
**Bambi**, the high-level formula interface built on PyMC. Specify and fit
models through those APIs, importing `unwrap` helpers from their defining
modules. The [model guide](models.md) explains how the components work together.

| Model component | Biological role | Python interface |
| --- | --- | --- |
| Regression formulas | Relate mean direction and concentration to treatments or continuous predictors; add animal or group differences | `bmb.Formula` and `bmb.Model` from Bambi |
| Circular and positive links | Map regression predictions to mean direction and positive concentration | `unwrap.link.bambi.LINKS` for Bambi; `unwrap.link.pymc` for explicit PyMC models |
| Priors | Express plausible parameter values before fitting | Bambi or PyMC priors, with helpers in `unwrap.prior` and `unwrap.distributions` |
| Fitting and checking | Estimate uncertainty and assess whether predictions describe the observations | Bambi's `model.fit()` or PyMC's sampling API; ArviZ for diagnostics and summaries |

## Links

See [Circular links](links.md) for the numerical functions, backend registries,
inputs, aliases, and boundary conventions. Source docstrings provide the same
conventions next to each function.

## Prior helpers: `unwrap.prior`

- `CircularUniformPrior()` creates a Bambi prior backed by a von Mises
  distribution with near-zero concentration. It approximates a circular uniform.
- `SoftplusNormalPrior(mu, sigma, *, mu_is_on_positive_scale=True)` creates a
  Normal prior whose location is converted to the pre-softplus scale when the
  flag is true, and attaches PyMC's `LogExpM1` transform. `sigma` is on the Normal
  scale. This transform controls PyMC's internal sampling coordinates; it does
  not itself turn Normal draws into a positive-valued prior. This helper is not
  used in the introductory tutorial; review its intended support before use.

The tutorial uses ordinary Normal priors for the concentration's linear
predictor and the softplus inverse link for the concentration itself.

## Distributions: `unwrap.distributions`

`CircularUniform(name, ...)` constructs a PyMC von Mises variable with a mean of
zero and concentration at machine epsilon.

`VonMisesMixture(name, w, mu, kappa, **kwargs)` wraps a PyMC mixture of von Mises
components. Weights must sum to one, means are radians, and concentrations are
positive. `.dist(w, mu, kappa, **kwargs)` constructs an unnamed distribution.

## Synthetic data: `unwrap.data`

`generate_circular_regression_data(num_samples, x_range, mean_intercept,
mean_slope, conc_intercept, conc_slope, mean_link, conc_link, seed=42)` generates
one predictor and a von Mises angular response. Supply link names from the
registry. The returned pandas DataFrame has columns `x`, `y`, `mean`, and
`concentration`; the last two are generating parameters for comparison with a fit.

## Concentration conversion: `unwrap.bessel`

`bessel_ratio(kappa)` maps a nonnegative scalar concentration to the von Mises
mean resultant length, using exponentially scaled Bessel functions. Positive
infinity maps to one; negative inputs and NaN are rejected.

`inverse_bessel_ratio(R, tolerance=1e-10, max_iterations=1000)` inverts this
mapping for `0 <= R < 1`. Zero maps to zero. Tolerance is relative to the
concentration bracket; failure to converge raises `RuntimeError`. The mapping
becomes poorly conditioned near one, where floating-point precision limits
recoverable concentration accuracy.

## Directions on a linear axis: `unwrap.circular` and `unwrap.plots`

Plotting a predicted direction against a continuous predictor on ordinary
axes needs care at the ±180° seam: wrapping the values makes the line and
its interval jump from the top of the plot to the bottom.

`circular_band(draws, prob=0.9)` takes posterior draws of an angle with shape
`(n_draws, n_points)` along an ordered grid and returns `(center, lo, hi)` in
radians. The centre is the circular mean at each point, unwrapped along the
grid so it is continuous; `lo` and `hi` are the shortest `prob` interval of
the wrapped deviations around it.

`plot_wrapped_band(ax, x, center, lo, hi, lower=-180)` draws that curve and
band on an axis showing one turn from `lower` degrees. Wherever the band
leaves the window it adds a copy shifted by a full turn, so it re-enters
from the other edge without a vertical jump. `wrap_into(y, lower=-180)`
places observed angles (degrees) in the same window.

```python
from unwrap.circular import circular_band
from unwrap.plots import plot_wrapped_band, wrap_into

center, lo, hi = circular_band(mu_draws, prob=0.9)   # mu_draws: (draws, len(x_grid))
ax.scatter(x_obs, wrap_into(np.rad2deg(y_obs)), s=8, color="#3a3a3a")
plot_wrapped_band(ax, x_grid, center, lo, hi, lower=-180)
```
