"""Density at a heading along a neighbor for pairs of predictors."""
import numpy as np
import pandas as pd

from unwrap.circular import (
    linear_hdi as _linear_hdi,
)

from .models import KAPPA_LINK, _kappa_of
from .step_terms import (
    SUMMARY_HDI_PROB, SWEPT_PREDICTORS, _draws, _n_draws, _step_kappa_eta,
    _window_density,
)


def joint_density_curves(idata, df, x, by, *, n_levels=3, n_draws=400, n_steps=300,
                         grid_size=30, range_q=(0.02, 0.98), level_q=(0.1, 0.9),
                         min_speed=0.03, hdi_prob=SUMMARY_HDI_PROB, seed=2):
    """Predictive density at the group direction against ``x`` at fixed ``by``.

    Two predictors of :data:`SWEPT_PREDICTORS` together, in the layout of
    the locust density x order summary: for a reference zebra (zebra terms
    at zero) before and after the approach, the density against ``x`` over the
    period's range (``range_q``), one curve per level of ``by`` (``n_levels``
    values between the period's ``level_q`` quantiles; log-spaced for speed
    and distance), every other predictor at the observed values of up to
    ``n_steps`` steps of the period. Speed moves the zebra's own and its
    neighbors' speed together and starts at ``min_speed``.

    Returns ``{"pre"/"post": [(level, grid, mean, low, high)]}``.
    """
    col_x, ov_x = SWEPT_PREDICTORS[x]
    col_b, ov_b = SWEPT_PREDICTORS[by]
    rng = np.random.default_rng(seed)
    S = _n_draws(idata)
    draws = rng.choice(S, size=min(n_draws, S), replace=False)
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")

    def space(lo, hi, n, name):
        if name == "alignment":
            return np.linspace(lo, hi, n)
        return np.geomspace(max(lo, min_speed if name == "speed" else 1e-3), hi, n)

    out = {}
    for k, p in (("pre", 0), ("post", 1)):
        d = df[df["Approach"].to_numpy() == p]
        sub = d if len(d) <= n_steps else d.iloc[np.sort(rng.choice(len(d), n_steps,
                                                                     replace=False))]
        grid = space(*np.quantile(d[col_x], range_q), grid_size, x)
        levels = space(*np.quantile(d[col_b], level_q), n_levels, by)
        mu = (b0[draws] + p * b1[draws])[:, None]
        rows = []
        for lev in levels:
            R = np.array([_window_density(mu, _kappa_of(_step_kappa_eta(
                idata, sub, draws, track=False,
                override={**ov_b(df, lev), **ov_x(df, v)}))).mean(axis=1)
                for v in grid])
            h = np.array([_linear_hdi(r, hdi_prob) for r in R])
            rows.append((float(lev), grid, R.mean(axis=1), h[:, 0], h[:, 1]))
        out[k] = rows
    return out


#: Transform of each swept predictor for kernel densities over its steps:
#: log speed and distance, logit alignment (bounded in (0, 1)).
def _kde_space(name, v):
    v = np.asarray(v, float)
    if name == "alignment":
        v = np.clip(v, 1e-4, 1 - 1e-4)
        return np.log(v / (1 - v))
    return np.log(np.maximum(v, 1e-3))


def joint_density_grid(idata, df, x, y, *, grid_size=36, n_draws=400, n_steps=300,
                       range_q=(0.01, 0.99), hull_q=0.02, min_speed=0.03, seed=3,
                       backend=None):
    """Predictive density at the group direction over a grid of two predictors.

    The two-predictor version of :func:`predictor_density_curves`: for a
    reference zebra (zebra terms at zero) before and after the approach, the
    posterior-mean density at the group direction (heading 0,
    ``_window_density``, per radian) with ``x`` and ``y`` (keys of :data:`SWEPT_PREDICTORS`) set
    to each point of a ``grid_size`` x ``grid_size`` grid over the period's
    ``range_q`` range of each (log-spaced for speed and distance), and
    every other predictor at the observed values of up to ``n_steps`` steps
    of the period (the third predictor is averaged over, not fixed). Speed
    moves the zebra's own and its neighbors' speed together and starts at
    ``min_speed``.

    ``inside`` marks the grid points within the region the period's steps
    cover: a Gaussian kernel density of the steps (log speed and distance,
    logit alignment; Scott's rule) at least its value at the ``hull_q``
    quantile of the steps (the smallest region holding ``1 - hull_q`` of
    them), so the surface is not read where there are no steps.

    Returns ``{"pre"/"post": {"x": grid, "y": grid, "density": (len(y),
    len(x)), "inside": bool (len(y), len(x))}}``. ``backend`` is
    ``"jax"`` (when installed) or ``"numpy"``; both give the same numbers.
    """
    from scipy.stats import gaussian_kde

    if backend is None:
        import importlib.util
        backend = "jax" if importlib.util.find_spec("jax") else "numpy"
    if backend == "jax" and KAPPA_LINK != "log":
        raise ValueError("the JAX backend assumes the log concentration link")
    col_x, ov_x = SWEPT_PREDICTORS[x]
    col_y, ov_y = SWEPT_PREDICTORS[y]
    rng = np.random.default_rng(seed)
    S = _n_draws(idata)
    draws = rng.choice(S, size=min(n_draws, S), replace=False)
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")

    def space(lo, hi, name):
        if name == "alignment":
            return np.linspace(lo, hi, grid_size)
        return np.geomspace(max(lo, min_speed if name == "speed" else 1e-3), hi, grid_size)

    out = {}
    for k, p in (("pre", 0), ("post", 1)):
        d = df[df["Approach"].to_numpy() == p]
        sub = d if len(d) <= n_steps else d.iloc[np.sort(rng.choice(len(d), n_steps,
                                                                     replace=False))]
        gx = space(*np.quantile(d[col_x], range_q), x)
        gy = space(*np.quantile(d[col_y], range_q), y)

        def eta(vx, vy):
            return _step_kappa_eta(idata, sub, draws, track=False,
                                   override={**ov_x(df, vx), **ov_y(df, vy)})

        eta_x = np.array([eta(v, gy[0]) for v in gx])                    # (G, D, N)
        # The concentration predictor is additive in the two predictors, so
        # moving y adds the same amount to every step.
        d_y = np.array([(eta(gx[0], w) - eta_x[0])[:, 0] for w in gy])   # (H, D)
        mu = b0[draws] + p * b1[draws]
        if backend == "jax":
            from unwrap import _decomposition_jax
            dens = _decomposition_jax.window_density_grid(eta_x, d_y, mu)
        else:
            dens = np.array([_window_density(mu[None, :, None],
                                             _kappa_of(eta_x + dy[None, :, None]))
                             .mean(axis=(1, 2)) for dy in d_y])
        pts = np.vstack([_kde_space(x, d[col_x]), _kde_space(y, d[col_y])])
        kde = gaussian_kde(pts)
        at = pts[:, rng.choice(pts.shape[1], min(3000, pts.shape[1]), replace=False)]
        level = np.quantile(kde(at), hull_q)
        X, Y = np.meshgrid(_kde_space(x, gx), _kde_space(y, gy))
        inside = kde(np.vstack([X.ravel(), Y.ravel()])).reshape(X.shape) >= level
        out[k] = {"x": gx, "y": gy, "density": dens, "inside": inside}
    return out


def joint_density_peaks(joint):
    """The highest density in each joint map and the predictor values where it is.

    ``joint`` maps each predictor pair ``(x, y)`` to
    :func:`joint_density_grid`'s output (one grid per period).
    """
    rows = []
    for (x, y), grids in joint.items():
        for period, v in grids.items():
            density = np.where(v["inside"], v["density"], -np.inf)
            iy, ix = np.unravel_index(np.argmax(density), density.shape)
            rows.append({"pair": f"{x} x {y}", "period": period,
                         "max density": float(density[iy, ix]),
                         x: float(v["x"][ix]), y: float(v["y"][iy])})
    return pd.DataFrame(rows)
