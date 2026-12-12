"""Posterior summaries behind the locust density/order publication figure.

The reference curves (panels e-h), the coefficient table and the
predictive-density rings are computed here from the stored posterior of
``locust_density_hier`` (the notebook's ``t_density * t_order`` model). Both
``locust_density_order.ipynb`` and ``locust_density_figure.py`` call these
functions, so the figure and the notebook report the same numbers.

Only NumPy, SciPy and unwrap are needed (no Bambi), so the figure script and
its CI job can import this module without the notebook dependencies.
"""
from __future__ import annotations

import numpy as np
from scipy.special import i0e

from unwrap.circular import circular_mean
from unwrap.link.numpy import circular_modulo, softplus

__all__ = ["ORDER_LEVELS", "DENSITY_LEVELS", "TERMS", "RINGS", "RING_THETA", "hdi",
           "reference_parameters", "reference_summary", "ring_pdf", "statistics"]

ORDER_LEVELS = np.array([0, .2, .4, .6, .8, 1.])
DENSITY_LEVELS = np.array([1, 4, 8, 16, 32, 64.])
TERMS = ("Intercept", "t_density", "t_order", "t_density:t_order")


def hdi(samples, probability):
    """Shortest contiguous interval, matching the notebook's ArviZ convention."""
    values = np.sort(np.asarray(samples), axis=0)
    count = int(np.floor(probability * len(values)))
    widths = values[count:] - values[:len(values) - count]
    indices = np.argmin(widths, axis=0)
    return np.take_along_axis(values, indices[None], axis=0)[0], np.take_along_axis(values, (indices + count)[None], axis=0)[0]


def reference_parameters(post, order, density):
    """Stored Bambi intercepts have already been uncentred after sampling.

    Use the original scaled predictors and their product. In particular, do
    not subtract training means again or multiply centred marginal columns.
    The concentration random intercept is zero for these reference curves.
    """
    order, density = np.broadcast_arrays(np.asarray(order, float), np.asarray(density, float))
    if (not np.isfinite(order).all() or not np.isfinite(density).all()
            or np.any((order < 0) | (order > 1) | (density < 1) | (density > 64))):
        raise ValueError("Prediction requested outside the fitted stimulus range")
    o, d = 2 * order.ravel() - 1, np.log2(density.ravel()) / 3 - 1
    design = np.stack([np.ones_like(o), d, o, d * o])
    eta = []
    for prefix in ("", "kappa_"):
        coefs = np.stack([post[prefix + term].transpose("chain", "draw").values.ravel() for term in TERMS])
        if not np.isfinite(coefs).all():
            raise ValueError("Non-finite posterior coefficients")
        eta.append(coefs.T @ design)
    return circular_modulo(eta[0]), softplus(eta[1])


def reference_summary(post, order, density):
    mu, kappa = reference_parameters(post, order, density)
    # Stable log density at zero: i0(k) = exp(k) * i0e(k).
    logp = kappa * (np.cos(mu) - 1) - np.log(2 * np.pi) - np.log(i0e(kappa))
    low, high = hdi(logp, .90)
    return {"mean": np.exp(logp.mean(axis=0)), "low": np.exp(low), "high": np.exp(high)}


#: Panel h rings: von Mises posterior predictive PDFs at three conditions
#: along the top curve of each panel, (order, density).
RINGS = {"over_order": ((0., 64.), (.5, 64.), (1., 64.)),
         "over_density": ((1., 1.), (1., 8.), (1., 64.))}
RING_THETA = np.linspace(-np.pi, np.pi, 361)


def ring_pdf(post, order, density):
    """exp(mean log f(theta)) over draws with the concentration offset at
    zero: the same geometric summary as panel h, so f(0) on the ring is the
    plotted curve value."""
    mu, kappa = reference_parameters(post, order, density)
    mu, kappa = mu.ravel()[:, None], kappa.ravel()[:, None]
    logp = kappa * (np.cos(RING_THETA[None] - mu) - 1) - np.log(2*np.pi) - np.log(i0e(kappa))
    low, high = hdi(logp, .90)
    return {"order": order, "density": density, "mean": np.exp(logp.mean(axis=0)),
            "low": np.exp(low), "high": np.exp(high)}


def statistics(post):
    order_grid = np.linspace(0, 1, 101)
    density_grid = np.geomspace(1, 64, 101)
    coefficients = []
    for term in TERMS:
        row = []
        for prefix in ("", "kappa_"):
            values = post[prefix + term].values.ravel()
            if term == "Intercept" and prefix == "":
                mean = float(circular_mean(values))
                lo, hi = hdi(circular_modulo(values - mean), .90)
                lo, hi = lo + mean, hi + mean
            else:
                mean = float(values.mean())
                lo, hi = hdi(values, .90)
            row.append([mean, float(lo), float(hi)])
        coefficients.append(row)
    return {"order_grid": order_grid, "density_grid": density_grid,
            "over_order": [reference_summary(post, order_grid, d) for d in DENSITY_LEVELS],
            "over_density": [reference_summary(post, o, density_grid) for o in ORDER_LEVELS],
            "coefficients": np.asarray(coefficients),
            "rings": {k: [ring_pdf(post, o, d) for o, d in v] for k, v in RINGS.items()}}
