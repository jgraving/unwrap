"""Regions and peaks of the density maps over pairs of predictors."""
import numpy as np
import pandas as pd

from .consensus_results import CURVE_PREDICTORS


def kde_space(name, v):
    """A predictor on the scale of its kernel density: the log of speed and distance, and the
    logit of the alignment, which is between 0 and 1."""
    v = np.asarray(v, float)
    if name == "alignment":
        v = np.clip(v, 1e-4, 1 - 1e-4)
        return np.log(v / (1 - v))
    return np.log(np.maximum(v, 1e-3))


def steps_region(d, x, y, gx, gy, *, hull_q, rng):
    """Grid points ``(len(gy), len(gx))`` in the region that the steps ``d`` cover: where a
    Gaussian kernel density of the steps (:func:`kde_space`) is at least its value at the
    ``hull_q`` quantile of the steps."""
    from scipy.stats import gaussian_kde

    pts = np.vstack([kde_space(name, d[CURVE_PREDICTORS[name][0]]) for name in (x, y)])
    kde = gaussian_kde(pts)
    at = pts[:, rng.choice(pts.shape[1], min(3000, pts.shape[1]), replace=False)]
    level = np.quantile(kde(at), hull_q)
    X, Y = np.meshgrid(kde_space(x, gx), kde_space(y, gy))
    return kde(np.vstack([X.ravel(), Y.ravel()])).reshape(X.shape) >= level


def joint_density_peaks(joint):
    """The highest density in each joint map and the predictor values where it is.

    ``joint`` maps each predictor pair ``(x, y)`` to
    :func:`consensus_results.joint_density`'s output (one grid before and one after the approach).
    """
    rows = []
    for (x, y), grids in joint.items():
        for approach, v in grids.items():
            density = np.where(v["inside"], v["density"], -np.inf)
            iy, ix = np.unravel_index(np.argmax(density), density.shape)
            rows.append({"pair": f"{x} x {y}", "approach": approach,
                         "max density": float(density[iy, ix]),
                         x: float(v["x"][ix]), y: float(v["y"][iy])})
    return pd.DataFrame(rows)
