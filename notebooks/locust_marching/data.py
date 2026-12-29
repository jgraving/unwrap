"""Preprocessing for notebooks/locust_marching/locust_marching.ipynb.

The raw per-animal tracking parts (``unwrap-data/locust_marching``) are
resampled into steps of equal straight-line length before any modelling:
every trajectory is densely interpolated, then walked so that each kept
point is where the path first gets one **step length** (:data:`STEP_LENGTH`)
away from the previous one, measured as straight-line (Euclidean) distance,
not distance along the path. Each consecutive pair of resampled positions
defines a step heading ``atan2(dY, dX)``.

:func:`unwrap.trajectory.rediscretize_trajectories` does the resampling. This
module sets the step length, carries the ``order`` and ``density`` of the
stimulus through, and numbers the animals (one recording is one animal,
under one order and density). :func:`fit_table` then builds the table that the
models are fitted to, with its scaled predictors.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.circular import wrap_pi
from unwrap.trajectory import rediscretize_trajectories

#: Length of a locust in the units of the recorded positions (m), in both
#: locust studies.
BODY_LENGTH = 0.04
#: Step length of both locust studies, in body lengths and in the units of the
#: recorded positions (m). The R versions set it in their own ``data.R``.
STEP_BODY_LENGTHS = 9
STEP_LENGTH = STEP_BODY_LENGTHS * BODY_LENGTH
#: Spacing of the interpolated positions (m).
TOLERANCE = 0.0001


def rediscretize_locust_marching(
    df: pd.DataFrame,
    step_length: float = STEP_LENGTH,
    n_jobs: int | None = -1,
) -> pd.DataFrame:
    """Rediscretize the raw density-order trajectories into steps.

    Parameters
    ----------
    df:
        Raw per-animal table (see
        :func:`unwrap.datasets.load_locust_marching`); must contain
        ``X``, ``Y``, ``fname``, ``order`` and ``density``.
    step_length:
        Target separation between consecutive rediscretized points
        (:data:`STEP_LENGTH` by default).
    n_jobs:
        Parallel workers for the per-animal rediscretization (``-1`` =
        all cores).

    Returns
    -------
    pd.DataFrame
        One row per step: ``fname``, ``order``, ``density``, ``X``,
        ``Y``, ``dX``, ``dY``, ``direction``, ``animal_id``.
        ``animal_id`` is dense 0..N-1 over the trajectories that
        survived rediscretization (a handful of raw recordings are too
        short or gappy to re-discretize at all).
    """
    steps = rediscretize_trajectories(
        df, step_length, trajectory="fname", x="X", y="Y",
        keep=["order", "density"], tolerance=TOLERANCE, n_jobs=n_jobs)
    steps[["order", "density"]] = steps[["order", "density"]].astype(float)
    # Numbered from 0 in the order of the file. The models only use the
    # number as a category.
    steps["animal_id"] = pd.factorize(steps["fname"])[0].astype("int32")
    return steps


#: Densities at the ends of the scaled density predictor.
DENS_MIN = 1.0
DENS_MAX = 64.0


def normalize(x):
    return (np.asarray(x, float) * 2.0) - 1.0


def log2_scale(x, min_size=DENS_MIN, max_size=DENS_MAX):
    x = np.asarray(x, float)
    return np.log2(x / min_size) / np.log2(max_size / min_size)


def design_matrix(order_vals, density_vals):
    """The scaled predictors of the prediction grids."""
    X = pd.DataFrame({"order": order_vals, "density": density_vals})
    X["t_order"] = normalize(X["order"].astype(float))
    X["t_density"] = normalize(log2_scale(X["density"].astype(float)))
    return X


def factor_levels(df):
    """Descending level vectors and the prediction grids (descending so
    legends/rows run largest -> smallest, as in the original figures)."""
    dens_levels = np.sort(df["density"].unique())[::-1]
    order_levels = np.sort(df["order"].unique())[::-1]
    return dens_levels, order_levels


def fit_table(merged_df):
    """The step-level modelling table: categorical ``animal_id``, wrapped
    ``y`` and the scaled predictors (the dead per-animal subsample branch
    of the original cell is dropped: ``n_samples_per_id`` was None)."""
    df = merged_df.copy()

    # Ensure categorical id
    df["animal_id"] = df["animal_id"].astype("category")

    # Wrap y to (-pi, pi]
    df["y"] = wrap_pi(df["direction"])
    df["t_density"] = normalize(log2_scale(df["density"].astype(float), DENS_MIN, DENS_MAX))
    df["t_order"] = normalize(df["order"].astype(float))

    print(f"num_samples: {df.shape[0]}")
    return df


def mean_direction_table(df):
    """One row per animal: the direction ``y`` of its mean step vector (the
    steps have equal length) and its scaled predictors."""
    g = df.assign(C=np.cos(df["y"]), S=np.sin(df["y"])).groupby("animal_id", observed=True)
    out = g.agg(C=("C", "sum"), S=("S", "sum"), t_density=("t_density", "first"),
                t_order=("t_order", "first")).reset_index()
    out["y"] = np.arctan2(out["S"], out["C"])
    return out.drop(columns=["C", "S"])
