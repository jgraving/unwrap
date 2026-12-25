"""Preprocessing for notebooks/locust_marching/locust_marching.ipynb.

The raw per-animal tracking parts (``unwrap-data/density_order``) are
resampled into steps of equal straight-line length before any modelling:
every trajectory is densely interpolated, then walked so that each kept
point is where the path first gets one **step length** (:data:`STEP_LENGTH`)
away from the previous one, measured as straight-line (Euclidean) distance,
not distance along the path. Each consecutive pair of resampled positions
defines a step heading ``atan2(dY, dX)``.

:func:`unwrap.trajectory.rediscretize_trajectories` does the resampling. This
module sets the step length, carries the ``order`` and ``density`` of the
stimulus through, and numbers the animals (one recording is one animal,
under one order and density).
"""

from __future__ import annotations

import pandas as pd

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
