"""The headings of the locust decision study, from the recorded positions."""
from __future__ import annotations

import pandas as pd

from unwrap.trajectory import rediscretize_trajectories

from locust_marching.data import STEP_LENGTH, TOLERANCE


def decision_steps(raw, step_length=STEP_LENGTH, n_jobs=-1):
    """One row per step of ``step_length`` along each recording of ``raw``
    (:func:`unwrap.datasets.load_locust_decision`), with its heading in
    ``direction``. ``animal_id`` numbers the animals that have steps from 0,
    and ``file_path`` is the source table of the recording."""
    steps = rediscretize_trajectories(
        raw, step_length, trajectory="fname", x="X", y="Y",
        keep=["source_table"], tolerance=TOLERANCE, method="nearest", n_jobs=n_jobs)
    steps["animal_id"] = pd.factorize(steps["fname"])[0]
    return steps.rename(columns={"source_table": "file_path"})[
        ["X", "Y", "dX", "dY", "fname", "direction", "animal_id", "file_path"]]
