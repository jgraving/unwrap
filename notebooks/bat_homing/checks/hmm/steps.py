"""The bat steps in order, for a model with dependence between successive steps.

The 13,573 steps of 67 bats are the ones that the study's mixture was fitted to: the
heading relative to the goal (radians), the bat (``tag``), its treatment and the
``run``, an uninterrupted stretch of steps. They are calculated from the tracks in
jgraving/unwrap-data (Goldshtein et al. 2024, see ``README.md``).
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import pandas as pd

from unwrap.hmm import Runs, pack_runs

RESULTS = Path(__file__).resolve().parent / "results"
TREATMENTS = ("Control", "Eye cover", "+ Magnet", "+ Anosmia")
#: How the treatments enter a model: the level of each treatment, 0 for control.
CODINGS = {"full": (0, 1, 2, 3), "pooled": (0, 1, 1, 1), "null": (0, 0, 0, 0)}


@dataclass(frozen=True)
class Design:
    """The steps as arrays, and their order for :mod:`unwrap.hmm`."""

    y: np.ndarray           # heading of each step
    individual: np.ndarray  # position in ``tags`` of the individual of each step
    treatment: np.ndarray   # treatment of each individual, 0 for control
    tags: np.ndarray        # tag of each individual
    run: np.ndarray         # run of each step
    runs: Runs

    @property
    def n_individuals(self):
        return len(self.tags)

    def with_headings(self, y):
        return replace(self, y=np.asarray(y, float))


def make_design(table):
    """The :class:`Design` of a table with ``tag``, ``treatment`` (from 1), ``run`` and ``heading``."""
    tags, individual = np.unique(table["tag"].astype(str).to_numpy(), return_inverse=True)
    treatment = table.groupby(individual)["treatment"].agg(["min", "max"])
    if (treatment["min"] != treatment["max"]).any():
        raise ValueError("an individual has more than one treatment")
    run = table["run"].to_numpy()
    return Design(table["heading"].to_numpy(float), individual, treatment["min"].to_numpy() - 1, tags,
                  run, pack_runs(run))


def load_table(data_root=None):
    """One row per step, with ``tag``, ``treatment``, ``run`` and ``heading``.
    ``data_root`` is an unwrap-data checkout. Without it, the tracks are downloaded."""
    from correlated_steps import data

    df = data.load_steps("bat_homing", data_root=data_root)
    # a step without a usable bearing was dropped, and the next one starts a new run
    new_run = (df["run"].diff() != 0) | (df["pos"].diff() != 1)
    return pd.DataFrame({"tag": df["tag"].astype(str), "treatment": df["treatment"].astype(int),
                         "run": new_run.cumsum() - 1, "heading": df["HeadingRadians"]})


def load_design(data_root=None):
    return make_design(load_table(data_root))
