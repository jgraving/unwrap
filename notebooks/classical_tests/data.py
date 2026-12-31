"""The simulated headings of the classical_tests example.

:func:`load` reads one example from ``headings.csv``, which the Python, R and
MATLAB versions share. ``python notebooks/classical_tests/data.py`` simulates
the headings and writes the file. All examples use one seed, which was chosen
before any test or model was run on them.

Columns: ``example``, ``individual``, ``group`` (0 or 1), ``x`` (a predictor,
or the direction of a cue in radians) and ``heading`` (radians). A column that
an example does not use is empty.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from unwrap.circular import wrap_pi
from unwrap.link.numpy import inverse_softplus, softplus

PATH = Path(__file__).resolve().parent / "headings.csv"
SEED = 42

#: The values that generated the headings. Directions and rotations in degrees.
TRUTH = {
    "one_group": {"direction": 60, "kappa": 1.5},
    "expected_direction": {"direction": 35, "kappa": 2.0},
    "two_directions": {"direction": 180, "rotation": 40, "kappa": 2.5},
    "two_concentrations": {"direction": 90, "kappa": (0.8, 4.0)},
    "before_after": {"rotation": 45, "kappa": 3.0},
    "repeated_headings": {"direction": -60, "kappa_mu": 3.0, "kappa": 4.0, "sd_kappa": 0.5},
    "continuous_predictor": {"direction": 100, "slope": 60, "kappa": 3.0},
    "second_direction": {"rotation": 30, "kappa": 3.0},
    "opposite_directions": {"direction": (40, -140), "kappa": 6.0, "weight": 0.55},
}


def simulate(seed=SEED):
    """Simulate the headings of all examples, one row per heading."""
    rng = np.random.default_rng(seed)
    tables = []

    def add(example, heading, individual=None, group=None, x=None):
        heading = np.asarray(heading)
        tables.append(pd.DataFrame({
            "example": example,
            "individual": np.arange(len(heading)) + 1 if individual is None else individual,
            "group": group, "x": x, "heading": wrap_pi(heading)}))

    def direction(example, key="direction"):
        return np.radians(TRUTH[example][key])

    for example, n in (("one_group", 30), ("expected_direction", 30)):
        add(example, rng.vonmises(direction(example), TRUTH[example]["kappa"], n))

    group = np.repeat([0, 1], 30)
    truth = TRUTH["two_directions"]
    add("two_directions", group=group, heading=rng.vonmises(
        direction("two_directions") + direction("two_directions", "rotation") * group, truth["kappa"]))
    add("two_concentrations", group=group, heading=rng.vonmises(
        direction("two_concentrations"), np.take(TRUTH["two_concentrations"]["kappa"], group)))

    n = 25
    before = rng.uniform(-np.pi, np.pi, n)
    after = before + rng.vonmises(direction("before_after", "rotation"), TRUTH["before_after"]["kappa"], n)
    add("before_after", np.concatenate([before, after]), group=np.repeat([0, 1], n),
        individual=np.tile(np.arange(n) + 1, 2))

    truth = TRUTH["repeated_headings"]
    individuals, repeats = 12, 10
    mean = rng.vonmises(direction("repeated_headings"), truth["kappa_mu"], individuals)
    kappa = softplus(inverse_softplus(truth["kappa"]) + truth["sd_kappa"] * rng.normal(size=individuals))
    code = np.repeat(np.arange(individuals), repeats)
    add("repeated_headings", rng.vonmises(mean[code], kappa[code]), individual=code + 1)

    x = rng.uniform(-1, 1, 40)
    add("continuous_predictor", x=x, heading=rng.vonmises(
        direction("continuous_predictor") + direction("continuous_predictor", "slope") * x,
        TRUTH["continuous_predictor"]["kappa"]))

    cue = rng.uniform(-np.pi, np.pi, 40)
    add("second_direction", x=cue, heading=cue + rng.vonmises(
        direction("second_direction", "rotation"), TRUTH["second_direction"]["kappa"], 40))

    truth = TRUTH["opposite_directions"]
    second = rng.random(80) > truth["weight"]
    add("opposite_directions", rng.vonmises(
        np.radians(np.take(truth["direction"], second.astype(int))), truth["kappa"]))
    return pd.concat(tables, ignore_index=True)


def load(example):
    """The headings of one example, without the columns that it does not use."""
    table = pd.read_csv(PATH)
    rows = table[table["example"] == example].drop(columns="example")
    if rows.empty:
        raise ValueError(f"No example {example!r}. The examples are {list(TRUTH)}.")
    rows = rows.dropna(axis=1, how="all").reset_index(drop=True)
    return rows.astype({"group": int}) if "group" in rows else rows


def rotations(rows):
    """The rotation of each individual between two headings, in radians: the heading
    in group 1 minus the heading in group 0."""
    wide = rows.pivot(index="individual", columns="group", values="heading")
    return pd.DataFrame({"individual": wide.index, "rotation": wrap_pi((wide[1] - wide[0]).to_numpy())})


if __name__ == "__main__":
    simulate().to_csv(PATH, index=False, float_format="%.10f")
    print(PATH)
