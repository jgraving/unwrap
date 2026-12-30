"""Where the HMM puts each bat's mean direction, over the whole circle.

    python direction_modes.py --out results

One bat at a time, the likelihood of its headings is computed at proposed values of
its four parameters, with directions all around the circle, and averaged over its
concentration, share and persistence within each 10 degrees of direction. The
broad population values (:data:`POPULATION`) stand in for the other bats. Writes
``direction_modes.csv``: the most probable direction, the circular mean of the
headings, the log probability of a direction more than 60 degrees from the most
probable one, and the other local maxima, if any, with their height below it (log units).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

import numpy as np
import pandas as pd
from scipy.special import logsumexp

from bat_homing.checks.hmm.group_loo import log_likelihood_at
from bat_homing.checks.hmm.steps import load_design

#: Concentration of the bats' directions around the goal, and mean and SD of the
#: concentration, share and persistence before their links.
POPULATION = {"direction": 5.0, "eta_kappa": (4.0, 2.0), "logit_w": (1.5, 1.5), "logit_rho": (2.5, 1.2)}


def direction_modes(design, n=40_000, bins=36, seed=0):
    rng = np.random.default_rng(seed)
    first = np.r_[True, np.diff(design.sequence) != 0]
    edges = np.linspace(-np.pi, np.pi, bins + 1)
    centre = (edges[:-1] + edges[1:]) / 2
    rows = []
    for i, tag in enumerate(design.tags):
        x = np.column_stack([rng.uniform(-np.pi, np.pi, n)] + [
            rng.normal(*POPULATION[k], n) for k in ("eta_kappa", "logit_w", "logit_rho")])
        steps = design.individual == i
        log_weight = (np.asarray(log_likelihood_at(design.y[steps], first[steps], x))
                      + POPULATION["direction"] * np.cos(x[:, 0]))
        where = np.digitize(x[:, 0], edges) - 1
        profile = np.array([logsumexp(log_weight[where == k]) for k in range(bins)])
        far = np.cos(centre - centre[profile.argmax()]) < 0.5
        maxima = (profile > np.roll(profile, 1)) & (profile > np.roll(profile, -1)) & far
        rows.append({"tag": tag, "treatment": design.treatment[i] + 1, "steps": steps.sum(),
                     "direction_deg": np.rad2deg(centre[profile.argmax()]),
                     "mean_heading_deg": np.rad2deg(np.angle(np.exp(1j * design.y[steps]).mean())),
                     "log_p_elsewhere": logsumexp(profile[far]) - logsumexp(profile),
                     "other_maxima": "; ".join(f"{np.rad2deg(centre[k]):.0f} deg {profile[k] - profile.max():.0f}"
                                               for k in np.flatnonzero(maxima))})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, help="unwrap-data checkout (default: download the tracks)")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    table = direction_modes(load_design(args.data_root)).round(1)
    table.to_csv(args.out / "direction_modes.csv", index=False)
    print(table.sort_values("log_p_elsewhere").to_string())
