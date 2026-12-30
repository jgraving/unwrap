"""The probability that each step is directed, under the HMM and the mixture.

    python states.py --fits fits --out results

Writes ``step_states.csv``, one row per step:

* ``hmm``: the probability of the directed state given all headings of the sequence
  (forward-backward algorithm), averaged over posterior draws, with its 90%
  interval over draws in ``hmm_lo`` and ``hmm_hi``. There is no smoothing window:
  how far neighboring steps count is set by the bat's estimated persistence;
* ``mixture``: the published mixture's probability, from the step's own heading.

and ``state_turns.csv``: for the steps that a model calls directed or undirected with
probability above 0.9, how much the heading changes to the next step and how many
headings point away from the goal.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

os.environ.setdefault("JAX_PLATFORMS", "cpu")

import jax
import numpy as np
import pandas as pd

from unwrap.hmm import smooth_directed

from bat_homing.checks.hmm import model as m
from bat_homing.checks.hmm.compare import expit, thinned
from bat_homing.checks.hmm.steps import load_table, make_design


def directed_draws(draws, design, markov):
    """The probability that each step is directed in each draw, ``(draws, steps)``."""
    individuals = m.individual_parameters(draws, design, "full", markov)
    rho = expit(individuals["logit_rho"]) if markov else np.zeros_like(individuals["mu"])
    b = design.individual

    @jax.jit
    def one(mu, kappa, w, rho):
        return smooth_directed(design.y, mu[b], kappa[b], w[b], rho[b], design.sequences)

    return np.stack([one(*p) for p in zip(individuals["mu"], np.logaddexp(0, individuals["eta_kappa"]),
                                          expit(individuals["logit_w"]), rho)])


def state_turns(states, models):
    """How headings change within each state (``state_turns.csv``)."""
    following = (states["sequence"] == states["sequence"].shift(-1)).to_numpy()
    heading = states["heading"].to_numpy()
    turn = np.abs(np.rad2deg(np.angle(np.exp(1j * (np.roll(heading, -1) - heading)))))
    rows = []
    for model in models:
        for state, inside in (("directed", states[model] > 0.9), ("undirected", states[model] < 0.1)):
            inside = inside.to_numpy()
            both = following & inside & np.roll(inside, -1)
            rows.append({"model": model, "state": state, "share_of_steps": inside.mean(),
                         "successive_pairs": both.sum(), "median_turn_deg": np.median(turn[both]),
                         "turns_below_30_deg": np.mean(turn[both] < 30),
                         "headings_beyond_90_deg": np.mean(np.abs(heading[inside]) > np.pi / 2)})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fits", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--models", nargs="+", default=["hmm", "mixture"])
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--data-root", type=Path, help="unwrap-data checkout (default: download the tracks)")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    table = load_table(args.data_root)
    design = make_design(table)
    table["step_in_sequence"] = table.groupby("sequence").cumcount()
    for model in args.models:
        p = directed_draws(thinned(args.fits, model, args.draws), design, model == "hmm")
        table[model] = p.mean(0)
        if model == "hmm":
            table["hmm_lo"], table["hmm_hi"] = np.quantile(p, (0.05, 0.95), axis=0)
    table.round(5).to_csv(args.out / "step_states.csv", index=False)
    turns = state_turns(table.round(5), args.models)
    turns.round(4).to_csv(args.out / "state_turns.csv", index=False)
    print(turns.round(3).to_string())
    print(table[args.models].describe().round(3))
