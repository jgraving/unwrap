"""Treatment effects under the HMM and the mixture, and the dependence each leaves.

    python compare.py --fits fits --out results

Writes three tables:

* ``effects.csv``: for each coding of the treatments, each group's concentration,
  share of directed steps, mean direction and goalward probability for a bat with
  offsets of zero, as the paper reports them, and the differences from the control
  (posterior mean, 90% HDI and probability of a drop). ``goalward_30`` is the
  probability that a directed heading is within 30 degrees of the goal, and
  ``goalward_30_all`` that any heading is, directed or not. For the HMM also the
  persistence and the mean length of a directed bout;
* ``residual_autocorrelation.csv``: the autocorrelation of each step's unit vector
  minus its expectation. The mixture expects the same of every step of a bat, and
  the HMM's expectation uses the bat's earlier steps in the sequence;
* ``simulated_autocorrelation.csv``: the autocorrelation of the headings around each
  bat's mean, observed and in headings simulated from each model.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

os.environ.setdefault("JAX_PLATFORMS", "cpu")

import jax
import jax.numpy as jnp
import numpy as np
import pandas as pd
from unwrap.autocorrelation import Steps, expected_vector, heading_autocorrelation, residual_autocorrelation
from unwrap.hmm import predict_directed
from unwrap.intervals import circ_hdi_centered, linear_hdi_mean
from unwrap.vonmises import sector_probability

from bat_homing.checks.hmm import model as m
from bat_homing.checks.hmm.fit import fit_name
from bat_homing.checks.hmm.group_loo import stacked
from bat_homing.checks.hmm.steps import TREATMENTS, load_design

STEP_M = 20.0
LAGS = range(1, 31)
N_DRAWS = 300
LEVELS = {"full": TREATMENTS, "pooled": ("Control", "Eyes covered"), "null": ("All bats",)}


def expit(x):
    return 1 / (1 + np.exp(-x))


def group_quantities(draws, coding, markov):
    """Every quantity in every group, for a bat with offsets of zero: ``(draws, levels)``."""
    mu = m.population_predictor(draws, "mu", coding)
    kappa = np.logaddexp(0, m.population_predictor(draws, "kappa", coding))
    w = expit(m.population_predictor(draws, "w", coding))
    out = {"kappa": kappa, "w": w, "mu_deg": np.rad2deg(mu)}
    for half in (30, 90):
        directed = sector_probability(mu, kappa, np.deg2rad(half))
        out[f"goalward_{half}"] = directed
        out[f"goalward_{half}_all"] = w * directed + (1 - w) * half / 180
    if markov:
        rho = expit(m.population_predictor(draws, "rho", coding))
        out["rho"] = rho
        # a directed bout ends at a step with probability (1 - rho) (1 - w)
        out["log10_directed_bout_m"] = np.log10(STEP_M / ((1 - rho) * (1 - w)))
        out["log10_undirected_bout_m"] = np.log10(STEP_M / ((1 - rho) * w))
    return out


def effects_table(fits, models, codings):
    rows = []
    for coding in codings:
        for model in models:
            draws, _ = stacked(Path(fits) / f"{fit_name(model, coding)}.nc")
            for name, x in group_quantities(draws, coding, model == "hmm").items():
                contrasts = [("group", g, x[:, g]) for g in range(x.shape[1])]
                contrasts += [("minus control", g, x[:, g] - x[:, 0]) for g in range(1, x.shape[1])]
                for kind, g, v in contrasts:
                    if name == "mu_deg":
                        mean, lo, hi = np.rad2deg(circ_hdi_centered(np.deg2rad(v), 0.9))
                        drop = np.mean(np.sin(np.deg2rad(v)) < 0)
                    else:
                        (mean, lo, hi), drop = linear_hdi_mean(v, 0.9), np.mean(v < 0)
                    rows.append({"coding": coding, "model": model, "quantity": name, "kind": kind,
                                 "group": LEVELS[coding][g], "mean": mean, "lo": lo, "hi": hi,
                                 "sd": np.std(v) if name != "mu_deg" else
                                 np.rad2deg(np.sqrt(-2 * np.log(np.abs(np.exp(1j * np.deg2rad(v)).mean())))),
                                 "p_below_0": drop if kind != "group" else np.nan})
    return pd.DataFrame(rows)


def expected_vectors(draws, design, markov):
    """The mean vector of each step under the fit, ``(draws, steps)``: given the bat for the
    mixture, and given the bat and its earlier steps for the HMM."""
    individuals = m.individual_parameters(draws, design, "full", markov)
    kappa, w = np.logaddexp(0, individuals["eta_kappa"]), expit(individuals["logit_w"])
    share = w[:, design.individual]
    if markov:
        rho = expit(individuals["logit_rho"])

        @jax.jit
        def predicted(mu, kappa, w, rho):
            b = design.individual
            return predict_directed(design.y, mu[b], kappa[b], w[b], rho[b], design.sequences)

        for s in range(len(w)):
            share[s] = np.asarray(predicted(individuals["mu"][s], kappa[s], w[s], rho[s]))
    return expected_vector(individuals["mu"][:, design.individual], kappa[:, design.individual], share)


def thinned(fits, model, n):
    draws, _ = stacked(Path(fits) / f"{fit_name(model)}.nc")
    keep = np.linspace(0, len(draws["mu0"]) - 1, n).round().astype(int)
    return {k: v[keep] for k, v in draws.items()}


def autocorrelation_tables(fits, models, design, *, n_simulated=200, seed=1):
    rng = np.random.default_rng(seed)
    steps = Steps(design.individual, design.sequence)
    residual, simulated = [], []
    observed = heading_autocorrelation(design.y, steps, LAGS)
    simulated.append(observed.assign(source="observed"))
    for model in models:
        markov = model == "hmm"
        draws = thinned(fits, model, N_DRAWS)
        table = residual_autocorrelation(design.y, expected_vectors(draws, design, markov), steps,
                                         LAGS, n_draws=N_DRAWS)
        residual.append(table.assign(model=model))
        individuals = m.individual_parameters(draws, design, "full", markov)
        values = []
        for s in range(0, N_DRAWS, max(N_DRAWS // n_simulated, 1)):
            rho = expit(individuals["logit_rho"][s]) if markov else np.zeros(design.n_individuals)
            y, _ = m.simulate(design, individuals["mu"][s], np.logaddexp(0, individuals["eta_kappa"][s]),
                              expit(individuals["logit_w"][s]), rho, rng)
            values.append(heading_autocorrelation(y, steps, LAGS, n_boot=2)["mean"].to_numpy())
        lo, hi = np.quantile(values, (0.05, 0.95), axis=0)
        simulated.append(pd.DataFrame({"lag": list(LAGS), "mean": np.mean(values, 0), "lo": lo, "hi": hi,
                                       "source": model}))
    out = [pd.concat(tables, ignore_index=True) for tables in (residual, simulated)]
    for table in out:
        table.insert(1, "separation_m", table["lag"] * STEP_M)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fits", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--models", nargs="+", default=["hmm", "mixture"])
    parser.add_argument("--codings", nargs="+", default=["full", "pooled", "null"])
    parser.add_argument("--data-root", type=Path, help="unwrap-data checkout (default: download the tracks)")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    effects = effects_table(args.fits, args.models, args.codings)
    effects.round(4).to_csv(args.out / "effects.csv", index=False)
    print(effects[effects["kind"] != "group"].round(3).to_string())
    print(effects[effects["kind"] == "group"].round(3).to_string())
    residual, simulated = autocorrelation_tables(args.fits, args.models, load_design(args.data_root))
    residual.round(4).to_csv(args.out / "residual_autocorrelation.csv", index=False)
    simulated.round(4).to_csv(args.out / "simulated_autocorrelation.csv", index=False)
    for table, by in ((residual, "model"), (simulated, "source")):
        print(table.pivot(index="separation_m", columns=by, values="mean").round(3).to_string())


if __name__ == "__main__":
    main()
