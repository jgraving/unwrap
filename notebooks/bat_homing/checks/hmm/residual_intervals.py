"""Residual autocorrelation of both models with intervals over bats.

``compare.py`` gives the interval over posterior draws, which is too narrow to see
because all 13,573 steps enter each draw. Here every posterior draw is combined with
a bootstrap sample of the bats, so the interval also covers which bats were tracked::

    python residual_intervals.py --fits fits --out results
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

import numpy as np
import pandas as pd

from bat_homing.checks.hmm.compare import LAGS, N_DRAWS, STEP_M, expected_vectors, thinned
from bat_homing.checks.hmm.steps import load_design
from unwrap.autocorrelation import Steps

N_BOOT = 10  # samples of the bats for each posterior draw


def individual_sums(design, expected, steps):
    """The products of residuals at each lag and the squared residuals, summed within
    each bat: ``(draws, bats, lags)`` and ``(draws, bats)``."""
    residual = np.exp(1j * np.asarray(design.y)) - expected
    member = np.eye(design.n_individuals)[np.asarray(design.individual)]
    products = [(residual[:, i] * residual[:, j].conj()).real @ member[i]
                for i, j in (steps.pairs(lag) for lag in LAGS)]
    return np.stack(products, -1), (np.abs(residual) ** 2) @ member


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fits", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, help="unwrap-data checkout (default: download the tracks)")
    args = parser.parse_args()
    design = load_design(args.data_root)
    steps = Steps(design.individual, design.sequence)
    tables = []
    for model in ("mixture", "hmm"):
        expected = expected_vectors(thinned(args.fits, model, N_DRAWS), design, model == "hmm")
        products, squares = individual_sums(design, expected, steps)
        # the same bats in both models
        counts = np.random.default_rng(1).multinomial(
            design.n_individuals, np.full(design.n_individuals, 1 / design.n_individuals), (N_DRAWS, N_BOOT))
        values = np.einsum("dbn,dnl->dbl", counts, products) / np.einsum("dbn,dn->db", counts, squares)[..., None]
        lo, hi = np.quantile(values.reshape(-1, len(LAGS)), (0.05, 0.95), axis=0)
        mean = (products.sum(1) / squares.sum(1)[:, None]).mean(0)
        tables.append(pd.DataFrame({"lag": list(LAGS), "separation_m": np.array(LAGS) * STEP_M,
                                    "mean": mean, "lo": lo, "hi": hi, "model": model}))
    table = pd.concat(tables).round(4)
    table.to_csv(args.out / "residual_autocorrelation_individuals.csv", index=False)
    print(table[table.lag.isin((1, 2, 5, 10, 30))].to_string(index=False))


if __name__ == "__main__":
    main()
