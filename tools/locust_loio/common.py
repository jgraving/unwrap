"""Shared pieces of the locust leave-one-individual-out scripts."""
import json
import os
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = Path(os.environ.get("LOCUST_LOIO_WORK", HERE / "work"))
FITTER = HERE / "fitter" / "target" / "release" / "locust_loio"
DATA_BIN = WORK / "data.bin"
DATA_NPZ = WORK / "data.npz"

# Candidate specifications: (name, mask over t_density, t_order, t_density:t_order,
# file stem used in jgraving/unwrap-data loio/locust_density_order/).
SPECS = [
    ("Density × Order", "111", "density_x_order"),
    ("Density + Order", "110", "density_plus_order"),
    ("Order", "010", "order"),
    ("Density", "100", "density"),
    ("Intercept-only", "000", "intercept_only"),
]
# Sampler settings shared by every fit (full-data and per fold).
TUNE, DRAWS, CHAINS, TARGET_ACCEPT = 1000, 1000, 4, 0.9
FULL_SEED = 7
N_NODES = 60          # Gauss-Hermite nodes for the held-out kappa offset


def load_data():
    """``y``, centred design ``Xc`` (n, 3), individual index ``g`` and their count."""
    d = np.load(DATA_NPZ)
    return d["y"], d["Xc"], d["g"].astype(int), int(d["g"].max()) + 1


def run_fit(holdout, mask, seed, out, *, draws=DRAWS):
    """Run the Rust fitter; returns its JSON report."""
    r = subprocess.run([str(FITTER), "sample", str(DATA_BIN), str(holdout), mask, str(TUNE),
                        str(draws), str(CHAINS), str(seed), str(TARGET_ACCEPT), str(out)],
                       capture_output=True, text=True, check=True)
    return json.loads(r.stdout)


def read_draws(path, n_groups, chains=CHAINS):
    """(chain, draw, dim) constrained draws: the mu intercept wrapped and sigma = softplus(u)."""
    dim = 9 + n_groups
    a = np.fromfile(path, dtype="<f8").reshape(chains, -1, dim).copy()
    a[..., 0] = np.arctan2(np.sin(a[..., 0]), np.cos(a[..., 0]))
    a[..., 8] = np.logaddexp(0.0, a[..., 8])
    return a


def population_predictors(draws, mask, Xc):
    """``mu`` and ``eta`` (S, n) without the individual offsets, and ``sigma`` (S,).

    A masked term is sampled from its prior and does not enter the prediction.
    ``Xc`` may be any subset of rows of the design.
    """
    m = np.array([int(c) for c in mask], float)
    p = draws.reshape(-1, draws.shape[-1])
    mu = p[:, [0]] + (p[:, 1:4] * m) @ Xc.T
    eta = p[:, [4]] + (p[:, 5:8] * m) @ Xc.T
    return mu, eta, p[:, 8]


def gate(draws):
    """Convergence gate over every parameter: R-hat <= 1.01, bulk ESS >= 400 and
    tail ESS (the smaller of the 5% and 95% quantile ESS) >= 400."""
    import arviz as az

    rhat, bulk, tail = [], [], []
    for j in range(draws.shape[-1]):
        x = draws[:, :, j]
        rhat.append(float(az.rhat(x)))
        bulk.append(float(az.ess(x)))
        tail.append(min(float(az.ess(x, method="quantile", prob=0.05)),
                        float(az.ess(x, method="quantile", prob=0.95))))
    rhat, bulk, tail = max(rhat), min(bulk), min(tail)
    return dict(max_rhat=rhat, min_ess_bulk=bulk, min_ess_tail=tail,
                ok=bool(rhat <= 1.01 and bulk >= 400 and tail >= 400))
