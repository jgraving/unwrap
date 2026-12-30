"""Known parameters recovered from simulated bats.

    python fit.py --out fits --simulated 1
    python fit.py --out fits --simulated 1 --model mixture
    python recovery.py --fits fits --seeds 1 2 3 --out results

Each simulated data set has the bats, treatments and sequences of the real one, with
headings from the HMM at :data:`TRUTH`.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

import numpy as np
import pandas as pd

#: Values near the published mixture's estimates, with states that last (rho about 0.9)
#: and a treatment effect on every parameter.
TRUTH = {
    "mu0": 0.0, "mu_treat": np.array([0.15, -0.2, -0.1]), "mu_tag_kappa": 8.0,
    "eta_kappa0": 4.0, "kappa_treat": np.array([-0.9, -0.6, -1.5]), "sigma_kappa_tag": 1.2,
    "logit_p0": 1.5, "beta_treat": np.array([-0.5, 0.0, 0.5]), "sigma_p_tag": 0.8,
    "logit_rho0": 2.2, "rho_treat": np.array([0.5, 0.0, -0.5]), "sigma_rho_tag": 0.5,
}


def simulated_individuals(design, seed):
    """``design`` with simulated headings, and the true value of every parameter."""
    from bat_homing.checks.hmm import model as m

    rng = np.random.default_rng(seed)
    truth = dict(TRUTH, mu_tag=rng.vonmises(0, TRUTH["mu_tag_kappa"], design.n_individuals),
                 **{m.OFFSETS[k]: rng.standard_normal(design.n_individuals) for k in ("kappa", "w", "rho")})
    individuals = m.individual_parameters({k: np.asarray(v)[None] for k, v in truth.items()}, design)
    y, _ = m.simulate(design, individuals["mu"][0], np.logaddexp(0, individuals["eta_kappa"][0]),
                      *(1 / (1 + np.exp(-individuals[k][0])) for k in ("logit_w", "logit_rho")), rng)
    return design.with_headings(y), truth


def recovery_table(fits, seeds, design):
    """The true value, and the posterior mean and 90% interval of each parameter."""
    import xarray as xr

    from bat_homing.checks.hmm.fit import fit_name

    rows = []
    for seed in seeds:
        _, truth = simulated_individuals(design, seed)
        for model in ("hmm", "mixture"):
            path = Path(fits) / f"{fit_name(model, simulated=seed)}.nc"
            if not path.exists():
                continue
            post = xr.open_dataset(path, group="posterior")
            for name in post.data_vars:
                draws = post[name].values.reshape(-1, *post[name].shape[2:])
                angle = name in ("mu0", "mu_treat", "mu_tag")
                for k, (true, x) in enumerate(zip(np.atleast_1d(truth[name]),
                                                  draws.reshape(len(draws), -1).T)):
                    if angle:  # as deviations from the truth, on the circle
                        x = true + np.angle(np.exp(1j * (x - true)))
                    lo, hi = np.quantile(x, (0.05, 0.95))
                    rows.append({"seed": seed, "model": model, "parameter": name, "element": k,
                                 "true": true, "mean": x.mean(), "lo": lo, "hi": hi,
                                 "covered": lo <= true <= hi})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    from bat_homing.checks.hmm.steps import load_design

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fits", type=Path, required=True)
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, help="unwrap-data checkout (default: download the tracks)")
    args = parser.parse_args()
    table = recovery_table(args.fits, args.seeds, load_design(args.data_root))
    args.out.mkdir(parents=True, exist_ok=True)
    table.round(4).to_csv(args.out / "recovery.csv", index=False)
    population = table[~table["parameter"].str.endswith("_tag") | table["parameter"].str.startswith("sigma")]
    print(population.round(2).to_string())
    print(table.assign(width=table["hi"] - table["lo"], error=table["mean"] - table["true"])
          .groupby(["model", "parameter"]).agg(covered=("covered", "mean"), n=("covered", "size"),
                                               error=("error", "mean"), width=("width", "mean")).round(3))
