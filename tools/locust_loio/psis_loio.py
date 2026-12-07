"""PSIS leave-one-individual-out from one full-data fit per specification.

For each specification: fit all 444 individuals once (seed 7, the same
sampler settings as the exact folds), check the convergence gate, then score
every individual with ``unwrap.inference.loo_group_marginal``: its
concentration offset is integrated over Normal(0, sigma) by 60-node
Gauss-Hermite quadrature and PSIS reweights the full-data posterior. Writes
``psis_<stem>.csv`` (one row per individual: ``elpd_psis``, ``pareto_k``) and
``psis_fits.json`` (gate and divergences of each full fit) to
``$LOCUST_LOIO_WORK``. About a minute per specification on 4 cores.

Usage: python tools/locust_loio/psis_loio.py
"""
import json

import arviz as az
import numpy as np
import pandas as pd

from common import FULL_SEED, N_NODES, SPECS, WORK, gate, load_data, population_predictors, \
    read_draws, run_fit
from unwrap.inference import loo_group_marginal


def main():
    y, Xc, g, G = load_data()
    meta = np.load(WORK / "data.npz", allow_pickle=False)
    fits = {}
    for name, mask, stem in SPECS:
        out = WORK / f"full_{mask}.bin"
        report = run_fit(-1, mask, FULL_SEED, out)
        draws = read_draws(out, G)
        gt = gate(draws)
        gt["divergences"] = int(sum(report["divergences"]))
        fits[name] = dict(mask=mask, seed=FULL_SEED, **gt)
        print(f"{name}: {gt}", flush=True)
        mu, eta, sigma = population_predictors(draws, mask, Xc)
        nc, nd = draws.shape[:2]
        idata = az.from_dict({"posterior": {"sigma": sigma.reshape(nc, nd)}})
        res = loo_group_marginal(idata, g, mu=mu, eta=eta, y=y, concentration_sigma="sigma",
                                 n_nodes=N_NODES)
        del mu, eta
        print(f"  {res}", flush=True)
        pd.DataFrame({"animal": res.groups, "animal_id": meta["animal_id"][res.groups],
                      "n_headings": meta["n_headings"][res.groups],
                      "elpd_psis": res.elpd_i, "pareto_k": res.pareto_k}) \
            .to_csv(WORK / f"psis_{stem}.csv", index=False)
    (WORK / "psis_fits.json").write_text(json.dumps(fits, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
