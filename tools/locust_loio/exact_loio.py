"""Exact leave-one-individual-out: one gated refit per held-out individual.

Each fold refits the model without individual i (seed 1000 + i) and scores
i's headings with ``unwrap.inference.group_marginal_log_likelihood`` (its
concentration offset integrated over Normal(0, sigma), 60-node
Gauss-Hermite) and ``heldout_elpd``. Gate per fold over all 453
parameters: R-hat <= 1.01, bulk and tail ESS >= 400, 0 divergences. A
failing fold is refit once with seed 50000 + i and 2000 draws, and ``ok``
records the final result.

Writes ``loio_<stem>.csv`` to ``$LOCUST_LOIO_WORK``, the per-individual
files published in jgraving/unwrap-data ``loio/locust_density_order/``.
Finished folds are skipped on restart. Each worker runs one fold with 4
chain threads; the published run used 16 cores (4 workers) for about 5 h
over the five specifications.

Usage: python tools/locust_loio/exact_loio.py [--workers N] [--specs 111,010,...]
"""
import argparse
import multiprocessing as mp
import os
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

from common import N_NODES, SPECS, WORK, gate, load_data, population_predictors, read_draws, \
    run_fit
from unwrap.inference import group_marginal_log_likelihood, heldout_elpd

COLUMNS = ["animal", "animal_id", "fname", "density", "order", "n_headings", "elpd_loio",
           "fit_seconds", "divergences", "max_rhat", "min_ess_bulk", "min_ess_tail", "attempt",
           "ok"]


def heldout_score(draws, mask, i):
    y, Xc, g, _ = load_data()
    rows = g == i
    mu, eta, sigma = population_predictors(draws, mask, Xc[rows])
    ll, _ = group_marginal_log_likelihood(y[rows], g[rows], mu, eta,
                                          concentration_sigma=sigma, n_nodes=N_NODES)
    return heldout_elpd(ll[:, 0])


def run_fold(i, mask, n_groups):
    fd, out = tempfile.mkstemp(suffix=".bin")
    os.close(fd)
    try:
        for attempt, seed, draws in ((1, 1000 + i, 1000), (2, 50000 + i, 2000)):
            report = run_fit(i, mask, seed, out, draws=draws)
            d = read_draws(out, n_groups)
            gt = gate(d)
            gt["divergences"] = int(sum(report["divergences"]))
            gt["ok"] = bool(gt["ok"] and gt["divergences"] == 0)
            if gt["ok"]:
                break
        elpd = heldout_score(d, mask, i)
    finally:
        os.remove(out)
    return dict(animal=i, elpd_loio=elpd, fit_seconds=report["seconds"], attempt=attempt, **gt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) // 4))
    ap.add_argument("--specs", default=",".join(m for _, m, _ in SPECS))
    a = ap.parse_args()
    _, _, _, G = load_data()
    meta = np.load(WORK / "data.npz")
    for name, mask, stem in SPECS:
        if mask not in a.specs.split(","):
            continue
        fn = WORK / f"loio_{stem}.csv"
        done = {int(r.animal): r._asdict() for r in pd.read_csv(fn).itertuples(index=False)} \
            if fn.exists() else {}
        todo = [i for i in range(G) if i not in done]
        print(f"{name}: {len(done)} done, {len(todo)} to run, {a.workers} workers", flush=True)
        t0 = time.time()
        with ProcessPoolExecutor(a.workers, mp_context=mp.get_context("spawn")) as ex:
            futs = [ex.submit(run_fold, i, mask, G) for i in todo]
            for n, f in enumerate(as_completed(futs), 1):
                r = f.result()
                i = r["animal"]
                r.update(animal_id=meta["animal_id"][i], fname=meta["fname"][i],
                         density=meta["density"][i], order=meta["order"][i],
                         n_headings=int(meta["n_headings"][i]))
                done[i] = r
                pd.DataFrame([done[k] for k in sorted(done)])[COLUMNS].to_csv(fn, index=False)
                if not r["ok"]:
                    print(f"  fold {i} failed the gate: {r}", flush=True)
                if n % 25 == 0:
                    print(f"  {name} {len(done)}/{G} {round(time.time() - t0)} s", flush=True)
        res = pd.DataFrame([done[k] for k in sorted(done)])
        print(f"{name}: elpd {res.elpd_loio.sum():.2f}, failed {int((~res.ok).sum())}, "
              f"retried {int((res.attempt == 2).sum())}", flush=True)


if __name__ == "__main__":
    main()
