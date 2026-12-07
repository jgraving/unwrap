"""Model-selection table for Figure 5f: PSIS-LOIO with exact refits where k > 0.7.

Reads ``psis_<stem>.csv`` and ``psis_fits.json`` (psis_loio.py) and the
exact per-individual results ``loio_<stem>.csv`` (exact_loio.py, or the
published copies in jgraving/unwrap-data ``loio/locust_density_order/``,
found through ``--exact-dir``). Individuals with Pareto k > 0.7 get their
exact refit score (``GroupLOO.with_exact``). Writes, to ``--out`` (default
``notebooks/assets/locust_density_order/``):

* ``selection_methods.csv``: PSIS-LOIO and exact LOIO for every specification;
* ``psis_loio_selection.json``: the Figure 5f input;
* ``psis_vs_exact.csv``: per specification, the largest |PSIS - exact|
  over individuals with k <= 0.7.

Usage: python tools/locust_loio/selection.py [--exact-dir DIR] [--out DIR]
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from common import FULL_SEED, HERE, SPECS, WORK
from unwrap.inference import GroupLOO, compare_group_loo

THRESHOLD = 0.7


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exact-dir", type=Path, default=WORK)
    ap.add_argument("--out", type=Path,
                    default=HERE.parents[1] / "notebooks" / "assets" / "locust_density_order")
    a = ap.parse_args()
    fits = json.loads((WORK / "psis_fits.json").read_text())

    psis, exact, check = {}, {}, []
    for name, mask, stem in SPECS:
        p = pd.read_csv(WORK / f"psis_{stem}.csv")
        e = pd.read_csv(a.exact_dir / f"loio_{stem}.csv").set_index("animal").loc[p.animal]
        assert e["ok"].all(), f"{name}: an exact fold failed its gate"
        res = GroupLOO(p.elpd_psis, p.pareto_k, p.animal, None, None, THRESHOLD)
        need = res.needs_refit
        psis[name] = res.with_exact(e.loc[need, "elpd_loio"].to_dict())
        exact[name] = GroupLOO(e.elpd_loio, np.zeros(len(e)), p.animal, None, None, THRESHOLD,
                               exact=np.ones(len(e), bool))
        good = p.pareto_k.to_numpy() <= THRESHOLD
        diff = np.abs(p.elpd_psis.to_numpy() - e.elpd_loio.to_numpy())[good]
        check.append(dict(name=name, mask=mask, n_k_le_0_7=int(good.sum()),
                          max_abs_diff=float(diff.max()), n_refit=int(len(need))))

    tables = {"psis_loio": compare_group_loo(psis), "exact_loio": compare_group_loo(exact)}
    masks = {n: m for n, m, _ in SPECS}
    rows = []
    for method, t in tables.items():
        t = t.set_index("model")
        for name, mask, _ in SPECS:
            r = t.loc[name]
            k = psis[name].pareto_k
            rows.append(dict(method=method, name=name, mask=mask, has_order=mask[1] == "1",
                             elpd=round(r.elpd, 4), delta=round(r.delta_elpd, 4),
                             se=round(r.se_delta, 4), n=len(k),
                             n_pareto_k_gt_0_7=int(np.sum(k > THRESHOLD)) if method == "psis_loio"
                             else pd.NA,
                             pareto_k_max=round(float(k.max()), 4) if method == "psis_loio"
                             else None))
    a.out.mkdir(parents=True, exist_ok=True)
    rows = pd.DataFrame(rows).astype({"n_pareto_k_gt_0_7": "Int64"})
    rows.to_csv(a.out / "selection_methods.csv", index=False)
    pd.DataFrame(check).to_csv(a.out / "psis_vs_exact.csv", index=False)

    tp, te = tables["psis_loio"].set_index("model"), tables["exact_loio"].set_index("model")
    best = tables["psis_loio"].model.iloc[0]
    gates = [fits[n] for n, _, _ in SPECS]
    models = [dict(name=n, elpd=round(tp.loc[n, "elpd"], 4), delta=round(tp.loc[n, "delta_elpd"], 4),
                   se=round(tp.loc[n, "se_delta"], 4),
                   pareto_k_max=round(float(psis[n].pareto_k.max()), 4),
                   n_refit=int(psis[n].exact.sum()), best=best, has_order=masks[n][1] == "1",
                   exact_elpd=round(te.loc[n, "elpd"], 4),
                   exact_delta=round(te.loc[n, "delta_elpd"], 4),
                   exact_se=round(te.loc[n, "se_delta"], 4))
              for n, _, _ in SPECS]
    out = {
        "source_repository": "jgraving/unwrap",
        "source_path": "tools/locust_loio/",
        "basis": ("PSIS leave-one-individual-out from one gated full fit per specification of "
                  "the step-level hierarchical model (444 individuals, 23,740 headings), with "
                  "unwrap.inference.loo_group_marginal. Each held-out individual's concentration "
                  "random intercept is integrated over N(0, sigma^2) with 60-node Gauss-Hermite "
                  f"quadrature. Individuals with Pareto k > {THRESHOLD} are scored by exact "
                  "refits instead (n_refit)."),
        "fits": (f"nuts-rs low-rank mass matrix, 4 chains x (1000 tune + 1000 draws), "
                 f"target_accept 0.9, seed {FULL_SEED}; all 453 parameters R-hat <= "
                 f"{np.ceil(max(g['max_rhat'] for g in gates) * 1000) / 1000:.3f}, bulk ESS >= "
                 f"{np.floor(min(g['min_ess_bulk'] for g in gates)):.0f}, tail ESS >= "
                 f"{np.floor(min(g['min_ess_tail'] for g in gates)):.0f}, "
                 f"{sum(g['divergences'] for g in gates)} divergences"),
        "models": models,
        "exact_basis": ("Exact leave-one-individual-out: 444 refits per specification of the "
                        "same model, every refit R-hat <= 1.01, bulk/tail ESS >= 400, 0 "
                        "divergences (jgraving/unwrap-data loio/locust_density_order/)"),
    }
    (a.out / "psis_loio_selection.json").write_text(json.dumps(out, indent=2, ensure_ascii=False)
                                                    + "\n")
    print(rows.to_string(index=False))
    print(pd.DataFrame(check).to_string(index=False))


if __name__ == "__main__":
    main()
