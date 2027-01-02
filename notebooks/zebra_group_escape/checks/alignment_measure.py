"""How should the model measure how well the neighbors are aligned?

Answer: as the angular spread of their headings. It predicts a held-out zebra better
than the 0 to 1 alignment score (ELPD +57, SE 12, better for 48 of 59 zebras)
and fits the poorly aligned steps after the approach better. The approach
decomposition is nearly the same.

The study's final model takes neighbor alignment as the angular spread of the
neighbors' headings, ``sqrt(2 (1 - R))`` (:func:`data.alignment_predictor`),
with ``R`` the 0 to 1 alignment score. This script compares it with the pinned
fit of the same model with ``R`` itself on the same steps, with the same code:
sampling gate, leave-one-zebra-out ELPD, posterior predictive checks and the
approach decomposition. Both fits have the same formulas, priors, seed and
sampler settings.

    python notebooks/zebra_group_escape/checks/alignment_measure.py --out OUT
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

MODEL = "+ neighbor alignment"
SPREAD, SCORE = "spread", "score"
#: Pinned fit with the 0 to 1 score (unwrap-fits, ``fit_cache/``), sampled at
#: unwrap 7088b2a.
SCORE_FIT = "zebra_masked5m_k3_log_lin_align01_M2"
SCORE_REVISION = "61e8eda939218ffea5aebfc3665dfe34bd6d601a"
SCORE_SHA256 = "75a416c37311aeccbd749a42261da43bb53cce8688e84e7df64b707a2bd0abbc"


def score_table(df):
    """The step table with ``AlignmentZ`` as the standardized 0 to 1 score."""
    a = df["GroupAlignment"]
    return df.assign(AlignmentZ=(a - a.mean()) / a.std())


def summarise_fit(idata, table, out, tag, backend=None):
    """One fit of :data:`MODEL` on ``table``: ``(summary, elpd_i)``.

    The sampling gate, leave-one-zebra-out ELPD, posterior predictive checks
    and approach decomposition, with the study's own code. The tables are
    written to ``out`` with the suffix ``tag``. ``backend`` is the
    decomposition's (:func:`posthoc.approach_decomposition`).
    """
    from zebra_group_escape import posthoc

    group_loo = posthoc.group_loo_comparison({MODEL: (None, idata)}, table)
    elpd = group_loo.attrs["elpd_i"][MODEL]
    k = group_loo.attrs["pareto_k"][MODEL]
    pop, ind = posthoc.ppc_stats(idata, table, statistic="resultant_length")
    thirds = posthoc.ppc_individual_alignment(idata, table, statistic="resultant_length")
    dec = posthoc.approach_decomposition(idata, table, backend=backend)
    pop.to_csv(out / f"ppc_population_{tag}.csv", index=False)
    ind.to_csv(out / f"ppc_individual_{tag}.csv", index=False)
    thirds.to_csv(out / f"ppc_thirds_{tag}.csv", index=False)
    dec["contrib"].to_csv(out / f"decomposition_{tag}.csv", index=False)
    inside = lambda t: ((t["observed"] >= t["ppc_low"]) & (t["observed"] <= t["ppc_high"]))
    post = idata.posterior
    return {
        "gate": posthoc.fit_gate(idata),
        "elpd_loio": float(elpd.sum()),
        "max_pareto_k": float(k.max()), "zebras_k_over_0.7": list(k.index[k > 0.7]),
        "ppc_bins_outside": pop.loc[~inside(pop), ["Condition", "alignment", "observed",
                                                   "ppc_low", "ppc_high"]].to_dict("records"),
        "ppc_median_gap": (pop["ppc_mean"] - pop["observed"]).abs()
            .groupby(pop["Condition"]).median().to_dict(),
        "ppc_zebra_periods_inside": [int(inside(ind).sum()), len(ind)],
        "ppc_zebra_thirds_inside": float(thirds["inside"].mean()),
        "density_pre_post": dec["R"],
        "decomposition": dec["contrib"].to_dict("records"),
        "kappa_coefficients": {
            v: [float(post[v].mean()), *np.quantile(post[v], [0.05, 0.95]).tolist()]
            for v in post.data_vars if v.startswith("kappa_") and post[v].ndim == 2}}, elpd


def elpd_difference(a, b, df):
    """Paired leave-one-zebra-out difference ``a - b``, in total and by flight."""
    from unwrap.loo import compare_elpd

    total = compare_elpd({"a": a, "b": b}, reference="b").set_index("model").loc["a"]
    flight = df.groupby("Track", observed=True)["Observation"].first().astype(str)
    flight.index = flight.index.astype(str)
    return {"elpd": float(total["delta_elpd"]), "se": float(total["se_delta"]),
            "zebras_better": int(total["n_better"]), "zebras": int(total["n"]),
            "by_flight": (a - b).groupby(flight.reindex(a.index)).sum().to_dict()}


def main(argv=None):
    import arviz as az

    from unwrap import pinned
    from zebra_group_escape import data, fit

    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--out", required=True)
    p.add_argument("--data-root", default=None)
    a = p.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    df = data.build_step_table(data_root=None if a.data_root is None else Path(a.data_root))
    spread = fit.fit_models(df, [MODEL])[MODEL][1]
    root = pinned.fetch(Path.home() / ".cache" / "unwrap-fits" / SCORE_REVISION,
                        {f"fit_cache/{SCORE_FIT}.nc": SCORE_SHA256}, SCORE_REVISION,
                        download=True, repo=pinned.FITS_REPO)
    score = az.from_netcdf(root / "fit_cache" / f"{SCORE_FIT}.nc")

    report, elpd = {"steps": len(df), "forms": {}}, {}
    for tag, idata, table in ((SPREAD, spread, df), (SCORE, score, score_table(df))):
        report["forms"][tag], elpd[tag] = summarise_fit(idata, table, out, tag)
    report["spread_minus_score"] = elpd_difference(elpd[SPREAD], elpd[SCORE], df)
    pd.DataFrame(elpd).to_csv(out / "loio_elpd_i.csv", index_label="Track")
    (out / "alignment_measure.json").write_text(json.dumps(report, indent=2, default=float))
    print(json.dumps(report, indent=2, default=float))


if __name__ == "__main__":
    main()
