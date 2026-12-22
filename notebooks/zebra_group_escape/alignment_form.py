"""Check: neighbor alignment as the 0 to 1 score or as a log concentration.

The study's final model takes neighbor alignment as the 0 to 1 score
(``AlignmentZ`` in :func:`data.build_zebra_step_table`, a straight line on
log kappa). Earlier fits used the log of the von Mises concentration it
implies, ``log A^-1(R)``, which goes to infinity as ``R`` goes to 1 and so
needed an upper bound, 0.99. This script fits (or reads) the final model with
the 0 to 1 score and compares it with the pinned fit of the earlier form on
the same steps, with the same code: sampling gate, leave-one-zebra-out ELPD,
posterior predictive checks and the approach decomposition.

    UNWRAP_PY_FIT_CACHE_DIR=DIR python notebooks/zebra_group_escape/alignment_form.py --out OUT
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

MODEL = "+ neighbor alignment"
SCORE, LOG = "0 to 1 score", "log concentration, bounded at 0.99"
#: Pinned fit of the earlier form (unwrap-fits, ``fit_cache/``) and its bound.
EARLIER = "zebra_masked5m_k3_log_lin_M2"
EARLIER_REVISION = "09e686cf130356d34f2d95b5b2e31eaa21b964c4"
EARLIER_SHA256 = "6435077b90ee88a32d2f3e452e9f079b0e77c73fad7b476d85fb1d766359ca98"
EARLIER_CLIP = (1e-3, 0.99)


def earlier_table(df):
    """The step table with ``AlignmentZ`` as the earlier fits had it."""
    from unwrap.circular import vonmises_kappa_from_R

    v = np.log(vonmises_kappa_from_R(
        np.clip(df["GroupAlignment"].to_numpy(float), *EARLIER_CLIP)))
    return df.assign(AlignmentZ=(v - v.mean()) / v.std(ddof=1))


def summarise_fit(idata, table, out, tag, backend=None):
    """One fit of :data:`MODEL` on ``table``: ``(summary, elpd_i)``.

    The sampling gate, leave-one-zebra-out ELPD, posterior predictive checks
    and approach decomposition, with the study's own code. The tables are
    written to ``out`` with the suffix ``tag``. ``backend`` is the
    decomposition's (:func:`posthoc.approach_decomposition`).
    """
    from zebra_group_escape import posthoc

    loio = posthoc.loio_comparison({MODEL: (None, idata)}, table)
    elpd = loio.attrs["elpd_i"][MODEL]
    k = loio.attrs["pareto_k"][MODEL]
    pop, ind = posthoc.ppc_stats(idata, table)
    thirds = posthoc.ppc_individual_alignment(idata, table)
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
    d = a - b
    flight = df.groupby("Track", observed=True)["Observation"].first().astype(str)
    flight.index = flight.index.astype(str)
    return {"elpd": float(d.sum()), "se": float(np.sqrt(len(d)) * d.std(ddof=1)),
            "zebras_better": int((d > 0).sum()), "zebras": len(d),
            "by_flight": d.groupby(flight.reindex(d.index)).sum().to_dict()}


def main(argv=None):
    import arviz as az

    from unwrap import fit_cache, pinned
    from zebra_group_escape import data, fit

    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--out", required=True)
    p.add_argument("--data-root", default=None)
    a = p.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    fit_cache.enable_for_refit()
    df = data.build_zebra_step_table(data_root=None if a.data_root is None else Path(a.data_root))
    df_log = earlier_table(df)
    root = pinned.fetch(Path.home() / ".cache" / "unwrap-fits" / EARLIER_REVISION,
                        {f"fit_cache/{EARLIER}.nc": EARLIER_SHA256}, EARLIER_REVISION,
                        download=True, repo=pinned.FITS_REPO)
    earlier = az.from_netcdf(root / "fit_cache" / f"{EARLIER}.nc")
    score = fit.fit_models(df, [MODEL])[MODEL][1]

    al = df["GroupAlignment"]
    report = {"steps": len(df), "alignment_mean": float(al.mean()), "alignment_sd": float(al.std()),
              "share_above_0.99": float((al > EARLIER_CLIP[1]).mean()), "forms": {}}
    elpd = {}
    for label, idata, table, tag in ((SCORE, score, df, "score"), (LOG, earlier, df_log, "log")):
        report["forms"][label], elpd[label] = summarise_fit(idata, table, out, tag)
    report["score_minus_log"] = elpd_difference(elpd[SCORE], elpd[LOG], df)
    pd.DataFrame(elpd).to_csv(out / "loio_elpd_i.csv", index_label="Track")
    (out / "alignment_form.json").write_text(json.dumps(report, indent=2, default=float))
    print(json.dumps(report, indent=2, default=float))


if __name__ == "__main__":
    main()
