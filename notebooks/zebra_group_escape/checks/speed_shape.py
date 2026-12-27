"""Is a straight line enough for the effect of the zebra's own speed?

Answer: yes. Adding a squared term does not improve the prediction of a new
zebra (final model: ELPD -0.2, SE 2.8).

The study's models take the zebra's own speed as a straight line in ``SpeedZ``.
This script compares them with the variants that add ``SpeedSq`` and its
approach interaction (:data:`models.MODEL_VARIANTS`) and writes
``results/speed_shape.json``: the approach
decomposition and sampling gate of the final model in both forms, and the
leave-one-zebra-out ELPD of the squared minus the straight-line form for the
final model, "+ focal speed" and "+ neighbor distance". It samples nothing.

The straight-line models are the pinned main fits (:mod:`fit`). The squared
ones are read from the folders given with ``--fits`` and checked by SHA-256:

* ``zebra_masked5m_k3_log_lin_spread_Q2.nc``: ``fit_cache/`` of the
  unwrap-fits branch ``zebra-spread-check-fits``;
* ``zebra_masked5m_k3_log_lin_Q0.nc`` and ``_Q1.nc``: ``fit_cache/`` of
  unwrap-fits-archive. These two models have no alignment term, so they were
  not refitted when alignment became an angular spread.

    python notebooks/zebra_group_escape/checks/speed_shape.py --fits DIR [DIR ...] --out FILE
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

FINAL = "+ neighbor alignment"
QUADRATIC = " (quadratic speed)"
#: Unwrap commit the final model was sampled at, in both forms.
UNWRAP_COMMIT = "4d7c22a25c0ca7ccb1170c04e2566db282509844"
#: The fits with a squared speed term: ``model -> (file stem, SHA-256)``.
QUADRATIC_FITS = {
    "+ focal speed": ("zebra_masked5m_k3_log_lin_Q0",
             "8f9985b40b60f51275c28a288e06d1b3de696765adf145a27b99790486ecaed3"),
    "+ neighbor distance": ("zebra_masked5m_k3_log_lin_Q1",
                         "c1868c0bf0000dfc4e4b3fc9694840c7d6e8a630edd03a56c49a04fc1f32e455"),
    FINAL: ("zebra_masked5m_k3_log_lin_spread_Q2",
            "9f9c463b6363a430c34e77d898d02f9f7b7089354d8011b0d0e3279ea4829cdf"),
}
#: Names in the JSON of the factors of :func:`posthoc.approach_decomposition`.
FACTORS = {"Direct": "direct", "Indirect": "indirect", "Speed": "speed",
           "Neighbor distance": "neighbor_distance",
           "Neighbor alignment": "neighbor_alignment", "Total": "total"}
DESCRIPTION = (
    "Approach decomposition of the zebra heading concentration, linear (the main model) vs "
    "quadratic own speed (the sensitivity variant: SpeedSq and Approach:SpeedSq added). "
    "Statistic: posthoc.approach_decomposition(idata, df_steps) defaults, stat='density' "
    "(population predictive density of headings at the neighbor direction, heading 0, per "
    "radian), seed 0, 400 posterior draws, 800 step pairs, 8 simulated zebras, "
    "within='interventional'. Intervals are 90% HDIs. Neighbor alignment enters as the "
    "angular spread of the neighbors' headings. direct.mediators_at_pre = approach effect "
    "with all three mediators at the pre-approach step's values; direct.mediators_at_post = "
    "the same with them at the post-approach step's values; direct is their average.")
GROUP_LOO_DESCRIPTION = (
    "PSIS leave-one-zebra-out (posthoc.group_loo_comparison defaults, JAX backend): ELPD of the "
    "model with SpeedSq minus the same model with own speed as a straight line, summed over "
    "zebras; se from the paired per-zebra differences (sqrt(n) * sd); zebras_better = zebras "
    "the quadratic predicts better.")


def load_quadratic(name, folders):
    """The squared-speed fit of model ``name``, from the first folder that has it."""
    import arviz as az

    from unwrap import pinned

    stem, sha = QUADRATIC_FITS[name]
    path = next((p for d in folders if (p := Path(d) / f"{stem}.nc").exists()), None)
    if path is None:
        raise FileNotFoundError(f"{stem}.nc is in none of the --fits folders "
                                "(the docstring says where to get it)")
    if pinned.sha256(path) != sha:
        raise ValueError(f"{path.name} is not the expected fit (SHA-256 differs)")
    return az.from_netcdf(path)


def interval_record(mean, low, high):
    return {"mean": float(mean), "hdi90": [float(low), float(high)]}


def decomposition_record(name, fit_name, idata, df, backend=None):
    """Approach decomposition and sampling gate of one fit, as JSON values."""
    from zebra_group_escape import posthoc

    dec = posthoc.approach_decomposition(idata, df, backend=backend)
    levels, gate = dec["R"], posthoc.fit_gate(idata)
    rec = {"model": name, "fit": fit_name,
           "levels": {"pre": interval_record(*levels["pre"]), "post": interval_record(*levels["post"]),
                      "approach_on_mediators_pre": interval_record(*levels["direct"])}}
    for r in dec["contrib"].to_dict("records"):
        rec[FACTORS[r["factor"]]] = {**interval_record(r["mean"], r["lo"], r["hi"]),
                                     "share_of_total": float(r["share"])}
    # The direct effect is the average of the two orders.
    direct, at_pre = rec["direct"], levels["direct"][0] - levels["pre"][0]
    direct["mediators_at_pre"] = {"mean": float(at_pre)}
    direct["mediators_at_post"] = {"mean": float(2 * direct["mean"] - at_pre)}
    rec["gates"] = {"divergences": gate["divergences"], "max_r_hat": round(gate["max_r_hat"], 4),
                    "min_ess_bulk": round(gate["min_ess_bulk"])}
    return rec


def compare(folders, df, backend=None):
    """The whole comparison (see the module docstring) as a JSON-ready dict."""
    from zebra_group_escape import fit, posthoc
    from zebra_group_escape.checks.alignment_measure import elpd_difference

    quadratic = {name: load_quadratic(name, folders) for name in QUADRATIC_FITS}
    linear = {name: idata for name, (_, idata) in fit.fit_models(df, list(QUADRATIC_FITS)).items()}
    out = {"description": DESCRIPTION, "unwrap_commit": UNWRAP_COMMIT, "fits": {}}
    for name, stem, idata in ((FINAL, fit.fit_name(FINAL), linear[FINAL]),
                              (FINAL + QUADRATIC, QUADRATIC_FITS[FINAL][0], quadratic[FINAL])):
        out["fits"][name] = decomposition_record(name, stem, idata, df, backend)
    group_loo = {"description": GROUP_LOO_DESCRIPTION}
    for name in QUADRATIC_FITS:
        a, b = (posthoc.group_loo_comparison({name: (None, i)}, df).attrs["elpd_i"][name]
                for i in (quadratic[name], linear[name]))
        d = elpd_difference(a, b, df)
        group_loo[name] = {"delta_elpd": round(d["elpd"], 2), "se": round(d["se"], 2),
                      "zebras_better": d["zebras_better"], "zebras": d["zebras"]}
    out["loio_quadratic_minus_linear"] = group_loo
    return out


def main(argv=None):
    from zebra_group_escape import data

    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--fits", required=True, nargs="+", help="folders with the squared-speed fits")
    p.add_argument("--out", required=True, help="JSON file to write")
    p.add_argument("--data-root", default=None)
    p.add_argument("--backend", default=None, help="approach_decomposition backend")
    a = p.parse_args(argv)
    df = data.build_step_table(data_root=None if a.data_root is None else Path(a.data_root))
    text = json.dumps(compare(a.fits, df, a.backend), indent=2) + "\n"
    Path(a.out).write_text(text)
    print(text)


if __name__ == "__main__":
    main()
