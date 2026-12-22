"""Check: neighbor alignment as the 0 to 1 score or as an angular spread.

The angular spread of the neighbors' headings is the mean angular deviation
``sqrt(2 (1 - R))`` in radians, with ``R`` the 0 to 1 alignment score: 0 when
they are perfectly aligned and 1.41 (81 degrees) when they cancel out. It is
finite over the whole range of ``R``, so it needs neither a bound nor a log.
This script fits the final model once with it (standardized, with its sign
reversed so that larger is more aligned, as with the score) and compares it
with the pinned fit with the score on the same steps, with the same formulas,
priors, seed and sampler settings and the same code: sampling gate,
leave-one-zebra-out ELPD, posterior predictive checks, approach decomposition
and the curves against alignment.

    UNWRAP_PY_FIT_CACHE_DIR=DIR python notebooks/zebra_group_escape/spread_form.py --out OUT
"""
from __future__ import annotations

import argparse
import contextlib
import json
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from zebra_group_escape import data, fit, posthoc, response_curves, step_terms
from zebra_group_escape.alignment_form import MODEL, elpd_difference, summarise_fit

SCORE, SPREAD = "score", "spread"
CACHE_PREFIX = fit.CACHE_PREFIX.replace("_align01", "") + "_spread"


def angular_spread(alignment):
    """Mean angular deviation (radians) of headings with resultant length ``alignment``."""
    return np.sqrt(2.0 * (1.0 - np.minimum(np.asarray(alignment, float), 1.0)))


def spread_table(df):
    """The step table with ``AlignmentZ`` as the standardized, reversed spread."""
    v = -angular_spread(df["GroupAlignment"])
    return df.assign(AlignmentZ=(v - v.mean()) / v.std(ddof=1))


def _spread_to_z(df, alignment):
    """:func:`step_terms._alignment_to_z` for :func:`spread_table`."""
    v = -angular_spread(df["GroupAlignment"])
    z = df["AlignmentZ"].to_numpy(float)
    sd = float(np.std(v) / np.std(z))
    return (-angular_spread(alignment) - float(v.mean() - sd * z.mean())) / sd


@contextlib.contextmanager
def spread_curves():
    """Evaluate the response curves with the spread's standardization."""
    modules = (step_terms, response_curves, posthoc)
    saved = [m._alignment_to_z for m in modules]
    try:
        for m in modules:
            m._alignment_to_z = _spread_to_z
        yield
    finally:
        for m, f in zip(modules, saved):
            m._alignment_to_z = f


def write_curves(idata, df, out, tag):
    """The curves of the main figure against alignment, and the table at 0.6 and 0.8."""
    effects = posthoc.approach_effects(idata, df)
    pd.concat([pd.DataFrame(dict(zip(("alignment", "mean", "low", "high"), effects[kind][k])))
               .assign(quantity=name, period=k)
               for kind, name in (("density", "density"), ("curves", "resultant length"))
               for k in ("pre", "post")]).to_csv(out / f"curves_{tag}.csv", index=False)
    table = response_curves.resultant_length_table(idata, df)
    table.to_csv(out / f"resultant_length_{tag}.csv", index=False)
    return table.to_dict("records")


def main(argv=None):
    from unwrap import fit_cache

    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--out", required=True)
    p.add_argument("--data-root", default=None)
    a = p.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if fit_cache.enabled():
        raise SystemExit("unset UNWRAP_PY_FIT_CACHE: the fit with the score is read from its pin")

    df = data.build_zebra_step_table(data_root=None if a.data_root is None else Path(a.data_root))
    df_spread = spread_table(df)
    report, elpd = {"steps": len(df), "forms": {}}, {}
    score = fit.fit_models(df, [MODEL])[MODEL][1]
    report["forms"][SCORE], elpd[SCORE] = summarise_fit(score, df, out, SCORE)
    report["forms"][SCORE]["resultant_length"] = write_curves(score, df, out, SCORE)
    fit_cache.enable_for_refit()
    spread = fit.fit_models(df_spread, [MODEL], cache_prefix=CACHE_PREFIX)[MODEL][1]
    report["forms"][SPREAD], elpd[SPREAD] = summarise_fit(spread, df_spread, out, SPREAD)
    with spread_curves():
        report["forms"][SPREAD]["resultant_length"] = write_curves(spread, df_spread, out, SPREAD)
    report["spread_minus_score"] = elpd_difference(elpd[SPREAD], elpd[SCORE], df)
    pd.DataFrame(elpd).to_csv(out / "loio_elpd_i.csv", index_label="Track")
    (out / "spread_form.json").write_text(json.dumps(report, indent=2, default=float))
    print(json.dumps(report, indent=2, default=float))


if __name__ == "__main__":
    main()
