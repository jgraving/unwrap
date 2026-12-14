"""Split the zebra approach decomposition's speed factor into group and relative speed.

Runs :func:`posthoc.approach_decomposition` on the cached "+ neighbor
alignment" fits, with own speed as a quadratic (the paper's model) and as a
straight line, under three factor sets:

* ``combined``: speed as one factor (:data:`posthoc.DECOMPOSITION_FACTORS`,
  the paper's panel f);
* ``group_relative``: neighbor speed and the focal zebra's speed relative to
  its neighbors (:data:`posthoc.SPEED_SPLIT_FACTORS`);
* ``own_neighbor``: focal and neighbor speed, each moved alone
  (:data:`posthoc.OWN_NEIGHBOR_FACTORS`).

The fits are only read, never refitted: a miss stops the script. The
linear-speed fit is not pinned, so run with ``UNWRAP_PY_FIT_CACHE=1`` and the
development fit cache that holds it.

    python -m zebra_group_escape.speed_split --out OUTDIR [--backend jax]

(run from ``notebooks/``). Writes ``speed_split.json`` (one table per speed
form and factor set) and draft panels ``panel_f_group_relative*.png/pdf``.
"""
import argparse
import json
from pathlib import Path

from . import data, fit, plots, posthoc

FACTOR_SETS = {"combined": posthoc.DECOMPOSITION_FACTORS,
               "group_relative": posthoc.SPEED_SPLIT_FACTORS,
               "own_neighbor": posthoc.OWN_NEIGHBOR_FACTORS}
SPEED_FORMS = {"quadratic": "+ neighbor alignment",
               "linear": "+ neighbor alignment (linear speed)"}


def _cached_fit(name, df):
    def refuse(*args, **kwargs):
        raise RuntimeError(f"no cached fit for {name!r}; not refitting")
    return fit.load_or_fit(fit.fit_name(name), refuse, meta=fit.fit_meta(name, df),
                           data=df, label=f"zebra {name}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--backend", default=None)
    args = ap.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    df = data.build_zebra_step_table()
    results = {}
    for form, name in SPEED_FORMS.items():
        idata = _cached_fit(name, df)
        results[form] = {}
        for label, factors in FACTOR_SETS.items():
            dec = posthoc.approach_decomposition(idata, df, factors=factors,
                                                 backend=args.backend)
            results[form][label] = dec["contrib"].to_dict(orient="records")
            print(f"\n{form} / {label}\n{dec['contrib'].round(3).to_string(index=False)}")
            if label == "group_relative":
                plots.plot_approach_decomposition(
                    dec, save_path=str(args.out / f"panel_f_group_relative_{form}.pdf"))
    (args.out / "speed_split.json").write_text(json.dumps(results, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
