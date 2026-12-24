"""Can the between-beetle direction prior be weaker when both conditions are pooled?

The beetles' directions are pooled with a von Mises population whose
concentration has the prior LogNormal(log 30, 0.5). This check gives it a weak
prior, LogNormal(log 5, 1), in two models that pool the directions with the
light off as well as on:

* ``pooled``: the comparison model of the study
  (:func:`models.pooled_offsets_model`);
* ``cell_means``: the same with a separate population direction for each
  condition, instead of a light-off direction plus a light effect.

Answer: no. Neither fit converges (``results/direction_prior.csv``). The study
therefore keeps the tighter prior, and leaves the light-off directions
unpooled, which predicts a new beetle better (jgraving/unwrap#523).

The original runs came from development scripts on the branch of
jgraving/unwrap#523 (commits 5fa0d1aa and 432a2227), and their draws were not
kept. This script rebuilds the same two models. Without ``--refit`` it only
builds and prints them::

    python notebooks/beetle_light_pollution/checks/direction_prior.py [--refit DIR]

``--refit DIR`` samples them, saves the fits and the table in ``DIR``. Run it
on a compute machine.
"""
import argparse
from pathlib import Path
import sys

import bambi as bmb
import pandas as pd

STUDY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STUDY.parent))

from unwrap.diagnostics import circular_summary  # noqa: E402
from unwrap.link.bambi import LINKS  # noqa: E402

from beetle_light_pollution import data, fit, models  # noqa: E402

#: Median and log-scale SD of the weak prior on the between-beetle
#: concentration of directions (the study uses 30 and 0.5).
WEAK = (5, 1.0)


def pooled(df):
    priors = models.pooled_offsets_priors()
    for term in ("off|Individual", "on|Individual"):
        priors[term] = models._direction_offsets(*WEAK)
    return _model("HeadingRadians ~ Light + (0 + off|Individual) + (0 + on|Individual)",
                  priors, df)


def cell_means(df):
    priors = {
        "off": models._uniform_direction(),
        "on": models._uniform_direction(),
        "off|Individual": models._direction_offsets(*WEAK),
        "on|Individual": models._direction_offsets(*WEAK),
        "kappa": models._concentration_priors(),
    }
    return _model("HeadingRadians ~ 0 + off + on + (0 + off|Individual) + (0 + on|Individual)",
                  priors, df)


def _model(direction, priors, df):
    return bmb.Model(
        bmb.Formula(direction, "kappa ~ Light + (1 + Light|Individual)"),
        models.with_condition_indicators(df), family="vonmises", priors=priors,
        link={"mu": "identity", "kappa": LINKS["softplus"]},
        noncentered=False, center_predictors=False, dropna=True)


MODELS = {"pooled": pooled, "cell_means": cell_means}


def sampling(idata):
    """Divergences, maximum R-hat and minimum ESS over every parameter."""
    names = list(idata.posterior.data_vars)
    angles = [v for v in names
              if v in ("Intercept", "Light", "off", "on", "off|Individual", "on|Individual")]
    s = circular_summary(idata, var_names=names, circ_var_names=angles)
    return {"divergences": int(idata.sample_stats["diverging"].sum()),
            "max_rhat": s["r_hat"].max(), "min_ess_bulk": s["ess_bulk"].min(),
            "min_ess_tail": s["ess_tail"].min()}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--refit", type=Path, metavar="DIR", help="sample the two models")
    parser.add_argument("--data-root")
    args = parser.parse_args(argv)
    df = data.load_beetle_model_table(data_root=args.data_root)
    rows = []
    for name, build in MODELS.items():
        model = build(df)
        print(name, model, sep="\n", flush=True)
        if args.refit:
            args.refit.mkdir(parents=True, exist_ok=True)
            idata = model.fit(**fit.TREATMENT_SAMPLER, random_seed=fit.SEED, progressbar=False)
            idata.to_netcdf(args.refit / f"beetles_direction_prior_{name}.nc")
            rows.append({"model": name, **sampling(idata)})
    if rows:
        table = pd.DataFrame(rows).round(4)
        print(table.to_string(index=False))
        table.to_csv(args.refit / "direction_prior.csv", index=False)


if __name__ == "__main__":
    main()
