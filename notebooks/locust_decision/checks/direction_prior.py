"""Can the prior on the agreement between locusts' directions be wider?

The locusts' directions vary around the population's with a concentration that
has a ``LogNormal(log 30, 0.1)`` prior, which keeps them close together. This
check fits the two models with wider priors: SDs of 0.3 and 0.5 on the log
scale instead of 0.1.

Answer: yes for the one-direction model, and the comparison of the two models
depends on it. With the study's SD of 0.1 the one-direction model does not
converge (R-hat 1.54), and its fit is worse than it has to be, because the prior
holds the locusts' directions closer together than one direction per locust
needs. With an SD of 0.3 both models pass every sampling check, and two
directions predict better by 142 ELPD (SE 28 over locusts, better for 40 of 51).
Their directions are the same as with the study's prior, -87 and 80 degrees, and
the wider prior also predicts better (ELPD +12.9, SE 6.2 over locusts). With an
SD of 0.5 the difference is the same, but both fits narrowly miss the checks
(R-hat 1.035 with two directions, 4 divergences with one).

Read the saved fits and rewrite ``results/direction_prior.csv``::

    python notebooks/locust_decision/checks/direction_prior.py

``--refit DIR`` samples the models with wider priors again, saves them in
``DIR`` and reads those. Run it on a compute machine.
"""
import argparse
from pathlib import Path
import sys

import arviz as az
import numpy as np
import pandas as pd
import pymc as pm
import pytensor.tensor as pt

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from unwrap import pinned  # noqa: E402
from unwrap.link.pymc import circular_modulo  # noqa: E402
from unwrap.loo import compare_elpd  # noqa: E402

from locust_decision import fit, models  # noqa: E402
from locust_decision.checks.link import checks, heading_loo, sample, two_directions  # noqa: E402

RESULTS = Path(__file__).parent / "results"
STUDY_SD = 0.1


def one_direction(df, direction_sd=STUDY_SD):
    """``models.build_unimodal(df)`` with another prior SD of the log
    concentration of the locusts' directions around the population's."""
    directions, individuals, n = models.observations(df)
    with pm.Model() as model:
        mu_pop = pm.VonMises("mu_pop", mu=0.0, kappa=1e-6)
        mu_kappa = pm.LogNormal("mu_kappa", mu=np.log(30.0), sigma=direction_sd)
        mu = pm.VonMises("mu_raw", mu=0.0, kappa=mu_kappa, shape=n) + mu_pop
        pm.Deterministic("mu", circular_modulo(mu))
        eta_pop = pm.Normal("kappa_log_pop", mu=models.inverse_softplus(2.0), sigma=0.5)
        sigma = pm.HalfNormal("kappa_sigma", sigma=1.5)
        offsets = pm.Normal("kappa_log", mu=0.0, sigma=1.0, shape=n)
        kappa = pm.Deterministic("kappa", pt.softplus(eta_pop + sigma * offsets))
        pm.VonMises("directions_obs", mu=mu[individuals], kappa=kappa[individuals],
                    observed=directions)
    return model


#: Model -> how to build it and its pinned fit.
MODELS = {"two directions": (two_directions, "bimodal"),
          "one direction": (one_direction, "unimodal")}

#: The saved fits (jgraving/unwrap-fits): (model, prior SD) -> file.
REVISION = "86c2c69fa9e12bf67ef1c331dd49243d7a0354da"
FILES = {
    ("two directions", 0.3): "checks/priors/locusts_bimodal_direction_prior_0.3.nc",
    ("two directions", 0.5): "checks/priors/failed/locusts_bimodal_direction_prior_0.5.nc",
    ("one direction", 0.3): "checks/priors/locusts_unimodal_direction_prior_0.3.nc",
    ("one direction", 0.5): "checks/priors/failed/locusts_unimodal_direction_prior_0.5.nc",
}
SHA256 = {
    FILES["two directions", 0.3]:
        "5904e10a209b54626497292a3c2e91fdb579620c1dce3d411bc4ee16c041475b",
    FILES["two directions", 0.5]:
        "639b4b8dbb33c5709edb99040f0b81f72826bf44b4ef6e394c4d05aa96946553",
    FILES["one direction", 0.3]:
        "42eea6473600eb6ed182f6e3fa8ce197900d7e5a94f7cb8bbf37ba6e5ef29a42",
    FILES["one direction", 0.5]:
        "0f3b00f1e82e537a4123e57b6671210b76a07cbb9d06c70971aa8c5f31d5ec14",
}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--refit", type=Path, metavar="DIR", help="sample the wider priors")
    parser.add_argument("--data-root", help="folder that holds the unwrap-data checkout")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args(argv)

    df = fit.load_steps(args.data_root)
    if args.refit:
        root = args.refit
        for (name, width), path in FILES.items():
            (root / path).parent.mkdir(parents=True, exist_ok=True)
            sample(MODELS[name][0](df, direction_sd=width)).to_netcdf(root / path)
    else:
        root = pinned.fetch(Path.home() / ".cache" / "unwrap-fits" / REVISION, SHA256, REVISION,
                            download=True, repo=pinned.FITS_REPO)

    fits = {(name, STUDY_SD): fit.load_pinned(kind) for name, (_, kind) in MODELS.items()}
    fits |= {key: az.from_netcdf(root / path) for key, path in FILES.items()}
    scores = {key: heading_loo(idata, df) for key, idata in fits.items()}
    rows = []
    for name, width in sorted(fits, key=lambda key: (list(MODELS).index(key[0]), key[1])):
        row = {"model": name, "prior_sd": width, **checks(fits[name, width])}
        # two directions against one with the same prior
        pair = {model: scores[model, width] for model in MODELS if (model, width) in scores}
        table = compare_elpd({name: scores[name, width], **pair}, group=df["animal_id"].to_numpy(),
                             reference="one direction" if len(pair) == 2 else name)
        elpd = table.set_index("model").loc[name]
        row |= {"elpd": elpd["elpd"], "pareto_k_max": elpd["pareto_k_max"]}
        if name == "two directions" and len(pair) == 2:
            row |= {"gain_over_one": elpd["delta_elpd"], "gain_se": elpd["se_delta"],
                    "gain_se_locusts": elpd["se_delta_group"],
                    "locusts_better": elpd["n_better"]}
        rows.append(row)
    table = pd.DataFrame(rows).round(4)
    print(table.to_string(index=False))
    args.out.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out / "direction_prior.csv", index=False)


if __name__ == "__main__":
    main()
