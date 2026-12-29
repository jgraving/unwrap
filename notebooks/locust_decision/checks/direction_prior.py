"""How wide can the prior on the between-individual concentration be?

The locusts' directions vary around the population's with a concentration that
has a ``LogNormal(log 30, SD)`` prior. The study uses an SD of 0.3
(``models.DIRECTION_SD``). This check compares it with SDs of 0.1, which the
study used before, and 0.5.

Answer: yes, up to an SD of 0.3. It is the only one of the three at which both
models pass every sampling check. With 0.1 the one-direction model does not
converge (R-hat 1.54), and its fit is worse than it has to be, because the prior
holds the locusts' directions closer together than one direction per locust
needs. With 0.5 both models miss the checks (R-hat 1.035 and bulk ESS 167 with
two directions, 4 divergences with one).

With 0.3 two directions predict better than one by 142 ELPD (SE 28 over locusts,
better for 40 of 51), and the difference is the same with 0.5. The directions
are the same with all three, and 0.3 also predicts better than 0.1 (ELPD +12.9,
SE 6.2 over locusts).

The one-direction model with 0.3 stays close to the limits. Sampled again with
seeds 1, 2 and 3, it passes with the first two (R-hat 1.008 and 1.006, bulk ESS
420 and 443) and misses the R-hat limit of 1.01 with the third (1.013). The
two-direction model passes with every seed (R-hat of at most 1.002), and the
advantage of two directions is 142 ELPD with all of them.
With 12,000 instead of 4,000 draws per chain, R-hat is at most 1.005 and the bulk
ESS at least 1,437 at all four seeds, with 2, 2, 0 and 0 divergences, and the
advantage stays at 142 ELPD.

In the one-direction model the prior and the data disagree: the prior puts the
concentration of the locusts' directions between 18 and 49 (90%), and the
posterior is 1.9 (1.5 to 2.4). This hardly affects the comparison, because the
wider prior with an SD of 0.5 raises the ELPD of this model by only about 5.

Read the saved fits and rewrite ``results/direction_prior.csv``::

    python notebooks/locust_decision/checks/direction_prior.py

``--refit DIR`` samples the models with the other priors again, saves them in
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
STUDY_SD = models.DIRECTION_SD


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
    ("two directions", 0.1): "fit_cache/locust_direction_bimodal.nc",
    ("one direction", 0.1): "fit_cache/locust_direction_unimodal.nc",
    ("two directions", 0.5): "checks/priors/failed/locusts_bimodal_direction_prior_0.5.nc",
    ("one direction", 0.5): "checks/priors/failed/locusts_unimodal_direction_prior_0.5.nc",
}
SHA256 = {
    FILES["two directions", 0.1]:
        "b6c7b687ffcb26986b0a8f85339a61d38fafcce7d1ad38301271b584b51f5cac",
    FILES["one direction", 0.1]:
        "b2401b0c978964e5573c5dd3bfbe68aa4fd4c2c3f029cedad77e9541dbe092bf",
    FILES["two directions", 0.5]:
        "639b4b8dbb33c5709edb99040f0b81f72826bf44b4ef6e394c4d05aa96946553",
    FILES["one direction", 0.5]:
        "0f3b00f1e82e537a4123e57b6671210b76a07cbb9d06c70971aa8c5f31d5ec14",
}
#: The commit at which the study's fits still had an SD of 0.1.
FIRST_REVISION = "be2165860614681a11fa5fe6045bb39e31670d31"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--refit", type=Path, metavar="DIR", help="sample the other priors again")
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
                            download=True, repo=pinned.FITS_REPO,
                            revisions={path: FIRST_REVISION for (_, width), path in FILES.items()
                                       if width == 0.1})

    fits = {(name, STUDY_SD): fit.load_pinned(kind) for name, (_, kind) in MODELS.items()}
    fits |= {key: models.name_sorted(az.from_netcdf(root / path)) for key, path in FILES.items()}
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
