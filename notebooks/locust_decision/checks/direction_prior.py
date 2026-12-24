"""Can the prior on the agreement between locusts' directions be wider?

The locusts' directions vary around the population's with a concentration that
has a ``LogNormal(log 30, 0.1)`` prior, which keeps them close together. This
check fits the two models with wider priors: SDs of 0.3 and 0.5 on the log
scale instead of 0.1.

Answer: not with these models. The two-direction model does not converge with
an SD of 0.5 (R-hat 1.53, smallest effective
sample size 7). The one-direction model converges at none of the
three widths, the study's included (R-hat 1.05 to 1.12), so it is only a
reference that the two-direction model is compared with. The study keeps the
SD of 0.1.

The numbers are in ``results/direction_prior.csv``, with the values that were
recorded for the wider priors. The fits with wider priors
were not saved, so without ``--refit`` this script only checks the two fits
with the study's prior, which are::

    python notebooks/locust_decision/checks/direction_prior.py

``--refit DIR`` samples the models with wider priors and saves the fits and the
table in ``DIR``. Run it on a compute machine.
"""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pymc as pm
import pytensor.tensor as pt

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from unwrap.link.pymc import circular_modulo  # noqa: E402

from locust_decision import fit, models  # noqa: E402
from locust_decision.checks.link import checks, sample, two_directions  # noqa: E402

STUDY_SD = 0.1


def one_direction(df, direction_sd=STUDY_SD):
    """``models.build_unimodal(df)`` with another prior SD of the log
    concentration of the locusts' directions around the population's."""
    directions, individuals, n = models._observations(df)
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


#: Model -> how to build it, its pinned fit and the prior SDs tested.
MODELS = {
    "two directions": (two_directions, "bimodal", (0.5,)),
    "one direction": (one_direction, "unimodal", (0.3, 0.5)),
}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--refit", type=Path, metavar="DIR", help="sample the wider priors")
    parser.add_argument("--data-root", help="unwrap-data checkout")
    args = parser.parse_args(argv)

    rows = [{"model": name, "prior_sd": STUDY_SD, **checks(fit.load_pinned(kind))}
            for name, (_, kind, _) in MODELS.items()]
    if args.refit:
        args.refit.mkdir(parents=True, exist_ok=True)
        df = fit.load_steps(args.data_root)
        for name, (build, kind, widths) in MODELS.items():
            for width in widths:
                idata = sample(build(df, direction_sd=width))
                idata.to_netcdf(args.refit / f"locusts_{kind}_direction_prior_{width:g}.nc")
                rows.append({"model": name, "prior_sd": width, **checks(idata)})
    table = pd.DataFrame(rows).sort_values(["model", "prior_sd"], ascending=[False, True]).round(4)
    print(table.to_string(index=False))
    if args.refit:
        table.to_csv(args.refit / "direction_prior.csv", index=False)


if __name__ == "__main__":
    main()
