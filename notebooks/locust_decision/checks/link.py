"""Do the two-direction locust results depend on the link for the concentration?

The study puts the concentration of both directions on a softplus scale. This
check fits the two-direction model with a log link instead, with priors that
cover a similar range of concentrations.

Answer: unknown, because the log-link fits do not pass the sampling checks.
With the study's sampler settings, the direction of one locust has a tail
effective sample size of 305, below the limit of 400. With twice as many draws,
one of the four chains spends part of them in a second solution for another
locust (R-hat 1.07). The study keeps softplus, whose fit passes, and draws no
conclusion from the log-link fits.

Read the saved fits and rewrite ``results/link_fits.csv``::

    python notebooks/locust_decision/checks/link.py

``--refit DIR`` samples the two log-link fits again, saves them in ``DIR`` and
reads those. Run it on a compute machine.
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
from unwrap.diagnostics import circular_summary  # noqa: E402
from unwrap.link.pymc import circular_modulo  # noqa: E402

from locust_decision import fit, models  # noqa: E402

RESULTS = Path(__file__).parent / "results"
MAIN = "softplus"
ANGLES = ("mu_pop_sorted", "mu_sorted", "mu_pop", "mu")

#: The saved log-link fits: jgraving/unwrap-fits, branch
#: ``prior-and-link-checks``. Fit -> file, draws per chain.
REVISION = "f7072bd4ec4aa47ff2d29191da3eba4ebfd82019"
FILES = {
    "log": ("checks/link/failed/dec.nc", 1000),
    "log, twice the draws": ("checks/link/failed/dec2.nc", 2000),
}
SHA256 = {
    "checks/link/failed/dec.nc":
        "bd6a77bf8fc99e3c5243f163f95a0fc96336f7b2f0c0a073b1520731c0152adb",
    "checks/link/failed/dec2.nc":
        "f600f24bec00dfd6073ed8020d35fe78da93796f2270d21b824ceb7420082fa8",
}


def two_directions(df, link="softplus", concentration_sd=0.5, between_sd=1.5, direction_sd=0.1):
    """``models.build_bimodal(df)`` with another link for the concentration, or
    other prior SDs: of the population concentrations, of the concentrations
    between locusts, and of the log concentration of the locusts' directions
    around the population's. The defaults are the study's model."""
    inverse = {"softplus": pt.softplus, "log": pt.exp}[link]
    centre = {"softplus": models.inverse_softplus(2.0), "log": np.log(2.0)}[link]
    directions, individuals, n = models._observations(df)
    with pm.Model() as model:
        mu_pop = pm.VonMises("mu_pop_unsorted", mu=0, kappa=1e-6, shape=(2,))
        order = pt.argsort(circular_modulo(mu_pop))

        def in_order(name, x):
            return pm.Deterministic(f"{name}_sorted", models.sort(x, order))

        in_order("mu_pop", mu_pop)
        mu_kappa = pm.LogNormal("mu_kappa_unsorted", mu=np.log(30.0), sigma=direction_sd,
                                shape=(2,))
        in_order("mu_kappa", mu_kappa)
        mu = models.sort(pm.VonMises("mu_unsorted", mu=0, kappa=mu_kappa, shape=(n, 2)) + mu_pop,
                         order)
        pm.Deterministic("mu_sorted", circular_modulo(mu))

        eta_pop = pm.Normal("kappa_log_pop_unsorted", mu=centre, sigma=concentration_sd,
                            shape=(2,))
        in_order("kappa_pop", inverse(eta_pop))
        sigma = pm.HalfNormal("kappa_sigma_unsorted", sigma=between_sd, shape=(2,))
        in_order("kappa_sigma", sigma)
        offsets = pm.Normal("kappa_log_unsorted", mu=0, sigma=1.0, shape=(n, 2))
        kappa = in_order("kappa", inverse(eta_pop + sigma * offsets))

        logit_pop = pm.Normal("weights_logit_pop_unsorted", mu=0, sigma=0.5)
        in_order("weights_pop", pm.math.sigmoid(pt.stack([logit_pop, -logit_pop])))
        logit_sigma = pm.HalfNormal("logit_sigma", sigma=3.0)
        logit = (pm.Normal("weights_logit_unsorted", mu=0, sigma=1.0, shape=(n,)) * logit_sigma
                 + logit_pop)
        weights = in_order("weights", pm.math.sigmoid(pt.stack([logit, -logit], axis=-1)))

        components = pm.VonMises.dist(mu=mu[individuals], kappa=kappa[individuals])
        pm.Mixture("directions_obs", w=weights[individuals], comp_dists=components,
                   observed=directions)
    return model


def sample(model, draws=fit.SAMPLER["draws"]):
    """Sample with the study's seed and settings, except for ``draws``."""
    with model:
        return pm.sample(**{**fit.SAMPLER, "draws": draws}, random_seed=fit.SEED,
                         progressbar=False)


def checks(idata):
    """The sampling checks of one fit. Of the two-direction model, only the
    quantities that do not depend on the order of the two directions."""
    idata = models.name_sorted(idata)
    names = [str(v) for v in idata.posterior.data_vars]
    if "mu_pop_sorted" in names:
        names = models.gated_parameters(idata.posterior)
    table = circular_summary(idata, var_names=names, circ_diag="circular",
                             circ_var_names=[v for v in ANGLES if v in names])
    worst = table["r_hat"].max()
    ess = table[["ess_bulk", "ess_tail"]].min()
    divergences = int(idata.sample_stats["diverging"].sum())
    return {"divergences": divergences, "max_rhat": worst, "min_ess_bulk": ess["ess_bulk"],
            "min_ess_tail": ess["ess_tail"],
            "passed": bool(divergences == 0 and worst <= 1.01 and ess.min() >= 400)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-root", help="unwrap-data checkout")
    parser.add_argument("--refit", type=Path, metavar="DIR", help="sample the fits again")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args(argv)

    if args.refit:
        root, df = args.refit, fit.load_steps(args.data_root)
        for path, draws in FILES.values():
            idata = sample(two_directions(df, "log", concentration_sd=0.25, between_sd=0.75),
                           draws)
            (root / path).parent.mkdir(parents=True, exist_ok=True)
            idata.to_netcdf(root / path)
    else:
        root = pinned.fetch(Path.home() / ".cache" / "unwrap-fits" / REVISION, SHA256, REVISION,
                            download=True, repo=pinned.FITS_REPO)

    rows = [{"fit": MAIN, "draws_per_chain": fit.SAMPLER["draws"],
             **checks(fit.load_pinned("bimodal"))}]
    for name, (path, draws) in FILES.items():
        rows.append({"fit": name, "draws_per_chain": draws,
                     **checks(az.from_netcdf(root / path))})
    table = pd.DataFrame(rows).round(4)
    print(table.to_string(index=False))
    args.out.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out / "link_fits.csv", index=False)


if __name__ == "__main__":
    main()
