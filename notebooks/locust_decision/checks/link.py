"""Do the two-direction locust results depend on the link for the concentration?

The study puts the concentration of both directions on a softplus scale. This
check fits the two-direction model with a log link instead, with priors that
cover a similar range of concentrations. Both fits have the SD of 0.1 that the
study first used for the prior on how closely the locusts' directions agree
(``DIRECTION_SD``).

Answer: no. Both fits pass the sampling checks, and the directions, their
concentrations and their weights agree well within the 90% intervals. The two
links also predict the headings equally well. The log link's ELPD is higher by
8.9 (SE 8.4 over locusts), but one locust with a very concentrated heading
contributes 8.2 of that.

The study now has an SD of 0.3. The log-link model sampled with it once misses
the checks (R-hat 1.013, bulk ESS 407, tail ESS 112, no divergences), so that
fit is not used.

Read the saved fits and rewrite ``results/link_*.csv``::

    python notebooks/locust_decision/checks/link.py

``--refit DIR`` samples the log-link fit again, saves it in ``DIR`` and reads
that. Run it on a compute machine.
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
from unwrap.diagnostics import check_convergence  # noqa: E402
from unwrap.intervals import circ_hdi_centered, linear_hdi_mean  # noqa: E402
from unwrap.link.pymc import circular_modulo  # noqa: E402
from unwrap.loo import compare_elpd, loo_pointwise  # noqa: E402
from unwrap.mixture import vonmises_mixture_logpdf  # noqa: E402
from unwrap.vonmises import vonmises_logpdf  # noqa: E402

from locust_decision import fit, models  # noqa: E402

RESULTS = Path(__file__).parent / "results"
MAIN = "softplus"
ANGLES = ("mu_pop_sorted", "mu_sorted", "mu_pop", "mu")

#: Prior SD of the log concentration of the locusts' directions around the
#: population's, in both fits.
DIRECTION_SD = 0.1

#: The saved fits (jgraving/unwrap-fits) and their SHA-256. The softplus fit is
#: the study's, from the last commit at which its prior SD was 0.1.
REVISION = "73b542f65a184afe41d610f9b6bdfbfe8aef76e5"
LOG_FIT = "checks/link/locust_decision_log.nc"
SOFTPLUS_FIT = "fit_cache/locust_direction_bimodal.nc"
SHA256 = {LOG_FIT: "2da061b6443e30049023cabb4397e5ef427b3215937c60b96f5dbd90f51aae6f",
          SOFTPLUS_FIT: "b6c7b687ffcb26986b0a8f85339a61d38fafcce7d1ad38301271b584b51f5cac"}
SOFTPLUS_REVISION = "be2165860614681a11fa5fe6045bb39e31670d31"


def two_directions(df, link="softplus", concentration_sd=0.5, between_sd=1.5,
                   direction_sd=models.DIRECTION_SD):
    """``models.build_bimodal(df)`` with another link for the concentration, or
    other prior SDs: of the population concentrations, of the between-individual
    concentrations, and of the log concentration of the locusts' directions
    around the population's. The defaults are the study's model."""
    inverse = {"softplus": pt.softplus, "log": pt.exp}[link]
    centre = {"softplus": models.inverse_softplus(2.0), "log": np.log(2.0)}[link]
    directions, individuals, n = models.observations(df)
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


def sample(model):
    """Sample with the study's seed and settings."""
    with model:
        return pm.sample(**fit.SAMPLER, random_seed=fit.SEED, progressbar=False)


def checks(idata):
    """The sampling checks of one fit. Of the two-direction model, only the
    quantities that do not depend on the order of the two directions."""
    idata = models.name_sorted(idata)
    names = [str(v) for v in idata.posterior.data_vars]
    if "mu_pop_sorted" in names:
        names = models.gated_parameters(idata.posterior)
    check = check_convergence(idata, [v for v in ANGLES if v in names], var_names=names).as_dict()
    return {k: check[k] for k in ("divergences", "max_rhat", "min_ess_bulk", "min_ess_tail",
                                  "passed")}


def estimates(idata):
    """Population estimates with their 90% intervals: the two directions in
    degrees, their concentrations and the mixture weight of component 1."""
    draws = {v: idata.posterior[f"{v}_pop_sorted"].to_numpy().reshape(-1, 2)
             for v in ("mu", "kappa", "weights")}
    out = {}
    for i in (0, 1):
        out[f"direction_{i + 1}_deg"] = np.degrees(circ_hdi_centered(draws["mu"][:, i], 0.9))
        out[f"kappa_{i + 1}"] = linear_hdi_mean(draws["kappa"][:, i], 0.9)
    out["weight_1"] = linear_hdi_mean(draws["weights"][:, 0], 0.9)
    return out


def heading_loo(idata, df):
    """PSIS-LOO of every heading, with one or two directions: its ELPD and Pareto k."""
    directions, individuals, _ = models.observations(df)

    def draws(name):
        return idata.posterior[name].to_numpy()[:, :, individuals]

    if "mu_sorted" in idata.posterior:
        log_lik = vonmises_mixture_logpdf(directions, *map(
            draws, ("mu_sorted", "kappa_sorted", "weights_sorted")))
    else:
        log_lik = vonmises_logpdf(directions, draws("mu"), draws("kappa"))
    tree = az.from_dict({"posterior": {"_": np.zeros(log_lik.shape[:2])},
                         "log_likelihood": {"heading": log_lik}})
    elpd, k, _ = loo_pointwise(tree, var_name="heading")
    return pd.DataFrame({"elpd_i": np.asarray(elpd), "pareto_k": np.asarray(k)})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-root", help="unwrap-data checkout")
    parser.add_argument("--refit", type=Path, metavar="DIR", help="sample the fits again")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args(argv)

    df = fit.load_steps(args.data_root)
    root = pinned.fetch(Path.home() / ".cache" / "unwrap-fits" / REVISION, SHA256, REVISION,
                        download=True, repo=pinned.FITS_REPO,
                        revisions={SOFTPLUS_FIT: SOFTPLUS_REVISION})
    fits = {MAIN: models.name_sorted(az.from_netcdf(root / SOFTPLUS_FIT))}
    if args.refit:
        root = args.refit
        idata = sample(two_directions(df, "log", concentration_sd=0.25, between_sd=0.75,
                                      direction_sd=DIRECTION_SD))
        (root / LOG_FIT).parent.mkdir(parents=True, exist_ok=True)
        idata.to_netcdf(root / LOG_FIT)
    fits["log"] = az.from_netcdf(root / LOG_FIT)

    scores = {name: heading_loo(idata, df) for name, idata in fits.items()}
    locust = df["animal_id"].to_numpy()
    by_individual = (scores["log"]["elpd_i"] - scores[MAIN]["elpd_i"]).groupby(locust).sum()
    tables = {
        "link_fits": pd.DataFrame([{"fit": name, **checks(idata)}
                                   for name, idata in fits.items()]),
        "link_estimates": pd.DataFrame(
            [{"fit": name, "quantity": quantity, "mean": mean, "lo": lo, "hi": hi}
             for name, idata in fits.items()
             for quantity, (mean, lo, hi) in estimates(idata).items()]),
        "link_elpd": compare_elpd(scores, group=locust, reference=MAIN).reset_index(),
    }
    args.out.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table = table.round(4)
        print(table.to_string(index=False), end="\n\n")
        table.to_csv(args.out / f"{name}.csv", index=False)
    top = by_individual.abs().idxmax()
    print(f"Log minus softplus without locust {top}, which contributes {by_individual[top]:.1f}: "
          f"{by_individual.drop(top).sum():.1f}")


if __name__ == "__main__":
    main()
