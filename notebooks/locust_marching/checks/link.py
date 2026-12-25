"""Do the order and density results depend on the links for the concentrations?

The full model has two concentrations: ``kappa``, of a locust's headings around
its own mean direction, and ``kappa_mu``, of the locusts' mean directions
around the population's. The study uses a log link for ``kappa`` and softplus
for ``kappa_mu``. This check compares the four combinations of the two links in
the density x order model, with the mean directions integrated out.

Answer: the log link is much better for ``kappa``: with softplus for
``kappa_mu``, it predicts a new locust better than softplus (ELPD +62.8, SE
15.0, better for 280 of 454 locusts). For ``kappa_mu``, softplus is slightly
better (by 7.3, SE 2.6, with softplus for ``kappa``). No effect of density or
order that excludes zero changes sign. One effect starts to exclude zero: at
order 0.2, that of density on the agreement between locusts is 0.17 (90%
interval -0.09 to 0.43) with the study's links, and 0.21 (0.01 to 0.41) with a
log link for both.

The priors on the log scale have 0.43 times the SDs of the softplus ones, which
allows a similar spread of concentrations around 2. The fits with the softplus
SDs kept on the log scale ("wide priors") score the same (ELPD -0.2).
The study's own fit has priors on ``kappa`` between these two sets, so it is
not one of the fits here.

Read the saved fits and rewrite ``results/link_*.csv``. The ELPD scores
integrate over every locust's concentration, so run them on a compute machine::

    python notebooks/locust_marching/checks/link.py

``--no-group-loo`` leaves out the ELPD scores. ``--refit DIR`` samples the five
fits that ``DIR`` doesn't hold yet, saves them there and reads those. To sample
some of them side by side, first give each process its own fit with
``--refit DIR --only NAME``, which stops after sampling.
"""
import argparse
from pathlib import Path
import sys

import arviz as az
import numpy as np
import pandas as pd
from scipy.special import i0e, i1e

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from unwrap import pinned  # noqa: E402
from unwrap.intervals import linear_hdi  # noqa: E402
from unwrap.vonmises import log_i0  # noqa: E402
from unwrap.loo import loo_pointwise  # noqa: E402
from unwrap.link.numpy import inverse_softplus, softplus  # noqa: E402

from locust_marching import fit, models, posthoc  # noqa: E402

RESULTS = Path(__file__).parent / "results"
RHS = "t_density * t_order"
MAIN = "softplus for both"
#: The study's links.
STUDY = "log for kappa"

#: Prior SDs of the intercept, slopes and between-locust SD on each scale. The
#: matched ones are the softplus ones times the slope of softplus where the
#: concentration is 2.
SOFTPLUS_SD = {"kappa": 0.5, "kmu": 1.0, "slope": 2.0, "sigma": 2.0}
MATCHED_SD = {name: (1 - np.exp(-2.0)) / 2 * sd for name, sd in SOFTPLUS_SD.items()}

#: Fit -> link of kappa, link of kappa_mu, prior SDs with a log link.
SPECS = {
    MAIN: ("softplus", "softplus", None),
    "log for kappa": ("log", "softplus", MATCHED_SD),
    "log for kappa_mu": ("softplus", "log", MATCHED_SD),
    "log for both": ("log", "log", MATCHED_SD),
    "log for both, wide priors": ("log", "log", SOFTPLUS_SD),
}

#: The saved fits (jgraving/unwrap-fits) and their SHA-256.
REVISION = "c12d2b514248883ee74d6f07fd2f8ebb3434bba6"
FILES = {
    MAIN: "checks/link/locust_density_softplus_both.nc",
    "log for kappa": "checks/link/locust_density_log_kappa.nc",
    "log for kappa_mu": "checks/link/locust_density_log_kappa_mu.nc",
    "log for both": "checks/link/locust_density_log_both.nc",
    "log for both, wide priors": "checks/link/locust_density_log_both_wide.nc",
}
SHA256 = {
    FILES[MAIN]:
        "f9a22823bdd761065cae1e6d27b9635e11f3ffeaf057a3ab6f5435462b36cb62",
    FILES["log for kappa"]:
        "ca644c372341adea2568ea71c35691655c2808d2106b42cd6e3479ea8fbcfa1b",
    FILES["log for kappa_mu"]:
        "1a5f008d5f07e3c386b40ab0ea81e8625b5b00e4d2cd7c0c7f5f1ee47dcdd31e",
    FILES["log for both"]:
        "c07f9a2cc8b4f1520c55874eb746d998fb54c9907783bfd09ab6d0d4b8b571e1",
    FILES["log for both, wide priors"]:
        "055bf94ab86660d15516a605912a1b168114f8bd8b72b8c8a2238fe52e25f253",
}

INVERSE = {"softplus": softplus, "log": np.exp}
#: Grid of the linear predictor of kappa, for the integral over the locusts'
#: offsets. It is finer with a log link, where the offsets vary less.
GRID = {"softplus": np.arange(-15.0, 60.0, 0.125), "log": np.arange(-20.0, 20.0, 0.04)}


def locust_table(df):
    """One row per locust: its number of headings and the sums of their
    cosines and sines."""
    g = df.assign(C=np.cos(df["y"]), S=np.sin(df["y"])).groupby("animal_id", observed=True)
    return g.agg(n=("y", "size"), C=("C", "sum"), S=("S", "sum"))


def build(df, kappa_link, kmu_link, log_sd):
    """``models.direction_agreement_model(df)`` with the links and priors of one of
    :data:`SPECS`."""
    import pymc as pm
    import pytensor.tensor as pt

    X, t = models.animal_predictors(df, models.formula_terms(RHS)), locust_table(df)
    n, C, S = (t[c].to_numpy(float) for c in ("n", "C", "S"))
    sd = {"softplus": SOFTPLUS_SD, "log": log_sd}
    centre = {"softplus": float(inverse_softplus(2.0)), "log": np.log(2.0)}
    inverse = {"softplus": pt.softplus, "log": pt.exp}

    def bessel(x):
        return pt.log(pt.ive(0, x)) + x

    with pm.Model(coords={"locust": X.index.astype(str), "term": list(X.columns)}) as model:
        def predictor(name, link):
            intercept = pm.Normal(f"{name}_intercept", centre[link], sd[link][name])
            slope = pm.Normal(f"{name}_slope", 0.0, sd[link]["slope"], dims="term")
            return intercept + pt.dot(X.to_numpy(), slope)

        eta = predictor("kappa", kappa_link)
        sigma = pm.HalfNormal("sigma", sd[kappa_link]["sigma"])
        kappa = inverse[kappa_link](eta + sigma * pm.Normal("z", 0.0, 1.0, dims="locust"))
        kappa_mu = inverse[kmu_link](predictor("kmu", kmu_link))
        mu = pm.VonMises("mu", 0.0, 3.0)
        length = pt.sqrt((kappa * C + kappa_mu * pt.cos(mu)) ** 2
                         + (kappa * S + kappa_mu * pt.sin(mu)) ** 2 + 1e-12)
        pm.Potential("headings", bessel(length) - bessel(kappa_mu)
                     - n * (bessel(kappa) + np.log(2 * np.pi)))
    return model


def predictor(idata, name, X):
    """Draws of the linear predictor of ``name`` at the rows of ``X``: (draw, row)."""
    post = idata.posterior
    slope = post[f"{name}_slope"].sel(term=list(X.columns)).to_numpy().reshape(-1, X.shape[1])
    return post[f"{name}_intercept"].to_numpy().reshape(-1, 1) + slope @ X.to_numpy().T


def log_lik(idata, df, kappa_link, kmu_link, chunk=100):
    """``posthoc.direction_agreement_log_lik`` for either link: the log likelihood of
    each locust's headings as a new locust, (draw, locust)."""
    X, t = models.animal_predictors(df, models.formula_terms(RHS)), locust_table(df)
    n, C, S = (t[c].to_numpy(float) for c in ("n", "C", "S"))
    grid = GRID[kappa_link]
    k, step = INVERSE[kappa_link](grid), grid[1] - grid[0]
    base = -np.outer(n, log_i0(k) + np.log(2 * np.pi)) + np.log(step)
    eta = predictor(idata, "kappa", X)
    kappa_mu = INVERSE[kmu_link](predictor(idata, "kmu", X))
    mu, sigma = (idata.posterior[v].to_numpy().ravel() for v in ("mu", "sigma"))
    out = np.empty(eta.shape)
    for i in range(0, len(eta), chunk):
        s = slice(i, i + chunk)
        m, sd, q = mu[s, None, None], sigma[s, None, None], kappa_mu[s][:, :, None]
        ll = (log_i0(np.hypot(k * C[:, None] + q * np.cos(m), k * S[:, None] + q * np.sin(m)))
              - log_i0(q) + base - 0.5 * ((grid - eta[s][:, :, None]) / sd) ** 2 - np.log(sd)
              - 0.5 * np.log(2 * np.pi))
        top = ll.max(-1, keepdims=True)
        out[s] = np.log(np.exp(ll - top).sum(-1)) + top[..., 0]
    return out


def group_loo(idata, df, kappa_link, kmu_link):
    """Leave-one-locust-out ELPD and Pareto k of every locust."""
    ll = log_lik(idata, df, kappa_link, kmu_link)
    ll = ll.reshape(idata.posterior.sizes["chain"], -1, ll.shape[1])
    tree = az.from_dict({"posterior": {"_": np.zeros(ll.shape[:2])},
                         "log_likelihood": {"locust": ll}})
    elpd, k, _ = loo_pointwise(tree, var_name="locust")
    return np.asarray(elpd), np.asarray(k)


def paired_se(difference):
    """Standard error of a sum of differences, one per locust."""
    return np.sqrt(difference.size * difference.var(ddof=1))


def effects(idata, df, kappa_link, kmu_link):
    """Draws of the mean resultant length at the lowest and the highest density
    (at each order, and at the mean order) and of order (at each density, and
    at the mean density), and their difference: ``(quantity, predictor, at)``
    -> draws. ``kappa`` is that of a typical locust."""
    terms = models.formula_terms(RHS)
    steps = df.assign(**{"t_density:t_order": df["t_density"] * df["t_order"]})
    mean = steps[terms].mean()
    levels = {c: np.unique(df[c].round(9)) for c in ("t_density", "t_order")}
    out = {}
    for quantity, name, link in (("within a locust", "kappa", kappa_link),
                                 ("between locusts", "kmu", kmu_link)):
        for moved, fixed in (("t_density", "t_order"), ("t_order", "t_density")):
            for at, value in [("mean", mean[fixed]),
                              *((f"{v:.3f}", v) for v in levels[fixed])]:
                X = pd.DataFrame({moved: levels[moved][[0, -1]], fixed: value})
                X["t_density:t_order"] = X["t_density"] * X["t_order"]
                kappa = INVERSE[link](predictor(idata, name, X[terms] - mean))
                R = i1e(kappa) / i0e(kappa)
                key = (f"resultant length {quantity}", moved[2:], f"{fixed[2:]} {at}")
                out[key] = R[:, 1] - R[:, 0]
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-root", help="unwrap-data checkout")
    parser.add_argument("--refit", type=Path, metavar="DIR", help="sample the fits again")
    parser.add_argument("--only", choices=list(SPECS), metavar="NAME",
                        help="with --refit, sample this fit and stop: " + ", ".join(SPECS))
    parser.add_argument("--no-group-loo", action="store_true", help="leave out the ELPD scores")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args(argv)

    if args.only and not args.refit:
        parser.error("--only needs --refit")
    df = fit.load_steps(args.data_root)
    if args.refit:
        root = args.refit
        for name in [args.only] if args.only else SPECS:
            path = root / FILES[name]
            if path.exists():
                continue
            idata = fit.fit_hierarchical(build(df, *SPECS[name]), seed=fit.SEED)
            path.parent.mkdir(parents=True, exist_ok=True)
            partial = path.with_suffix(".partial.nc")
            idata.to_netcdf(partial)
            partial.rename(path)
        if args.only:
            return
    else:
        root = pinned.fetch(Path.home() / ".cache" / "unwrap-fits" / REVISION, SHA256, REVISION,
                            download=True, repo=pinned.FITS_REPO)

    fit_rows, effect_rows, scores = [], [], {}
    for name, (kappa_link, kmu_link, _) in SPECS.items():
        idata = az.from_netcdf(root / FILES[name])
        gate = posthoc.sampling_gates(idata)
        row = {"fit": name, **{key: gate[key] for key in (
            "divergences", "max_rhat", "min_ess_bulk", "min_ess_tail", "passed")}}
        if not args.no_group_loo:
            scores[name], k = group_loo(idata, df, kappa_link, kmu_link)
            row |= {"loio_elpd": scores[name].sum(), "max_pareto_k": k.max()}
        fit_rows.append(row)
        for (quantity, moved, at), x in effects(idata, df, kappa_link, kmu_link).items():
            lo, hi = linear_hdi(x, 0.9)
            effect_rows.append({"quantity": quantity, "highest_minus_lowest": moved, "at": at,
                                "fit": name, "mean": x.mean(), "hdi_low": lo, "hdi_high": hi})

    for row in fit_rows if scores else ():
        gain, change = (scores[row["fit"]] - scores[name] for name in (MAIN, STUDY))
        row |= {"gain_over_softplus": gain.sum(), "gain_se": paired_se(gain),
                "locusts_better": int((gain > 0).sum()),
                "change_from_study": change.sum(), "change_se": paired_se(change)}

    tables = {"link_effects": pd.DataFrame(effect_rows).sort_values(
        ["quantity", "highest_minus_lowest", "at"], kind="stable")}
    if args.no_group_loo:
        print(pd.DataFrame(fit_rows).round(4).to_string(index=False))
    else:
        tables["link_fits"] = pd.DataFrame(fit_rows)
    args.out.mkdir(parents=True, exist_ok=True)
    for stem, table in tables.items():
        print(table.round(4).to_string(index=False))
        table.round(4).to_csv(args.out / f"{stem}.csv", index=False)


if __name__ == "__main__":
    main()
