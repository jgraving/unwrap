"""Do the density and order results hold when each heading can follow the one before it?

The study's density x order model treats the headings of a locust as independent, but
successive headings are correlated. Refitting to every 7th step removes most of the
correlation and most of the data. This check keeps every step and models the
correlation with a von Mises autoregression::

    p(y[t] | y[t-1])  is proportional to
        exp(kappa_i cos(y[t] - direction_i) + pull_i cos(y[t] - y[t-1]))

The sum of two cosines is one cosine, so this is a von Mises distribution whose mean
direction and concentration are the angle and length of the sum of two arrows
(:func:`autoregression_model`). With ``pull_i = 0`` it is the study's model. Everything else
is the same: a direction and a concentration for each locust, with effects of density,
order and their interaction on ``kappa`` and ``kappa_mu``.

Answer: the conclusions hold. Agreement within and between locusts rises with order
and with density in both models. The study's model overestimates the agreement
within locusts and underestimates the agreement between them, mostly at low order and
low density, and the refits to every 7th step differ from it in the same way.

``kappa`` alone does not say how closely the headings agree in the autoregressive
model, so the models are compared by the mean resultant length of the headings of a
long path (:func:`long_run_length`).

Read the saved fits and rewrite ``results/autoregression_*.csv``::

    python notebooks/locust_marching/checks/autoregression.py

``--refit DIR`` samples the fits that ``DIR`` doesn't hold yet, saves them there and
reads those. The autoregressive model takes about two hours. The saved fits to simulated data
sampled ``log_kappa`` and ``pull`` directly (a centered parameterization) with a target
acceptance rate of 0.9 and 1,000 draws per chain. ``--refit`` uses the settings of the
main fit for them too.
"""
import argparse
from pathlib import Path
import sys

import arviz as az
import numpy as np
import pandas as pd
import xarray as xr
from scipy.special import i0e
from scipy.stats import norm, qmc, t as student_t

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from unwrap import pinned  # noqa: E402
from unwrap.autocorrelation import (  # noqa: E402
    Steps, expected_vector, heading_autocorrelation, residual_autocorrelation)
from unwrap.intervals import linear_hdi, linear_hdi_mean  # noqa: E402
from unwrap.link.numpy import inverse_softplus, softplus  # noqa: E402
from unwrap.loo import elpd_diff_from_pointwise, psis_group_loo  # noqa: E402
from unwrap.vonmises import (  # noqa: E402
    concentration_from_resultant_length, log_i0, resultant_length_from_concentration,
    vonmises_logpdf)

from locust_marching import fit, models, posthoc  # noqa: E402

RESULTS = Path(__file__).parent / "results"
STUDY, THINNED, AUTOREGRESSIVE = "study", "every 7th step", "autoregressive"
EVERY = 7
#: 2,000 draws after 2,000 tuning steps in each of 4 chains: max R-hat 1.005, min bulk ESS
#: 1,361, min tail ESS 1,171, no divergences. With a centered parameterization, the
#: same settings left 2 divergences, and an acceptance rate of 0.9 with 1,000 draws left 12.
SAMPLER = {"draws": 2000, "tune": 2000, "chains": 4, "target_accept": 0.95}
#: The refits to every 7th step.
THINNED_SAMPLER = {"draws": 1000, "tune": 1000, "chains": 4, "target_accept": 0.95}

#: Parameters of the simulated datasets, one dataset per seed.
TRUTH = {"kappa_intercept": -0.3, "kappa_slope": [0.2, 0.9, 0.4], "sigma": 0.7,
         "kmu_intercept": 2.5, "kmu_slope": [1.0, 3.0, 1.0], "mu": 0.1,
         "pull_mean": 2.5, "pull_sd": 1.0}
SEEDS = (123, 124, 125, 126)

#: The saved fits (jgraving/unwrap-fits) and their SHA-256.
REVISION = "248e28f9971003de18e055322621abcf9cfa58ce"
MAIN_FILE = "checks/autoregression/locusts.nc"
THINNED_FILES = [f"checks/autoregression/every_7th_step_{start}.nc" for start in range(EVERY)]
SIMULATED_FILES = {seed: f"checks/autoregression/simulated_{seed}.nc" for seed in SEEDS}
SHA256 = {
    "checks/autoregression/locusts.nc":
        "37adba3d9d6cc6f4c72350f312ed343984868ee589c41fb124ab6692584ca2bc",
    "checks/autoregression/every_7th_step_0.nc":
        "5952204727028e7392f4e231d2c13dba4de3c6bf5b139b789528b0eceb332fda",
    "checks/autoregression/every_7th_step_1.nc":
        "89fe45167f37c215beeca33c61bab93dfc0e45566448846428f05f90fa2ab864",
    "checks/autoregression/every_7th_step_2.nc":
        "83ecd334dc025fe037d8381db59e4adcc7b62ac9c5ef5e999a611d1dd074f3a6",
    "checks/autoregression/every_7th_step_3.nc":
        "de476c3d5496ee0874b049ea99a6163024868b6bb3d3f7ea2a22cf4ba7fa2c97",
    "checks/autoregression/every_7th_step_4.nc":
        "06d900a5847c16ad9a62a3b79b2a35acc3da1d9ed9c6e2b7705b547f602576ac",
    "checks/autoregression/every_7th_step_5.nc":
        "90184bb738d85cf4ea5dc788946b5883da7e900b6011f85166680e54519c4751",
    "checks/autoregression/every_7th_step_6.nc":
        "20a8b294825dcc5d94d7cbf85af779129af61dac3b18c581ebbadbcc597a8814",
    "checks/autoregression/simulated_123.nc":
        "d077a167740ba3cfc81a319ecf6f5e74c110d4d8e08608ccec948e4195bcae91",
    "checks/autoregression/simulated_124.nc":
        "5a41f617bb1aad552c6e6109a3af8387208b44e34108e5204df47d408d95f627",
    "checks/autoregression/simulated_125.nc":
        "de43985279281dbc27112730736e4be6ffcef2bf991b01a1ef088e6c083339fa",
    "checks/autoregression/simulated_126.nc":
        "916a574ecec88cf5ffeb2bf3bed08b63b5f0971afa8caab850d54b6fd08312f6",
}


def previous_heading(df):
    """The locust of each step (a number), the heading before it, and False at the first
    step of each locust, which has none."""
    locust = models.animal_predictors(df).index.get_indexer(df["animal_id"])
    return (locust, np.r_[0.0, df["y"].to_numpy()[:-1]],
            np.r_[False, locust[1:] == locust[:-1]])


def autoregression_model(df):
    """The study's density x order model plus a pull toward the previous heading. The
    priors on the pull are Normal(0, 3) for its mean and HalfNormal(2) for its SD between
    locusts."""
    import pymc as pm
    import pytensor.tensor as pt

    X = models.animal_predictors(df)
    locust, last, has_last = previous_heading(df)
    with pm.Model(coords={"locust": X.index.astype(str), "term": list(X.columns)}) as model:
        # the concentration and the mean direction of each locust, as in the study's model
        kappa_intercept = pm.Normal("kappa_intercept", np.log(2.0), models.KAPPA_INTERCEPT_SD)
        kappa_slope = pm.Normal("kappa_slope", 0.0, models.KAPPA_SLOPE_SD, dims="term")
        sigma = pm.HalfNormal("sigma", models.SIGMA_PRIOR)
        z = pm.Normal("z", 0.0, 1.0, dims="locust")
        log_kappa = pm.Deterministic(
            "log_kappa", kappa_intercept + pt.dot(X.to_numpy(), kappa_slope) + sigma * z,
            dims="locust")
        kmu_intercept = pm.Normal("kmu_intercept", inverse_softplus(2.0), 1.0)
        kmu_slope = pm.Normal("kmu_slope", 0.0, models.SLOPE_PRIORS["t_order"][1], dims="term")
        kappa_mu = pt.softplus(kmu_intercept + pt.dot(X.to_numpy(), kmu_slope))
        direction = pm.VonMises("direction", pm.VonMises("mu", 0.0, 3.0), kappa_mu, dims="locust")

        # the pull of each locust toward its previous heading
        pull_mean = pm.Normal("pull_mean", 0.0, 3.0)
        pull_sd = pm.HalfNormal("pull_sd", 2.0)
        z_pull = pm.Normal("z_pull", 0.0, 1.0, dims="locust")
        pull = pm.Deterministic("pull", pull_mean + pull_sd * z_pull, dims="locust")

        # add the two arrows
        kappa, pull = pt.exp(log_kappa)[locust], pull[locust] * has_last
        C = kappa * pt.cos(direction[locust]) + pull * np.cos(last)
        S = kappa * pt.sin(direction[locust]) + pull * np.sin(last)
        pm.VonMises("y", pt.arctan2(S, C), pt.sqrt(C**2 + S**2 + 1e-12),
                    observed=df["y"].to_numpy())
    return model


def simulate(direction, kappa, pull, locust, rng):
    """Headings from the autoregressive model, one step after another. ``direction``,
    ``kappa`` and ``pull`` have one value per locust, and ``locust`` is that of each step."""
    y = np.empty(len(locust))
    for step, i in enumerate(locust):
        arrow = kappa[i] * np.exp(1j * direction[i])
        if step and locust[step - 1] == i:
            arrow += pull[i] * np.exp(1j * y[step - 1])
        y[step] = rng.vonmises(np.angle(arrow), np.abs(arrow))
    return y


def simulated_data(df, seed):
    """``df`` with headings simulated from :data:`TRUTH`, and the true ``log_kappa``,
    ``direction`` and ``pull`` of each locust."""
    X = models.animal_predictors(df).to_numpy()
    rng = np.random.default_rng(seed)
    log_kappa = (TRUTH["kappa_intercept"] + X @ TRUTH["kappa_slope"]
                 + TRUTH["sigma"] * rng.normal(size=len(X)))
    direction = rng.vonmises(TRUTH["mu"], softplus(TRUTH["kmu_intercept"] + X @ TRUTH["kmu_slope"]))
    pull = TRUTH["pull_mean"] + TRUTH["pull_sd"] * rng.normal(size=len(X))
    y = simulate(direction, np.exp(log_kappa), pull, previous_heading(df)[0], rng)
    return df.assign(y=y), {"log_kappa": log_kappa, "direction": direction, "pull": pull}


def thinned(df, start):
    """Every 7th step of each locust, from step ``start``."""
    return df[df.groupby("animal_id", observed=True).cumcount() % EVERY == start].reset_index(drop=True)


def refit(df, root):
    """Sample the fits that ``root`` doesn't hold."""
    def save(name, table, model, seed, sampler, recomputable):
        path = root / name
        if path.exists():
            return
        idata = fit.fit_hierarchical(model(table), seed=seed, sampler=sampler)
        posterior = idata.posterior.to_dataset().drop_vars(recomputable).astype("float32")
        path.parent.mkdir(parents=True, exist_ok=True)
        stats = idata.sample_stats.to_dataset()[["diverging"]]
        xr.DataTree.from_dict({"posterior": posterior, "sample_stats": stats}).to_netcdf(path)

    offsets = ["z", "z_pull"]
    save(MAIN_FILE, df, autoregression_model, fit.SEED, SAMPLER, offsets)
    for start, name in enumerate(THINNED_FILES):
        save(name, thinned(df, start), models.direction_agreement_model, fit.SEED,
             THINNED_SAMPLER, [])
    for seed, name in SIMULATED_FILES.items():
        save(name, simulated_data(df, seed)[0], autoregression_model, seed, SAMPLER, offsets)


def flat(idata, name):
    """Draws of ``name`` with the chains joined: (draw, ...)."""
    x = idata.posterior[name].to_numpy()
    return x.reshape(-1, *x.shape[2:]).astype(float)


def long_run_length(kappa, pull, n_points=720, chunk=1000):
    """Mean resultant length of the headings of an endless path. The density of its
    headings, at the angle ``x`` from the locust's direction, is proportional to
    ``exp(kappa cos(x)) I0(length of the sum of the two arrows)``, so it is symmetric around
    that direction."""
    cos = np.cos(np.linspace(-np.pi, np.pi, n_points, endpoint=False))
    out = np.empty(len(kappa))
    for i in range(0, len(kappa), chunk):
        k, p = kappa[i:i + chunk, None], pull[i:i + chunk, None]
        log_density = k * cos + log_i0(np.sqrt(np.maximum(k**2 + p**2 + 2 * k * p * cos, 0.0)))
        density = np.exp(log_density - log_density.max(-1, keepdims=True))
        out[i:i + chunk] = (density * cos).sum(-1) / density.sum(-1)
    return out


def agreement(idata, fitted, df):
    """Mean resultant length of the headings of a typical locust (within individuals) and of
    the locusts' mean directions (between individuals), over order at the mean density, over
    density at the mean order, and the change from the lowest to the highest of each.
    ``fitted`` are the steps of the fit, and ``df`` all steps."""
    levels = {name: df[[name, f"t_{name}"]].drop_duplicates().sort_values(name)
              for name in ("order", "density")}
    rows = []
    for over, table in levels.items():
        X = pd.DataFrame({"t_density": df["t_density"].mean(), "t_order": df["t_order"].mean()},
                         index=range(len(table)))
        X[f"t_{over}"] = table[f"t_{over}"].to_numpy()
        _, eta, kappa_mu, _ = posthoc.population_draws(idata, fitted, X)
        if "pull_mean" in idata.posterior:
            within = np.column_stack([long_run_length(k, flat(idata, "pull_mean"))
                                      for k in np.exp(eta).T])
        else:
            within = resultant_length_from_concentration(np.exp(eta))
        for quantity, R in (("within individuals", within),
                            ("between individuals", resultant_length_from_concentration(kappa_mu))):
            values = [*zip(table[over], R.T), ("highest minus lowest", R[:, -1] - R[:, 0])]
            for value, draws in values:
                mean, lo, hi = linear_hdi_mean(draws, 0.9)
                rows.append({"quantity": quantity, "over": over, "value": value,
                             "mean": mean, "lo": lo, "hi": hi})
    return pd.DataFrame(rows)


def individual_draws(idata, df):
    """Draws of the direction, ``kappa`` and pull of each locust, each (draw, locust)."""
    if "pull" in idata.posterior:
        return flat(idata, "direction"), np.exp(flat(idata, "log_kappa")), flat(idata, "pull")
    _, direction, kappa = posthoc.fitted_animals(idata, df)
    return direction, kappa, np.zeros_like(kappa)


def autocorrelation(idata, df, n_draws=200):
    """Residual autocorrelation of a fit, and the heading autocorrelation of headings
    simulated from it, at lags of 1 to 10 steps."""
    locust, last, has_last = previous_heading(df)
    steps = Steps(locust)
    direction, kappa, pull = individual_draws(idata, df)
    pick = np.linspace(0, len(kappa) - 1, n_draws).astype(int)
    direction, kappa, pull = direction[pick], kappa[pick], pull[pick]

    arrow = (kappa * np.exp(1j * direction))[:, locust] + pull[:, locust] * has_last * np.exp(1j * last)
    residual = residual_autocorrelation(
        df["y"], expected_vector(np.angle(arrow), np.abs(arrow)), steps, n_draws=n_draws)
    rng = np.random.default_rng(1)
    simulated = np.array([
        heading_autocorrelation(simulate(*draw, locust, rng), steps, n_boot=1)["mean"]
        for draw in zip(direction, kappa, pull)])
    lo, hi = np.quantile(simulated, [0.05, 0.95], axis=0)
    return pd.concat([
        residual.assign(quantity="residuals"),
        pd.DataFrame({"quantity": "simulated headings", "lag": residual["lag"],
                      "mean": simulated.mean(0), "lo": lo, "hi": hi})])


def held_out_log_lik(idata, df, n_points=512):
    """Log likelihood of each locust's headings as a held-out locust, (draw, locust). Its
    direction, ``log_kappa`` and pull are integrated out by importance sampling: quasi-random
    points spread around the locust's posterior, weighted by the population's distribution of
    each posterior draw. With 2,048 points instead of 512, the ELPD changes by 0.02."""
    locust, last, has_last = previous_heading(df)
    y, X = df["y"].to_numpy(), models.animal_predictors(df).to_numpy()
    eta = flat(idata, "kappa_intercept")[:, None] + flat(idata, "kappa_slope") @ X.T
    kappa_mu = softplus(flat(idata, "kmu_intercept")[:, None] + flat(idata, "kmu_slope") @ X.T)
    mu, sigma, pull_mean, pull_sd = (
        flat(idata, name)[:, None] for name in ("mu", "sigma", "pull_mean", "pull_sd"))
    direction, log_kappa, pull = (flat(idata, name) for name in ("direction", "log_kappa", "pull"))

    u = qmc.Sobol(3, seed=1).random(n_points)
    spread = student_t.ppf(u[:, 1:], 5)
    angle = np.linspace(-np.pi, np.pi, 4001)
    out = np.empty(eta.shape)
    for i in range(len(X)):
        # points and their log density: a wide von Mises and Student t around the posterior
        center = np.exp(1j * direction[:, i]).mean()
        kappa = concentration_from_resultant_length(min(abs(center), 1 - 1e-9)) / 2
        density = 0.8 * np.exp(vonmises_logpdf(angle, 0.0, kappa)) + 0.2 / (2 * np.pi)
        cdf = np.r_[0.0, np.cumsum(density[1:] + density[:-1])]
        x = np.interp(u[:, 0], cdf / cdf[-1], angle)
        d, log_q = np.angle(center) + x, np.log(np.interp(x, angle, density))
        lk, p = (draws[:, i].mean() + 1.4 * draws[:, i].std() * e
                 for draws, e in zip((log_kappa, pull), spread.T))
        for draws, e in zip((log_kappa, pull), spread.T):
            log_q = log_q + student_t.logpdf(e, 5) - np.log(1.4 * draws[:, i].std())

        own = locust == i
        arrow = (np.exp(lk + 1j * d)[:, None] + p[:, None] * has_last[own] * np.exp(1j * last[own]))
        log_lik = vonmises_logpdf(y[own], np.angle(arrow), np.abs(arrow)).sum(-1)
        weight = (log_lik - log_q + vonmises_logpdf(d, mu, kappa_mu[:, i, None])
                  + norm.logpdf(lk, eta[:, i, None], sigma) + norm.logpdf(p, pull_mean, pull_sd))
        top = weight.max(-1, keepdims=True)
        out[:, i] = np.log(np.exp(weight - top).mean(-1)) + top[:, 0]
    return out


def group_loo(idata, df):
    """Leave-one-individual-out ELPD and Pareto k of every locust."""
    log_lik = (held_out_log_lik(idata, df) if "pull" in idata.posterior
               else posthoc.direction_agreement_log_lik(idata, df))
    n = log_lik.shape[1]
    loo = psis_group_loo(log_lik.reshape(idata.posterior.sizes["chain"], -1, n), np.arange(n))
    return loo.elpd_i, loo.pareto_k


def sampling(idata):
    gate = posthoc.sampling_gates(idata)
    return {key: gate[key] for key in (
        "divergences", "max_rhat", "min_ess_bulk", "min_ess_tail", "passed")}


def population_table(idata, **columns):
    """Mean and 90% HDI of every population parameter of the autoregressive model."""
    rows = []
    for name in TRUTH:
        draws = flat(idata, name)
        slopes = {f"{name}[{term}]": draws[:, i] for i, term in enumerate(models.TERMS)
                  } if draws.ndim == 2 else {name: draws}
        for label, x in slopes.items():
            mean, lo, hi = linear_hdi_mean(x, 0.9)
            rows.append({**columns, "parameter": label, "mean": mean, "lo": lo, "hi": hi})
    return pd.DataFrame(rows)


def recovery(idata, df, seed):
    """Estimates of one simulated dataset beside the true values. ``covered`` says whether the
    90% interval contains the true value and, for the values of each locust, for which share
    of the locusts it does."""
    table = population_table(idata, simulation=seed)
    table["true"] = np.hstack([TRUTH[name] for name in TRUTH])
    table["covered"] = ((table["lo"] <= table["true"]) & (table["true"] <= table["hi"])).astype(float)
    rows = []
    for name, true in simulated_data(df, seed)[1].items():
        # deviations from the true value, so that the directions need no wrapping
        error = flat(idata, name) - true
        if name == "direction":
            center = np.angle(np.exp(1j * error).mean(0))
            error = np.angle(np.exp(1j * (error - center))) + center
        lo, hi = np.array([linear_hdi(e, 0.9) for e in error.T]).T
        rows.append({"simulation": seed, "parameter": f"{name} of each individual",
                     "covered": ((lo <= 0) & (0 <= hi)).mean()})
    return pd.concat([table, pd.DataFrame(rows)])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-root", help="unwrap-data checkout")
    parser.add_argument("--refit", type=Path, metavar="DIR", help="sample the fits again")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args(argv)

    df = fit.load_steps(args.data_root)
    if args.refit:
        root = args.refit
        refit(df, root)
    else:
        root = pinned.fetch(Path.home() / ".cache" / "unwrap-fits" / REVISION, SHA256, REVISION,
                            download=True, repo=pinned.FITS_REPO)
    study = fit.load_or_fit_direction_agreement(models.direction_agreement_model(df), df)
    autoregressive = az.from_netcdf(root / MAIN_FILE)

    fits, lengths, correlations, scores = [], [], [], {}
    for name, idata in ((STUDY, study), (AUTOREGRESSIVE, autoregressive)):
        scores[name], pareto_k = group_loo(idata, df)
        fits.append({"model": name, **sampling(idata), "loio_elpd": scores[name].sum(),
                     "max_pareto_k": np.max(pareto_k)})
        lengths.append(agreement(idata, df, df).assign(model=name))
        correlations.append(autocorrelation(idata, df).assign(model=name))
    gain, se = elpd_diff_from_pointwise(scores[AUTOREGRESSIVE], scores[STUDY])
    fits[1] |= {"gain": gain, "gain_se": se,
                "individuals_better": int((scores[AUTOREGRESSIVE] > scores[STUDY]).sum())}

    for start, name in enumerate(THINNED_FILES):
        idata = az.from_netcdf(root / name)
        fits.append({"model": THINNED, "start": start, **sampling(idata)})
        lengths.append(agreement(idata, thinned(df, start), df).assign(model=THINNED, start=start))
    recovered = []
    for seed, name in SIMULATED_FILES.items():
        idata = az.from_netcdf(root / name)
        fits.append({"model": f"simulated data, seed {seed}", **sampling(idata)})
        recovered.append(recovery(idata, df, seed))
    correlations.append(heading_autocorrelation(df["y"], Steps(previous_heading(df)[0]))
                        .assign(quantity="headings", model="data"))

    args.out.mkdir(parents=True, exist_ok=True)
    for name, table in {
            "fits": pd.DataFrame(fits), "resultant_lengths": pd.concat(lengths),
            "autocorrelation": pd.concat(correlations), "recovery": pd.concat(recovered),
            "parameters": population_table(autoregressive)}.items():
        table = table[[c for c in ("model", "start", "quantity") if c in table]
                      + [c for c in table if c not in ("model", "start", "quantity")]].round(4)
        print(table.to_string(index=False))
        table.to_csv(args.out / f"autoregression_{name}.csv", index=False)


if __name__ == "__main__":
    main()
