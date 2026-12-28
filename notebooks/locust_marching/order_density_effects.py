"""How the within- and between-individual concentrations, and the alignment with the
group, depend on order and density, at the population level."""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi, linear_hdi_mean
from unwrap.vonmises import resultant_length_from_concentration, vonmises_pdf

from .data import design_matrix, factor_levels, mean_direction_table


def population_draws(idata, df, X):
    """Population-level draws of the full model at the rows of ``X`` (raw
    scaled predictors): ``mu`` (draw, 1), the linear predictor of the
    concentration without an offset and the between-animal concentration ``kappa_mu``, both
    (draw, row), and ``sigma`` (draw, 1)."""
    from locust_marching.models import TERMS

    post = idata.posterior
    product = df["t_density"] * df["t_order"]
    centre = np.array([df["t_density"].mean(), df["t_order"].mean(), product.mean()])
    x = np.column_stack([X["t_density"], X["t_order"], X["t_density"] * X["t_order"]]) - centre

    def eta(name):
        slope = post[f"{name}_slope"].sel(term=TERMS).values.reshape(-1, len(TERMS))
        return post[f"{name}_intercept"].values.reshape(-1, 1) + slope @ x.T

    return (post["mu"].values.reshape(-1, 1), eta("kappa"), np.logaddexp(0.0, eta("kmu")),
            post["sigma"].values.reshape(-1, 1))


def offset_nodes(n=21):
    """Gauss-Hermite nodes and weights of a standard normal."""
    x, w = np.polynomial.hermite_e.hermegauss(n)
    return x, w / w.sum()


def new_animal_alignment(mu, eta, kmu, sigma):
    """Population-level expected ``cos`` of the headings, (draw, row): the
    alignment of the headings with the animal's mean direction, averaged over
    the concentration offset, times that of the mean direction with the
    march."""
    x, w = offset_nodes()
    within = sum(wi * resultant_length_from_concentration(np.exp(eta + sigma * xi)) for xi, wi in zip(x, w))
    return within * resultant_length_from_concentration(kmu) * np.cos(mu)


def level_pdfs(theta, mu, eta, kmu):
    """Predictive densities at ``theta``, each (draw, theta), at the two
    levels of the model: ``between``, of the individuals' mean directions,
    and ``within``, of the headings of an individual whose mean direction is
    the population's, with its concentration offset at zero. ``mu``, ``eta``
    and ``kmu`` have shape (draw, 1)."""
    return {"between": vonmises_pdf(theta, mu, kmu),
            "within": vonmises_pdf(theta, mu, np.exp(eta))}


def order_effects(idata, df, hdi_prob=0.9):
    """Mean resultant lengths by order, at the mean density of the steps, of
    the mean-direction model (only ``between`` animals) or a direction-agreement
    model, the PyMC one or the :func:`standard_names` of a Bambi one
    (``between`` animals, and ``within`` a typical animal). In a Bambi one the
    value between animals does not depend on density. One row per quantity and
    order level: ``mean``, ``low``, ``high``."""
    from scipy.special import i0e, i1e

    from locust_marching.models import TERMS

    orders = np.unique(df["t_order"])
    d = float(df["t_density"].mean())
    X = np.column_stack([np.full(len(orders), d), orders, d * orders])
    post = idata.posterior
    direct = {}
    if "kmu_slope" in post:
        product = df["t_density"] * df["t_order"]
        X = X - np.array([d, df["t_order"].mean(), product.mean()])
        parts = {q: (post[f"{name}_intercept"].values.reshape(-1, 1),
                     post[f"{name}_slope"].sel(term=TERMS).values.reshape(-1, len(TERMS)))
                 for q, name in (("within", "kappa"), ("between", "kmu"))}
    elif "agreement" in post:  # standard_names of a Bambi fit
        parts = {"within": (
            post["kappa_intercept"].values.reshape(-1, 1),
            np.column_stack([post[f"kappa_{t}"].values.ravel() for t in TERMS]))}
        k = post["agreement"].values
        direct["between"] = np.broadcast_to(k.reshape(k.shape[0] * k.shape[1], -1),
                                              (k.shape[0] * k.shape[1], len(orders)))
    else:  # Bambi stores the intercept for uncentred predictors
        parts = {"between": (
            post["kappa_Intercept"].values.reshape(-1, 1),
            np.column_stack([post[f"kappa_{t}"].values.ravel() for t in TERMS]))}
    rows = []
    # log link for the concentration of the headings, softplus for the
    # between-animal concentration
    inverse = {"within": np.exp, "between": lambda x: np.logaddexp(0.0, x)}
    kappas = {q: inverse[q](intercept + slope @ X.T)
              for q, (intercept, slope) in parts.items()} | direct
    for quantity, k in kappas.items():
        R = i1e(k) / i0e(k)
        for j, o in enumerate(orders):
            low, high = linear_hdi_mean(R[:, j], hdi_prob)[1:]
            rows.append({"quantity": quantity, "order": round((o + 1) / 2, 6),
                         "mean": float(R[:, j].mean()), "low": float(low), "high": float(high)})
    return pd.DataFrame(rows)


def effects_table(effects):
    """The table of :func:`order_effects` for reading: one row per order, the
    mean and 90 % HDI of the mean resultant length within and between animals."""
    text = [f"{row.mean:.2f} [{row.low:.2f}, {row.high:.2f}]"
            for row in effects.itertuples()]
    return effects.assign(text=text).pivot(index="order", columns="quantity", values="text")[
        list(dict.fromkeys(effects["quantity"]))].rename_axis(columns=None)


def observed_agreement(means):
    """Mean resultant length of the animals' mean directions at each order."""
    g = means.assign(z=np.exp(1j * means["y"])).groupby(means["t_order"].round(6))["z"].mean()
    return pd.Series(np.abs(g.to_numpy()), index=((g.index + 1) / 2).round(6), name="observed")


def observed_resultant_lengths(df, min_steps=10):
    """The two quantities that the models describe, computed from the headings
    at each order: ``within`` is the mean resultant length of a locust's
    headings, averaged over the locusts with at least ``min_steps`` steps
    (with few steps it is biased upwards), and ``between`` that of the
    locusts' mean directions (:func:`observed_agreement`)."""

    g = df.assign(z=np.exp(1j * df["y"])).groupby("animal_id", observed=True).agg(
        z=("z", "mean"), n=("z", "size"), t_order=("t_order", "first"))
    enough = g[g["n"] >= min_steps]
    within = enough["z"].abs().groupby(enough["t_order"].round(6)).mean()
    between = observed_agreement(mean_direction_table(df))
    return pd.DataFrame({"within": within.to_numpy(), "between": between.to_numpy()},
                        index=between.index.rename("order"))


def alignment_stats(idata, df, hdi_prob=0.9, grid_size=50, max_draws=2000, seed=123):
    """Population-level posterior predictive alignment
    (:func:`new_animal_alignment`) on the order/density grids: one curve per
    density level (over order) and one per order level (over density), with
    posterior mean and HDI over ``max_draws`` draws."""
    dens_levels, order_levels = factor_levels(df)

    order_grid = np.linspace(order_levels.min(), order_levels.max(), grid_size)
    density_grid = np.geomspace(max(dens_levels.min(), 1e-6), dens_levels.max(), grid_size)
    rng = np.random.default_rng(seed)
    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    rows = rng.choice(total, size=min(max_draws, total), replace=False)

    def _at(X):
        align = new_animal_alignment(*(v[rows] for v in population_draws(idata, df, X)))
        low, high = linear_hdi(align, hdi_prob, axis=0)
        return {"mean": align.mean(axis=0), "low": low, "high": high}

    pred_i = {}
    for d in dens_levels:
        X = design_matrix(order_grid, np.full_like(order_grid, d, dtype=float))
        pred_i[d] = _at(X)

    pred_ii = {}
    for o in order_levels:
        X = design_matrix(np.full_like(density_grid, o, dtype=float), density_grid)
        pred_ii[o] = _at(X)

    return {
        "pred_i": pred_i,
        "pred_ii": pred_ii,
        "order_grid": order_grid,
        "density_grid": density_grid,
        "dens_levels": dens_levels,
        "order_levels": order_levels,
    }


def polar_pdf_stats(idata, df, hdi_prob=0.90, max_draws=1200, seed=123,
                    theta=None):
    """Predictive densities between and within individuals (:func:`level_pdfs`)
    in each order-density cell, on a 360-point circle: ``summ[level][order,
    density]`` is the median and HDI band over ``max_draws`` posterior draws.
    ``peak_max`` is the highest bound of a band at either level."""
    dens_levels, order_levels = factor_levels(df)
    if theta is None:
        theta = np.linspace(-np.pi, np.pi, 360, endpoint=False)

    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    rows = np.random.default_rng(seed).choice(total, size=min(max_draws, total), replace=False)
    summ = {"between": {}, "within": {}}
    peak_max = 0.0
    for o in order_levels:
        for d in dens_levels:
            X = design_matrix(np.array([o], dtype=float), np.array([d], dtype=float))
            mu, eta, kmu, _ = (v[rows] for v in population_draws(idata, df, X))
            for level, pdfs in level_pdfs(theta[None, :], mu, eta, kmu).items():
                lo, hi = linear_hdi(pdfs, hdi_prob, axis=0)
                summ[level][(float(o), float(d))] = dict(med=np.median(pdfs, axis=0), lo=lo, hi=hi)
                peak_max = max(peak_max, hi.max())

    return {
        "summ": summ,
        "theta": theta,
        "order_levels": order_levels,
        "dens_levels": dens_levels,
        "peak_max": peak_max,
    }
