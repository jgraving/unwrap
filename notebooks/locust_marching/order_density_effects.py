"""How agreement and alignment depend on order and density, for a new locust."""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi, linear_hdi_mean
from unwrap.vonmises import resultant_length_from_concentration

from .step_table import design_matrix, factor_levels


def _population(idata, df, X):
    """Draws of the full model for a new animal at the rows of ``X`` (raw
    scaled predictors): ``mu`` (draw, 1), the linear predictor of the
    concentration without an offset and the agreement ``kappa_mu``, both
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


def _offset_nodes(n=21):
    """Gauss-Hermite nodes and weights of a standard normal."""
    x, w = np.polynomial.hermite_e.hermegauss(n)
    return x, w / w.sum()


def new_animal_alignment(mu, eta, kmu, sigma):
    """Expected ``cos`` of the headings of a new animal, (draw, row): the
    alignment of the headings with the animal's mean direction, averaged over
    the concentration offset, times that of the mean direction with the
    march."""
    x, w = _offset_nodes()
    within = sum(wi * resultant_length_from_concentration(np.exp(eta + sigma * xi)) for xi, wi in zip(x, w))
    return within * resultant_length_from_concentration(kmu) * np.cos(mu)


def new_animal_pdf(theta, mu, eta, kmu, sigma):
    """Density of a heading of a new animal at ``theta``, (draw, theta). The
    mean direction integrates out exactly (two convolved von Mises
    distributions) and the concentration offset by quadrature. ``mu``,
    ``eta``, ``kmu`` and ``sigma`` have shape (draw, 1)."""
    from unwrap.vonmises import log_i0

    x, w = _offset_nodes()
    out = 0.0
    for xi, wi in zip(x, w):
        k = np.exp(eta + sigma * xi)
        length = np.sqrt(k ** 2 + kmu ** 2 + 2 * k * kmu * np.cos(theta - mu))
        out = out + wi * np.exp(log_i0(length) - log_i0(k) - log_i0(kmu))
    return out / (2 * np.pi)


def order_effects(idata, df, hdi_prob=0.9):
    """Mean resultant lengths by order, at the mean density of the steps, of
    the mean-direction model (``agreement`` between animals) or an
    own-direction model, the PyMC one or the :func:`standard_names` of a Bambi
    one (``agreement``, and the ``concentration`` of a typical animal's
    headings). The agreement of a Bambi one does not depend on density. One row per quantity and order level: ``mean``, ``low``,
    ``high``."""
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
                 for q, name in (("concentration", "kappa"), ("agreement", "kmu"))}
    elif "agreement" in post:  # standard_names of a Bambi fit
        parts = {"concentration": (
            post["kappa_intercept"].values.reshape(-1, 1),
            np.column_stack([post[f"kappa_{t}"].values.ravel() for t in TERMS]))}
        k = post["agreement"].values
        direct["agreement"] = np.broadcast_to(k.reshape(k.shape[0] * k.shape[1], -1),
                                              (k.shape[0] * k.shape[1], len(orders)))
    else:  # Bambi stores the intercept for uncentred predictors
        parts = {"agreement": (
            post["kappa_Intercept"].values.reshape(-1, 1),
            np.column_stack([post[f"kappa_{t}"].values.ravel() for t in TERMS]))}
    rows = []
    # log link for the concentration of the headings, softplus for the agreement
    inverse = {"concentration": np.exp, "agreement": lambda x: np.logaddexp(0.0, x)}
    kappas = {q: inverse[q](intercept + slope @ X.T)
              for q, (intercept, slope) in parts.items()} | direct
    for quantity, k in kappas.items():
        R = i1e(k) / i0e(k)
        for j, o in enumerate(orders):
            low, high = linear_hdi_mean(R[:, j], hdi_prob)[1:]
            rows.append({"quantity": quantity, "order": round((o + 1) / 2, 6),
                         "mean": float(R[:, j].mean()), "low": float(low), "high": float(high)})
    return pd.DataFrame(rows)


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
    from .step_table import mean_direction_table

    g = df.assign(z=np.exp(1j * df["y"])).groupby("animal_id", observed=True).agg(
        z=("z", "mean"), n=("z", "size"), t_order=("t_order", "first"))
    enough = g[g["n"] >= min_steps]
    within = enough["z"].abs().groupby(enough["t_order"].round(6)).mean()
    between = observed_agreement(mean_direction_table(df))
    return pd.DataFrame({"within": within.to_numpy(), "between": between.to_numpy()},
                        index=between.index.rename("order"))


def _group_draws(idata, df, groups):
    """Draws of the population direction, the agreement and the linear
    predictor of the concentration at each group's stimulus, and ``sigma``."""
    from locust_marching.models import TERMS

    post = idata.posterior
    if "kmu_slope" in post:
        return _population(idata, df, groups)
    # standard_names of a Bambi fit: uncentred predictors, and one agreement
    # for all stimuli or one per order level
    X = np.column_stack([groups["t_density"], groups["t_order"],
                         groups["t_density"] * groups["t_order"]])
    slopes = np.column_stack([post[f"kappa_{t}"].values.ravel() for t in TERMS])
    eta = post["kappa_intercept"].values.reshape(-1, 1) + slopes @ X.T
    agreement = post["agreement"].values
    agreement = agreement.reshape(agreement.shape[0] * agreement.shape[1], -1)
    level = np.zeros(len(groups), int)
    if agreement.shape[1] > 1:
        level = np.unique(groups["t_order"], return_inverse=True)[1]
    mu = post["mu"].values.reshape(-1, 1) if "mu" in post else np.zeros((len(eta), 1))
    return mu, eta, agreement[:, level], post["sigma"].values.reshape(-1, 1)


def simulated_resultant_lengths(idata, df, *, draws=1000, min_steps=10, hdi_prob=0.9, seed=123):
    """What :func:`observed_resultant_lengths` would be for new locusts from an
    own-direction model. For each of ``draws`` posterior draws, every locust is
    replaced by a new one with the same stimulus and number of steps: a new
    mean direction, a new concentration offset and new headings. The same two
    quantities are then computed from the simulated headings, so they can be
    compared with the observed ones directly. One row per quantity (``within``
    and ``between``) and order: ``mean``, ``low``, ``high``."""
    groups = df.groupby("animal_id", observed=True).agg(
        t_density=("t_density", "first"), t_order=("t_order", "first"), n=("y", "size"))
    n = groups["n"].to_numpy()
    row = np.repeat(np.arange(len(n)), n)
    first = np.r_[0, np.cumsum(n)[:-1]]
    orders, level = np.unique(groups["t_order"].round(6), return_inverse=True)
    enough = n >= min_steps

    mu, eta, kmu, sigma = _group_draws(idata, df, groups)
    rng = np.random.default_rng(seed)
    out = np.empty((min(draws, len(eta)), 2, len(orders)))
    for i, k in enumerate(rng.choice(len(eta), size=len(out), replace=False)):
        direction = rng.vonmises(mu[k], kmu[k])
        kappa = np.exp(eta[k] + sigma[k] * rng.standard_normal(len(n)))
        z = np.add.reduceat(np.exp(1j * rng.vonmises(direction[row], kappa[row])), first)
        length = np.abs(z) / n
        for j in range(len(orders)):
            out[i, 0, j] = length[enough & (level == j)].mean()
            out[i, 1, j] = np.abs((z / np.abs(z))[level == j].mean())
    rows = []
    for q, quantity in enumerate(("within", "between")):
        for j, o in enumerate(orders):
            low, high = linear_hdi_mean(out[:, q, j], hdi_prob)[1:]
            rows.append({"quantity": quantity, "order": round((o + 1) / 2, 6),
                         "mean": float(out[:, q, j].mean()), "low": float(low), "high": float(high)})
    return pd.DataFrame(rows)


def alignment_stats(idata, df, hdi_prob=0.9, grid_size=50, max_draws=2000, seed=123):
    """Posterior predictive alignment of a new animal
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
        align = new_animal_alignment(*(v[rows] for v in _population(idata, df, X)))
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
    """Per order-density cell: the posterior predictive density of a heading
    of a new animal (:func:`new_animal_pdf`) on a 900-point circle, as the
    median and HDI band over ``max_draws`` posterior draws."""
    dens_levels, order_levels = factor_levels(df)
    if theta is None:
        theta = np.linspace(-np.pi, np.pi, 900, endpoint=False)

    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    rows = np.random.default_rng(seed).choice(total, size=min(max_draws, total), replace=False)
    summ = {}
    peak_max = 0.0
    for o in order_levels:
        for d in dens_levels:
            X = design_matrix(np.array([o], dtype=float), np.array([d], dtype=float))
            pdfs = new_animal_pdf(theta[None, :],
                                  *(v[rows] for v in _population(idata, df, X)))
            lo, hi = linear_hdi(pdfs, hdi_prob, axis=0)
            summ[(float(o), float(d))] = dict(med=np.median(pdfs, axis=0), lo=lo, hi=hi)
            peak_max = max(peak_max, hi.max())

    return {
        "summ": summ,
        "theta": theta,
        "order_levels": order_levels,
        "dens_levels": dens_levels,
        "peak_max": peak_max,
    }
