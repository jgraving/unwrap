"""Each locust's own mean direction and concentration, from any of the fits."""
from __future__ import annotations

import re

import numpy as np
import arviz as az


def standard_names(idata, df):
    """A fit of ``models.individual_direction_model`` with the names and the
    order of animals of ``models.direction_agreement_model``: ``mu`` (0 with one
    agreement per order level, where it is fixed and left out), ``direction``,
    ``sigma``, ``z``, the ``kappa`` coefficients, and ``agreement``, one value
    or one per order level. The offsets of the empty group ``none``, which
    have no data, are dropped."""
    import xarray as xr

    from locust_marching.models import TERMS

    post = idata.posterior
    table = df.groupby("animal_id", observed=True)["t_order"].first()
    ids = table.index.astype(str)

    def of_animals(name, factor, rows):
        x = post[name].transpose("chain", "draw", f"{factor}__factor_dim", ...)
        found = x.get_index(f"{factor}__factor_dim").astype(str).get_indexer(ids[rows])
        assert (found >= 0).all(), name
        return x.values.reshape(*x.shape[:3])[:, :, found]

    out = {"kappa_intercept": post["kappa_Intercept"],
           **{f"kappa_{t}": post[f"kappa_{t}"] for t in TERMS},
           "sigma": post["kappa_1|animal_id_sigma"]}
    every = np.ones(len(ids), bool)
    out["z"] = (("chain", "draw", "locust"),
                of_animals("kappa_1|animal_id_offset", "animal_id", every))
    if "1|animal_id" in post:
        out["mu"] = post["1|animal_id_mu"]
        out["agreement"] = post["1|animal_id_kappa"]
        direction = of_animals("1|animal_id", "animal_id", every)
    else:
        level = np.unique(table.round(6), return_inverse=True)[1]
        groups = [f"is_L{j}|locust_L{j}" for j in range(level.max() + 1)]
        out["agreement"] = (("chain", "draw", "level"),
                            np.stack([post[f"{g}_kappa"].values for g in groups], -1))
        direction = np.empty((*post["kappa_Intercept"].shape, len(ids)))
        for j, g in enumerate(groups):
            direction[:, :, level == j] = of_animals(g, f"locust_L{j}", level == j)
    out["direction"] = (("chain", "draw", "locust"), direction)
    keep = {"chain": post["chain"], "draw": post["draw"], "locust": ids}
    tree = az.from_dict({"posterior": {"_": np.zeros(direction.shape[:2])},
                         "sample_stats": {"diverging": idata.sample_stats["diverging"].values}})
    tree["posterior"] = xr.DataTree(xr.Dataset(out, coords=keep))
    return tree


#: What each population parameter is, in the order of :func:`population_table`.
POPULATION_PARAMETERS = {
    "mu": "Mean direction of all individuals, μ",
    "agreement": "Between individuals, κ_μ",
    "kmu_intercept": "Between individuals, κ_μ: intercept",
    "kmu_slope[t_density]": "Between individuals, κ_μ: density",
    "kmu_slope[t_order]": "Between individuals, κ_μ: order",
    "kmu_slope[t_density:t_order]": "Between individuals, κ_μ: density × order",
    "kappa_intercept": "Within individuals, κ: intercept",
    "kappa_slope[t_density]": "Within individuals, κ: density",
    "kappa_slope[t_order]": "Within individuals, κ: order",
    "kappa_slope[t_density:t_order]": "Within individuals, κ: density × order",
    "sigma": "Within individuals, κ: SD of the differences between individuals, σ_κ",
}

#: The same for ``models.mean_direction_model``, with the names Bambi gives them.
MEAN_DIRECTION_PARAMETERS = {
    "Intercept": "Mean direction: intercept",
    "t_density": "Mean direction: density",
    "t_order": "Mean direction: order",
    "t_density:t_order": "Mean direction: density × order",
    "kappa_Intercept": "Between individuals, κ: intercept",
    "kappa_t_density": "Between individuals, κ: density",
    "kappa_t_order": "Between individuals, κ: order",
    "kappa_t_density:t_order": "Between individuals, κ: density × order",
}


def population_table(idata, hdi_prob=0.9):
    """Mean and HDI of the population parameters of a fit, with a description
    of each and its name in the model code. Coefficients are on the scale of
    the linear predictor, and ``mu`` is in radians."""
    from unwrap.diagnostics import circular_summary

    names = [v for v in idata.posterior.data_vars if v not in ("z", "direction")]
    rows = circular_summary(idata, var_names=names, hdi_prob=hdi_prob,
                            circ_var_names=[v for v in names if v in ("mu", "Intercept")])
    described = POPULATION_PARAMETERS
    if "kappa_Intercept" in rows.index:
        described = MEAN_DIRECTION_PARAMETERS
    else:  # standard_names calls the slopes of Bambi's fits kappa_t_order, ...
        rows.index = [re.sub(r"^kappa_(t_.*)$", r"kappa_slope[\1]", name) for name in rows.index]
    rows = rows.loc[[name for name in described if name in rows.index]]
    out = rows.iloc[:, [0, 2, 3]].set_axis(["mean", "low", "high"], axis=1)
    out["name in the code"] = out.index
    return out.set_axis([described[name] for name in out.index]).rename_axis("parameter")


def agreement_by_animal(post, df):
    """``agreement`` of :func:`standard_names` for each animal, (draw, animal)."""
    k = post["agreement"].values.reshape(post["agreement"].shape[0]
                                         * post["agreement"].shape[1], -1)
    table = df.groupby("animal_id", observed=True)["t_order"].first()
    level = np.unique(table.round(6), return_inverse=True)[1]
    return k[:, level] if k.shape[1] > 1 else np.repeat(k, len(table), axis=1)


def direction_agreement_eta(idata, df, name):
    """Linear predictor ``name`` (``"kappa"`` or ``"kmu"``) of an
    direction-agreement model without the animals' offsets, (draw, animal)."""
    from locust_marching.models import TERMS, animal_predictors

    post = idata.posterior
    if "agreement" in post:  # standard_names: Bambi's uncentred intercept
        x = animal_predictors(df, TERMS)
        first = df.groupby("animal_id", observed=True)[["t_density", "t_order"]].first()
        x = x.assign(**first, **{TERMS[2]: first["t_density"] * first["t_order"]})
        return post["kappa_intercept"].values.reshape(-1, 1) + sum(
            post[f"kappa_{t}"].values.reshape(-1, 1) * x[t].to_numpy() for t in TERMS)
    n = df["animal_id"].nunique()
    eta = np.repeat(post[f"{name}_intercept"].values.reshape(-1, 1), n, axis=1)
    if f"{name}_slope" in post:
        terms = [str(t) for t in post["term"].values]
        slope = post[f"{name}_slope"].values.reshape(-1, len(terms))
        eta = eta + slope @ animal_predictors(df, terms).to_numpy().T
    return eta


def individual_directions(idata, df, seed=123):
    """Posterior draws of each animal's direction, (draw, animal), for a fit
    of ``models.direction_agreement_model(..., integrate=True)``.

    Given the other parameters, an animal's direction is von Mises, with mean
    direction and concentration the angle and length of
    ``kappa_i (C_i, S_i) + kappa_mu,i (cos mu, sin mu)``. One exact draw per
    posterior draw completes the posterior."""
    g = df.assign(C=np.cos(df["y"]), S=np.sin(df["y"])).groupby("animal_id", observed=True)
    resultant = g["C"].sum().to_numpy() + 1j * g["S"].sum().to_numpy()
    post = idata.posterior
    sigma = post["sigma"].values.reshape(-1, 1)
    offset = sigma * post["z"].values.reshape(len(sigma), -1)
    kappa = np.exp(direction_agreement_eta(idata, df, "kappa") + offset)
    kmu = np.logaddexp(0.0, direction_agreement_eta(idata, df, "kmu"))
    v = kappa * resultant + kmu * np.exp(1j * post["mu"].values.reshape(-1, 1))
    return np.random.default_rng(seed).vonmises(np.angle(v), np.abs(v))


def fitted_animals(idata, df):
    """The animals of the fit: a table with ``animal_id``, ``density``,
    ``order`` and ``n_steps``, and the draws of each one's mean direction and
    concentration, both (draw, animal) in the table's order. If the fit
    integrated the directions out, :func:`individual_directions` draws them."""
    post = idata.posterior
    table = (df.groupby("animal_id", observed=True)
             .agg(density=("density", "first"), order=("order", "first"), n_steps=("y", "size"))
             .reset_index())
    table["animal_id"] = table["animal_id"].astype(str)
    assert list(post["locust"].values.astype(str)) == list(table["animal_id"])
    direction = (post["direction"].values.reshape(-1, len(table)) if "direction" in post
                 else individual_directions(idata, df))
    offset = post["sigma"].values.reshape(-1, 1) * post["z"].values.reshape(-1, len(table))
    return table, direction, np.exp(direction_agreement_eta(idata, df, "kappa") + offset)
