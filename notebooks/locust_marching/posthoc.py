"""Post-hoc computations for notebooks/locust_marching/locust_marching.ipynb.

Entry point per figure/evaluation block in the notebook (the matplotlib
"how" lives in ``plots.py``, which calls into this module
so the notebook cells stay one call):

- :func:`fit_table`: the step-level modelling table of the hierarchical
  fits (categorical ``animal_id``, wrapped ``y``, scaled predictors);
- :func:`sampling_gates`: the hard sampling gates every candidate fit
  must pass (the models are in ``models.py``, the fits in ``fit.py``);
- :func:`loio_comparison`: PSIS leave-one-individual-out of every
  candidate (:func:`unwrap.inference.loo_group_marginal`), ranked by ΔELPD
  vs the best, with the Pareto k summary (:func:`high_k_individuals`);
- :func:`own_direction_comparison`: the same for the full model's
  candidates, and :func:`step_comparison` for the models that build up to it;
- :func:`alignment_stats`: posterior predictive alignment of a new animal
  under the full model on the order/density grids (90 % HDI);
- :func:`polar_pdf_stats`: per-cell posterior predictive density of a
  heading of a new animal (median + 90 % HDI band) for the polar
  small-multiples;
- :func:`data_cell_bootstrap` / :func:`model_cell_ppc`: the hierarchical
  bootstrap of the alignment statistic (resample animals, then steps
  within animals) for each observed order-density cell, on the data vs
  on the individual-level posterior predictive;
- :func:`individual_ppc`: per-animal alignment, within-animal bootstrap
  (data) vs individual-level posterior predictive (model).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import arviz as az
import xarray as xr

from unwrap.circular import (
    circular_summary,
    A_of_kappa as _A_of_kappa,
)
from unwrap.link import softplus as _softplus_np
from unwrap.inference import compare_group_loo, loo_group_marginal

# ----------------------------------------------------------------------
# Transform helpers (the original analysis' definitions, kept verbatim).
# ----------------------------------------------------------------------
DENS_MIN = 1.0
DENS_MAX = 64.0


def normalize(x):
    return (np.asarray(x, float) * 2.0) - 1.0


def log2_scale(x, min_size=DENS_MIN, max_size=DENS_MAX):
    x = np.asarray(x, float)
    return np.log2(x / min_size) / np.log2(max_size / min_size)


# ----------------------------------------------------------------------
# Posterior linear predictors (shared by the figure entries).
# ----------------------------------------------------------------------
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
    within = sum(wi * _A_of_kappa(_softplus_np(eta + sigma * xi)) for xi, wi in zip(x, w))
    return within * _A_of_kappa(kmu) * np.cos(mu)


def new_animal_pdf(theta, mu, eta, kmu, sigma):
    """Density of a heading of a new animal at ``theta``, (draw, theta). The
    mean direction integrates out exactly (two convolved von Mises
    distributions) and the concentration offset by quadrature. ``mu``,
    ``eta``, ``kmu`` and ``sigma`` have shape (draw, 1)."""
    from unwrap.bessel import log_i0

    x, w = _offset_nodes()
    out = 0.0
    for xi, wi in zip(x, w):
        k = _softplus_np(eta + sigma * xi)
        length = np.sqrt(k ** 2 + kmu ** 2 + 2 * k * kmu * np.cos(theta - mu))
        out = out + wi * np.exp(log_i0(length) - log_i0(k) - log_i0(kmu))
    return out / (2 * np.pi)


def _make_X(order_vals, density_vals):
    """The scaled predictors of the prediction grids."""
    X = pd.DataFrame({"order": order_vals, "density": density_vals})
    X["t_order"] = normalize(X["order"].astype(float))
    X["t_density"] = normalize(log2_scale(X["density"].astype(float)))
    return X


def _levels(df):
    """Descending level vectors and the prediction grids (descending so
    legends/rows run largest -> smallest, as in the original figures)."""
    dens_levels = np.sort(df["density"].unique())[::-1]
    order_levels = np.sort(df["order"].unique())[::-1]
    return dens_levels, order_levels


# ----------------------------------------------------------------------
# Entry point 2: the step-level modelling table of the final fit
# ----------------------------------------------------------------------
def fit_table(merged_df):
    """The step-level modelling table: categorical ``animal_id``, wrapped
    ``y`` and the scaled predictors (the dead per-animal subsample branch
    of the original cell is dropped: ``n_samples_per_id`` was None)."""
    df = merged_df.copy()

    # Ensure categorical id
    df["animal_id"] = df["animal_id"].astype("category")

    # Wrap y to (-pi, pi]
    df["y"] = ((df["direction"] + np.pi) % (2 * np.pi)) - np.pi
    df["t_density"] = normalize(log2_scale(df["density"].astype(float), DENS_MIN, DENS_MAX))
    df["t_order"] = normalize(df["order"].astype(float))

    print(f"num_samples: {df.shape[0]}")
    return df


# ----------------------------------------------------------------------
# Entry point 3: sampling gates and PSIS-LOIO of the five candidates
# ----------------------------------------------------------------------
#: Hard gates on every free parameter of every candidate fit.
GATES = dict(max_rhat=1.01, min_ess=400, max_divergences=0)


def sampling_gates(idata):
    """R-hat, bulk and tail ESS over every free parameter, and the number
    of divergences. Tail ESS is the smaller of the 5% and 95% quantile ESS.
    Returns a dict with the worst values and the parameters that hold them."""
    post = idata.posterior
    names, rhat, bulk, tail = [], [], [], []
    for v in post.data_vars:
        da = post[v]
        if any(d.startswith("__obs__") for d in da.dims):
            continue                                  # deterministics per observation
        x = da.values.reshape(da.sizes["chain"], da.sizes["draw"], -1)
        for j in range(x.shape[2]):
            names.append(v if x.shape[2] == 1 else f"{v}[{j}]")
            rhat.append(float(az.rhat(x[..., j])))
            bulk.append(float(az.ess(x[..., j], method="bulk")))
            tail.append(min(float(az.ess(x[..., j], method="quantile", prob=p))
                            for p in (0.05, 0.95)))
    rhat, bulk, tail = map(np.asarray, (rhat, bulk, tail))
    out = {
        "n_params": len(names),
        "max_rhat": float(rhat.max()), "max_rhat_param": names[int(rhat.argmax())],
        "min_ess_bulk": float(bulk.min()), "min_ess_bulk_param": names[int(bulk.argmin())],
        "min_ess_tail": float(tail.min()), "min_ess_tail_param": names[int(tail.argmin())],
        "divergences": int(idata.sample_stats.diverging.sum()),
    }
    out["passed"] = (out["max_rhat"] <= GATES["max_rhat"]
                     and min(out["min_ess_bulk"], out["min_ess_tail"]) >= GATES["min_ess"]
                     and out["divergences"] <= GATES["max_divergences"])
    return out


def loio(model, idata, df, n_nodes=60, method="adaptive"):
    """PSIS leave-one-individual-out of one hierarchical fit.

    Each held-out individual's concentration offset is integrated over
    N(0, sigma^2) by adaptive quadrature around each draw's and
    individual's mode (:func:`unwrap.inference.loo_group_marginal`).
    ``n_nodes`` matters only with ``method="gauss_hermite"``, the earlier
    prior-spread rule."""
    # The predictors are constant within an individual, so predict once per
    # individual (444 rows, not 23,740) and expand to the observations: this
    # keeps the memory of five comparisons within a laptop's.
    ids = df["animal_id"].astype(str).to_numpy()
    first = df.groupby(ids, sort=False).head(1)
    pred = model.predict(idata, data=first, kind="response_params",
                         include_group_specific=False, inplace=False)
    row = pd.Index(first["animal_id"].astype(str)).get_indexer(ids)
    mu = pred.posterior["mu"].values[..., row]
    kappa = pred.posterior["kappa"].values[..., row]
    del pred
    return loo_group_marginal(
        idata, ids, mu=mu, kappa=kappa, y=df["y"].to_numpy(),
        concentration_sigma="kappa_1|animal_id_sigma", n_nodes=n_nodes, method=method)


def loio_comparison(fits, df, n_nodes=60):
    """PSIS-LOIO of every candidate, ranked by ELPD with paired differences
    across individuals. Returns ``(table, results)``; ``table`` has the
    columns the figures read (``pretty_name``, ``delta_elpd``,
    ``se_delta_elpd``, ``has_order``) and the Pareto k summary."""
    import gc

    results = {}
    for name, (model, idata) in fits.items():
        results[name] = loio(model, idata, df, n_nodes=n_nodes)
        gc.collect()
    table = compare_group_loo(results).rename(
        columns={"model": "pretty_name", "se_delta": "se_delta_elpd"})
    table["has_order"] = table["pretty_name"].str.contains("Order")
    table["best_model"] = table.loc[0, "pretty_name"]
    return table, results


def mean_direction_table(df):
    """One row per animal: the direction ``y`` of its mean step vector (the
    steps have equal length) and its scaled predictors."""
    g = df.assign(C=np.cos(df["y"]), S=np.sin(df["y"])).groupby("animal_id", observed=True)
    out = g.agg(C=("C", "sum"), S=("S", "sum"), t_density=("t_density", "first"),
                t_order=("t_order", "first")).reset_index()
    out["y"] = np.arctan2(out["S"], out["C"])
    return out.drop(columns=["C", "S"])


def standard_names(idata, df):
    """A fit of ``models.individual_direction_model`` with the names and the
    order of animals of ``models.own_direction_model``: ``mu`` (0 with one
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


def _agreement_by_animal(post, df):
    """``agreement`` of :func:`standard_names` for each animal, (draw, animal)."""
    k = post["agreement"].values.reshape(post["agreement"].shape[0]
                                         * post["agreement"].shape[1], -1)
    table = df.groupby("animal_id", observed=True)["t_order"].first()
    level = np.unique(table.round(6), return_inverse=True)[1]
    return k[:, level] if k.shape[1] > 1 else np.repeat(k, len(table), axis=1)


def _own_direction_eta(idata, df, name):
    """Linear predictor ``name`` (``"kappa"`` or ``"kmu"``) of an
    own-direction model without the animals' offsets, (draw, animal)."""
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


def own_direction_log_lik(idata, df, step=0.125, chunk=100):
    """Log likelihood of each animal's headings as a new animal, (draw,
    animal). The direction integrates out in closed form,

        p(y_i | mu, kappa, kappa_mu)
            = I0(|kappa (C_i, S_i) + kappa_mu (cos mu, sin mu)|)
              / ((2 pi I0(kappa))^n_i I0(kappa_mu)),

    with ``C_i`` and ``S_i`` the sums of the cosines and sines of the
    ``n_i`` headings, and the concentration offset on a grid of the linear
    predictor with spacing ``step``."""
    from unwrap.bessel import log_i0

    g = df.assign(C=np.cos(df["y"]), S=np.sin(df["y"])).groupby("animal_id", observed=True)
    C, S = (g[c].sum().to_numpy()[:, None] for c in ("C", "S"))
    n = g.size().to_numpy(float)
    eta = _own_direction_eta(idata, df, "kappa")
    post = idata.posterior
    kmu = (_agreement_by_animal(post, df) if "agreement" in post
           else np.logaddexp(0.0, _own_direction_eta(idata, df, "kmu")))
    sigma = post["sigma"].values.ravel()
    mu = post["mu"].values.ravel() if "mu" in post else np.zeros(len(sigma))
    if sigma.min() < step:
        raise ValueError(f"the smallest between-animal SD ({sigma.min():.3g}) is below the "
                         f"grid spacing ({step:g}); pass a smaller step")
    grid = np.arange(-15.0, 60.0, step)
    k = np.logaddexp(0.0, grid)
    base = -np.outer(n, log_i0(k) + np.log(2 * np.pi)) + np.log(step)
    out = np.empty(eta.shape)
    for i in range(0, len(eta), chunk):
        s = slice(i, i + chunk)
        m, sd, q = mu[s, None, None], sigma[s, None, None], kmu[s][:, :, None]
        ll = (log_i0(np.hypot(k * C + q * np.cos(m), k * S + q * np.sin(m))) - log_i0(q) + base
              - 0.5 * ((grid - eta[s][:, :, None]) / sd) ** 2 - np.log(sd)
              - 0.5 * np.log(2 * np.pi))
        top = ll.max(-1, keepdims=True)
        out[s] = np.log(np.exp(ll - top).sum(-1)) + top[..., 0]
    return out


def own_directions(idata, df, seed=123):
    """Posterior draws of each animal's direction, (draw, animal), for a fit
    of ``models.own_direction_model(..., integrate=True)``.

    Given the other parameters, an animal's direction is von Mises, with mean
    direction and concentration the angle and length of
    ``kappa_i (C_i, S_i) + kappa_mu,i (cos mu, sin mu)``. One exact draw per
    posterior draw completes the posterior."""
    g = df.assign(C=np.cos(df["y"]), S=np.sin(df["y"])).groupby("animal_id", observed=True)
    resultant = g["C"].sum().to_numpy() + 1j * g["S"].sum().to_numpy()
    post = idata.posterior
    sigma = post["sigma"].values.reshape(-1, 1)
    offset = sigma * post["z"].values.reshape(len(sigma), -1)
    kappa = np.logaddexp(0.0, _own_direction_eta(idata, df, "kappa") + offset)
    kmu = np.logaddexp(0.0, _own_direction_eta(idata, df, "kmu"))
    v = kappa * resultant + kmu * np.exp(1j * post["mu"].values.reshape(-1, 1))
    return np.random.default_rng(seed).vonmises(np.angle(v), np.abs(v))


def compare_versions(sampled, integrated, df, hdi_prob=0.9):
    """The sampled and the integrated fit of one own-direction model side by
    side: mean and HDI of every population parameter. ``difference`` is in
    posterior SDs of the sampled fit. ``attrs["directions"]`` is the largest
    difference between the two in the posterior mean vector of an animal's
    direction (0: identical, 2: opposite and certain)."""
    rows = {}
    for label, idata in (("sampled", sampled), ("integrated", integrated)):
        s = circular_summary(idata, var_names=[v for v in idata.posterior.data_vars
                                               if v not in ("z", "direction")],
                             circ_var_names=["mu"], hdi_prob=hdi_prob)
        rows[label] = s.iloc[:, :4].set_axis(["mean", "sd", "low", "high"], axis=1)
    out = pd.concat(rows, axis=1)
    out["difference"] = ((out[("integrated", "mean")] - out[("sampled", "mean")])
                         / out[("sampled", "sd")])
    a = sampled.posterior["direction"].values
    a = np.exp(1j * a.reshape(-1, a.shape[-1])).mean(0)
    b = np.exp(1j * own_directions(integrated, df)).mean(0)
    out.attrs["directions"] = float(np.abs(a - b).max())
    return out


def own_direction_loio(idata, df):
    """PSIS leave-one-individual-out of an own-direction model, one row per
    animal with ``elpd_i`` and ``pareto_k``."""
    from unwrap.inference import loo_pointwise

    ll = own_direction_log_lik(idata, df)
    ll = ll.reshape(idata.posterior.sizes["chain"], -1, ll.shape[1])
    tree = az.from_dict({"posterior": {"_": np.zeros(ll.shape[:2])},
                         "log_likelihood": {"animal": ll}})
    elpd_i, k, _ = loo_pointwise(tree, var_name="animal")
    ids = df.groupby("animal_id", observed=True).size().index.astype(str)
    return pd.DataFrame({"elpd_i": np.asarray(elpd_i), "pareto_k": np.asarray(k)}, index=ids)


def own_direction_gate(idata):
    """The gate of :func:`sampling_gates` for an own-direction model, whose
    ``direction`` needs circular diagnostics: some animals walk against the
    march, at the seam of the angle. Returns the same worst values, and in
    ``failed`` every quantity outside ``GATES`` with its R-hat and ESS."""
    s = circular_summary(idata, circ_var_names=[v for v in ("mu", "direction")
                                                if v in idata.posterior])
    bad = s[(s["r_hat"] > GATES["max_rhat"])
            | (s[["ess_bulk", "ess_tail"]].min(axis=1) < GATES["min_ess"])]
    out = {"n_params": len(s),
           "max_rhat": float(s["r_hat"].max()), "max_rhat_param": s["r_hat"].idxmax(),
           "min_ess_bulk": float(s["ess_bulk"].min()),
           "min_ess_bulk_param": s["ess_bulk"].idxmin(),
           "min_ess_tail": float(s["ess_tail"].min()),
           "min_ess_tail_param": s["ess_tail"].idxmin(),
           "divergences": int(idata.sample_stats.diverging.sum()),
           "failed": bad[["r_hat", "ess_bulk", "ess_tail"]].to_dict("index")}
    out["passed"] = bad.empty and out["divergences"] <= GATES["max_divergences"]
    return out


def own_direction_comparison(fits, df, hdi_prob=0.9):
    """PSIS leave-one-individual-out of the own-direction candidates
    (``fit.fit_own_direction``), ranked by ELPD with paired differences
    across animals, and the between-animal SD ``sigma`` of the concentration
    with its HDI. Returns ``(table, results)`` with one table of
    :func:`own_direction_loio` per candidate in ``results``."""
    results = {name: own_direction_loio(idata, df) for name, idata in fits.items()}
    best = max(results, key=lambda name: results[name]["elpd_i"].sum())
    rows = []
    for name, r in results.items():
        d = (r["elpd_i"] - results[best]["elpd_i"]).to_numpy()
        sigma, low, high = _linear_hdi_mean(fits[name].posterior["sigma"].values.ravel(), hdi_prob)
        rows.append({"model": name, "elpd": r["elpd_i"].sum(), "delta": d.sum(),
                     "se_delta": np.sqrt(len(d) * d.var(ddof=1)),
                     "pareto_k_max": r["pareto_k"].max(),
                     "n_k_over_0_7": int((r["pareto_k"] > 0.7).sum()),
                     "sigma": sigma, "sigma_low": low, "sigma_high": high})
    return (pd.DataFrame(rows).sort_values("elpd", ascending=False, ignore_index=True), results)


def step_comparison(scores):
    """What each model adds to the one before it. ``scores`` maps the models'
    names, in that order, to the scores of the animals (a Series by animal).
    One row per model with ``elpd``, the paired ``gain`` over the previous
    model with its standard error, and the number of animals it predicts
    ``better``."""
    rows, before = [], None
    for name, s in scores.items():
        row = {"model": name, "elpd": s.sum()}
        if before is not None:
            d = s - before.reindex(s.index)
            assert d.notna().all()
            row |= {"gain": d.sum(), "se_gain": np.sqrt(len(d) * d.var(ddof=1)),
                    "better": int((d > 0).sum()), "n": len(d)}
        rows.append(row)
        before = s
    return pd.DataFrame(rows)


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
    kappas = {q: np.logaddexp(0.0, intercept + slope @ X.T)
              for q, (intercept, slope) in parts.items()} | direct
    for quantity, k in kappas.items():
        R = i1e(k) / i0e(k)
        for j, o in enumerate(orders):
            low, high = _linear_hdi_mean(R[:, j], hdi_prob)[1:]
            rows.append({"quantity": quantity, "order": round((o + 1) / 2, 6),
                         "mean": float(R[:, j].mean()), "low": float(low), "high": float(high)})
    return pd.DataFrame(rows)


def observed_agreement(means):
    """Mean resultant length of the animals' mean directions at each order."""
    g = means.assign(z=np.exp(1j * means["y"])).groupby(means["t_order"].round(6))["z"].mean()
    return pd.Series(np.abs(g.to_numpy()), index=((g.index + 1) / 2).round(6), name="observed")


def high_k_individuals(results):
    """Individuals with Pareto k above the threshold, per candidate."""
    rows = []
    for name, r in results.items():
        for g in r.needs_refit:
            i = int(np.flatnonzero(r.groups == g)[0])
            rows.append({"model": name, "animal_id": g, "pareto_k": float(r.pareto_k[i]),
                         "elpd_i": float(r.elpd_i[i])})
    return pd.DataFrame(rows, columns=["model", "animal_id", "pareto_k", "elpd_i"])


# ----------------------------------------------------------------------
# Entry point 4: posterior predictive directional alignment
# ----------------------------------------------------------------------
def alignment_stats(idata, df, hdi_prob=0.9, grid_size=50, max_draws=2000, seed=123):
    """Posterior predictive alignment of a new animal
    (:func:`new_animal_alignment`) on the order/density grids: one curve per
    density level (over order) and one per order level (over density), with
    posterior mean and HDI over ``max_draws`` draws."""
    dens_levels, order_levels = _levels(df)

    order_grid = np.linspace(order_levels.min(), order_levels.max(), grid_size)
    density_grid = np.geomspace(max(dens_levels.min(), 1e-6), dens_levels.max(), grid_size)
    rng = np.random.default_rng(seed)
    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    rows = rng.choice(total, size=min(max_draws, total), replace=False)

    def _at(X):
        align = new_animal_alignment(*(v[rows] for v in _population(idata, df, X)))
        # az.hdi treats the LAST axis of a raw 2D array as the samples
        # axis, so hand it (n_points, S).
        hdi = az.hdi(align.T, prob=hdi_prob, skipna=True)
        return {"mean": align.mean(axis=0), "low": hdi[:, 0], "high": hdi[:, 1]}

    pred_i = {}
    for d in dens_levels:
        X = _make_X(order_grid, np.full_like(order_grid, d, dtype=float))
        pred_i[d] = _at(X)

    pred_ii = {}
    for o in order_levels:
        X = _make_X(np.full_like(density_grid, o, dtype=float), density_grid)
        pred_ii[o] = _at(X)

    return {
        "pred_i": pred_i,
        "pred_ii": pred_ii,
        "order_grid": order_grid,
        "density_grid": density_grid,
        "dens_levels": dens_levels,
        "order_levels": order_levels,
    }


# ----------------------------------------------------------------------
# Entry point 6: per-cell posterior predictive von Mises PDFs (polar)
# ----------------------------------------------------------------------
def polar_pdf_stats(idata, df, hdi_prob=0.90, max_draws=1200, seed=123,
                    theta=None):
    """Per order-density cell: the posterior predictive density of a heading
    of a new animal (:func:`new_animal_pdf`) on a 900-point circle, as the
    median and HDI band over ``max_draws`` posterior draws."""
    dens_levels, order_levels = _levels(df)
    if theta is None:
        theta = np.linspace(-np.pi, np.pi, 900, endpoint=False)

    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    rows = np.random.default_rng(seed).choice(total, size=min(max_draws, total), replace=False)
    summ = {}
    peak_max = 0.0
    for o in order_levels:
        for d in dens_levels:
            X = _make_X(np.array([o], dtype=float), np.array([d], dtype=float))
            pdfs = new_animal_pdf(theta[None, :],
                                  *(v[rows] for v in _population(idata, df, X)))
            # az.hdi treats the LAST axis of a raw 2D array as the samples axis.
            hdi = az.hdi(pdfs.T, prob=hdi_prob, skipna=True)
            summ[(float(o), float(d))] = dict(
                med=np.median(pdfs, axis=0), lo=hdi[:, 0], hi=hdi[:, 1])
            peak_max = max(peak_max, hdi[:, 1].max())

    return {
        "summ": summ,
        "theta": theta,
        "order_levels": order_levels,
        "dens_levels": dens_levels,
        "peak_max": peak_max,
    }


def _linear_hdi_mean(x, hdi_prob=0.95):
    x = np.asarray(x, float)
    h = az.hdi(x, prob=hdi_prob, skipna=True)
    return float(x.mean()), float(h[0]), float(h[1])


# ----------------------------------------------------------------------
# Entry point 8: empirical hierarchical bootstrap per treatment cell
# ----------------------------------------------------------------------
def data_cell_bootstrap(df, B=1000, ci=0.95, seed=123, n_jobs=-1, verbose=0):
    """Hierarchical bootstrap of the alignment statistic per observed
    order-density cell: resample animals (with replacement), then resample
    steps within each resampled animal; the statistic is
    ``Re(mean(exp(i*y)))`` over the resampled steps, averaged over the
    resampled animals. Returns the per-cell mean and HDI."""
    rng_master = np.random.default_rng(seed)

    records = []
    for aid, g in df.groupby("animal_id", observed=True):
        dens = float(g["density"].iloc[0])
        ordv = float(g["order"].iloc[0])
        u = np.exp(1j * g["y"].to_numpy())
        records.append({"animal_id": aid, "density": dens, "order": ordv, "u": u})
    animal_tbl = pd.DataFrame(records)

    cell_groups = {}
    for (dens, ordv), sub in animal_tbl.groupby(["density", "order"], observed=True):
        cell_groups[(float(dens), float(ordv))] = sub["animal_id"].to_numpy()

    u_by_animal = dict(zip(animal_tbl["animal_id"], animal_tbl["u"]))

    def _hdi_1d(x, prob):
        h = az.hdi(x, prob=prob, skipna=True)
        h = np.asarray(h)
        if h.ndim == 2:
            return float(h[0, 0]), float(h[0, 1])
        return float(h[0]), float(h[1])

    def _bootstrap_one_cell(cell_key, animals, cell_seed):
        rng = np.random.default_rng(cell_seed)
        animals = np.asarray(animals)
        nA = len(animals)
        boots = np.empty(B, dtype=float)

        for b in range(B):
            samp_animals = animals[rng.integers(0, nA, size=nA)]
            z_sum = 0.0 + 0.0j

            for aid in samp_animals:
                u = u_by_animal[aid]
                idx = rng.integers(0, len(u), size=len(u))
                z_sum += u[idx].mean()

            boots[b] = np.real(z_sum / nA)

        low, high = _hdi_1d(boots, ci)

        return {
            "density": cell_key[0],
            "order": cell_key[1],
            "n_animals": int(nA),
            "emp_mean": float(boots.mean()),
            "emp_low": float(low),
            "emp_high": float(high),
        }

    cells = list(cell_groups.items())
    cell_seeds = rng_master.integers(0, 2**32 - 1, size=len(cells), dtype=np.uint32)

    from joblib import Parallel, delayed

    out = Parallel(n_jobs=n_jobs, prefer="threads", verbose=verbose)(
        delayed(_bootstrap_one_cell)(cell_key, animals, int(cell_seeds[i]))
        for i, (cell_key, animals) in enumerate(cells)
    )

    return pd.DataFrame(out)


def _fitted_animals(idata, df):
    """The animals of the fit: a table with ``animal_id``, ``density``,
    ``order`` and ``n_steps``, and the draws of each one's mean direction and
    concentration, both (draw, animal) in the table's order."""
    post = idata.posterior
    table = (df.groupby("animal_id", observed=True)
             .agg(density=("density", "first"), order=("order", "first"), n_steps=("y", "size"))
             .reset_index())
    table["animal_id"] = table["animal_id"].astype(str)
    assert list(post["locust"].values.astype(str)) == list(table["animal_id"])
    direction = post["direction"].values.reshape(-1, len(table))
    offset = post["sigma"].values.reshape(-1, 1) * post["z"].values.reshape(-1, len(table))
    return table, direction, _softplus_np(_own_direction_eta(idata, df, "kappa") + offset)


# ----------------------------------------------------------------------
# Entry point 9: model-side hierarchical bootstrap (cell-level PPC)
# ----------------------------------------------------------------------
def model_cell_ppc(df, idata, B=600, ci=0.95, seed=2025, n_jobs=-1,
                   bootstrap_steps=True):
    """Posterior predictive version of :func:`data_cell_bootstrap`: for
    each bootstrap draw, simulate the same number of steps per animal from
    that animal's own mean direction and concentration under the full model
    and apply the identical hierarchical bootstrap to the simulated data. Returns the per-cell model mean and HDI."""
    rng_master = np.random.default_rng(seed)
    animal_tbl, direction, kappa_all = _fitted_animals(idata, df)
    S_total = len(direction)
    dens_arr = animal_tbl["density"].to_numpy(float)
    order_arr = animal_tbl["order"].to_numpy(float)
    nsteps_arr = animal_tbl["n_steps"].to_numpy(int)

    cell_to_rows = {}
    for i in range(len(animal_tbl)):
        key = (float(dens_arr[i]), float(order_arr[i]))
        cell_to_rows.setdefault(key, []).append(i)

    def _hdi_1d(x, prob):
        h = az.hdi(x, prob=prob, skipna=True)
        h = np.asarray(h)
        if h.ndim == 2:
            return float(h[0, 0]), float(h[0, 1])
        return float(h[0]), float(h[1])

    def _one_cell(cell_key, row_idx_list, cell_seed):
        rng = np.random.default_rng(cell_seed)
        rows = np.asarray(row_idx_list, dtype=int)
        nA = len(rows)
        boots = np.empty(B, dtype=float)

        for b in range(B):
            samp_rows = rows[rng.integers(0, nA, size=nA)]
            s = int(rng.integers(0, S_total))

            z_sum = 0.0 + 0.0j
            for rr in samp_rows:
                n_steps = int(nsteps_arr[rr])
                mu, kappa = direction[s, rr], kappa_all[s, rr]

                y_rep = rng.vonmises(mu, kappa, size=n_steps)
                u = np.exp(1j * y_rep)

                if bootstrap_steps:
                    idx = rng.integers(0, n_steps, size=n_steps)
                    z_sum += u[idx].mean()
                else:
                    z_sum += u.mean()

            boots[b] = float(np.real(z_sum / nA))

        low, high = _hdi_1d(boots, ci)
        return {
            "density": cell_key[0],
            "order": cell_key[1],
            "n_animals": int(nA),
            "model_mean": float(boots.mean()),
            "model_low": float(low),
            "model_high": float(high),
        }

    cells = list(cell_to_rows.items())
    cell_seeds = rng_master.integers(0, 2**32 - 1, size=len(cells), dtype=np.uint32)

    from joblib import Parallel, delayed

    out = Parallel(n_jobs=n_jobs, prefer="threads", verbose=0)(
        delayed(_one_cell)(cell_key, row_idx_list, int(cell_seeds[i]))
        for i, (cell_key, row_idx_list) in enumerate(cells)
    )

    return pd.DataFrame(out)


# ----------------------------------------------------------------------
# Entry point 10: per-animal PPC (data bootstrap vs model PPC)
# ----------------------------------------------------------------------
def individual_ppc(df, idata, b_boot=800, s_ppc=400, boot_seed=123,
                   ppc_seed=2025, hdp=0.95):
    """Per animal, within one order-density condition: the within-animal
    bootstrap of the alignment statistic (data) against the individual
    level posterior predictive (model: simulate the same number of steps
    from that animal's own mu/kappa). Returns a one-row-per-animal table;
    the 6x6 panel grid is drawn by the plots module."""
    animal_tbl, direction, kappa_all = _fitted_animals(idata, df)
    S_total = len(direction)
    y_by_animal = {str(aid): g["y"].to_numpy()
                   for aid, g in df.groupby("animal_id", observed=True)}

    def alignment_stat(y):
        y = np.asarray(y, dtype=float)
        return float(np.real(np.exp(1j * y).mean()))

    def bootstrap_alignment(y, B, seed):
        rng = np.random.default_rng(seed)
        u = np.exp(1j * np.asarray(y, dtype=float))
        n = len(u)
        boots = np.empty(B, dtype=float)
        for b in range(B):
            idx = rng.integers(0, n, size=n)
            boots[b] = float(np.real(u[idx].mean()))
        return boots

    rng_master = np.random.default_rng(ppc_seed)
    out_rows = []

    for j, row in enumerate(animal_tbl.itertuples(index=False)):
        aid = row.animal_id
        n_steps = int(row.n_steps)
        y_obs = y_by_animal[aid]

        # ---- DATA bootstrap ----
        boots = bootstrap_alignment(y_obs, B=b_boot, seed=boot_seed + j)
        data_mean = float(boots.mean())
        data_low, data_high = az.hdi(boots, prob=hdp, skipna=True)
        data_low, data_high = float(data_low), float(data_high)

        # ---- MODEL PPC ----
        draw_idx = rng_master.choice(S_total, size=min(s_ppc, S_total), replace=False)

        mu, kappa = direction[draw_idx, j], kappa_all[draw_idx, j]

        rng = np.random.default_rng(ppc_seed + 10_000 + j)
        reps = np.empty(len(draw_idx), dtype=float)
        for i in range(len(draw_idx)):
            y_rep = rng.vonmises(mu[i], kappa[i], size=n_steps)
            reps[i] = alignment_stat(y_rep)

        model_mean = float(reps.mean())
        model_low, model_high = az.hdi(reps, prob=hdp, skipna=True)

        out_rows.append({
            "animal_id": aid,
            "density": float(row.density),
            "order": float(row.order),
            "data_mean": data_mean,
            "data_low": data_low,
            "data_high": data_high,
            "model_mean": model_mean,
            "model_low": float(model_low),
            "model_high": float(model_high),
        })

    return pd.DataFrame(out_rows)
