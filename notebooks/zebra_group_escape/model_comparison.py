"""The convergence gate, leave-one-out and leave-one-zebra-out comparison."""
import numpy as np
import pandas as pd

from .models import ALL_MODELS, KAPPA_LINK, KAPPA_TERMS, MODELS
from .step_terms import _observation_terms


def elpd_by_track(elpd_i, tracks):
    """Sum pointwise ELPD within each zebra (``tracks`` labels each row)."""
    codes, uniq = pd.factorize(pd.Series(tracks))
    return np.bincount(codes, weights=np.asarray(elpd_i, float),
                       minlength=len(uniq))


def loo_comparison(fits, df):
    """PSIS-LOO table for the models, ranked best first.

    ``delta_elpd`` is each model minus the best. ``se_delta`` is the usual
    pointwise SE of the difference; ``se_delta_track`` sums the pointwise
    differences within each zebra first, then takes the SE across the 18
    zebras, which allows for dependence between steps of the same animal
    (the more conservative of the two).
    """
    from unwrap.inference import elpd_diff_from_pointwise, loo_pointwise

    rows, pointwise = [], {}
    for name, (_, idata) in fits.items():
        elpd_i, k, loo = loo_pointwise(idata)
        pointwise[name] = elpd_i
        response, mu_rhs, kappa_rhs, question = ALL_MODELS[name]
        rows.append({
            "model": name, "response": response,
            "mu": mu_rhs, "kappa": kappa_rhs, "question": question,
            "elpd": float(loo.elpd), "se": float(loo.se), "p_loo": float(loo.p),
            "pareto_k_max": float(np.max(k)),
            "n_k_over_0.7": int(np.sum(k > 0.7)),
        })
    table = pd.DataFrame(rows)
    best = table.loc[table["elpd"].idxmax(), "model"]
    tracks = df["Track"].to_numpy()
    d, se, se_t = [], [], []
    for name in table["model"]:
        dd, ss = elpd_diff_from_pointwise(pointwise[name], pointwise[best])
        per_track = elpd_by_track(pointwise[name] - pointwise[best], tracks)
        n = per_track.size
        d.append(dd)
        se.append(ss)
        se_t.append(float(np.sqrt(n * np.var(per_track, ddof=1))) if n > 1 else np.nan)
    table["delta_elpd"] = d
    table["se_delta"] = se
    table["se_delta_track"] = se_t
    return table.sort_values("delta_elpd", ascending=False).reset_index(drop=True)


#: Directions of the step-level fits, which need the circular diagnostics.
_STEP_ANGLES = ("Intercept", "Approach", "Observation", "Observation:Approach",
                "1|Observation", "1|Track", "Approach|Track")


def fit_gate(idata, model=None):
    """The notebook's convergence gate on a step-level fit, as numbers.

    Counts the divergences and the estimates with bulk ESS < 400 or R-hat >
    1.01 (``flagged``), with the circular versions for directions. ``model``
    only labels the fit (in the figure's summary cache).
    """
    from unwrap.diagnostics import circular_summary

    summ = circular_summary(
        idata, circ_var_names=[v for v in _STEP_ANGLES if v in idata.posterior])
    return {"divergences": int(idata.sample_stats.diverging.values.sum()),
            "flagged": int(((summ["ess_bulk"] < 400) | (summ["r_hat"] > 1.01)).sum()),
            "max_r_hat": float(summ["r_hat"].max()),
            "min_ess_bulk": float(summ["ess_bulk"].min())}


def _has_group_offset(post):
    """Whether a fit measures direction from the group (``offset(GroupHeading)``).

    Every model in :data:`MODELS` does; older single-flight fits without
    alignment or flight terms did not.
    """
    return ("kappa_AlignmentZ" in post or "Observation" in post
            or "1|Observation" in post or "kappa_AlignmentZ|Track" in post
            or "kappa_Approach|Track" in post or "kappa_SpeedZ" in post)


def _fixed_parts(post, df):
    """``(S, n)`` mean-direction and kappa predictors without the zebra terms.

    The population part of each step's predictors for every posterior draw
    (chains stacked): the group offset (group models), intercepts, approach,
    flight terms and alignment slopes, but not ``1|Track`` /
    ``kappa_1|Track``. Used to integrate a held-out zebra's offsets out
    (:func:`loio_comparison`).
    """
    def v(name):
        if name not in post:
            return None
        return post[name].stack(sample=("chain", "draw")).to_numpy()

    x = df["Approach"].to_numpy(float)
    mu = v("Intercept")[:, None] + v("Approach")[:, None] * x
    if _has_group_offset(post):
        mu = mu + df["GroupHeading"].to_numpy(float)
    S = mu.shape[0]
    mu_obs, eta_obs = _observation_terms(post, df, x, draws=np.arange(S))
    mu = mu + mu_obs
    eta = v("kappa_Intercept")[:, None] + v("kappa_Approach")[:, None] * x + eta_obs
    for term in KAPPA_TERMS:
        if f"kappa_{term}" in post:
            col = df[term].to_numpy(float)
            eta = eta + v(f"kappa_{term}")[:, None] * col
            if f"kappa_Approach:{term}" in post:
                eta = eta + v(f"kappa_Approach:{term}")[:, None] * x * col
    return mu, eta


def loio_comparison(fits, df, *, n_nodes=40, n_slope_nodes=7, slope_thin=4,
                    n_qmc=1024, force_qmc=False, backend=None):
    """PSIS leave-one-zebra-out table for the models, ranked best first.

    The unit is the zebra: each zebra's whole track is scored with its own
    direction offset (``1|Track``, von Mises) and concentration intercept
    and slopes (``kappa_1|Track``, ``kappa_AlignmentZ|Track``,
    ``kappa_Approach|Track``, Normal) integrated over their population
    distributions (by adaptive quadrature: around each draw's and zebra's
    mode, adaptive Gauss-Hermite with ``n_slope_nodes`` per dimension, on
    every ``slope_thin``-th draw; 5, 7 and 9 nodes agree to about 0.01
    ELPD), and PSIS reweights the
    full-data posterior towards the fit without that zebra
    (:func:`unwrap.inference.loo_group_marginal`), so this asks how well a
    model predicts a new zebra. ``se_delta`` is the SE of the
    paired differences across zebras. ``pareto_k`` above 0.7 flags zebras
    whose PSIS estimate is unreliable (they would need an exact refit
    without that zebra). ``backend`` is passed to ``loo_group_marginal``;
    None uses ``"jax"`` when JAX is installed (the same numbers, much
    faster on a GPU) and ``"numpy"`` otherwise.
    """
    from unwrap.inference import compare_group_loo, loo_group_marginal

    if backend is None:
        import importlib.util
        backend = "jax" if importlib.util.find_spec("jax") else "numpy"

    results = {}
    for name, (_, idata) in fits.items():
        if any(f"kappa_{t}|Track_sigma" in idata.posterior
               for t in ("Approach",) + KAPPA_TERMS):
            # Every slope_thin-th draw keeps the cost of the adaptive rule down.
            idata = idata.isel(draw=slice(None, None, slope_thin))
        mu, eta = _fixed_parts(idata.posterior, df)
        # Per-zebra concentration slopes are integrated out jointly with the
        # intercept (adaptive quadrature, unwrap.inference).
        slopes = [(f"kappa_{col}|Track_sigma", df[col].to_numpy(float))
                  for col in ("Approach",) + KAPPA_TERMS
                  if f"kappa_{col}|Track_sigma" in idata.posterior]
        results[name] = loo_group_marginal(
            idata, df["Track"].astype(str).to_numpy(), mu=mu, eta=eta,
            y=df["Heading"].to_numpy(float), direction_kappa="1|Track_kappa",
            concentration_sigma="kappa_1|Track_sigma",
            concentration_slopes=slopes or None,
            n_nodes=n_slope_nodes if slopes else n_nodes,
            # Tensor-product Gauss-Hermite grows as n_slope_nodes**d; with
            # more than three concentration effects, randomized QMC from a
            # Student-t around the mode (n_qmc points) instead.
            rule="qmc" if len(slopes) + 1 > 3 or force_qmc else None, n_qmc=n_qmc,
            kappa_link="exp" if KAPPA_LINK == "log" else KAPPA_LINK,
            backend=backend)
        del mu, eta
    table = compare_group_loo(results).rename(
        columns={"elpd": "elpd_loio", "n_k_over_threshold": "n_k_over_0.7"})
    table["zebras_k_over_0.7"] = [
        ", ".join(str(g) for g in results[m].groups[results[m].pareto_k > 0.7])
        for m in table["model"]]
    for col, i in (("mu", 1), ("kappa", 2), ("question", 3)):
        table[col] = [ALL_MODELS[m][i] for m in table["model"]]
    # Column names shared with loo_comparison, so the plots take either
    # table: here every difference is already across zebras.
    table["elpd"] = table["elpd_loio"]
    table["se_delta_track"] = table["se_delta"]
    table = table.sort_values("delta_elpd", ascending=False).reset_index(drop=True)
    # Each zebra's ELPD and Pareto k per model, for the paired steps
    # (loio_steps) and the diagnostics.
    table.attrs["elpd_i"] = {m: pd.Series(np.asarray(r.elpd_i, float),
                                          index=np.asarray(r.groups).astype(str))
                             for m, r in results.items()}
    table.attrs["pareto_k"] = {m: pd.Series(np.asarray(r.pareto_k, float),
                                            index=np.asarray(r.groups).astype(str))
                               for m, r in results.items()}
    return table


def loio_steps(table, models=None, exclude=()):
    """Paired leave-one-zebra-out gains up the model ladder.

    For each model in ``models`` (default: :data:`MODELS`, in order) against
    the one before it: the ELPD gain summed over zebras, its standard error
    from the paired per-zebra differences (``sqrt(n) * sd``), and how many
    zebras the larger model predicts better. ``exclude`` drops zebras from
    the sums (a sensitivity check for zebras with a high Pareto k; their
    PSIS estimates are left out, nothing is refitted). ``table`` is the
    result of :func:`loio_comparison`.
    """
    e = table.attrs["elpd_i"]
    models = list(MODELS) if models is None else list(models)
    rows = []
    for small, large in zip(models, models[1:]):
        d = (e[large] - e[small]).drop(index=list(exclude), errors="ignore")
        rows.append({"step": f"{small} -> {large}", "delta_elpd": float(d.sum()),
                     "se": float(np.sqrt(len(d)) * d.std(ddof=1)),
                     "zebras_better": int((d > 0).sum()), "zebras": len(d)})
    return pd.DataFrame(rows)


# --- Notebook tables ------------------------------------------------------


def gate_table(fits):
    """The convergence gate of every fit, one row per model.

    ``fits`` is ``{name: (model, idata)}`` (:func:`fit.fit_models`). Each
    row has the divergences, the number of estimates with bulk ESS < 400 or
    R-hat > 1.01 (circular for the directions) and the worst R-hat and bulk
    ESS (:func:`fit_gate`).
    """
    rows = []
    for name, (_, idata) in fits.items():
        g = fit_gate(idata)
        rows.append({"model": name, "divergences": g["divergences"],
                     "flagged parameters": g["flagged"],
                     "max r_hat": g["max_r_hat"], "min ess_bulk": g["min_ess_bulk"]})
    return pd.DataFrame(rows)


def pareto_k_table(table, models=None, threshold=0.7):
    """The highest Pareto k of each model and the zebras above ``threshold``.

    ``table`` is the result of :func:`loio_comparison`. Returns ``(k_table,
    high_k)``: the per-model table and the sorted zebras above the threshold
    in any model, for :func:`loio_steps` ``exclude=``.
    """
    k = table.attrs["pareto_k"]
    models = list(MODELS) if models is None else list(models)
    k_table = pd.DataFrame(
        [{"model": m, "max k": float(k[m].max()),
          f"zebras with k > {threshold}": ", ".join(k[m].index[k[m] > threshold])}
         for m in models])
    high_k = sorted({z for m in models for z in k[m].index[k[m] > threshold]})
    return k_table, high_k
