"""The convergence gate, leave-one-out and leave-one-zebra-out comparison."""
import numpy as np
import pandas as pd

from .models import ALL_MODELS, KAPPA_LINK, KAPPA_TERMS, MODELS, TERM_LABELS
from .step_terms import observation_terms


def loo_comparison(fits, df):
    """PSIS-LOO table for the models, ranked best first.

    ``delta_elpd`` is each model minus the best. ``se_delta`` is the usual
    pointwise SE of the difference; ``se_delta_track`` sums the pointwise
    differences within each individual first, then takes the SE across the 18
    zebras, which allows for dependence between steps of the same animal
    (the more conservative of the two).
    """
    from unwrap.loo import compare_elpd, loo_pointwise

    loo = {name: loo_pointwise(idata)[2] for name, (_, idata) in fits.items()}
    table = compare_elpd(loo, group=df["Track"].to_numpy()).rename(columns={
        "se_delta_group": "se_delta_track", "n_k_over_threshold": "n_k_over_0.7"})
    table["p_loo"] = [float(loo[name].p) for name in table["model"]]
    for i, column in enumerate(("response", "mu", "kappa", "question")):
        table[column] = [ALL_MODELS[name][i] for name in table["model"]]
    return table[["model", "response", "mu", "kappa", "question", "elpd", "se", "p_loo", "pareto_k_max",
                  "n_k_over_0.7", "delta_elpd", "se_delta", "se_delta_track"]]


#: Directions of the step-level fits, which need the circular diagnostics.
STEP_ANGLES = ("Intercept", "Approach", "Observation", "Observation:Approach", "Observation:Condition",
               "1|Observation", "1|Track", "Approach|Track")


def fit_gate(idata, model=None):
    """The notebook's convergence gate on a step-level fit, as numbers.

    Counts the divergences and the estimates with bulk ESS < 400 or R-hat >
    1.01 (``flagged``), with the circular versions for directions. ``model``
    only labels the fit (in the figure's summary cache).
    """
    from unwrap.diagnostics import check_convergence

    check = check_convergence(idata, [v for v in STEP_ANGLES if v in idata.posterior],
                              var_names=list(idata.posterior.data_vars), min_ess_tail=0)
    return {"divergences": check.divergences, "flagged": len(check.failed),
            "max_r_hat": check.max_rhat, "min_ess_bulk": check.min_ess_bulk}


def group_direction_parts(post, df):
    """``(draws, steps)`` mean direction and log concentration of
    :func:`models.group_direction_model`, without the effects of the zebras."""
    flat = {k: post[k].stack(sample=("chain", "draw")).transpose(..., "sample")
            for k in ("Observation:Condition", "kappa_Intercept", "kappa_Approach")}
    directions = flat["Observation:Condition"]
    levels = [str(v) for v in directions[directions.dims[0]].to_numpy()]
    cell = [levels.index(f"{o}, {c}") for o, c in zip(df["Observation"], df["Condition"])]
    eta = flat["kappa_Intercept"].to_numpy()[:, None] + (
        flat["kappa_Approach"].to_numpy()[:, None] * df["Approach"].to_numpy(float))
    return directions.to_numpy().T[:, cell], eta


def group_direction_loo(idata, df, *, n_nodes=7, thin=4, backend=None):
    """Leave-one-zebra-out ELPD and Pareto k of every zebra for
    :func:`models.group_direction_model`, by the method of :func:`group_loo_comparison`."""
    import importlib.util

    from unwrap.loo import loo_group_marginal

    idata = idata.isel(draw=slice(None, None, thin))
    mu, eta = group_direction_parts(idata.posterior, df)
    res = loo_group_marginal(
        idata, df["Track"].astype(str).to_numpy(), mu=mu, eta=eta, y=df["Heading"].to_numpy(float),
        concentration_sigma="kappa_1|Track_sigma",
        concentration_slopes=[("kappa_Approach|Track_sigma", df["Approach"].to_numpy(float))],
        n_nodes=n_nodes, kappa_link="exp",
        backend=backend or ("jax" if importlib.util.find_spec("jax") else "numpy"))
    return pd.DataFrame({"elpd_i": np.asarray(res.elpd_i, float), "pareto_k": np.asarray(res.pareto_k, float)},
                        index=pd.Index(np.asarray(res.groups).astype(str), name="Track"))


def has_group_offset(post):
    """Whether a fit measures direction from the group (``offset(GroupHeading)``).

    Every model in :data:`MODELS` does; older single-flight fits without
    alignment or flight terms did not.
    """
    return ("kappa_AlignmentZ" in post or "Observation" in post
            or "1|Observation" in post or "kappa_AlignmentZ|Track" in post
            or "kappa_Approach|Track" in post or "kappa_SpeedZ" in post)


def fixed_parts(post, df):
    """``(S, n)`` mean-direction and kappa predictors without the zebra terms.

    The population part of each step's predictors for every posterior draw
    (chains stacked): the group offset (group models), intercepts, approach,
    flight terms and alignment slopes, but not ``1|Track`` /
    ``kappa_1|Track``. Used to integrate a held-out zebra's offsets out
    (:func:`group_loo_comparison`).
    """
    def v(name):
        if name not in post:
            return None
        return post[name].stack(sample=("chain", "draw")).to_numpy()

    x = df["Approach"].to_numpy(float)
    mu = v("Intercept")[:, None] + v("Approach")[:, None] * x
    if has_group_offset(post):
        mu = mu + df["GroupHeading"].to_numpy(float)
    S = mu.shape[0]
    mu_obs, eta_obs = observation_terms(post, df, x, draws=np.arange(S))
    mu = mu + mu_obs
    eta = v("kappa_Intercept")[:, None] + v("kappa_Approach")[:, None] * x + eta_obs
    for term in KAPPA_TERMS:
        if f"kappa_{term}" in post:
            col = df[term].to_numpy(float)
            eta = eta + v(f"kappa_{term}")[:, None] * col
            if f"kappa_Approach:{term}" in post:
                eta = eta + v(f"kappa_Approach:{term}")[:, None] * x * col
    return mu, eta


def group_loo_comparison(fits, df, *, n_nodes=40, n_slope_nodes=7, slope_thin=4,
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
    (:func:`unwrap.loo.loo_group_marginal`), so this asks how well a
    model predicts a held-out zebra. ``se_delta`` is the SE of the
    paired differences across individuals. ``pareto_k`` above 0.7 flags zebras
    whose PSIS estimate is unreliable (they would need an exact refit
    without that zebra). ``backend`` is passed to ``loo_group_marginal``;
    None uses ``"jax"`` when JAX is installed (the same numbers, much
    faster on a GPU) and ``"numpy"`` otherwise.
    """
    from unwrap.loo import compare_elpd, loo_group_marginal

    if backend is None:
        import importlib.util
        backend = "jax" if importlib.util.find_spec("jax") else "numpy"

    results = {}
    for name, (_, idata) in fits.items():
        if any(f"kappa_{t}|Track_sigma" in idata.posterior
               for t in ("Approach",) + KAPPA_TERMS):
            # Every slope_thin-th draw keeps the cost of the adaptive rule down.
            idata = idata.isel(draw=slice(None, None, slope_thin))
        mu, eta = fixed_parts(idata.posterior, df)
        # Per-zebra concentration slopes are integrated out jointly with the
        # intercept (adaptive quadrature, unwrap.loo).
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
    table = compare_elpd(results).drop(columns=["n", "n_better"]).rename(
        columns={"elpd": "elpd_loio", "n_k_over_threshold": "n_k_over_0.7"})
    table["zebras_k_over_0.7"] = [
        ", ".join(str(g) for g in results[m].groups[results[m].pareto_k > 0.7])
        for m in table["model"]]
    for col, i in (("mu", 1), ("kappa", 2), ("question", 3)):
        table[col] = [ALL_MODELS[m][i] for m in table["model"]]
    # Column names shared with loo_comparison, so the plots take either
    # table: here every difference is already across individuals.
    table["elpd"] = table["elpd_loio"]
    table["se_delta_track"] = table["se_delta"]
    table = table.sort_values("delta_elpd", ascending=False).reset_index(drop=True)
    # Each zebra's ELPD and Pareto k per model, for the paired steps
    # (group_loo_steps) and the diagnostics.
    table.attrs["elpd_i"] = {m: pd.Series(np.asarray(r.elpd_i, float),
                                          index=np.asarray(r.groups).astype(str))
                             for m, r in results.items()}
    table.attrs["pareto_k"] = {m: pd.Series(np.asarray(r.pareto_k, float),
                                            index=np.asarray(r.groups).astype(str))
                               for m, r in results.items()}
    return table


def group_loo_steps(table, models=None, exclude=()):
    """Paired leave-one-zebra-out gains up the model ladder.

    For each model in ``models`` (default: :data:`MODELS`, in order) against
    the one before it: the ELPD gain summed over zebras, its standard error
    from the paired per-zebra differences (``sqrt(n) * sd``), and how many
    zebras the larger model predicts better. ``exclude`` drops zebras from
    the sums (a sensitivity check for zebras with a high Pareto k; their
    PSIS estimates are left out, nothing is refitted). ``table`` is the
    result of :func:`group_loo_comparison`.
    """
    from unwrap.loo import compare_elpd

    models = list(MODELS) if models is None else list(models)
    scores = {m: table.attrs["elpd_i"][m].drop(index=list(exclude), errors="ignore") for m in models}
    steps = compare_elpd(scores, reference="previous").iloc[1:]
    return pd.DataFrame({
        "step": [f"{small} -> {large}" for small, large in zip(models, models[1:])],
        "delta_elpd": steps["delta_elpd"].to_numpy(), "se": steps["se_delta"].to_numpy(),
        "zebras_better": steps["n_better"].to_numpy(), "zebras": steps["n"].to_numpy()})


# --- Notebook tables ------------------------------------------------------


_LABELS = {term: label for term, label in TERM_LABELS.items() if term != "SpeedSq"}
#: Population parameters of the "+ neighbor alignment" model, in words.
POPULATION_PARAMETERS = {
    "Intercept": "Mean direction relative to the neighbors, before the approach",
    "Approach": "Mean direction: change with the approach",
    "1|Track_kappa": "Concentration of the individuals' shifts in mean direction",
    "kappa_Intercept": "Concentration before the approach, average predictors",
    "kappa_Approach": "Concentration: change with the approach",
    **{f"kappa_{t}": f"Concentration: {label}, before the approach" for t, label in _LABELS.items()},
    **{f"kappa_Approach:{t}": f"Concentration: change in the slope of {label} with the approach"
       for t, label in _LABELS.items()},
    "kappa_1|Track_sigma": "Differences between individuals: concentration (SD)",
    "kappa_Approach|Track_sigma": "Differences between individuals: change with the approach (SD)",
    **{f"kappa_{t}|Track_sigma": f"Differences between individuals: slope of {label} (SD)"
       for t, label in _LABELS.items()},
}


def population_table(idata, hdi_prob=0.9):
    """Mean and HDI of the population parameters of a fit, with a description of
    each and its name in the model code. The mean directions are in radians, and
    the concentration is on the log scale."""
    from unwrap.diagnostics import circular_summary

    names = [name for name in POPULATION_PARAMETERS if name in idata.posterior]
    rows = circular_summary(idata, var_names=names, hdi_prob=hdi_prob,
                            circ_var_names=["Intercept", "Approach"]).loc[names]
    out = rows.iloc[:, [0, 2, 3]].set_axis(["mean", "low", "high"], axis=1)
    out["name in the code"] = out.index
    return out.set_axis([POPULATION_PARAMETERS[name] for name in names]).rename_axis("parameter")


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

    ``table`` is the result of :func:`group_loo_comparison`. Returns ``(k_table,
    high_k)``: the per-model table and the sorted zebras above the threshold
    in any model, for :func:`group_loo_steps` ``exclude=``.
    """
    k = table.attrs["pareto_k"]
    models = list(MODELS) if models is None else list(models)
    k_table = pd.DataFrame(
        [{"model": m, "max k": float(k[m].max()),
          f"individuals with k > {threshold}": ", ".join(k[m].index[k[m] > threshold])}
         for m in models])
    high_k = sorted({z for m in models for z in k[m].index[k[m] > threshold]})
    return k_table, high_k
