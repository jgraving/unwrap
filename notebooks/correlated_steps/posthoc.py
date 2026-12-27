"""Correlated steps: the statistics of the appendix.

Three statistics, with the names the paper uses:

* **residual autocorrelation** (:func:`residual_acf`): what the fitted model
  leaves unexplained, with :data:`N_DRAWS` posterior draws and
  :data:`N_PERMUTATIONS` permutations in the null;
* **heading autocorrelation** (:func:`heading_acf`): the headings around each
  animal's mean resultant vector;
* **turning-angle correlation**: the correlation between successive turns,
  the criterion for the step length (:func:`step_length_sweep`).

They are defined in :mod:`unwrap.autocorrelation`; this module applies them
to the five studies.

:func:`metric_comparison` sets the three measures side by side against a
within-animal permutation null, to show which of them read a high concentration as
dependence (the locusts at the highest density, across the order
treatments).

The robustness checks compare each refit on thinned steps with the full fit
(:func:`effect_table`, :func:`sd_ratios`), rank the density--order
candidates by leave-one-locust-out on every third step
(:func:`group_loo_ranking`) and recompute the standard errors of the step-level
PSIS-LOO comparisons with the animal as the unit (:func:`se_by_animal`).
"""
from __future__ import annotations

import time

import numpy as np
import pandas as pd

from unwrap.autocorrelation import (
    design_effect, expected_vector, heading_autocorrelation, pearson, residual_autocorrelation,  # noqa: F401
    shuffle_headings, shuffle_turns, step_length_correlation, turn_products, turning_angle_correlation,
)
from unwrap.link.numpy import inverse_softplus

from correlated_steps import data

#: posterior draws per residual autocorrelation (spread evenly over chains)
N_DRAWS = 300
#: permutations of each animal's steps in the null
N_PERMUTATIONS = 200
#: bootstrap resamples of the animals (heading autocorrelation)
N_BOOT = 1000
#: interval level everywhere
PROB = 0.90
SEED = 2026

#: lags shown for each study
LAGS = {"locust_marching": range(1, 11), "locust_decision": range(1, 11),
        "bat_homing": range(1, 31), "zebra_group_escape": range(1, 11),
        "beetle_light_pollution": range(1, 6)}


def draw_index(idata, n=N_DRAWS):
    """Indices of ``n`` evenly spaced draws over all chains."""
    post = idata.posterior
    total = post.sizes["chain"] * post.sizes["draw"]
    return np.unique(np.linspace(0, total - 1, min(n, total)).round().astype(int))


def stacked_draws(da, idx):
    """Draws ``idx`` of ``da`` with chain and draw flattened into the first axis."""
    arr = np.asarray(da.transpose("chain", "draw", ...))
    return arr.reshape((-1,) + arr.shape[2:])[idx]


def expected_vectors(study, model, idata, df, n_draws=N_DRAWS):
    """``E[u_t]`` as complex numbers, shape ``(draws, steps)``, under the fit
    ``(model, idata)`` of ``study`` on table ``df`` (in the frame of the
    study's response: compass for the zebras, goal-relative for the bats)."""
    idx = draw_index(idata, n_draws)
    if study == "locust_marching":
        from locust_marching import posthoc as la_posthoc

        # each locust's own mean direction and concentration
        table, direction, kappa = la_posthoc.fitted_animals(idata, df)
        row = pd.Index(table["animal_id"]).get_indexer(df["animal_id"].astype(str))
        return (expected_vector(direction[idx], kappa[idx]))[:, row]
    if study in ("zebra_group_escape", "beetle_light_pollution"):
        import xarray as xr

        post = posterior_dataset(idata)
        per_chain = int(np.ceil(n_draws / post.sizes["chain"]))
        keep = np.unique(np.linspace(0, post.sizes["draw"] - 1, per_chain).round().astype(int))
        sub = xr.DataTree.from_dict({"posterior": post.isel(draw=keep)})
        if study == "beetle_light_pollution":
            from beetle_light_pollution.models import with_condition_indicators

            df = with_condition_indicators(df)
        pred = model.predict(sub, data=df, kind="response_params", inplace=False)
        mu = np.asarray(pred.posterior["mu"].transpose("chain", "draw", ...))
        kappa = np.asarray(pred.posterior["kappa"].transpose("chain", "draw", ...))
        mu, kappa = (a.reshape((-1,) + a.shape[2:]) for a in (mu, kappa))
        return expected_vector(mu, kappa)
    if study == "locust_decision":
        ind = df["animal_id"].to_numpy().astype(int)
        mu = stacked_draws(idata.posterior["mu_sorted"], idx)[:, ind]          # (S, n, 2)
        kappa = stacked_draws(idata.posterior["kappa_sorted"], idx)[:, ind]
        w = stacked_draws(idata.posterior["weights_sorted"], idx)[:, ind]
        return expected_vector(mu, kappa, w).sum(-1)
    if study == "bat_homing":
        mu = stacked_draws(idata.posterior["mu"], idx)
        kappa = stacked_draws(idata.posterior["kappa"], idx)
        p = stacked_draws(idata.posterior["p_goal"], idx)[..., 0]
        return expected_vector(mu, kappa, p)
    raise KeyError(study)


def posterior_dataset(idata):
    """The posterior group as an xarray ``Dataset``, for a DataTree or InferenceData."""
    post = idata["posterior"] if not hasattr(idata.posterior, "stack") else idata.posterior
    return post.to_dataset() if hasattr(post, "to_dataset") else post


def residual_acf(study, model, idata, df, lags=None, *, n_perm=N_PERMUTATIONS, seed=SEED):
    """Residual autocorrelation of a study's fit and its permutation null
    (:func:`unwrap.autocorrelation.residual_autocorrelation`), with the
    ``separation`` of the steps in the study's unit."""
    table = residual_autocorrelation(
        df[data.STUDIES[study].heading].to_numpy(float), expected_vectors(study, model, idata, df),
        data.steps(df), LAGS[study] if lags is None else lags, n_permutations=n_perm, prob=PROB, seed=seed)
    table.insert(1, "separation", table["lag"] * data.STUDIES[study].spacing)
    return table


def heading_acf(study, df, lags=None, *, n_boot=N_BOOT, seed=SEED, heading=None):
    """Heading autocorrelation of a study
    (:func:`unwrap.autocorrelation.heading_autocorrelation`). ``heading``
    names another column of angles (radians) to use instead of the study's
    response (the zebras' heading relative to the neighbors, ``RelHeading``)."""
    table = heading_autocorrelation(
        df[heading or data.STUDIES[study].heading].to_numpy(float), data.steps(df),
        LAGS[study] if lags is None else lags, n_boot=n_boot, prob=PROB, seed=seed)
    table.insert(1, "separation", table["lag"] * data.STUDIES[study].spacing)
    return table


# ----------------------------------------------------------------------
# Estimates on all steps and on thinned steps
# ----------------------------------------------------------------------
#: ``study -> [(label, kind, extractor)]``; ``kind`` is "kappa" (link scale)
#: or "mu" (degrees). Extractors take the posterior and return draws.
def read_parameter(name, *, sel=None):
    """An extractor that returns all draws of ``name`` (at the index ``sel``)."""
    def get(post):
        da = post[name]
        if sel is not None:
            da = da.isel(sel)
        return np.asarray(da).reshape(-1)
    return get


def in_degrees(get):
    """The extractor ``get`` with its draws converted from radians to degrees."""
    return lambda post: np.rad2deg(get(post))


BAT_LABELS = ("eye cover", "+ magnet", "+ anosmia")


def effects(study, idata):
    """The effects shown in the thinning figure, as ``{(label, kind): draws}``."""
    post = idata.posterior
    out = {}
    if study == "locust_marching":
        # kappa: the concentration of a locust's headings around its own mean
        # direction; kappa_mu: the between-individual concentration
        for symbol, name in (("κ", "kappa_slope"), ("κ_μ", "kmu_slope")):
            for label, term in (("order", "t_order"), ("density", "t_density"),
                                ("density × order", "t_density:t_order")):
                out[(f"{symbol}: {label}", "kappa")] = np.asarray(
                    post[name].sel(term=term)).reshape(-1)
        out[("μ: population", "mu")] = in_degrees(read_parameter("mu"))(post)
        out[("σ: individual κ", "sd")] = read_parameter("sigma")(post)
    elif study == "locust_decision":
        for c in (0, 1):
            out[(f"κ, component {c + 1}", "kappa")] = inverse_softplus(
                read_parameter("kappa_pop_sorted", sel={"kappa_pop_sorted_dim_0": c})(post))
        for c in (0, 1):
            out[(f"κ SD, component {c + 1}", "kappa")] = read_parameter(
                "kappa_sigma_sorted", sel={"kappa_sigma_sorted_dim_0": c})(post)
        for c in (0, 1):
            draws = read_parameter("mu_pop_sorted", sel={"mu_pop_sorted_dim_0": c})(post)
            out[(f"μ, component {c + 1}", "mu")] = np.rad2deg(np.angle(np.exp(1j * draws)))
    elif study == "bat_homing":
        for c, label in enumerate(BAT_LABELS):
            out[(f"κ: {label}", "kappa")] = read_parameter("kappa_treat", sel={"kappa_treat_dim_0": c})(post)
        for c, label in enumerate(BAT_LABELS):
            out[(f"p(directed): {label}", "kappa")] = read_parameter(
                "beta_treat", sel={"beta_treat_dim_0": c})(post)
        for c, label in enumerate(BAT_LABELS):
            draws = read_parameter("mu_treat", sel={"mu_treat_dim_0": c})(post)
            out[(f"μ: {label}", "mu")] = np.rad2deg(np.angle(np.exp(1j * draws)))
        out[("σ: tag κ", "sd")] = read_parameter("sigma_kappa_tag")(post)
        out[("σ: tag p", "sd")] = read_parameter("sigma_p_tag")(post)
    elif study == "zebra_group_escape":
        for name, label in ZEBRA_KAPPA_TERMS:
            out[(f"κ: {label}", "kappa")] = read_parameter(f"kappa_{name}")(post)
        out[("μ: approach", "mu")] = in_degrees(read_parameter("Approach"))(post)
    else:
        raise KeyError(study)
    return out


ZEBRA_KAPPA_TERMS = (
    ("Approach", "approach"), ("SpeedZ", "speed"), ("NeighborSpeedZ", "neighbor speed"),
    ("DistanceZ", "distance"), ("AlignmentZ", "alignment"),
    ("Approach:SpeedZ", "approach × speed"),
    ("Approach:NeighborSpeedZ", "appr. × nbr speed"),
    ("Approach:DistanceZ", "appr. × distance"),
    ("Approach:AlignmentZ", "appr. × alignment"))


def summarize_draws(draws, kind):
    """``(mean, low, high, sd)`` of the draws, on the circle (degrees) for ``kind``
    ``"mu"``, with a central interval of probability :data:`PROB`."""
    a = (1 - PROB) / 2
    if kind == "mu":
        centre = np.rad2deg(np.angle(np.exp(1j * np.deg2rad(draws)).mean()))
        rel = np.rad2deg(np.angle(np.exp(1j * np.deg2rad(draws - centre))))
        return (centre, centre + np.quantile(rel, a), centre + np.quantile(rel, 1 - a),
                float(np.std(rel)))
    return (float(np.mean(draws)), float(np.quantile(draws, a)),
            float(np.quantile(draws, 1 - a)), float(np.std(draws)))


def effect_table(study, fits):
    """Posterior mean, :data:`PROB` interval and SD of every effect in each
    fit of ``fits`` (``{label: idata}``, e.g. all steps and every second
    step), one row per effect and fit."""
    rows = []
    for fit_label, idata in fits.items():
        for (name, kind), draws in effects(study, idata).items():
            mean, lo, hi, sd = summarize_draws(draws, kind)
            rows.append({"study": study, "fit": fit_label, "effect": name, "kind": kind,
                         "mean": mean, "lo": lo, "hi": hi, "sd": sd})
    return pd.DataFrame(rows)


def sd_ratios(table, full="All steps"):
    """Posterior SD of each thinned fit over the full fit's, per effect."""
    wide = table.pivot_table(index=["study", "effect", "kind"], columns="fit", values="sd")
    ratios = wide.drop(columns=full).div(wide[full], axis=0)
    return ratios.reset_index()


#: The parameters of :func:`effects` in words, by study and start of the name.
PARAMETER_GROUPS = {
    "locust_marching": (("κ_μ:", "Effects of order and density on κ_μ, between individuals"),
                        ("κ:", "Effects of order and density on κ, within individuals"),
                        ("μ:", "Mean direction of the population"),
                        ("σ:", "Differences between individuals in κ (SD)")),
    "locust_decision": (("κ SD", "Differences between individuals in κ (SD)"),
                        ("κ,", "Concentration κ of each component"),
                        ("μ,", "Mean direction of each component")),
    "bat_homing": (("κ:", "Effects of the treatments on κ"),
                   ("p(directed):", "Effects of the treatments on the mixture weight, p(directed)"),
                   ("μ:", "Effects of the treatments on the mean direction"),
                   ("σ:", "Differences between individuals (SD)")),
    "zebra_group_escape": (("κ:", "Effects of the approach and the neighbors on κ"),
                           ("μ:", "Effect of the approach on the mean direction"))}


def parameter_group(study, effect):
    """The description in :data:`PARAMETER_GROUPS` of an effect of :func:`effects`."""
    return next(text for start, text in PARAMETER_GROUPS[study] if effect.startswith(start))


def sd_ratio_table(table, fit="Every 2nd step"):
    """:func:`sd_ratios` of one thinned fit, as the smallest and largest ratio
    in each group of parameters."""
    ratios = sd_ratios(table)
    ratios["parameters"] = [parameter_group(s, e) for s, e in zip(ratios["study"], ratios["effect"])]
    ratios["study"] = [data.STUDIES[s].title for s in ratios["study"]]
    return (ratios.groupby(["study", "parameters"])[fit].agg(["min", "max"])
            .rename(columns={"min": "smallest ratio", "max": "largest ratio"}))


# ----------------------------------------------------------------------
# Model comparisons
# ----------------------------------------------------------------------
def group_loo_ranking(fits, df):
    """Leave-one-locust-out of the five density--order candidates
    (``locust_marching.posthoc.direction_agreement_comparison``)."""
    from locust_marching import posthoc as la_posthoc

    table, _ = la_posthoc.direction_agreement_comparison(fits, df)
    table = table.rename(columns={"model": "pretty_name", "delta": "delta_elpd",
                                  "se_delta": "se_delta_elpd"})
    table["pretty_name"] = table["pretty_name"].replace("Intercept-only", "No predictors")
    return table


def se_by_animal(elpd_a, elpd_b, animal):
    """``Delta ELPD = sum(elpd_a - elpd_b)`` with its SE computed over steps
    (the usual PSIS-LOO SE) and over animals (pointwise differences summed
    within each animal first)."""
    from unwrap.loo import compare_elpd

    table = compare_elpd({"a": elpd_a, "b": elpd_b}, group=animal, reference="b").set_index("model")
    row = table.loc["a"]
    return {"animals": int(row["n_groups"]), "delta_elpd": float(row["delta_elpd"]),
            "se_step": float(row["se_delta"]), "se_animal": float(row["se_delta_group"])}


def is_angle(name):
    """Mean-direction intercepts and offsets, which live on the circle (not
    the scales of their group effects, ``*_sigma``)."""
    if name.endswith("_sigma"):
        return False
    return name == "direction" or (name.startswith("mu") and not name.startswith("mu_kappa")
            and name not in ("mu_tag_kappa",)) or name == "Intercept" or name.startswith("1|")


def sampling_summary(idata, max_size=1000):
    """Divergences, max R-hat and min bulk and tail ESS over the parameters
    of a fit, as the studies gate them: per-observation quantities and the
    locust mixture's label-dependent ``*_unsorted`` parameters left out
    (:func:`locust_decision.models.gated_parameters`), angles on the circle
    (:func:`unwrap.diagnostics.check_convergence`)."""
    from unwrap.diagnostics import check_convergence

    post = idata.posterior
    names = [v for v in post.data_vars
             if int(np.prod(post[v].shape[2:], dtype=int)) <= max_size
             and not v.endswith("_offset")]
    if any(v.endswith("_sorted") for v in names):
        from locust_decision.models import gated_parameters

        gated = gated_parameters(post)
        names = [v for v in names if v in gated]
    angles = [v for v in names if is_angle(v)]
    check = check_convergence(idata, angles, var_names=names)
    return {"divergences": check.divergences, "max_rhat": round(check.max_rhat, 4),
            "min_ess_bulk": round(check.min_ess_bulk),
            "min_ess_tail": round(check.min_ess_tail)}


def sampling_table(fits):
    """:func:`sampling_summary` of several fits (``{label: idata}``), one row per fit."""
    table = pd.DataFrame({label: sampling_summary(idata) for label, idata in fits.items()}).T
    return (table.astype({"divergences": int, "min_ess_bulk": int, "min_ess_tail": int})
            .rename(columns={"max_rhat": "highest R-hat", "min_ess_bulk": "lowest bulk ESS",
                             "min_ess_tail": "lowest tail ESS"}))


def pointwise_elpd(idata):
    from unwrap.loo import loo_pointwise

    return loo_pointwise(idata)[0]


def mixture_se_rows(df, bimodal, unimodal):
    """Locust direction choice: the bimodal minus the unimodal model.
    ``bimodal`` and ``unimodal`` are ``(model, idata)`` pairs."""
    import pymc as pm

    lls = []
    for model, idata in (bimodal, unimodal):
        if getattr(idata, "log_likelihood", None) is None:
            idata = pm.compute_log_likelihood(idata, model=model, progressbar=False)
        lls.append(idata)
    return [{"data": "Locust mixture", "subset": "Total",
             **se_by_animal(pointwise_elpd(lls[0]), pointwise_elpd(lls[1]), df["animal"])}]


BAT_TREATMENTS = ("Control", "Eye cover", "+ Magnet", "+ Anosmia")


def bat_se_rows(df, vmu, vm):
    """Bats: the vMU minus the von Mises model, in total and within each
    treatment. ``vmu`` and ``vm`` are idata with the per-step log-likelihood."""
    d_vmu, d_vm = pointwise_elpd(vmu), pointwise_elpd(vm)
    rows = [{"data": "Bats", "subset": "Total", **se_by_animal(d_vmu, d_vm, df["animal"])}]
    codes = pd.Categorical(df["treatment"]).codes
    for c, label in enumerate(BAT_TREATMENTS):
        keep = codes == c
        rows.append({"data": "Bats", "subset": label,
                     **se_by_animal(d_vmu[keep], d_vm[keep], df["animal"].to_numpy()[keep])})
    return rows


def se_table(rows):
    """The rows of :func:`mixture_se_rows` and :func:`bat_se_rows` with
    ``ratio``, the ELPD difference over its standard error across animals, and
    ``inflation``, that standard error over the one across steps."""
    t = pd.DataFrame(rows)
    t["ratio"] = t["delta_elpd"] / t["se_animal"]
    t["inflation"] = t["se_animal"] / t["se_step"]
    return t


# ----------------------------------------------------------------------
# Choosing the step length
# ----------------------------------------------------------------------
#: Step lengths of the sweep, in each study's unit.
STEP_LENGTHS = {
    "locust_marching": tuple(range(1, 16)),
    "locust_decision": tuple(range(1, 16)),
    "zebra_group_escape": (1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.5, 10.0, 15.0),
    "bat_homing": (10.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 120.0, 150.0, 200.0),
}
#: Least post-approach steps a zebra keeps for its individual effects.
MIN_POST_STEPS = 10


def step_headings(study, df):
    """Each step's direction of travel in a fixed frame (radians): the
    rediscretized direction for the locusts, the compass heading for the
    zebras and the step bearing for the bats (their model response is
    goal-relative, which would add the change in the goal bearing to every
    turn)."""
    if study in ("locust_marching", "locust_decision"):
        return df["direction"].to_numpy(float)
    if study == "zebra_group_escape":
        return df["Heading"].to_numpy(float)
    if study == "bat_homing":
        return np.deg2rad(df["step_bearing_deg"].to_numpy(float))
    raise KeyError(study)


# ----------------------------------------------------------------------
# Which metric: concentration against dependence between steps
# ----------------------------------------------------------------------
#: The metrics compared by :func:`metric_comparison`, with their labels.
METRICS = {"resultant": "Mean resultant length",
           "plain": "Heading correlation",
           "centred": "Heading autocorrelation (centered per individual)",
           "turning": "Turning-angle correlation"}
#: Density (animals per m²) of the comparison across the order treatments.
COMPARISON_DENSITY = 64.0


def metric_sums(headings, steps):
    """Per-animal sums from which :func:`metrics_from_sums` computes the four
    :data:`METRICS` at lag 1, as a dict of arrays with one entry per animal."""
    h = np.asarray(headings, float)
    u = np.exp(1j * h)
    centre = steps.sum(u) / np.bincount(steps.code)
    e = u - centre[steps.code]
    i, j = steps.pairs()
    return {"resultant": np.abs(centre), "count": np.ones(steps.n_groups),
            "plain_num": steps.sum(np.cos(h[i] - h[j]), i),
            "plain_den": steps.sum(np.ones(i.size), i),
            "centred_num": steps.sum((e[i] * np.conj(e[j])).real, i),
            "centred_den": steps.sum(np.abs(e) ** 2),
            "turning": turn_products(h, steps)}


def metrics_from_sums(s, pick=None):
    """The four metrics from :func:`metric_sums`, pooled over the animals
    ``pick`` (all animals by default; an index array of shape ``(..., m)``
    for bootstrap resamples)."""
    def tot(v):
        return v.sum(-1) if pick is None else v[..., pick].sum(-1)

    return {"resultant": tot(s["resultant"]) / tot(s["count"]),
            "plain": tot(s["plain_num"]) / tot(s["plain_den"]),
            "centred": tot(s["centred_num"]) / tot(s["centred_den"]),
            "turning": pearson(*tot(s["turning"]))}


def metric_comparison(df, heading="direction", by="order", *, n_perm=N_PERMUTATIONS,
                      n_boot=N_BOOT, seed=SEED):
    """Within-individual concentration (mean resultant length) and three measures of
    dependence between successive steps (:data:`METRICS`, all at lag 1), for each group of ``df`` by
    ``by``, with a :data:`PROB` bootstrap interval over animals and the mean
    and :data:`PROB` range of a null in which each animal's steps are
    permuted.

    The permutation keeps each animal's headings, and so how directed it
    is, but removes any order among its steps, so the null shows what a
    metric reads for animals that are exactly as directed and have no
    dependence between steps. ``resultant`` is the mean over animals of
    each animal's mean resultant length; the heading correlation is the mean
    cosine of the difference between successive headings; the heading
    autocorrelation centres the headings on each animal's mean resultant
    vector (:func:`heading_acf`); the turning-angle correlation is
    :func:`unwrap.autocorrelation.turning_angle_correlation`, which also gets the null in which
    each animal's turns are permuted instead (``turns_null_*``,
    :func:`unwrap.autocorrelation.shuffle_turns`). Returns one row per group and metric."""
    rng = np.random.default_rng(seed)
    q = (1 - PROB) / 2
    rows = []
    for level, g in df.groupby(by, sort=True):
        g = g.reset_index(drop=True)
        h = g[heading].to_numpy(float)
        steps = data.steps(g)
        sums = metric_sums(h, steps)
        point = metrics_from_sums(sums)
        m = steps.n_groups
        pick = rng.integers(0, m, size=(n_boot, m))
        boot = metrics_from_sums(sums, pick)
        null = {k: np.empty(n_perm) for k in METRICS}
        for p in range(n_perm):
            shuffled = shuffle_headings(h, steps, rng)
            for k, v in metrics_from_sums(metric_sums(shuffled, steps)).items():
                null[k][p] = v
        turns = np.array([turning_angle_correlation(shuffle_turns(h, steps, rng), steps, n_boot=0)[0]
                          for _ in range(n_perm)])
        for k in METRICS:
            extra = ({"turns_null_mean": float(turns.mean()),
                      "turns_null_lo": float(np.quantile(turns, q)),
                      "turns_null_hi": float(np.quantile(turns, 1 - q))}
                     if k == "turning" else {})
            rows.append({**extra, by: level, "metric": k, "label": METRICS[k],
                         "value": float(point[k]), "lo": float(np.quantile(boot[k], q)),
                         "hi": float(np.quantile(boot[k], 1 - q)),
                         "null_mean": float(null[k].mean()),
                         "null_lo": float(np.quantile(null[k], q)),
                         "null_hi": float(np.quantile(null[k], 1 - q)),
                         "animals": m, "steps": len(g)})
    return pd.DataFrame(rows)


def zebra_step_stats(df):
    """The zebra quantities that depend on the step length: lag-1 heading
    autocorrelation (centred per zebra) of the compass heading and of the
    heading relative to the neighbors' mean direction, the median and 90th
    percentile of the step duration (s), and the post-approach steps per
    zebra (median over zebras with any, and how many keep at least
    :data:`MIN_POST_STEPS`)."""
    out = {}
    for label, column in (("heading", None), ("relative_heading", "RelHeading")):
        r = heading_acf("zebra_group_escape", df, [1], heading=column).iloc[0]
        out[f"{label}_lag1"] = float(r["mean"])
        out[f"{label}_lag1_lo"] = float(r["lo"])
        out[f"{label}_lag1_hi"] = float(r["hi"])
    secs = df["StepSeconds"].to_numpy(float)
    out["median_step_s"] = float(np.median(secs))
    out["slowest10_step_s"] = float(np.quantile(secs, 0.9))
    post = df[df["Approach"].to_numpy() == 1].groupby("Track", observed=True).size()
    out["median_post_steps"] = float(post.median())
    out["zebras_with_post_steps"] = int((post > 0).sum())
    out["zebras_keeping_min_post_steps"] = int((post >= MIN_POST_STEPS).sum())
    out["steps"] = int(len(df))
    out["post_tracks"] = sorted(post.index[post > 0].astype(str))
    out["post_tracks_keeping"] = sorted(post.index[post >= MIN_POST_STEPS].astype(str))
    return out


def step_length_sweep(study, data_root=None, lengths=None, *, log=print):
    """The turning-angle correlation of ``study`` at each step length
    (:data:`STEP_LENGTHS`), averaged over ten starting points of every track
    (:func:`unwrap.autocorrelation.step_length_correlation`), with the null in
    which each animal's turns are shuffled (``turns_null*``) and, for the zebras,
    :func:`zebra_step_stats`. Returns a DataFrame with one row per step length."""
    rows = []
    for length in (STEP_LENGTHS[study] if lengths is None else lengths):
        t0 = time.time()
        paths, step_length = data.trajectories(study, length, data_root=data_root)
        r = step_length_correlation(paths, step_length, n_draws=N_BOOT, prob=PROB,
                                    seed=SEED).iloc[0]
        row = {"study": study, "step_length": float(length), "turning": r["r"],
               "turning_lo": r["lo"], "turning_hi": r["hi"], "turn_pairs": round(r["pairs"]),
               "animals": int(r["individuals"]), "turns_null": r["null_mean"],
               "turns_null_lo": r["null_lo"], "turns_null_hi": r["null_hi"]}
        if study == "zebra_group_escape":
            row.update(zebra_step_stats(data.load_steps(study, data_root=data_root,
                                                        step_length=length)))
        rows.append(row)
        log(f"{study} at {length}: r = {r['r']:.3f} [{r['lo']:.3f}, {r['hi']:.3f}], "
            f"{r['individuals']} animals ({time.time() - t0:.0f} s)")
    return pd.DataFrame(rows)


#: The concentration terms of the zebra "+ neighbor alignment" model (all of
#: them; own speed is a straight line on the log scale, so there is no
#: ``SpeedSq``), with the labels of the step-length figure.
ZEBRA_MODEL_KAPPA_TERMS = (
    ("Approach", "Approach"), ("SpeedZ", "Own speed"),
    ("NeighborSpeedZ", "Neighbor speed"), ("DistanceZ", "Neighbor distance"),
    ("AlignmentZ", "Neighbor alignment"), ("Approach:SpeedZ", "Approach × own speed"),
    ("Approach:NeighborSpeedZ", "Approach × neighbor speed"),
    ("Approach:DistanceZ", "Approach × distance"),
    ("Approach:AlignmentZ", "Approach × alignment"))


def zebra_effect_table(fits):
    """Every concentration term of the zebra model (link scale, per SD of
    its predictor in that fit's table) and the approach effect on the mean
    direction (degrees), for each fit of ``fits`` (``{label: idata}``):
    posterior mean, :data:`PROB` interval and SD."""
    rows = []
    for fit_label, idata in fits.items():
        post = idata.posterior
        draws = {(label, "kappa"): read_parameter(f"kappa_{name}")(post)
                 for name, label in ZEBRA_MODEL_KAPPA_TERMS}
        draws[("Approach", "mu")] = in_degrees(read_parameter("Approach"))(post)
        for (name, kind), d in draws.items():
            mean, lo, hi, sd = summarize_draws(d, kind)
            rows.append({"fit": fit_label, "effect": name, "kind": kind, "mean": mean,
                         "lo": lo, "hi": hi, "sd": sd})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# Notebook tables
# ----------------------------------------------------------------------
def study_table(tables):
    """One row per study: the distance between successive steps, the steps,
    animals and unbroken runs of steps, and the pairs of successive steps."""
    return pd.DataFrame([
        {"study": data.STUDIES[k].title,
         "distance between steps": f"{data.STUDIES[k].spacing:g} {data.STUDIES[k].unit}",
         "steps": len(df), "animals": df["animal"].nunique(), "runs": df["run"].nunique(),
         "pairs of successive steps": len(data.steps(df).pairs()[0])}
        for k, df in tables.items()]).set_index("study").replace({"1 trials": "1 trial"})


def metric_comparison_table(comparison):
    """:func:`metric_comparison` as text, one row per order treatment: each
    correlation with its headings-shuffled null mean (and the turns-shuffled
    one for the turning-angle correlation). The cells stay under 50
    characters, the longest that pandas displays in full."""
    def cell(r):
        if r["metric"] == "resultant":
            return f"{r['value']:.2f}"
        text = f"{r['value']:.2f} (shuffled headings {r['null_mean']:.2f}"
        if r["metric"] == "turning":
            text += f", turns {r['turns_null_mean']:.2f}"
        return text + ")"

    return (comparison.assign(cell=comparison.apply(cell, axis=1))
            .pivot(index="order", columns="label", values="cell")[list(METRICS.values())])


def first_null_step_table(sweeps):
    """Each study's step length against the shortest one at which the
    turning-angle correlation reaches the turns-shuffled null."""
    return pd.DataFrame([
        {"study": data.STUDIES[k].title,
         "step length in the study": f"{data.STUDIES[k].spacing:g} {data.STUDIES[k].unit}",
         "turning-angle correlation at this length": "{:.2f} [{:.2f}, {:.2f}]".format(
             *t.set_index("step_length").loc[data.STUDIES[k].spacing,
                                             ["turning", "turning_lo", "turning_hi"]]),
         "shortest step in the range of shuffled turns":
             f"{t.loc[t['turning'] <= t['turns_null_hi'], 'step_length'].min():g} {data.STUDIES[k].unit}"}
        for k, t in sweeps.items()]).set_index("study")


def zebra_step_table(sweep, zebra_step, lengths=(2.0, 5.0)):
    """The zebra steps at the step lengths ``lengths`` (m): their number and
    duration, the post-approach steps per zebra, the turning-angle
    correlation and the residual autocorrelation one step and 10 m apart.
    ``sweep`` is the zebra step-length sweep and ``zebra_step`` the result of
    ``figures.compute_zebra_step_length``."""
    z = sweep.set_index("step_length").loc[list(lengths)]
    table = pd.DataFrame({
        "steps": z["steps"].astype(str),
        "median duration of a step (s)": z["median_step_s"].map("{:.1f}".format),
        "steps per individual after the approach (median)": z["median_post_steps"].map("{:.0f}".format),
        f"individuals with at least {MIN_POST_STEPS} steps after the approach":
            z["zebras_keeping_min_post_steps"].astype(str) + " of "
            + z["zebras_with_post_steps"].astype(str),
        "turning-angle correlation": z["turning"].map("{:.2f}".format),
        "residual autocorrelation, successive steps":
            [f"{zebra_step['residual'][k].iloc[0]['mean']:.2f}" for k in z.index],
        "residual autocorrelation, steps 10 m apart":
            [f"{zebra_step['residual'][k].iloc[1]['mean']:.2f}" for k in z.index],
    }).T
    return table.set_axis([f"{length:g} m steps" for length in lengths], axis=1)


def standard_error_table(se):
    """:func:`se_table` with its columns in words."""
    return se.set_index(["data", "subset"]).rename(columns={
        "delta_elpd": "ELPD difference", "se_step": "SE across steps",
        "se_animal": "SE across animals", "ratio": "difference / SE across animals",
        "inflation": "SE across animals / SE across steps"})


def lag1_table(acf):
    """Autocorrelation of successive steps in every study, with 90% intervals:
    what the model leaves, its range for shuffled steps, and the headings
    around each animal's mean direction."""
    def fmt(t, col=""):
        return (f"{t[col + 'mean'].iloc[0]:.2f} "
                f"[{t[col + 'lo'].iloc[0]:.2f}, {t[col + 'hi'].iloc[0]:.2f}]")

    return pd.DataFrame([
        {"study": data.STUDIES[k].title, "left by the model": fmt(r),
         "left by the model, steps shuffled": fmt(r, "null_"),
         "headings around each animal's mean": fmt(h)}
        for k, (r, h) in acf.items()]).set_index("study")
