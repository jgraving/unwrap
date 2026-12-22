"""Correlated steps: the statistics of the appendix.

Three statistics, with the names the paper uses:

* **residual autocorrelation** (:func:`residual_acf`): for step ``t`` the
  residual ``e_t = u_t - E[u_t]`` of the unit vector ``u_t = (cos y_t, sin y_t)``
  under the fitted model, where ``E[u_t] = A1(kappa_t) (cos mu_t, sin mu_t)``
  (summed over the components of a mixture, the uniform component adding
  nothing), and at lag ``k``

      rho_k = sum_t e_t . e_{t+k} / sum_t |e_t|^2,

  the numerator over the pairs of steps ``k`` apart along a run
  (:func:`data.lag_pairs`). It is computed for each of :data:`N_DRAWS`
  posterior draws and compared with a null in which each animal's steps
  are permuted (:data:`N_PERMUTATIONS`);
* **heading autocorrelation** (:func:`heading_acf`): the same ratio for the
  headings centred on each animal's mean resultant vector, with a
  bootstrap over animals;
* **turning-angle correlation** (:func:`turning_angle_correlation`): the
  Pearson correlation between the sines of successive turns, a turn being
  the wrapped difference of two successive step headings along a run,
  pooled over animals, with a bootstrap over animals. It is the criterion
  for the step length (:func:`step_length_sweep`).

:func:`metric_comparison` sets the three measures side by side against a
within-animal permutation null, to show which of them read directedness as
dependence (the locusts at the highest density, across the order
treatments).

The robustness checks compare each refit on thinned steps with the full fit
(:func:`effect_table`, :func:`sd_ratios`), rank the density--order
candidates by leave-one-locust-out on every third step
(:func:`loio_ranking`) and recompute the standard errors of the step-level
PSIS-LOO comparisons with the animal as the unit (:func:`se_by_animal`).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.special import i0e, i1e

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


def mean_resultant(kappa):
    """``A1(kappa) = I1(kappa) / I0(kappa)``, stable for large ``kappa``."""
    kappa = np.asarray(kappa, float)
    return i1e(kappa) / i0e(kappa)


def _draw_index(idata, n=N_DRAWS):
    post = idata.posterior
    total = post.sizes["chain"] * post.sizes["draw"]
    return np.unique(np.linspace(0, total - 1, min(n, total)).round().astype(int))


def _stacked(da, idx):
    """Draws ``idx`` of ``da`` with chain and draw flattened into the first axis."""
    arr = np.asarray(da.transpose("chain", "draw", ...))
    return arr.reshape((-1,) + arr.shape[2:])[idx]


def expected_vectors(study, model, idata, df, n_draws=N_DRAWS):
    """``E[u_t]`` as complex numbers, shape ``(draws, steps)``, under the fit
    ``(model, idata)`` of ``study`` on table ``df`` (in the frame of the
    study's response: compass for the zebras, goal-relative for the bats)."""
    idx = _draw_index(idata, n_draws)
    if study == "locust_marching":
        from locust_marching import posthoc as la_posthoc

        # each locust's own mean direction and concentration
        table, direction, kappa = la_posthoc.fitted_animals(idata, df)
        row = pd.Index(table["animal_id"]).get_indexer(df["animal_id"].astype(str))
        return (mean_resultant(kappa[idx]) * np.exp(1j * direction[idx]))[:, row]
    if study in ("zebra_group_escape", "beetle_light_pollution"):
        import xarray as xr

        post = _posterior(idata)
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
        return mean_resultant(kappa) * np.exp(1j * mu)
    if study == "locust_decision":
        ind = df["animal_id"].to_numpy().astype(int)
        mu = _stacked(idata.posterior["mu_sorted"], idx)[:, ind]          # (S, n, 2)
        kappa = _stacked(idata.posterior["kappa_sorted"], idx)[:, ind]
        w = _stacked(idata.posterior["weights_sorted"], idx)[:, ind]
        return (w * mean_resultant(kappa) * np.exp(1j * mu)).sum(-1)
    if study == "bat_homing":
        mu = _stacked(idata.posterior["mu"], idx)
        kappa = _stacked(idata.posterior["kappa"], idx)
        p = _stacked(idata.posterior["p_goal"], idx)[..., 0]
        return p * mean_resultant(kappa) * np.exp(1j * mu)
    raise KeyError(study)


def _posterior(idata):
    post = idata["posterior"] if not hasattr(idata.posterior, "stack") else idata.posterior
    return post.to_dataset() if hasattr(post, "to_dataset") else post


def _acf_from_residuals(e, df, lags):
    """``rho_k`` for residuals ``e`` (complex, ``(..., steps)``)."""
    den = (np.abs(e) ** 2).sum(-1)
    out = []
    for k in lags:
        i, j = data.lag_pairs(df, k)
        out.append((e[..., i] * np.conj(e[..., j])).real.sum(-1) / den)
    return np.stack(out, -1)


def _permute_within(groups, rng):
    """A permutation of the rows that shuffles rows only within each group."""
    perm = np.arange(len(groups))
    for rows in pd.Series(np.arange(len(groups))).groupby(groups).indices.values():
        perm[rows] = rng.permutation(rows)
    return perm


def residual_acf(study, model, idata, df, lags=None, *, n_perm=N_PERMUTATIONS,
                 seed=SEED):
    """Residual autocorrelation of the fit and its permutation null.

    Returns a DataFrame with one row per lag: ``lag``, ``separation``, the
    posterior mean and :data:`PROB` interval (``mean``, ``lo``, ``hi``) and
    the null's interval (``null_lo``, ``null_hi``, ``null_mean``)."""
    lags = list(LAGS[study] if lags is None else lags)
    u = np.exp(1j * df[data.STUDIES[study].heading].to_numpy(float))
    e = u[None, :] - expected_vectors(study, model, idata, df)
    rho = _acf_from_residuals(e, df, lags)
    rng = np.random.default_rng(seed)
    groups = df["animal"].to_numpy()
    null = np.empty((n_perm, len(lags)))
    for p in range(n_perm):
        perm = _permute_within(groups, rng)
        null[p] = _acf_from_residuals(e[p % len(e)][perm], df, lags)
    a = (1 - PROB) / 2
    spacing = data.STUDIES[study].spacing
    return pd.DataFrame({
        "lag": lags, "separation": np.asarray(lags) * spacing,
        "mean": rho.mean(0), "lo": np.quantile(rho, a, 0), "hi": np.quantile(rho, 1 - a, 0),
        "null_mean": null.mean(0), "null_lo": np.quantile(null, a, 0),
        "null_hi": np.quantile(null, 1 - a, 0)})


def heading_acf(study, df, lags=None, *, n_boot=N_BOOT, seed=SEED, heading=None):
    """Heading autocorrelation, centred on each animal's mean resultant
    vector, with a :data:`PROB` bootstrap interval over animals. ``heading``
    names another column of angles (radians) to use instead of the study's
    response (the zebras' heading relative to the neighbors, ``RelHeading``)."""
    lags = list(LAGS[study] if lags is None else lags)
    u = np.exp(1j * df[heading or data.STUDIES[study].heading].to_numpy(float))
    animal = pd.factorize(df["animal"])[0]
    n_animal = animal.max() + 1
    centre = np.bincount(animal, u.real, n_animal) + 1j * np.bincount(animal, u.imag, n_animal)
    centre /= np.bincount(animal, minlength=n_animal)
    e = u - centre[animal]
    den = np.bincount(animal, np.abs(e) ** 2, n_animal)
    num = np.empty((len(lags), n_animal))
    for c, k in enumerate(lags):
        i, j = data.lag_pairs(df, k)
        num[c] = np.bincount(animal[i], (e[i] * np.conj(e[j])).real, n_animal)
    point = num.sum(1) / den.sum()
    rng = np.random.default_rng(seed)
    pick = rng.integers(0, n_animal, size=(n_boot, n_animal))
    boot = num[:, pick].sum(-1) / den[pick].sum(-1)
    a = (1 - PROB) / 2
    return pd.DataFrame({"lag": lags, "separation": np.asarray(lags) * data.STUDIES[study].spacing,
                         "mean": point, "lo": np.quantile(boot, a, 1),
                         "hi": np.quantile(boot, 1 - a, 1)})


def design_effect(rho):
    """``1 + 2 sum_k rho_k`` over the lags given, and its square root (how
    much too narrow an interval that assumes independent steps is)."""
    d = 1 + 2 * float(np.sum(rho))
    return d, float(np.sqrt(d))


# ----------------------------------------------------------------------
# Estimates on all steps and on thinned steps
# ----------------------------------------------------------------------
#: ``study -> [(label, kind, extractor)]``; ``kind`` is "kappa" (link scale)
#: or "mu" (degrees). Extractors take the posterior and return draws.
def _var(name, *, sel=None):
    def get(post):
        da = post[name]
        if sel is not None:
            da = da.isel(sel)
        return np.asarray(da).reshape(-1)
    return get


def _deg(get):
    return lambda post: np.rad2deg(get(post))


BAT_LABELS = ("eye cover", "+ magnet", "+ anosmia")


def effects(study, idata):
    """The effects shown in the thinning figure, as ``{(label, kind): draws}``."""
    post = idata.posterior
    out = {}
    if study == "locust_marching":
        # kappa: the concentration of a locust's headings around its own mean
        # direction; kappa_mu: the agreement between locusts' mean directions
        for symbol, name in (("κ", "kappa_slope"), ("κ_μ", "kmu_slope")):
            for label, term in (("order", "t_order"), ("density", "t_density"),
                                ("density × order", "t_density:t_order")):
                out[(f"{symbol}: {label}", "kappa")] = np.asarray(
                    post[name].sel(term=term)).reshape(-1)
        out[("μ: population", "mu")] = _deg(_var("mu"))(post)
        out[("σ: individual κ", "sd")] = _var("sigma")(post)
    elif study == "locust_decision":
        for c in (0, 1):
            out[(f"κ, mode {c + 1}", "kappa")] = inverse_softplus(
                _var("kappa_pop_sorted", sel={"kappa_pop_sorted_dim_0": c})(post))
        for c in (0, 1):
            out[(f"κ SD, mode {c + 1}", "kappa")] = _var(
                "kappa_sigma_sorted", sel={"kappa_sigma_sorted_dim_0": c})(post)
        for c in (0, 1):
            draws = _var("mu_pop_sorted", sel={"mu_pop_sorted_dim_0": c})(post)
            out[(f"μ, mode {c + 1}", "mu")] = np.rad2deg(np.angle(np.exp(1j * draws)))
    elif study == "bat_homing":
        for c, label in enumerate(BAT_LABELS):
            out[(f"κ: {label}", "kappa")] = _var("kappa_treat", sel={"kappa_treat_dim_0": c})(post)
        for c, label in enumerate(BAT_LABELS):
            out[(f"p(oriented): {label}", "kappa")] = _var(
                "beta_treat", sel={"beta_treat_dim_0": c})(post)
        for c, label in enumerate(BAT_LABELS):
            draws = _var("mu_treat", sel={"mu_treat_dim_0": c})(post)
            out[(f"μ: {label}", "mu")] = np.rad2deg(np.angle(np.exp(1j * draws)))
        out[("σ: tag κ", "sd")] = _var("sigma_kappa_tag")(post)
        out[("σ: tag p", "sd")] = _var("sigma_p_tag")(post)
    elif study == "zebra_group_escape":
        for name, label in ZEBRA_KAPPA_TERMS:
            out[(f"κ: {label}", "kappa")] = _var(f"kappa_{name}")(post)
        out[("μ: approach", "mu")] = _deg(_var("Approach"))(post)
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


def _summary(draws, kind):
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
            mean, lo, hi, sd = _summary(draws, kind)
            rows.append({"study": study, "fit": fit_label, "effect": name, "kind": kind,
                         "mean": mean, "lo": lo, "hi": hi, "sd": sd})
    return pd.DataFrame(rows)


def sd_ratios(table, full="All steps"):
    """Posterior SD of each thinned fit over the full fit's, per effect."""
    wide = table.pivot_table(index=["study", "effect", "kind"], columns="fit", values="sd")
    ratios = wide.drop(columns=full).div(wide[full], axis=0)
    return ratios.reset_index()


# ----------------------------------------------------------------------
# Model comparisons
# ----------------------------------------------------------------------
def loio_ranking(fits, df):
    """Leave-one-locust-out of the five density--order candidates
    (``locust_marching.posthoc.own_direction_comparison``)."""
    from locust_marching import posthoc as la_posthoc

    table, _ = la_posthoc.own_direction_comparison(fits, df)
    return table.rename(columns={"model": "pretty_name", "delta": "delta_elpd",
                                 "se_delta": "se_delta_elpd"})


def se_by_animal(elpd_a, elpd_b, animal):
    """``Delta ELPD = sum(elpd_a - elpd_b)`` with its SE computed over steps
    (the usual PSIS-LOO SE) and over animals (pointwise differences summed
    within each animal first)."""
    d = np.asarray(elpd_a, float) - np.asarray(elpd_b, float)
    codes = pd.factorize(np.asarray(animal))[0]
    per_animal = np.bincount(codes, d)
    n, m = d.size, per_animal.size
    return {"animals": m, "delta_elpd": float(d.sum()),
            "se_step": float(np.sqrt(n * d.var(ddof=1))),
            "se_animal": float(np.sqrt(m * per_animal.var(ddof=1)))}


def _is_angle(name):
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
    (:func:`locust_decision.models.gated_parameters`), angles on the circle (:func:`unwrap.circular.circular_summary`)."""
    from unwrap.circular import circular_summary

    post = idata.posterior
    names = [v for v in post.data_vars
             if int(np.prod(post[v].shape[2:], dtype=int)) <= max_size
             and not v.endswith("_offset")]
    if any(v.endswith("_sorted") for v in names):
        from locust_decision.models import gated_parameters

        gated = gated_parameters(post)
        names = [v for v in names if v in gated]
    angles = [v for v in names if _is_angle(v)]
    s = circular_summary(idata, var_names=names, circ_var_names=angles)
    return {"divergences": int(idata.sample_stats.diverging.sum()),
            "max_rhat": round(float(s["r_hat"].max()), 4),
            "min_ess_bulk": round(float(s["ess_bulk"].min())),
            "min_ess_tail": round(float(s["ess_tail"].min()))}


def _elpd_i(idata):
    from unwrap.inference import loo_pointwise

    return loo_pointwise(idata)[0]


def mixture_se_rows(df, bimodal, unimodal):
    """Locust direction choice: the bimodal minus the unimodal model, with
    the unimodal fit scored chain by chain (as in ``locust_decision``).
    ``bimodal`` and ``unimodal`` are ``(model, idata)`` pairs."""
    import pymc as pm

    lls = []
    for model, idata in (bimodal, unimodal):
        if getattr(idata, "log_likelihood", None) is None:
            idata = pm.compute_log_likelihood(idata, model=model, progressbar=False)
        lls.append(idata)
    elpd_bi = _elpd_i(lls[0])
    rows = []
    for c in range(lls[1].posterior.sizes["chain"]):
        elpd_uni = _elpd_i(lls[1].isel(chain=[c]))
        rows.append({"data": "Locust mixture", "subset": f"unimodal chain {c}",
                     **se_by_animal(elpd_bi, elpd_uni, df["animal"])})
    return rows


BAT_TREATMENTS = ("Control", "Eye cover", "+ Magnet", "+ Anosmia")


def bat_se_rows(df, vmu, vm):
    """Bats: the vMU minus the von Mises model, in total and within each
    treatment. ``vmu`` and ``vm`` are idata with the per-step log-likelihood."""
    d_vmu, d_vm = _elpd_i(vmu), _elpd_i(vm)
    rows = [{"data": "Bats", "subset": "Total", **se_by_animal(d_vmu, d_vm, df["animal"])}]
    codes = pd.Categorical(df["treatment"]).codes
    for c, label in enumerate(BAT_TREATMENTS):
        keep = codes == c
        rows.append({"data": "Bats", "subset": label,
                     **se_by_animal(d_vmu[keep], d_vm[keep], df["animal"].to_numpy()[keep])})
    return rows


def se_table(rows):
    t = pd.DataFrame(rows)
    t["ratio"] = t["delta_elpd"] / t["se_animal"]
    t["inflation"] = t["se_animal"] / t["se_step"]
    return t


# ----------------------------------------------------------------------
# Choosing the step length
# ----------------------------------------------------------------------
#: Step lengths of the sweep, in each study's unit.
STEP_LENGTHS = {
    "locust_marching": tuple(range(1, 13)),
    "locust_decision": tuple(range(1, 13)),
    "zebra_group_escape": (1.0, 2.0, 3.0, 5.0, 7.5, 10.0, 15.0),
    "bat_homing": (10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 80.0, 100.0, 120.0, 150.0, 200.0),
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


def _pearson(n, sx, sy, sxx, syy, sxy):
    cov = sxy - sx * sy / n
    return cov / np.sqrt((sxx - sx ** 2 / n) * (syy - sy ** 2 / n))


def turning_angle_correlation(df, headings, *, n_boot=N_BOOT, seed=SEED):
    """Correlation between the sines of successive turns, pooled over
    animals, with its :data:`PROB` bootstrap interval over animals.

    A turn is the wrapped difference between the headings of two successive
    steps of a run (:func:`data.lag_pairs` at lag 1), and two turns are
    successive when they share their middle step. Returns ``(r, lo, hi,
    n_pairs)``."""
    h = np.asarray(headings, float)
    i, j = data.lag_pairs(df, 1)
    turn = np.full(len(df), np.nan)
    turn[j] = np.angle(np.exp(1j * (h[j] - h[i])))
    a, b = i, j
    keep = np.isfinite(turn[a]) & np.isfinite(turn[b])
    a, b = a[keep], b[keep]
    x, y = np.sin(turn[a]), np.sin(turn[b])
    animal = pd.factorize(df["animal"])[0][a]
    m = int(pd.factorize(df["animal"])[0].max()) + 1
    sums = np.stack([np.bincount(animal, w, m) for w in
                     (np.ones_like(x), x, y, x * x, y * y, x * y)])
    r = float(_pearson(*sums.sum(1)))
    rng = np.random.default_rng(seed)
    pick = rng.integers(0, m, size=(n_boot, m))
    boot = _pearson(*sums[:, pick].sum(-1))
    q = (1 - PROB) / 2
    return r, float(np.quantile(boot, q)), float(np.quantile(boot, 1 - q)), int(len(a))


def shuffle_headings(df, headings, rng):
    """``headings`` with each animal's values permuted among its own steps:
    every animal keeps its headings, and so how directed it is, but loses
    any order among its steps."""
    h = np.asarray(headings, float)
    animal = pd.factorize(df["animal"])[0]
    rows = np.argsort(animal, kind="stable")
    out = np.empty_like(h)
    out[rows] = h[np.lexsort((rng.random(len(h)), animal))]
    return out


def shuffle_turns(df, headings, rng):
    """Headings rebuilt from each animal's turns permuted among its own
    steps: every chain of successive steps keeps its first heading and the
    animal keeps its turns, but the order of the turns is random, so
    successive turns are independent (a correlated random walk with the
    animal's own turns)."""
    h = np.asarray(headings, float)
    n = len(h)
    i, j = data.lag_pairs(df, 1)
    turn = np.zeros(n)
    has = np.zeros(n, bool)
    turn[j] = np.angle(np.exp(1j * (h[j] - h[i])))
    has[j] = True
    animal = pd.factorize(df["animal"])[0]
    # permute the turns among each animal's steps that have one
    idx = np.flatnonzero(has)
    order = idx[np.argsort(animal[idx], kind="stable")]
    turn[order] = turn[idx[np.lexsort((rng.random(len(idx)), animal[idx]))]]
    # rebuild each chain of linked steps from its first heading, in order along the run
    seq = np.lexsort((df["pos"].to_numpy(), df["run"].to_numpy()))
    chain = np.cumsum(~has[seq])
    start = h[seq][np.r_[0, np.flatnonzero(np.diff(chain)) + 1]]
    steps = np.where(has[seq], turn[seq], 0.0)
    out = np.empty_like(h)
    out[seq] = np.angle(np.exp(1j * (start[chain - 1] + pd.Series(steps).groupby(chain).cumsum().to_numpy())))
    return out


def turning_nulls(df, headings, *, n_perm=N_PERMUTATIONS, seed=SEED):
    """The turning-angle correlation under two within-animal permutation
    nulls, as ``{"turns": (mean, lo, hi), "headings": (mean, lo, hi)}`` with
    the :data:`PROB` range over ``n_perm`` permutations.

    * ``turns`` (:func:`shuffle_turns`): turns independent, headings still
      persistent. Its value is close to zero, and the observed correlation
      reaching it is the step-length criterion: the steps no longer
      oversample the path.
    * ``headings`` (:func:`shuffle_headings`): headings independent. For a
      directed animal the correlation between successive turns is then
      negative (two successive turns share a heading, approaching -1/2 for
      concentrated headings), so this null is below zero and further below
      for more directed animals."""
    rng = np.random.default_rng(seed)
    q = (1 - PROB) / 2
    out = {}
    for name, shuffle in (("turns", shuffle_turns), ("headings", shuffle_headings)):
        r = np.array([_turning_r(df, shuffle(df, headings, rng)) for _ in range(n_perm)])
        out[name] = (float(r.mean()), float(np.quantile(r, q)), float(np.quantile(r, 1 - q)))
    return out


def _turning_r(df, headings):
    h = np.asarray(headings, float)
    i, j = data.lag_pairs(df, 1)
    turn = np.full(len(df), np.nan)
    turn[j] = np.angle(np.exp(1j * (h[j] - h[i])))
    keep = np.isfinite(turn[i]) & np.isfinite(turn[j])
    x, y = np.sin(turn[i[keep]]), np.sin(turn[j[keep]])
    return float(np.corrcoef(x, y)[0, 1])


# ----------------------------------------------------------------------
# Which metric: directedness against dependence between steps
# ----------------------------------------------------------------------
#: The metrics compared by :func:`metric_comparison`, with their labels.
METRICS = {"resultant": "Directedness (mean resultant length)",
           "plain": "Heading correlation",
           "centred": "Heading autocorrelation (centered per animal)",
           "turning": "Turning-angle correlation"}
#: Density (animals per m²) of the comparison across the order treatments.
COMPARISON_DENSITY = 64.0


def _metric_sums(df, headings):
    """Per-animal sums behind the four :data:`METRICS` at lag 1, as a dict of
    arrays with one entry per animal (factorized ``df["animal"]``)."""
    h = np.asarray(headings, float)
    animal = pd.factorize(df["animal"])[0]
    m = int(animal.max()) + 1
    u = np.exp(1j * h)
    n = np.bincount(animal, minlength=m)
    total = np.bincount(animal, u.real, m) + 1j * np.bincount(animal, u.imag, m)
    centre = total / n
    i, j = data.lag_pairs(df, 1)
    e = u - centre[animal]
    turn = np.full(len(df), np.nan)
    turn[j] = np.angle(np.exp(1j * (h[j] - h[i])))
    keep = np.isfinite(turn[i]) & np.isfinite(turn[j])
    a, b = i[keep], j[keep]
    x, y = np.sin(turn[a]), np.sin(turn[b])
    ta = animal[a]
    return {"resultant": np.abs(centre), "count": np.ones(m),
            "plain_num": np.bincount(animal[i], np.cos(h[i] - h[j]), m),
            "plain_den": np.bincount(animal[i], minlength=m).astype(float),
            "centred_num": np.bincount(animal[i], (e[i] * np.conj(e[j])).real, m),
            "centred_den": np.bincount(animal, np.abs(e) ** 2, m),
            "turning": np.stack([np.bincount(ta, w, m) for w in
                                 (np.ones_like(x), x, y, x * x, y * y, x * y)])}


def _metrics_from(s, pick=None):
    """The four metrics from :func:`_metric_sums`, pooled over the animals
    ``pick`` (all animals by default; an index array of shape ``(..., m)``
    for bootstrap resamples)."""
    def tot(v):
        return v.sum(-1) if pick is None else v[..., pick].sum(-1)

    return {"resultant": tot(s["resultant"]) / tot(s["count"]),
            "plain": tot(s["plain_num"]) / tot(s["plain_den"]),
            "centred": tot(s["centred_num"]) / tot(s["centred_den"]),
            "turning": _pearson(*tot(s["turning"]))}


def metric_comparison(df, heading="direction", by="order", *, n_perm=N_PERMUTATIONS,
                      n_boot=N_BOOT, seed=SEED):
    """Directedness and three measures of dependence between successive
    steps (:data:`METRICS`, all at lag 1), for each group of ``df`` by
    ``by``, with a :data:`PROB` bootstrap interval over animals and the mean
    and :data:`PROB` range of a null in which each animal's steps are
    permuted.

    The permutation keeps each animal's headings, and so how directed it
    is, but removes any order among its steps, so the null shows what a
    metric reads for animals that are exactly as directed and have no
    dependence between steps. ``directedness`` is the mean over animals of
    each animal's mean resultant length; the heading correlation is the mean
    cosine of the difference between successive headings; the heading
    autocorrelation centres the headings on each animal's mean resultant
    vector (:func:`heading_acf`); the turning-angle correlation is
    :func:`turning_angle_correlation`, which also gets the null in which
    each animal's turns are permuted instead (``turns_null_*``,
    :func:`shuffle_turns`). Returns one row per group and metric."""
    rng = np.random.default_rng(seed)
    q = (1 - PROB) / 2
    rows = []
    for level, g in df.groupby(by, sort=True):
        g = g.reset_index(drop=True)
        h = g[heading].to_numpy(float)
        sums = _metric_sums(g, h)
        point = _metrics_from(sums)
        m = len(sums["resultant"])
        pick = rng.integers(0, m, size=(n_boot, m))
        boot = _metrics_from(sums, pick)
        null = {k: np.empty(n_perm) for k in METRICS}
        for p in range(n_perm):
            hp = shuffle_headings(g, h, rng)
            for k, v in _metrics_from(_metric_sums(g, hp)).items():
                null[k][p] = v
        turns = np.array([_turning_r(g, shuffle_turns(g, h, rng)) for _ in range(n_perm)])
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
    (:data:`STEP_LENGTHS`), each table rediscretized by the study's own code
    (:func:`data.load_steps`), with its two permutation nulls
    (:func:`turning_nulls`: ``turns_null*`` and ``headings_null*``), and for
    the zebras :func:`zebra_step_stats`.
    Returns a DataFrame with one row per step length."""
    import time

    rows = []
    for length in (STEP_LENGTHS[study] if lengths is None else lengths):
        t0 = time.time()
        df = data.load_steps(study, data_root=data_root, step_length=length)
        headings = step_headings(study, df)
        r, lo, hi, n = turning_angle_correlation(df, headings)
        row = {"study": study, "step_length": float(length), "turning": r,
               "turning_lo": lo, "turning_hi": hi, "turn_pairs": n,
               "animals": int(df["animal"].nunique())}
        for name, (mean, nlo, nhi) in turning_nulls(df, headings).items():
            row.update({f"{name}_null": mean, f"{name}_null_lo": nlo,
                        f"{name}_null_hi": nhi})
        if study == "zebra_group_escape":
            row.update(zebra_step_stats(df))
        rows.append(row)
        log(f"{study} at {length}: r = {r:.3f} [{lo:.3f}, {hi:.3f}], {n} pairs "
            f"({time.time() - t0:.0f} s)")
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
        draws = {(label, "kappa"): _var(f"kappa_{name}")(post)
                 for name, label in ZEBRA_MODEL_KAPPA_TERMS}
        draws[("Approach", "mu")] = _deg(_var("Approach"))(post)
        for (name, kind), d in draws.items():
            mean, lo, hi, sd = _summary(d, kind)
            rows.append({"fit": fit_label, "effect": name, "kind": kind, "mean": mean,
                         "lo": lo, "hi": hi, "sd": sd})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------
# Notebook tables
# ----------------------------------------------------------------------
def study_table(tables):
    """One row per study: its step length, steps, animals, runs and the
    pairs of steps one step apart."""
    return pd.DataFrame([
        {"study": data.STUDIES[k].title,
         "step": f"{data.STUDIES[k].spacing:g} {data.STUDIES[k].unit}",
         "steps": len(df), "animals": df["animal"].nunique(), "runs": df["run"].nunique(),
         "pairs 1 step apart": len(data.lag_pairs(df, 1)[0])}
        for k, df in tables.items()]).set_index("study")


def metric_comparison_table(comparison):
    """:func:`metric_comparison` as text, one row per order treatment: each
    correlation with its headings-shuffled null mean (and the turns-shuffled
    one for the turning-angle correlation)."""
    def cell(r):
        if r["metric"] == "resultant":
            return f"{r['value']:.2f}"
        text = f"{r['value']:.2f} (headings shuffled {r['null_mean']:.2f}"
        if r["metric"] == "turning":
            text += f", turns shuffled {r['turns_null_mean']:.2f}"
        return text + ")"

    return (comparison.assign(cell=comparison.apply(cell, axis=1))
            .pivot(index="order", columns="label", values="cell")[list(METRICS.values())])


def sweep_table(sweeps):
    """The step-length sweeps of every study, one block per study."""
    return pd.concat({data.STUDIES[k].title: t.set_index("step_length")[
        ["turning", "turning_lo", "turning_hi", "turns_null", "headings_null", "animals"]]
        for k, t in sweeps.items()})


def first_null_step_table(sweeps):
    """Each study's step length against the shortest one at which the
    turning-angle correlation reaches the turns-shuffled null."""
    return pd.DataFrame([
        {"study": data.STUDIES[k].title, "used": f"{data.STUDIES[k].spacing:g} {data.STUDIES[k].unit}",
         "shortest step at the turns-shuffled null":
             f"{t.loc[t['turning'] <= t['turns_null_hi'], 'step_length'].min():g} {data.STUDIES[k].unit}"}
        for k, t in sweeps.items()]).set_index("study")


def zebra_step_table(sweep, zebra_step, lengths=(2.0, 5.0)):
    """The zebra steps at the step lengths ``lengths`` (m): their number and
    duration, the post-approach steps per zebra, the turning-angle
    correlation and the residual autocorrelation one step and 10 m apart.
    ``sweep`` is the zebra step-length sweep and ``zebra_step`` the result of
    ``figures.compute_zebra_step_length``."""
    z = sweep.set_index("step_length").loc[list(lengths)]
    return pd.DataFrame({
        "steps": z["steps"],
        "median step (s)": z["median_step_s"],
        "post-approach steps per zebra (median)": z["median_post_steps"],
        f"zebras with ≥ {MIN_POST_STEPS} post-approach steps":
            z["zebras_keeping_min_post_steps"].astype(str) + " of "
            + z["zebras_with_post_steps"].astype(str),
        "turning-angle correlation": z["turning"],
        "residual autocorrelation, lag 1":
            [zebra_step["residual"][k].iloc[0]["mean"] for k in z.index],
        "residual autocorrelation, 10 m apart":
            [zebra_step["residual"][k].iloc[1]["mean"] for k in z.index],
    })


def lag1_table(acf):
    """The lag-1 residual autocorrelation against its permutation null, and
    the lag-1 heading autocorrelation, of every study (90% intervals)."""
    def fmt(t, col=""):
        return (f"{t[col + 'mean'].iloc[0]:.2f} "
                f"[{t[col + 'lo'].iloc[0]:.2f}, {t[col + 'hi'].iloc[0]:.2f}]")

    return pd.DataFrame([
        {"study": data.STUDIES[k].title, "residual, lag 1": fmt(r),
         "null, lag 1": fmt(r, "null_"), "heading, lag 1": fmt(h)}
        for k, (r, h) in acf.items()]).set_index("study")
