"""Serial dependence between steps: the statistics of the appendix.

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
* **turning-angle correlation**: not used here (see the step-length
  appendix).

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

from heading_autocorrelation import data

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
LAGS = {"locust_alignment": range(1, 11), "locust_decision": range(1, 11),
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
    if study in ("locust_alignment", "zebra_group_escape", "beetle_light_pollution"):
        import xarray as xr

        post = _posterior(idata)
        per_chain = int(np.ceil(n_draws / post.sizes["chain"]))
        keep = np.unique(np.linspace(0, post.sizes["draw"] - 1, per_chain).round().astype(int))
        sub = xr.DataTree.from_dict({"posterior": post.isel(draw=keep)})
        pred = model.predict(sub, data=df, kind="response_params", inplace=False)
        mu = np.asarray(pred.posterior["mu"].transpose("chain", "draw", ...))
        kappa = np.asarray(pred.posterior["kappa"].transpose("chain", "draw", ...))
        mu, kappa = (a.reshape((-1,) + a.shape[2:]) for a in (mu, kappa))
        return mean_resultant(kappa) * np.exp(1j * mu)
    if study == "locust_decision":
        ind = df["animal_id"].to_numpy().astype(int)
        mu = _stacked(idata.posterior["mu"], idx)[:, ind]          # (S, n, 2)
        kappa = _stacked(idata.posterior["kappa"], idx)[:, ind]
        w = _stacked(idata.posterior["weights"], idx)[:, ind]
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


def heading_acf(study, df, lags=None, *, n_boot=N_BOOT, seed=SEED):
    """Heading autocorrelation, centred on each animal's mean resultant
    vector, with a :data:`PROB` bootstrap interval over animals."""
    lags = list(LAGS[study] if lags is None else lags)
    u = np.exp(1j * df[data.STUDIES[study].heading].to_numpy(float))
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
    if study == "locust_alignment":
        for label, mu_name, k_name in (("order", "t_order", "kappa_t_order"),
                                       ("density", "t_density", "kappa_t_density"),
                                       ("density × order", "t_density:t_order",
                                        "kappa_t_density:t_order")):
            out[(f"κ: {label}", "kappa")] = _var(k_name)(post)
            out[(f"μ: {label}", "mu")] = _deg(_var(mu_name))(post)
        out[("σ: individual κ", "sd")] = _var("kappa_1|animal_id_sigma")(post)
    elif study == "locust_decision":
        for c in (0, 1):
            out[(f"κ, mode {c + 1}", "kappa")] = inverse_softplus(
                _var("kappa_pop", sel={"kappa_pop_dim_0": c})(post))
        for c in (0, 1):
            out[(f"κ SD, mode {c + 1}", "kappa")] = _var(
                "kappa_sigma", sel={"kappa_sigma_dim_0": c})(post)
        for c in (0, 1):
            draws = _var("mu_pop", sel={"mu_pop_dim_0": c})(post)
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
    (``locust_alignment.posthoc.loio_comparison``)."""
    from locust_alignment import posthoc as la_posthoc

    table, _ = la_posthoc.loio_comparison(fits, df)
    return table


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
    return (name.startswith("mu") and not name.startswith("mu_kappa")
            and name not in ("mu_tag_kappa",)) or name == "Intercept" or name.startswith("1|")


def sampling_summary(idata, max_size=1000):
    """Divergences, max R-hat and min bulk and tail ESS over the parameters
    of a fit, as the studies gate them: per-observation quantities and the
    mixture's label-dependent ``*_unsorted`` components left out, angles on
    the circle (:func:`unwrap.circular.circular_summary`)."""
    from unwrap.circular import circular_summary

    post = idata.posterior
    names = [v for v in post.data_vars
             if int(np.prod(post[v].shape[2:], dtype=int)) <= max_size
             and not v.endswith("_offset")
             # label-dependent mixture components (locust_decision gates the
             # sorted, identified versions instead)
             and "_unsorted" not in v and v != "weights_logit_pop"]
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
