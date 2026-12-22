"""Population- and tag-level summaries of the bat homing fits (per-treatment
parameter posteriors, new-bat averages) and the vMU convergence check.
Re-exported by :mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import arviz as az

from unwrap.link import circular_modulo, softplus
from unwrap.circular import (
    A_of_kappa,
    vonmises_pdf as vonmises_pdf_scalar,
)

from .numerics import (
    GOALWARD_HALF_WIDTHS_DEG,
    KAPPA_UNIFORM,
    _stack_samples_first,
    _title_first_alpha,
    _treat_levels_and_labels,
    hdi_1d,
    sigmoid,
    vonmises_interval_mass,
)


# ---------------------------------------------------------------------------
# Population-level model summaries (per-treatment parameter posteriors)
# ---------------------------------------------------------------------------


def summarize_pop_p_kappa_mu_density0_goalward_alignment0_by_treatment(
    idata_mix_full,
    df_fit,
    *,
    treat_col="treatment",
    treat_name_col="treatmentName",
    hdi_prob=0.95,
    max_draws=2000,
    kappa_uniform=KAPPA_UNIFORM,
    goalward_half_widths_deg=GOALWARD_HALF_WIDTHS_DEG,
):
    """
    Summarize treatment-level posterior quantities for the full mixture model.

    Returns a DataFrame with:
      - p_*           : mixture weight (directed-component probability)
      - kappa_*       : directed-component concentration
      - dens0_mix_*   : full mixture predictive density at theta=0
      - dens0_dir_*   : directed-component-only predictive density at theta=0
      - dens0_*       : backward-compatible alias to dens0_mix_*
      - goal<d>_*     : goalward probability, the directed component's
                        probability of a bearing within ±d degrees of the
                        goal, for each d in goalward_half_widths_deg
                        (no mixture weight, no uniform component)
      - align0_*      : full mixture E[cos(theta)]
    """
    post = idata_mix_full.posterior

    for v in ["mu0", "logit_p0", "eta_kappa0"]:
        if v not in post.data_vars:
            raise KeyError(f"Missing '{v}'. Available: {list(post.data_vars)[:120]} ...")

    has_beta = "beta_treat" in post.data_vars
    has_kt   = "kappa_treat" in post.data_vars
    has_mt   = "mu_treat" in post.data_vars

    treat_levels, labels = _treat_levels_and_labels(df_fit, treat_col=treat_col, treat_name_col=treat_name_col)
    ref = treat_levels[0]
    nonref = treat_levels[1:]

    rng = np.random.default_rng(123)

    mu0 = circular_modulo(_stack_samples_first(post["mu0"]).reshape(-1))   # (S,)
    lp0 = _stack_samples_first(post["logit_p0"]).reshape(-1)               # (S,)
    ek0 = _stack_samples_first(post["eta_kappa0"]).reshape(-1)             # (S,)

    if has_beta:
        beta = _stack_samples_first(post["beta_treat"])
        if beta.ndim == 1:
            beta = beta[:, None]

    if has_kt:
        kt = _stack_samples_first(post["kappa_treat"])
        if kt.ndim == 1:
            kt = kt[:, None]

    if has_mt:
        mt = _stack_samples_first(post["mu_treat"])
        if mt.ndim == 1:
            mt = mt[:, None]

    S = lp0.size
    if (max_draws is not None) and (S > max_draws):
        idx = rng.choice(S, size=max_draws, replace=False)
        mu0 = mu0[idx]
        lp0 = lp0[idx]
        ek0 = ek0[idx]
        if has_beta: beta = beta[idx, :]
        if has_kt:   kt   = kt[idx, :]
        if has_mt:   mt   = mt[idx, :]
        S = max_draws

    f0_unif = float(vonmises_pdf_scalar(0.0, 0.0, kappa_uniform))  # ~ 1/(2π)
    A_unif  = float(A_of_kappa(kappa_uniform))

    rows = []
    for i, t in enumerate(treat_levels):
        is_ref = (t == ref)

        # Mixture weight p
        lp = lp0.copy()
        if (not is_ref) and has_beta:
            j = nonref.index(t)
            lp = lp + beta[:, j]
        p = sigmoid(lp)

        # Directed concentration kappa
        ek = ek0.copy()
        if (not is_ref) and has_kt:
            j = nonref.index(t)
            ek = ek + kt[:, j]
        kappa = softplus(ek)

        # Directed mean mu
        mu = mu0.copy()
        if (not is_ref) and has_mt:
            j = nonref.index(t)
            mu = circular_modulo(mu + mt[:, j])

        # Predictive density at theta=0
        # Directed component only (conditional on directed state)
        f0_dir = vonmises_pdf_scalar(0.0, mu, kappa)

        # Full mixture predictive density
        f0_mix = p * f0_dir + (1.0 - p) * f0_unif

        # Goalward probability within ±d of the goal (directed component)
        goalward = {}
        for d in goalward_half_widths_deg:
            half = np.deg2rad(float(d))
            g = vonmises_interval_mass(-half, half, mu, kappa)
            goalward[f"goal{int(round(d))}"] = g

        # Alignment to 0 (full mixture)
        A_goal = A_of_kappa(kappa)
        align0 = p * (A_goal * np.cos(mu)) + (1.0 - p) * A_unif

        # Summaries
        p_lo, p_hi = hdi_1d(p, prob=hdi_prob)
        k_lo, k_hi = hdi_1d(kappa, prob=hdi_prob)

        f_mix_lo, f_mix_hi = hdi_1d(f0_mix, prob=hdi_prob)
        f_dir_lo, f_dir_hi = hdi_1d(f0_dir, prob=hdi_prob)

        a_lo, a_hi = hdi_1d(align0, prob=hdi_prob)

        goalward_cols = {}
        for name, g in goalward.items():
            g_lo, g_hi = hdi_1d(g, prob=hdi_prob)
            goalward_cols[f"{name}_mean"] = float(np.mean(g))
            goalward_cols[f"{name}_lo"] = g_lo
            goalward_cols[f"{name}_hi"] = g_hi

        rows.append({
            "treatment": t,
            "label": labels[i],

            "p_mean": float(np.mean(p)),
            "p_lo": p_lo,
            "p_hi": p_hi,

            "kappa_mean": float(np.mean(kappa)),
            "kappa_lo": k_lo,
            "kappa_hi": k_hi,

            # Full mixture predictive density at theta=0
            "dens0_mix_mean": float(np.mean(f0_mix)),
            "dens0_mix_lo": f_mix_lo,
            "dens0_mix_hi": f_mix_hi,

            # Directed-component-only predictive density at theta=0
            "dens0_dir_mean": float(np.mean(f0_dir)),
            "dens0_dir_lo": f_dir_lo,
            "dens0_dir_hi": f_dir_hi,

            # Backward-compatible alias (old columns = full mixture)
            "dens0_mean": float(np.mean(f0_mix)),
            "dens0_lo": f_mix_lo,
            "dens0_hi": f_mix_hi,

            **goalward_cols,

            "align0_mean": float(np.mean(align0)),
            "align0_lo": a_lo,
            "align0_hi": a_hi,
        })

    out = pd.DataFrame(rows)
    out.attrs["uniform_density_at_0"] = float(f0_unif)
    out.attrs["goalward_half_widths_deg"] = tuple(float(d) for d in goalward_half_widths_deg)
    # Under uniform headings the goalward probability within ±d is d / 180.
    out.attrs["uniform_goalward"] = {
        f"goal{int(round(d))}": float(d) / 180.0 for d in goalward_half_widths_deg}
    return out


def build_res_treat_from_vonmises_idata(
    idata_treatment,
    df_track,
    *,
    theta0_deg=0.0,
    hdi_prob=0.95,
):
    post = idata_treatment.posterior
    theta0 = np.deg2rad(theta0_deg)

    # ---------- helpers ----------
    def _has(varname: str) -> bool:
        return varname in post.data_vars

    def vonmises_pdf(theta, mu, kappa):
        # pdf(theta | mu, kappa) = exp(kappa cos(theta-mu)) / (2π I0(kappa))
        return np.exp(kappa * np.cos(theta - mu)) / (2.0 * np.pi * np.i0(kappa))

    def _stack_samples(da):
        return da.stack(sample=("chain", "draw")).values.astype(float)

    def _format_treatment_name(name: str):
        s = str(name).strip().lower()
        parts = [p.strip() for p in s.split(",") if p.strip()]
        if "control" in parts and len(parts) > 1:
            parts = [p for p in parts if p != "control"]
        if not parts:
            parts = ["control"]
        parts = sorted(parts)
        parts = [_title_first_alpha(p) for p in parts]
        return ", ".join(parts)

    def _cat_dim(varname: str):
        da = post[varname]
        dims = [d for d in da.dims if d not in ("chain", "draw")]
        if len(dims) != 1:
            raise ValueError(f"Expected 1 non-(chain/draw) dim for '{varname}', got {da.dims}")
        return dims[0]

    def _sel_level(varname: str, lvl, nonref_levels):
        dim = _cat_dim(varname)
        coords = list(post[varname].coords[dim].values)
        if lvl in coords:
            return {dim: lvl}
        idx = nonref_levels.index(lvl)
        return {dim: coords[idx]}

    # ---------- require intercepts ----------
    if not _has("Intercept"):
        raise KeyError(f"Missing 'Intercept' (needed for μ). Available: {list(post.data_vars)[:40]} ...")
    if not _has("kappa_Intercept"):
        raise KeyError(f"Missing 'kappa_Intercept' (needed for κ). Available: {list(post.data_vars)[:40]} ...")

    mu_has_treat = _has("treatment")
    k_has_treat  = _has("kappa_treatment")

    # ---------- treatment levels ----------
    treat_levels = (
        df_track["treatment"].cat.categories.tolist()
        if hasattr(df_track["treatment"], "cat")
        else sorted(df_track["treatment"].unique())
    )
    ref = treat_levels[0]
    nonref = treat_levels[1:]

    # ---------- pretty labels ----------
    nice = {t: str(t) for t in treat_levels}
    if "treatmentName" in df_track.columns:
        name_map = df_track.groupby("treatment", observed=False)["treatmentName"].first().to_dict()
        for t in treat_levels:
            nice[t] = _format_treatment_name(name_map.get(t, t))
    else:
        for t in treat_levels:
            nice[t] = _format_treatment_name(t)

    # ---------- rows to plot ----------
    rows_have_treat = (mu_has_treat or k_has_treat) and (len(nonref) > 0)
    if rows_have_treat:
        labels = ["Control"] + [nice[t] for t in nonref]
        row_treatment = [ref] + nonref
    else:
        labels = ["Control"]
        row_treatment = [ref]

    # ---------- population-level intercept draws ----------
    b0_mu = _stack_samples(post["Intercept"])        # (S,)
    b0_k  = _stack_samples(post["kappa_Intercept"])  # (S,)

    # ---------- compute predictive density at theta0 ----------
    dens_draws_by_row = []
    for t in row_treatment:
        eta_mu = b0_mu.copy()
        eta_k  = b0_k.copy()

        if t != ref:
            if mu_has_treat:
                b_trt_mu = _stack_samples(post["treatment"].sel(**_sel_level("treatment", t, nonref)))
                eta_mu = eta_mu + b_trt_mu
            if k_has_treat:
                b_trt_k = _stack_samples(post["kappa_treatment"].sel(**_sel_level("kappa_treatment", t, nonref)))
                eta_k = eta_k + b_trt_k

        mu    = circular_modulo(eta_mu)
        kappa = softplus(eta_k)
        dens0 = vonmises_pdf(theta0, mu, kappa)  # (S,)
        dens_draws_by_row.append(dens0)

    # ---------- summaries ----------
    dens0_mean = np.array([d.mean() for d in dens_draws_by_row], float)
    hdi = np.array([az.hdi(d, prob=hdi_prob) for d in dens_draws_by_row], float)  # (K, 2)
    dens0_lo = hdi[:, 0]
    dens0_hi = hdi[:, 1]

    res_treat = pd.DataFrame({
        "label": labels,
        "dens0_mean": dens0_mean,
        "dens0_lo": dens0_lo,
        "dens0_hi": dens0_hi,
    })

    return res_treat


def summarize_taglevel_from_model_terms(
    idata_mix_full,
    df_fit,
    *,
    treat_col="treatment",
    treat_name_col="treatmentName",
    individual_col="tag",          # your "individual" is tag
    hdi_prob=0.95,
    max_draws=2000,
    kappa_uniform=KAPPA_UNIFORM,
    seed=123,
    return_draws=False,
):
    """
    Build tag-level params from pop + treatment + tag offsets:
      mu_it    = wrap(mu0 + mu_treat[t] + mu_tag[i])
      kappa_it = softplus(eta_kappa0 + kappa_treat[t] + eta_kappa_tag[i] * sigma_kappa_tag)
      p_it     = sigmoid(logit_p0 + beta_treat[t] + logit_p_tag[i] * sigma_p_tag)

    Then derived:
      dens0_it, align0_it

    With ``return_draws=True`` also returns each tag's posterior draws of
    those four quantities, ``{tag: {"treatment", "treatment_label", "p",
    "kappa", "dens0", "align0"}}``.
    """
    post = idata_mix_full.posterior

    # required vars in *your* model
    required = ["mu0", "mu_tag", "eta_kappa0", "eta_kappa_tag", "sigma_kappa_tag",
                "logit_p0", "logit_p_tag", "sigma_p_tag"]
    missing = [v for v in required if v not in post.data_vars]
    if missing:
        raise KeyError(f"Missing required posterior vars: {missing}. Available: {list(post.data_vars)[:120]} ...")

    # optional treatment contrasts
    has_mt   = "mu_treat" in post.data_vars
    has_kt   = "kappa_treat" in post.data_vars
    has_beta = "beta_treat" in post.data_vars

    # treatment levels
    treat_levels, treat_labels = _treat_levels_and_labels(df_fit, treat_col=treat_col, treat_name_col=treat_name_col)
    n_treat = len(treat_levels)

    ref = treat_levels[0]
    nonref = treat_levels[1:]
    treat_to_j = {t: nonref.index(t) for t in nonref}  # nonref -> 0..K-1

    # map each tag -> its (single) treatment (mode if messy)
    tmp = df_fit[[individual_col, treat_col]].copy()
    tmp[treat_col] = pd.Categorical(tmp[treat_col], categories=treat_levels, ordered=True)
    tag_to_treat = (tmp.groupby(individual_col, observed=False)[treat_col]
                      .agg(lambda s: s.mode().iloc[0] if len(s.mode()) else s.iloc[0])
                      .to_dict())

    tag_codes = np.array(sorted(tag_to_treat.keys(), key=lambda x: str(x)), dtype=object)
    n_tag = len(tag_codes)

    # IMPORTANT: tag index order must match the model's tag_idx ordering.
    # If you built tag_idx with np.unique(df_track["tag"], return_inverse=True), then
    # tag_codes_model is np.unique(df_track["tag"])[0] in sorted order.
    # We'll align to that by using np.unique on df_fit (same operation).
    tag_codes_model = np.unique(df_fit[individual_col].to_numpy())
    if len(tag_codes_model) != n_tag:
        raise ValueError("Tag code mismatch between df grouping and np.unique. Check df contents.")

    # posterior arrays
    rng = np.random.default_rng(seed)

    mu0 = circular_modulo(_stack_samples_first(post["mu0"]).reshape(-1))                 # (S,)
    mu_tag = _stack_samples_first(post["mu_tag"])                                        # (S, n_tag)

    ek0 = _stack_samples_first(post["eta_kappa0"]).reshape(-1)                           # (S,)
    ek_tag = _stack_samples_first(post["eta_kappa_tag"])                                 # (S, n_tag)
    sigk = _stack_samples_first(post["sigma_kappa_tag"]).reshape(-1)                     # (S,)

    lp0 = _stack_samples_first(post["logit_p0"]).reshape(-1)                             # (S,)
    lp_tag = _stack_samples_first(post["logit_p_tag"])                                   # (S, n_tag)
    sigp = _stack_samples_first(post["sigma_p_tag"]).reshape(-1)                         # (S,)

    # treatment arrays -> full (S, n_treat) with 0 at ref
    def _full_contr(arr_name):
        if arr_name not in post.data_vars:
            return None
        arr = _stack_samples_first(post[arr_name])
        if arr.ndim == 1:
            arr = arr[:, None]
        if arr.shape[1] != (n_treat - 1):
            raise ValueError(f"{arr_name} second dim {arr.shape[1]} != n_treat-1={n_treat-1}")
        z = np.zeros((arr.shape[0], 1), float)
        return np.concatenate([z, arr], axis=1)  # (S, n_treat)

    mu_treat_full = _full_contr("mu_treat")       # (S, n_treat) or None
    ktreat_full   = _full_contr("kappa_treat")    # (S, n_treat) or None
    beta_full     = _full_contr("beta_treat")     # (S, n_treat) or None

    # basic shape checks
    S = mu0.size
    if mu_tag.shape[1] != len(tag_codes_model):
        raise ValueError(f"mu_tag has n={mu_tag.shape[1]} but df unique tags has {len(tag_codes_model)}.")
    if ek_tag.shape[1] != len(tag_codes_model) or lp_tag.shape[1] != len(tag_codes_model):
        raise ValueError("Tag RE shapes don't match df unique tags; check tag indexing order.")

    # subsample draws once
    if (max_draws is not None) and (S > max_draws):
        idx = rng.choice(S, size=max_draws, replace=False)
        mu0 = mu0[idx]
        mu_tag = mu_tag[idx, :]
        ek0 = ek0[idx]
        ek_tag = ek_tag[idx, :]
        sigk = sigk[idx]
        lp0 = lp0[idx]
        lp_tag = lp_tag[idx, :]
        sigp = sigp[idx]
        if mu_treat_full is not None: mu_treat_full = mu_treat_full[idx, :]
        if ktreat_full   is not None: ktreat_full   = ktreat_full[idx, :]
        if beta_full     is not None: beta_full     = beta_full[idx, :]
        S = max_draws

    # constants for uniform component
    f0_unif = float(vonmises_pdf_scalar(0.0, 0.0, kappa_uniform))
    A_unif  = float(A_of_kappa(kappa_uniform))

    # tag index lookup in model order
    tag_to_index = {tag_codes_model[i]: i for i in range(len(tag_codes_model))}

    rows = []
    draws = {}
    for tag_val in tag_codes_model:
        i_tag = tag_to_index[tag_val]
        t = tag_to_treat.get(tag_val, None)
        if t is None:
            continue
        t = str(t)
        if t not in treat_levels:
            # if df has different string repr, fall back to categorical compare
            t = tag_to_treat[tag_val]

        t_idx = treat_levels.index(t)

        # mu(tag,treat)
        mu_s = mu0 + mu_tag[:, i_tag]
        if mu_treat_full is not None:
            mu_s = mu_s + mu_treat_full[:, t_idx]
        mu_s = circular_modulo(mu_s)

        # kappa(tag,treat)
        eta_k_s = ek0 + (ek_tag[:, i_tag] * sigk)
        if ktreat_full is not None:
            eta_k_s = eta_k_s + ktreat_full[:, t_idx]
        kappa_s = softplus(eta_k_s)

        # p(tag,treat)
        logit_s = lp0 + (lp_tag[:, i_tag] * sigp)
        if beta_full is not None:
            logit_s = logit_s + beta_full[:, t_idx]
        p_s = sigmoid(logit_s)

        # derived
        f0_goal = vonmises_pdf_scalar(0.0, mu_s, kappa_s)
        dens0_s = p_s * f0_goal + (1.0 - p_s) * f0_unif

        A_goal = A_of_kappa(kappa_s)
        align0_s = p_s * (A_goal * np.cos(mu_s)) + (1.0 - p_s) * A_unif

        # summarize helper
        def _summ(x):
            lo, hi = hdi_1d(x, prob=hdi_prob)
            return float(np.mean(x)), lo, hi

        draws[tag_val] = {"treatment": t, "treatment_label": treat_labels[t_idx],
                          "p": p_s, "kappa": kappa_s, "dens0": dens0_s, "align0": align0_s}

        p_m, p_lo, p_hi = _summ(p_s)
        k_m, k_lo, k_hi = _summ(kappa_s)
        d_m, d_lo, d_hi = _summ(dens0_s)
        a_m, a_lo, a_hi = _summ(align0_s)

        rows.append({
            "treatment": t,
            "treatment_label": treat_labels[t_idx],
            "individual": tag_val,

            "p_mean": p_m, "p_lo": p_lo, "p_hi": p_hi,
            "kappa_mean": k_m, "kappa_lo": k_lo, "kappa_hi": k_hi,
            "dens0_mean": d_m, "dens0_lo": d_lo, "dens0_hi": d_hi,
            "align0_mean": a_m, "align0_lo": a_lo, "align0_hi": a_hi,
        })

    out = pd.DataFrame(rows)
    out["treatment"] = pd.Categorical(out["treatment"], categories=treat_levels, ordered=True)
    if return_draws:
        return out, treat_levels, draws
    return out, treat_levels


def treatment_new_bat_average(
    idata_mix_full,
    df_fit,
    *,
    treat_col="treatment",
    treat_name_col="treatmentName",
    hdi_prob=0.90,
    max_draws=2000,
    n_new_bats=500,
    kappa_uniform=KAPPA_UNIFORM,
    seed=123,
):
    """Per treatment, the expected mixture weight ``p``, concentration
    ``kappa``, predictive density at the goal ``dens0`` and alignment
    ``align0`` of a new bat (posterior mean and ``hdi_prob`` HDI).

    In each posterior draw, ``n_new_bats`` bat offsets are drawn from the
    fitted between-bat distributions (direction offset von Mises with
    concentration ``mu_tag_kappa``, concentration and weight offsets
    Normal with SDs ``sigma_kappa_tag`` and ``sigma_p_tag``), and each
    quantity is averaged over them. The interval therefore carries the
    uncertainty about the treatment terms and the between-bat spread, the
    question a treatment comparison asks and the one leave-one-individual-out
    scores. Two other summaries answer different questions: the population
    terms with every bat offset at zero
    (:func:`pop_summary_by_treatment_from_model_terms`) describe one bat
    heading straight for the goal, which lies above nearly every real bat
    for ``dens0`` and ``align0``; and the average over the observed bats
    describes only those bats, so its interval is far narrower than any
    treatment difference the data support."""
    post = idata_mix_full.posterior
    treat_levels, labels = _treat_levels_and_labels(
        df_fit, treat_col=treat_col, treat_name_col=treat_name_col)
    n_treat = len(treat_levels)

    def _flat(name):
        return _stack_samples_first(post[name]).reshape(-1)

    def _full_contr(name):
        if name not in post.data_vars:
            return None
        arr = _stack_samples_first(post[name])
        if arr.ndim == 1:
            arr = arr[:, None]
        if arr.shape[1] != n_treat - 1:
            raise ValueError(f"{name} dim {arr.shape[1]} != n_treat-1={n_treat - 1}")
        return np.concatenate([np.zeros((arr.shape[0], 1)), arr], axis=1)

    terms = {"mu0": _flat("mu0"), "mu_tag_kappa": _flat("mu_tag_kappa"),
             "ek0": _flat("eta_kappa0"), "sigk": _flat("sigma_kappa_tag"),
             "lp0": _flat("logit_p0"), "sigp": _flat("sigma_p_tag")}
    contr = {k: _full_contr(v) for k, v in
             (("mu", "mu_treat"), ("kappa", "kappa_treat"), ("p", "beta_treat"))}

    rng = np.random.default_rng(seed)
    S = terms["mu0"].size
    if max_draws is not None and S > max_draws:
        idx = rng.choice(S, size=max_draws, replace=False)
        terms = {k: v[idx] for k, v in terms.items()}
        contr = {k: (None if v is None else v[idx]) for k, v in contr.items()}
        S = max_draws

    # New-bat offsets, one set per draw (S, n_new_bats), shared by every
    # treatment so the treatments are compared on the same bats.
    mu_new = np.stack([rng.vonmises(0.0, k, size=n_new_bats) for k in terms["mu_tag_kappa"]])
    zk = rng.standard_normal((S, n_new_bats))
    zp = rng.standard_normal((S, n_new_bats))

    f0_unif = float(vonmises_pdf_scalar(0.0, 0.0, kappa_uniform))
    A_unif = float(A_of_kappa(kappa_uniform))

    rows = []
    for t_idx, t in enumerate(treat_levels):
        def _add(name):
            return 0.0 if contr[name] is None else contr[name][:, t_idx, None]
        mu_s = terms["mu0"][:, None] + _add("mu") + mu_new
        kappa_s = softplus(terms["ek0"][:, None] + _add("kappa") + zk * terms["sigk"][:, None])
        p_s = sigmoid(terms["lp0"][:, None] + _add("p") + zp * terms["sigp"][:, None])
        dens0_s = p_s * vonmises_pdf_scalar(0.0, mu_s, kappa_s) + (1.0 - p_s) * f0_unif
        align0_s = p_s * A_of_kappa(kappa_s) * np.cos(mu_s) + (1.0 - p_s) * A_unif
        row = {"treatment": t, "treatment_label": labels[t_idx]}
        for q, x in (("p", p_s), ("kappa", kappa_s), ("dens0", dens0_s), ("align0", align0_s)):
            x = x.mean(axis=1)
            lo, hi = hdi_1d(x, prob=hdi_prob)
            row.update({f"{q}_mean": float(np.mean(x)), f"{q}_lo": lo, f"{q}_hi": hi})
        rows.append(row)
    out = pd.DataFrame(rows)
    out["treatment"] = pd.Categorical(out["treatment"], categories=treat_levels, ordered=True)
    return out


def pop_summary_by_treatment_from_model_terms(
    idata_mix_full,
    df_fit,
    *,
    treat_col="treatment",
    treat_name_col="treatmentName",
    hdi_prob=0.95,
    max_draws=2000,
    kappa_uniform=KAPPA_UNIFORM,
    seed=123,
):
    post = idata_mix_full.posterior

    for v in ["mu0", "logit_p0", "eta_kappa0"]:
        if v not in post.data_vars:
            raise KeyError(f"Missing '{v}' in posterior. Available: {list(post.data_vars)[:120]} ...")

    treat_levels, labels = _treat_levels_and_labels(df_fit, treat_col=treat_col, treat_name_col=treat_name_col)
    n_treat = len(treat_levels)

    rng = np.random.default_rng(seed)

    mu0 = circular_modulo(_stack_samples_first(post["mu0"]).reshape(-1))    # (S,)
    lp0 = _stack_samples_first(post["logit_p0"]).reshape(-1)                # (S,)
    ek0 = _stack_samples_first(post["eta_kappa0"]).reshape(-1)              # (S,)

    def _full_contr(arr_name):
        if arr_name not in post.data_vars:
            return None
        arr = _stack_samples_first(post[arr_name])
        if arr.ndim == 1:
            arr = arr[:, None]
        if arr.shape[1] != (n_treat - 1):
            raise ValueError(f"{arr_name} dim {arr.shape[1]} != n_treat-1={n_treat-1}")
        return np.concatenate([np.zeros((arr.shape[0], 1)), arr], axis=1)   # (S, n_treat)

    mu_treat_full = _full_contr("mu_treat")
    ktreat_full   = _full_contr("kappa_treat")
    beta_full     = _full_contr("beta_treat")

    S = lp0.size
    if (max_draws is not None) and (S > max_draws):
        idx = rng.choice(S, size=max_draws, replace=False)
        mu0 = mu0[idx]; lp0 = lp0[idx]; ek0 = ek0[idx]
        if mu_treat_full is not None: mu_treat_full = mu_treat_full[idx, :]
        if ktreat_full   is not None: ktreat_full   = ktreat_full[idx, :]
        if beta_full     is not None: beta_full     = beta_full[idx, :]
        S = max_draws

    f0_unif = float(vonmises_pdf_scalar(0.0, 0.0, kappa_uniform))
    A_unif  = float(A_of_kappa(kappa_uniform))

    def _summ(x):
        lo, hi = hdi_1d(x, prob=hdi_prob)
        return float(np.mean(x)), lo, hi

    rows = []
    for t_idx, t in enumerate(treat_levels):
        mu_s = mu0.copy()
        if mu_treat_full is not None:
            mu_s = circular_modulo(mu_s + mu_treat_full[:, t_idx])
        else:
            mu_s = circular_modulo(mu_s)

        ek_s = ek0.copy()
        if ktreat_full is not None:
            ek_s = ek_s + ktreat_full[:, t_idx]
        kappa_s = softplus(ek_s)

        lp_s = lp0.copy()
        if beta_full is not None:
            lp_s = lp_s + beta_full[:, t_idx]
        p_s = sigmoid(lp_s)

        f0_goal = vonmises_pdf_scalar(0.0, mu_s, kappa_s)
        dens0_s = p_s * f0_goal + (1.0 - p_s) * f0_unif

        A_goal = A_of_kappa(kappa_s)
        align0_s = p_s * (A_goal * np.cos(mu_s)) + (1.0 - p_s) * A_unif

        p_m, p_lo, p_hi = _summ(p_s)
        k_m, k_lo, k_hi = _summ(kappa_s)
        d_m, d_lo, d_hi = _summ(dens0_s)
        a_m, a_lo, a_hi = _summ(align0_s)

        rows.append({
            "treatment": t,
            "treatment_label": labels[t_idx],

            "p_mean": p_m, "p_lo": p_lo, "p_hi": p_hi,
            "kappa_mean": k_m, "kappa_lo": k_lo, "kappa_hi": k_hi,
            "dens0_mean": d_m, "dens0_lo": d_lo, "dens0_hi": d_hi,
            "align0_mean": a_m, "align0_lo": a_lo, "align0_hi": a_hi,
        })

    out = pd.DataFrame(rows)
    out["treatment"] = pd.Categorical(out["treatment"], categories=treat_levels, ordered=True)
    return out


#: The vMU fit's latent parameters whose convergence the notebook checks;
#: the component mean directions are angles.
VMU_CHECK_VARS = ("mu0", "mu_tag_kappa", "mu_tag", "mu_treat", "eta_kappa0",
                  "sigma_kappa_tag", "eta_kappa_tag", "kappa_treat", "logit_p0",
                  "sigma_p_tag", "logit_p_tag", "beta_treat")
VMU_ANGULAR_VARS = ("mu0", "mu_tag", "mu_treat")


def vmu_convergence(idata, *, rhat_max=1.01, ess_min=400):
    """Convergence of the vMU fit's latent parameters.

    Circular R-hat and ESS for the component mean directions (population,
    per-bat offsets, treatment shifts), which ignore whole turns between
    chains, as in the R twin. Returns the worst R-hat and ESS of each term
    (every per-bat offset is a row of its own), and prints the parameters
    with R-hat above ``rhat_max`` or bulk or tail ESS below ``ess_min``.
    """
    from unwrap.circular import circular_summary

    present = [v for v in VMU_CHECK_VARS if v in idata.posterior.data_vars]
    summ = circular_summary(
        idata, var_names=present,
        circ_var_names=[v for v in VMU_ANGULAR_VARS if v in present],
    ).round(3)
    by_term = (
        summ.assign(term=summ.index.str.replace(r"\[.*\]$", "", regex=True))
        .groupby("term", sort=False)
        .agg(n=("r_hat", "size"), max_r_hat=("r_hat", "max"),
             min_ess_bulk=("ess_bulk", "min"), min_ess_tail=("ess_tail", "min"))
    )
    bad_rhat = summ.loc[summ["r_hat"] > rhat_max].sort_values("r_hat", ascending=False)
    bad_ess = summ.loc[(summ["ess_bulk"] < ess_min) | (summ["ess_tail"] < ess_min)].sort_values(
        ["ess_bulk", "ess_tail"], ascending=True)
    print(f"Total params in summary: {len(summ)}")
    for label, bad in ((f"RHAT > {rhat_max}", bad_rhat),
                       (f"ESS bulk or tail < {ess_min}", bad_ess)):
        if len(bad):
            print(f"\n{label}:")
            print(bad[["r_hat", "ess_bulk", "ess_tail"]])
        else:
            print(f"\n{label}: none ✅")
    return by_term
