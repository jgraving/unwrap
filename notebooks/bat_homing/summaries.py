"""Population- and tag-level summaries of the bat homing fits (per-treatment
parameter posteriors, new-bat averages) and the vMU convergence check.
Re-exported by :mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.link import circular_modulo, inverse_logit, softplus
from unwrap.intervals import circ_hdi_centered, linear_hdi, linear_hdi_mean
from unwrap.vonmises import resultant_length_from_concentration, sector_probability, vonmises_pdf

from .numerics import (
    BAMBI_TERMS,
    GOALWARD_HALF_WIDTHS_DEG,
    KAPPA_UNIFORM,
    mixture_draws,
    mixture_terms,
    stack_draws,
    treat_levels_and_labels,
    treatment_draws,
)


def goal_density_and_alignment(p, mu, kappa, kappa_uniform):
    """Predictive density at the goal direction (0 rad) of a mixture of a
    von Mises(``mu``, ``kappa``) with weight ``p`` and a uniform component, and
    the expected cosine of the angle between heading and goal, per draw."""
    uniform = float(vonmises_pdf(0.0, 0.0, kappa_uniform))   # ~ 1/(2π)
    density = p * vonmises_pdf(0.0, mu, kappa) + (1.0 - p) * uniform
    alignment = (p * (resultant_length_from_concentration(kappa) * np.cos(mu))
                 + (1.0 - p) * float(resultant_length_from_concentration(kappa_uniform)))
    return density, alignment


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
    treat_levels, labels = treat_levels_and_labels(df_fit, treat_col=treat_col, treat_name_col=treat_name_col)
    draws = mixture_draws(idata_mix_full.posterior, len(treat_levels), max_draws=max_draws)

    rows = []
    for i, t in enumerate(treat_levels):
        p = inverse_logit(draws.logit_p[:, i])
        kappa = softplus(draws.eta_kappa[:, i])
        mu = draws.mu[:, i]

        # Directed component only (conditional on the directed state), and the
        # full mixture
        f0_dir = vonmises_pdf(0.0, mu, kappa)
        f0_mix, align0 = goal_density_and_alignment(p, mu, kappa, kappa_uniform)

        # Goalward probability within ±d of the goal (directed component)
        goalward = {}
        for d in goalward_half_widths_deg:
            half = np.deg2rad(float(d))
            g = sector_probability(mu, kappa, half)
            goalward[f"goal{int(round(d))}"] = g

        # Summaries
        p_lo, p_hi = linear_hdi(p, prob=hdi_prob)
        k_lo, k_hi = linear_hdi(kappa, prob=hdi_prob)

        f_mix_lo, f_mix_hi = linear_hdi(f0_mix, prob=hdi_prob)
        f_dir_lo, f_dir_hi = linear_hdi(f0_dir, prob=hdi_prob)

        a_lo, a_hi = linear_hdi(align0, prob=hdi_prob)

        goalward_cols = {}
        for name, g in goalward.items():
            g_lo, g_hi = linear_hdi(g, prob=hdi_prob)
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
    out.attrs["uniform_density_at_0"] = float(vonmises_pdf(0.0, 0.0, kappa_uniform))
    out.attrs["goalward_half_widths_deg"] = tuple(float(d) for d in goalward_half_widths_deg)
    # Under uniform headings the goalward probability within ±d is d / 180.
    out.attrs["uniform_goalward"] = {
        f"goal{int(round(d))}": float(d) / 180.0 for d in goalward_half_widths_deg}
    return out


def treatment_coefficients(idata_treatment, df_track, *, hdi_prob=0.95):
    """Population coefficients of the Bambi von Mises model, one row for the
    intercept (the control) and one per treatment effect.

    Columns ``label`` and the mean and HDI of each coefficient: ``mu_mean``,
    ``mu_lo``, ``mu_hi`` for the mean direction (on the circle, radians) and
    ``kappa_mean``, ``kappa_lo``, ``kappa_hi`` for the concentration (before
    the inverse link). A coefficient that the model leaves out is NaN.
    """
    post = idata_treatment.posterior
    terms = {"mu": ("Intercept", "treatment"), "kappa": ("kappa_Intercept", "kappa_treatment")}
    if not any(name in post.data_vars for names in terms.values() for name in names):
        raise ValueError(f"The posterior has none of the coefficients {list(terms.values())}")

    def mean_and_hdi(name, draws):
        if name == "mu":
            return circ_hdi_centered(circular_modulo(draws), hdi_prob)
        return linear_hdi_mean(draws, hdi_prob=hdi_prob)

    levels, names = treat_levels_and_labels(df_track)
    treatments = levels[1:]
    if not any(effect in post.data_vars for _, effect in terms.values()):
        treatments = []
    table = pd.DataFrame({"label": ["Control (Intercept)", *names[1:len(treatments) + 1]]})
    for name, (intercept, effect) in terms.items():
        rows = np.full((len(table), 3), np.nan)
        if intercept in post.data_vars:
            rows[0] = mean_and_hdi(name, stack_draws(post[intercept]))
        if effect in post.data_vars:
            for i, level in enumerate(treatments, start=1):
                rows[i] = mean_and_hdi(name, treatment_draws(post, effect, level, treatments))
        table[[f"{name}_mean", f"{name}_lo", f"{name}_hi"]] = rows
    return table


def build_res_treat_from_vonmises_idata(
    idata_treatment,
    df_track,
    *,
    theta0_deg=0.0,
    hdi_prob=0.95,
):
    post = idata_treatment.posterior
    theta0 = np.deg2rad(theta0_deg)
    for name in ("Intercept", "kappa_Intercept"):
        if name not in post.data_vars:
            raise KeyError(f"Missing '{name}'. Available: {list(post.data_vars)[:40]} ...")
    mu_has_treat = "treatment" in post.data_vars
    k_has_treat  = "kappa_treatment" in post.data_vars

    treat_levels, names = treat_levels_and_labels(df_track)
    ref, nonref = treat_levels[0], treat_levels[1:]

    # ---------- rows to plot ----------
    rows_have_treat = (mu_has_treat or k_has_treat) and (len(nonref) > 0)
    if rows_have_treat:
        labels = ["Control"] + names[1:]
        row_treatment = [ref] + nonref
    else:
        labels = ["Control"]
        row_treatment = [ref]

    # ---------- population-level intercept draws ----------
    b0_mu = stack_draws(post["Intercept"])        # (S,)
    b0_k  = stack_draws(post["kappa_Intercept"])  # (S,)

    # ---------- compute predictive density at theta0 ----------
    dens_draws_by_row = []
    for t in row_treatment:
        eta_mu = b0_mu.copy()
        eta_k  = b0_k.copy()

        if t != ref:
            if mu_has_treat:
                eta_mu = eta_mu + treatment_draws(post, "treatment", t, nonref)
            if k_has_treat:
                eta_k = eta_k + treatment_draws(post, "kappa_treatment", t, nonref)

        mu    = circular_modulo(eta_mu)
        kappa = softplus(eta_k)
        dens0 = vonmises_pdf(theta0, mu, kappa)  # (S,)
        dens_draws_by_row.append(dens0)

    # ---------- summaries ----------
    dens0_mean = np.array([d.mean() for d in dens_draws_by_row], float)
    dens0_lo, dens0_hi = linear_hdi(np.array(dens_draws_by_row), hdi_prob, axis=1)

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
      p_it     = inverse_logit(logit_p0 + beta_treat[t] + logit_p_tag[i] * sigma_p_tag)

    Then derived:
      dens0_it, align0_it

    With ``return_draws=True`` also returns each tag's posterior draws of
    those four quantities, ``{tag: {"treatment", "treatment_label", "p",
    "kappa", "dens0", "align0"}}``.
    """
    post = idata_mix_full.posterior

    # treatment levels
    treat_levels, treat_labels = treat_levels_and_labels(df_fit, treat_col=treat_col, treat_name_col=treat_name_col)
    n_treat = len(treat_levels)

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

    params = mixture_draws(post, n_treat, max_draws=max_draws, seed=seed, individuals=True)
    if params.individual_mu.shape[1] != len(tag_codes_model):
        raise ValueError(f"mu_tag has n={params.individual_mu.shape[1]} but df unique tags "
                         f"has {len(tag_codes_model)}.")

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

        mu_s, eta_k_s, logit_s = params.of_individual(t_idx, i_tag)
        kappa_s = softplus(eta_k_s)
        p_s = inverse_logit(logit_s)
        dens0_s, align0_s = goal_density_and_alignment(p_s, mu_s, kappa_s, kappa_uniform)

        draws[tag_val] = {"treatment": t, "treatment_label": treat_labels[t_idx],
                          "p": p_s, "kappa": kappa_s, "dens0": dens0_s, "align0": align0_s}

        p_m, p_lo, p_hi = linear_hdi_mean(p_s, hdi_prob)
        k_m, k_lo, k_hi = linear_hdi_mean(kappa_s, hdi_prob)
        d_m, d_lo, d_hi = linear_hdi_mean(dens0_s, hdi_prob)
        a_m, a_lo, a_hi = linear_hdi_mean(align0_s, hdi_prob)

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


def treatment_new_individual_average(
    idata_mix_full,
    df_fit,
    *,
    treat_col="treatment",
    treat_name_col="treatmentName",
    hdi_prob=0.90,
    max_draws=2000,
    n_new_individuals=500,
    kappa_uniform=KAPPA_UNIFORM,
    seed=123,
):
    """Per treatment, the expected mixture weight ``p``, concentration
    ``kappa``, predictive density at the goal ``dens0`` and alignment
    ``align0`` of a new bat (posterior mean and ``hdi_prob`` HDI).

    In each posterior draw, ``n_new_individuals`` bat offsets are drawn from the
    fitted between-bat distributions (direction offset von Mises with
    concentration estimated by the fit, concentration and weight offsets
    Normal with their fitted SDs), and each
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
    treat_levels, labels = treat_levels_and_labels(
        df_fit, treat_col=treat_col, treat_name_col=treat_name_col)
    rng = np.random.default_rng(seed)
    draws = mixture_draws(post, len(treat_levels), max_draws=max_draws, seed=rng)
    S = len(draws.mu)
    terms = mixture_terms(post)
    mu_tag_kappa, sigma_kappa, sigma_p = (
        stack_draws(post[terms[key].spread], draws.index).reshape(S, 1)
        for key in ("mu", "eta_kappa", "logit_p"))

    # New-bat offsets, one set per draw (S, n_new_individuals), shared by every
    # treatment so the treatments are compared on the same bats.
    mu_new = np.stack([rng.vonmises(0.0, k, size=n_new_individuals) for k in mu_tag_kappa[:, 0]])
    zk = rng.standard_normal((S, n_new_individuals))
    zp = rng.standard_normal((S, n_new_individuals))

    rows = []
    for t_idx, t in enumerate(treat_levels):
        mu_s = draws.mu[:, t_idx, None] + mu_new
        kappa_s = softplus(draws.eta_kappa[:, t_idx, None] + zk * sigma_kappa)
        p_s = inverse_logit(draws.logit_p[:, t_idx, None] + zp * sigma_p)
        dens0_s, align0_s = goal_density_and_alignment(p_s, mu_s, kappa_s, kappa_uniform)
        row = {"treatment": t, "treatment_label": labels[t_idx]}
        for q, x in (("p", p_s), ("kappa", kappa_s), ("dens0", dens0_s), ("align0", align0_s)):
            mean, lo, hi = linear_hdi_mean(x.mean(axis=1), hdi_prob)
            row.update({f"{q}_mean": mean, f"{q}_lo": lo, f"{q}_hi": hi})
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
    treat_levels, labels = treat_levels_and_labels(df_fit, treat_col=treat_col, treat_name_col=treat_name_col)
    draws = mixture_draws(idata_mix_full.posterior, len(treat_levels),
                          max_draws=max_draws, seed=seed)

    rows = []
    for t_idx, t in enumerate(treat_levels):
        kappa_s = softplus(draws.eta_kappa[:, t_idx])
        p_s = inverse_logit(draws.logit_p[:, t_idx])
        dens0_s, align0_s = goal_density_and_alignment(
            p_s, draws.mu[:, t_idx], kappa_s, kappa_uniform)

        p_m, p_lo, p_hi = linear_hdi_mean(p_s, hdi_prob)
        k_m, k_lo, k_hi = linear_hdi_mean(kappa_s, hdi_prob)
        d_m, d_lo, d_hi = linear_hdi_mean(dens0_s, hdi_prob)
        a_m, a_lo, a_hi = linear_hdi_mean(align0_s, hdi_prob)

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
#: The same for the fit sampled in Bambi.
VMU_BAMBI_CHECK_VARS = tuple(f"{prefix}{term}" for prefix, spread in
                             (("", "kappa"), ("kappa_", "sigma"), ("w_", "sigma"))
                             for term in ("Intercept", "treatment", "1|tag", f"1|tag_{spread}"))
VMU_BAMBI_ANGULAR_VARS = ("Intercept", "treatment", "1|tag")


def vmu_check_vars(post):
    """The latent parameters to check in a vMU posterior, and the angles among them."""
    if mixture_terms(post) is BAMBI_TERMS:
        return VMU_BAMBI_CHECK_VARS, VMU_BAMBI_ANGULAR_VARS
    return VMU_CHECK_VARS, VMU_ANGULAR_VARS


def vmu_convergence(idata, *, rhat_max=1.01, ess_min=400):
    """Convergence of the vMU fit's latent parameters.

    Circular R-hat and ESS for the component mean directions (population,
    per-bat offsets, treatment shifts), which ignore whole turns between
    chains, as in the R twin. Prints the check and returns the worst R-hat
    and ESS of each term.
    """
    from unwrap.diagnostics import check_convergence

    names, angles = vmu_check_vars(idata.posterior)
    present = [v for v in names if v in idata.posterior.data_vars]
    check = check_convergence(idata, [v for v in angles if v in present],
                              var_names=present, max_rhat=rhat_max, min_ess=ess_min)
    print(check)
    return check.by_variable()
