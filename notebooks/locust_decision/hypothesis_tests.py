"""Density, ELPD and alignment at the directions that the two hypotheses predict."""
import arviz as az
import numpy as np
import pymc as pm

from unwrap.circular import wrap_pi as wrap_pm_pi

from .mixture_density import Z, HDI_PROB, P_UNIFORM, _norm_w, _combine_perp, _mixture_logpdf

USE_MEDIAN = True     # True: median (+HDI) on the log scale; False: mean


def _population_mixture_logp(trace_bimodal):
    """Per-draw log predictive density of the population mixture at the
    hypothesized directions (forward 0, perpendicular +/ -pi/2)."""
    posterior = trace_bimodal["posterior"]
    components = pm.VonMises.dist(
        mu=posterior["mu_pop_sorted"].values.reshape(-1, 2),
        kappa=posterior["kappa_pop_sorted"].values.reshape(-1, 2),
    )
    directions_mixture = pm.Mixture.dist(
        w=posterior["weights_pop_sorted"].values.reshape(-1, 2),
        comp_dists=components,
    )
    logp_forward = pm.logp(directions_mixture, value=0).eval().ravel()
    logp_L = pm.logp(directions_mixture, value=-np.pi / 2).eval().ravel()
    logp_R = pm.logp(directions_mixture, value=np.pi / 2).eval().ravel()
    logp_perp = _combine_perp(logp_L, logp_R)
    return logp_forward, logp_perp


def hypothesis_density_stats(trace_bimodal):
    """Population posterior PREDICTIVE DENSITY at the hypothesized
    directions: median (or mean) and 90% HDI summarized on the log scale,
    then exponentiated back to the density scale. Returns ``centers``
    (2,), ``xerr`` (2, 2) and the uniform baseline ``P_UNIFORM``."""
    logp_forward, logp_perp = _population_mixture_logp(trace_bimodal)

    vals_log = [np.asarray(logp_forward), np.asarray(logp_perp)]
    centers_log = np.array(
        [np.median(v) if USE_MEDIAN else v.mean() for v in vals_log],
        dtype=float)
    hdis_log = np.vstack([az.hdi(v, prob=HDI_PROB) for v in vals_log]).astype(float)

    centers = np.exp(centers_log)
    hdis = np.exp(hdis_log)
    xerr = np.vstack([centers - hdis[:, 0], hdis[:, 1] - centers])

    return {"centers": centers, "xerr": xerr, "p_uniform": P_UNIFORM}


def hypothesis_elpd_stats(trace_bimodal):
    """Population ELPD (mean of the per-draw log predictive densities) at
    the hypothesized directions with +/- Z standard errors, on the log
    scale. Returns ``elpds`` (2,), ``xerr`` (2,) and the log-uniform
    reference ``logp_uniform``."""
    logp_forward, logp_perp = _population_mixture_logp(trace_bimodal)

    vals_log = [np.asarray(logp_forward), np.asarray(logp_perp)]
    elpds = np.array([v.mean() for v in vals_log], dtype=float)
    ses = np.array([v.std(ddof=1) / np.sqrt(v.size) for v in vals_log],
                   dtype=float)
    xerr = Z * ses

    return {
        "elpds": elpds,
        "xerr": xerr,
        "logp_uniform": np.log(P_UNIFORM),
    }


def _individual_hypothesis_arrays(trace_bimodal):
    """Per-draw per-individual log predictive densities at the three
    hypothesized directions; returns logp_fwd / logp_L / logp_R of shape
    (S, I) and n_ind."""
    posterior = trace_bimodal["posterior"]
    mu_all = posterior["mu_sorted"].values
    kappa_all = posterior["kappa_sorted"].values
    w_all = posterior["weights_sorted"].values

    n_chain, n_draw, n_ind, n_comp = mu_all.shape
    assert n_comp == 2, f"Expected 2 components, got {n_comp}"

    S = n_chain * n_draw
    mu = mu_all.reshape(S, n_ind, 2)
    kappa = kappa_all.reshape(S, n_ind, 2)
    w = w_all.reshape(S, n_ind, 2)

    logp_fwd = _mixture_logpdf(0.0, mu, kappa, w)
    logp_L = _mixture_logpdf(-np.pi / 2.0, mu, kappa, w)
    logp_R = _mixture_logpdf(+np.pi / 2.0, mu, kappa, w)
    return logp_fwd, logp_L, logp_R, n_ind


def _center_and_hdi_log(x_log, use_median=True, hdi_prob=HDI_PROB):
    center = np.median(x_log) if use_median else float(np.mean(x_log))
    low, high = az.hdi(x_log, prob=hdi_prob)
    return float(center), float(low), float(high)


def hypothesis_individual_stats(trace_bimodal):
    """Per-individual predictive DENSITY HDIs at the hypothesized
    directions (median + 90% HDI on the log scale, exponentiated back),
    plus P(VE > OF) per individual, with a pooled row (the expectation
    across individuals per draw) appended. Assumed 2-component bimodal
    fit; dense ``df["animal_id"]`` indexing (n_ind from the fit)."""
    logp_fwd, logp_L, logp_R, n_ind = _individual_hypothesis_arrays(trace_bimodal)
    logp_perp = _combine_perp(logp_L, logp_R)

    p_VE_gt_OF = (logp_perp > logp_fwd).mean(axis=0)  # (I,)

    center_f_log = np.empty(n_ind, float)
    center_p_log = np.empty(n_ind, float)
    hdi_f_log = np.empty((n_ind, 2), float)
    hdi_p_log = np.empty((n_ind, 2), float)

    for i in range(n_ind):
        c, lo, hi = _center_and_hdi_log(
            logp_fwd[:, i], use_median=USE_MEDIAN, hdi_prob=HDI_PROB)
        center_f_log[i] = c
        hdi_f_log[i] = (lo, hi)
        c, lo, hi = _center_and_hdi_log(
            logp_perp[:, i], use_median=USE_MEDIAN, hdi_prob=HDI_PROB)
        center_p_log[i] = c
        hdi_p_log[i] = (lo, hi)

    # Pooled row: expectation across individuals per draw (on the log
    # scale).
    logp_fwd_pool_draw = logp_fwd.mean(axis=1)
    logp_perp_pool_draw = logp_perp.mean(axis=1)

    c, lo, hi = _center_and_hdi_log(
        logp_fwd_pool_draw, use_median=USE_MEDIAN, hdi_prob=HDI_PROB)
    center_f_pool_log = c
    hdi_f_pool_log = (lo, hi)
    c, lo, hi = _center_and_hdi_log(
        logp_perp_pool_draw, use_median=USE_MEDIAN, hdi_prob=HDI_PROB)
    center_p_pool_log = c
    hdi_p_pool_log = (lo, hi)

    p_VE_gt_OF_pool = (logp_perp_pool_draw > logp_fwd_pool_draw).mean()

    # Append pooled and back-transform to the density scale.
    center_f_log_all = np.concatenate([center_f_log, [center_f_pool_log]])
    center_p_log_all = np.concatenate([center_p_log, [center_p_pool_log]])
    hdi_f_log_all = np.vstack([hdi_f_log, np.array(hdi_f_pool_log, float)])
    hdi_p_log_all = np.vstack([hdi_p_log, np.array(hdi_p_pool_log, float)])
    p_VE_gt_OF_all = np.concatenate([p_VE_gt_OF, [p_VE_gt_OF_pool]])

    return {
        "center_f_all": np.exp(center_f_log_all),
        "center_p_all": np.exp(center_p_log_all),
        "hdi_f_all": np.exp(hdi_f_log_all),
        "hdi_p_all": np.exp(hdi_p_log_all),
        "p_VE_gt_OF_all": p_VE_gt_OF_all,
        "n_ind": n_ind,
        "p_uniform": P_UNIFORM,
    }


def hypothesis_elpd_individual_stats(trace_bimodal):
    """Per-individual ELPD (mean of the per-draw log predictive
    densities) at the hypothesized directions with +/- Z standard errors,
    plus P(VE > OF) per individual, with a pooled row appended (the
    expectation across individuals, NOT the sum)."""
    logp_fwd, logp_L, logp_R, n_ind = _individual_hypothesis_arrays(
        trace_bimodal)
    logp_perp = _combine_perp(logp_L, logp_R)

    S = logp_fwd.shape[0]

    elpd_f = logp_fwd.mean(axis=0)
    elpd_p = logp_perp.mean(axis=0)
    se_f = logp_fwd.std(axis=0, ddof=1) / np.sqrt(S)
    se_p = logp_perp.std(axis=0, ddof=1) / np.sqrt(S)
    p_VE_gt_OF = (logp_perp > logp_fwd).mean(axis=0)

    # Pooled row (expectation across individuals per draw).
    logp_fwd_pool_draw = logp_fwd.mean(axis=1)
    logp_perp_pool_draw = logp_perp.mean(axis=1)

    elpd_f_pool = logp_fwd_pool_draw.mean()
    elpd_p_pool = logp_perp_pool_draw.mean()
    se_f_pool = logp_fwd_pool_draw.std(ddof=1) / np.sqrt(S)
    se_p_pool = logp_perp_pool_draw.std(ddof=1) / np.sqrt(S)
    p_VE_gt_OF_pool = (logp_perp_pool_draw > logp_fwd_pool_draw).mean()

    return {
        "elpd_f_all": np.concatenate([elpd_f, [elpd_f_pool]]),
        "elpd_p_all": np.concatenate([elpd_p, [elpd_p_pool]]),
        "se_f_all": np.concatenate([se_f, [se_f_pool]]),
        "se_p_all": np.concatenate([se_p, [se_p_pool]]),
        "p_gt_all": np.concatenate([p_VE_gt_OF, [p_VE_gt_OF_pool]]),
        "n_ind": n_ind,
        "logp_uniform": np.log(P_UNIFORM),
    }


def population_alignment_stats(trace_bimodal):
    """Population posterior MEAN alignment (weights only; no kappa):
    forward alignment (weight-averaged cosine of the component means
    around 0) and axial perpendicular alignment (around +/-pi/2), with
    means and 90% HDIs. Returns ``means`` (2,), ``xerr`` (2, 2)."""
    posterior = trace_bimodal["posterior"]
    mu = posterior["mu_pop_sorted"].values.reshape(-1, 2)
    w = posterior["weights_pop_sorted"].values.reshape(-1, 2)

    phi_forward = 0.0
    align_forward = np.sum(w * np.cos(mu - phi_forward), axis=1)
    phi_perp = np.pi / 2
    align_perp_axial = np.sum(w * np.cos(2 * (mu - phi_perp)), axis=1)

    vals = [np.asarray(align_forward), np.asarray(align_perp_axial)]
    means = np.array([v.mean() for v in vals], dtype=float)
    hdis = np.vstack([az.hdi(v, prob=HDI_PROB) for v in vals]).astype(float)
    xerr = np.vstack([means - hdis[:, 0], hdis[:, 1] - means])

    return {"means": means, "xerr": xerr}


def individual_alignment_stats(trace_bimodal):
    """Per-individual posterior MEAN alignment scores (weights only; no
    kappa): OF = sum_k w_k cos(mu_k - 0), VE = sum_k w_k cos(2 (mu_k -
    pi/2)) (axial). Returns per-individual means and 90% HDIs plus
    P(VE > OF) per individual."""
    posterior = trace_bimodal["posterior"]
    mu_all = posterior["mu_sorted"].values
    w_all = posterior["weights_sorted"].values

    n_chain, n_draw, n_ind, n_comp = mu_all.shape
    assert n_comp == 2, f"Expected 2 components, got {n_comp}"

    S = n_chain * n_draw
    mu = wrap_pm_pi(mu_all.reshape(S, n_ind, 2))
    w = _norm_w(w_all.reshape(S, n_ind, 2))

    phi_forward = 0.0
    phi_perp = np.pi / 2

    align_forward = np.sum(w * np.cos(mu - phi_forward), axis=-1)
    # axial (+/- pi/2 treated as one direction)
    align_perp_axial = np.sum(w * np.cos(2.0 * (mu - phi_perp)), axis=-1)

    p_VE_gt_OF = (align_perp_axial > align_forward).mean(axis=0)  # (I,)

    mean_f = align_forward.mean(axis=0)
    mean_p = align_perp_axial.mean(axis=0)

    hdi_f = np.vstack([az.hdi(align_forward[:, i], prob=HDI_PROB)
                       for i in range(n_ind)])
    hdi_p = np.vstack([az.hdi(align_perp_axial[:, i], prob=HDI_PROB)
                       for i in range(n_ind)])

    return {
        "mean_f": mean_f, "mean_p": mean_p,
        "hdi_f": hdi_f, "hdi_p": hdi_p,
        "p_VE_gt_OF": p_VE_gt_OF,
        "n_ind": n_ind,
    }
