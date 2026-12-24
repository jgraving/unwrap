"""Posterior predictive checks: the observed statistics beside simulated ones."""
import numpy as np
import pandas as pd

from unwrap.bootstrap import resample_groups
from unwrap.circular import circular_mean
from unwrap.intervals import linear_hdi as _linear_hdi

from .models import _kappa_of
from .step_terms import (
    SUMMARY_HDI_PROB, _draws, _observation_terms, _step_kappa_eta, _track_draws,
)


def _simulate_rel_heading(idata, df, n_draws, rng):
    """``(n_draws, n_steps)`` posterior predictive headings relative to the group direction.

    Each replicate simulates a travel direction for every observed step from
    the full "× alignment" model (the step's group direction and
    alignment, the approach, and the zebra's direction and concentration
    offsets, and the step's speed) for one posterior draw.
    """
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")
    b_i, tracks = _track_draws(idata, "1|Track")
    j = np.array([tracks.index(t) for t in df["Track"].astype(str)])
    x = df["Approach"].to_numpy(float)
    g = df["GroupHeading"].to_numpy(float)
    draws = rng.choice(b0.size, size=min(n_draws, b0.size), replace=False)
    mu_obs, _ = _observation_terms(idata.posterior, df, x, draws=draws)
    out = np.empty((draws.size, len(df)))
    for c in range(0, draws.size, 50):
        dc = draws[c:c + 50]
        kappa_c = _kappa_of(_step_kappa_eta(idata, df, dc))
        for k, s in enumerate(dc):
            d = c + k
            mo = mu_obs if np.isscalar(mu_obs) else mu_obs[d]
            mu = g + b0[s] + x * b1[s] + b_i[s, j] + mo
            out[d] = rng.vonmises(mu, kappa_c[k]) - g
    return out


def ppc_stats(idata, df, *, n_draws=400, n_boot=1000, n_bins=8,
              hdi_prob=SUMMARY_HDI_PROB, seed=123):
    """Posterior predictive check of the "× alignment" model.

    Simulates a new travel direction for every observed step from the full
    model (the step's own group direction and alignment, the approach, and
    the zebra's direction and concentration offsets) for ``n_draws``
    posterior draws, and compares the replicated data with the observed
    steps on two summaries, both measured from the group direction:

    * **population:** the mean resultant length of the relative heading in
      ``n_bins`` group-alignment bins (the observed bins of
      :func:`observed_alignment_bins`), before and after the approach. The
      data uncertainty is a hierarchical bootstrap (resample zebras, then
      steps within each zebra; ``n_boot`` replicates);
    * **individual:** each zebra's mean resultant length of the relative
      heading before and after, with a within-zebra bootstrap of its steps.

    Returns two tables with the data-bootstrap and posterior-predictive
    means and HDIs.
    """
    rng = np.random.default_rng(seed)
    tracks = _track_draws(idata, "1|Track")[1]

    tr = df["Track"].astype(str).to_numpy()
    j = np.array([tracks.index(t) for t in tr])
    x = df["Approach"].to_numpy(float)
    edges = np.quantile(df["GroupAlignment"], np.linspace(0, 1, n_bins + 1))
    bins = np.clip(np.digitize(df["GroupAlignment"], edges[1:-1]), 0, n_bins - 1)
    cells = [(c, k) for c in (0, 1) for k in range(n_bins)]
    cell_of = {ck: np.flatnonzero((x == ck[0]) & (bins == ck[1])) for ck in cells}
    cells = [ck for ck in cells if cell_of[ck].size]
    ind = [(t, c) for t in range(len(tracks)) for c in (0, 1)]
    ind_of = {tc: np.flatnonzero((j == tc[0]) & (x == tc[1])) for tc in ind}
    ind = [tc for tc in ind if ind_of[tc].size]

    def R(a):
        return np.hypot(np.cos(a).mean(), np.sin(a).mean())

    # Posterior predictive replicates.
    rel_pp = _simulate_rel_heading(idata, df, n_draws, rng)
    pp_cell = np.array([[R(r[cell_of[ck]]) for ck in cells] for r in rel_pp])
    pp_ind = np.array([[R(r[ind_of[tc]]) for tc in ind] for r in rel_pp])

    # Data bootstrap: zebras, then steps within zebra (population); steps
    # within zebra (individual).
    rel_obs = df["RelHeading"].to_numpy(float)
    by_track = [np.flatnonzero(j == t) for t in range(len(tracks))]
    bs_cell = np.empty((n_boot, len(cells)))
    for b in range(n_boot):
        idx = np.concatenate(resample_groups(by_track, rng))
        xb, kb, rb = x[idx], bins[idx], rel_obs[idx]
        bs_cell[b] = [R(rb[(xb == c) & (kb == k)]) if np.any((xb == c) & (kb == k))
                      else np.nan for c, k in cells]
    bs_ind = np.array([[R(rel_obs[rng.choice(ind_of[tc], ind_of[tc].size)])
                        for tc in ind] for _ in range(n_boot)])

    def summ(a):
        a = a[np.isfinite(a)]
        lo, hi = _linear_hdi(a, hdi_prob)
        return float(a.mean()), float(lo), float(hi)

    label = {0: "pre-approach", 1: "post-approach"}
    al = df["GroupAlignment"].to_numpy(float)
    pop = pd.DataFrame([
        {"Condition": label[c], "alignment": float(al[cell_of[(c, k)]].mean()),
         "n": int(cell_of[(c, k)].size),
         "observed": R(rel_obs[cell_of[(c, k)]]),
         **dict(zip(("boot_mean", "boot_low", "boot_high"), summ(bs_cell[:, i]))),
         **dict(zip(("ppc_mean", "ppc_low", "ppc_high"), summ(pp_cell[:, i])))}
        for i, (c, k) in enumerate(cells)])
    indiv = pd.DataFrame([
        {"Track": tracks[t], "Condition": label[c], "n": int(ind_of[(t, c)].size),
         "observed": R(rel_obs[ind_of[(t, c)]]),
         **dict(zip(("boot_mean", "boot_low", "boot_high"), summ(bs_ind[:, i]))),
         **dict(zip(("ppc_mean", "ppc_low", "ppc_high"), summ(pp_ind[:, i])))}
        for i, (t, c) in enumerate(ind)])
    return pop, indiv


def ppc_individual_alignment(idata, df, *, n_draws=400, n_boot=1000,
                             n_bins=3, hdi_prob=SUMMARY_HDI_PROB, seed=123):
    """Posterior predictive check of each zebra's alignment effect.

    Splits each zebra's steps before and after the approach into
    ``n_bins`` bins at the quantiles of its own group alignment, and
    compares the observed mean resultant length of the heading relative to
    the group direction in each bin (with a bootstrap of the bin's steps)
    with the "× alignment" posterior predictive (``n_draws``
    replicates of every step, as in :func:`ppc_stats`). Returns one row per
    zebra, period and bin with the mean alignment, the observed value and
    the bootstrap and posterior predictive means and HDIs, and an
    ``inside`` flag for an observed value inside its predictive HDI.
    """
    rng = np.random.default_rng(seed)
    rel_pp = _simulate_rel_heading(idata, df, n_draws, rng)
    rel_obs = df["RelHeading"].to_numpy(float)
    al = df["GroupAlignment"].to_numpy(float)

    def R(a, axis=-1):
        return np.hypot(np.cos(a).mean(axis=axis), np.sin(a).mean(axis=axis))

    def summ(a):
        lo, hi = _linear_hdi(a, hdi_prob)
        return float(a.mean()), float(lo), float(hi)

    label = {0: "pre-approach", 1: "post-approach"}
    rows = []
    for (track, c), sub in df.groupby([df["Track"].astype(str), "Approach"],
                                      sort=True):
        idx = np.flatnonzero(df.index.isin(sub.index))
        edges = np.quantile(al[idx], np.linspace(0, 1, n_bins + 1))
        b = np.clip(np.digitize(al[idx], edges[1:-1]), 0, n_bins - 1)
        for k in range(n_bins):
            cell = idx[b == k]
            if cell.size < 2:
                continue
            boot = np.array([R(rel_obs[rng.choice(cell, cell.size)])
                             for _ in range(n_boot)])
            pp = R(rel_pp[:, cell], axis=1)
            obs = float(R(rel_obs[cell]))
            pm, plo, phi = summ(pp)
            rows.append({"Track": track, "Condition": label[int(c)],
                         "bin": k, "n": int(cell.size),
                         "alignment": float(al[cell].mean()),
                         "observed": obs,
                         **dict(zip(("boot_mean", "boot_low", "boot_high"),
                                    summ(boot))),
                         "ppc_mean": pm, "ppc_low": plo, "ppc_high": phi,
                         "inside": bool(plo <= obs <= phi)})
    return pd.DataFrame(rows)


def ppc_direction_stats(idata, df, *, by="alignment", n_draws=400,
                        n_boot=1000, n_bins=8, hdi_prob=SUMMARY_HDI_PROB,
                        seed=123):
    """Posterior predictive check of the mean direction ("× alignment").

    The companion of :func:`ppc_stats` for the circular mean of the heading
    measured from the group direction (degrees, 0 = travelling with the
    group, positive = clockwise of it), on the same summaries: the
    ``n_bins`` group-alignment bins before and after the approach (data
    from a hierarchical bootstrap of zebras, then steps) and each zebra
    before and after (bootstrap of its steps). Replicates come from
    :func:`_simulate_rel_heading`. Means are circular; intervals are the
    shortest ``hdi_prob`` interval of the deviations from that mean, so
    they stay contiguous across +-180 deg.

    ``by`` chooses the population bins: ``"alignment"`` (quantiles of group
    alignment, column ``alignment``; alignment is not in the mean model, so
    a flat offset is what the model predicts) or ``"group_direction"``
    (quantiles of the group's compass heading, the mean model's offset,
    unwrapped around its circular mean; column ``group_direction`` holds
    the bin's circular-mean compass bearing in degrees, ``[0, 360)``).
    """
    rng = np.random.default_rng(seed)
    rel_pp = _simulate_rel_heading(idata, df, n_draws, rng)
    rel_obs = df["RelHeading"].to_numpy(float)
    tracks = _track_draws(idata, "1|Track")[1]
    j = np.array([tracks.index(t) for t in df["Track"].astype(str)])
    x = df["Approach"].to_numpy(float)
    gh = df["GroupHeading"].to_numpy(float)
    if by == "alignment":
        key = df["GroupAlignment"].to_numpy(float)
    elif by == "group_direction":
        centre = np.arctan2(np.sin(gh).mean(), np.cos(gh).mean())
        key = np.angle(np.exp(1j * (gh - centre)))
    else:
        raise ValueError(f"by must be 'alignment' or 'group_direction', not {by!r}")
    edges = np.quantile(key, np.linspace(0, 1, n_bins + 1))
    bins = np.clip(np.digitize(key, edges[1:-1]), 0, n_bins - 1)
    cells = [(c, k) for c in (0, 1) for k in range(n_bins)]
    cell_of = {ck: np.flatnonzero((x == ck[0]) & (bins == ck[1])) for ck in cells}
    cells = [ck for ck in cells if cell_of[ck].size]
    ind = [(t, c) for t in range(len(tracks)) for c in (0, 1)]
    ind_of = {tc: np.flatnonzero((j == tc[0]) & (x == tc[1])) for tc in ind}
    ind = [tc for tc in ind if ind_of[tc].size]

    def summ(a):
        a = a[np.isfinite(a)]
        m = float(circular_mean(a))
        dev = np.angle(np.exp(1j * (a - m)))
        lo, hi = _linear_hdi(dev, hdi_prob)
        # With few steps the bootstrap means spread around the circle and the
        # shortest interval need not contain their circular mean (a zebra
        # with a handful of steps in a period); widen it to reach the mean.
        lo, hi = min(lo, 0.0), max(hi, 0.0)
        return tuple(float(np.rad2deg(v)) for v in (m, m + lo, m + hi))

    pp_cell = np.stack([circular_mean(rel_pp[:, cell_of[ck]], axis=1) for ck in cells], axis=1)
    pp_ind = np.stack([circular_mean(rel_pp[:, ind_of[tc]], axis=1) for tc in ind], axis=1)
    by_track = [np.flatnonzero(j == t) for t in range(len(tracks))]
    bs_cell = np.empty((n_boot, len(cells)))
    for b in range(n_boot):
        idx = np.concatenate(resample_groups(by_track, rng))
        xb, kb, rb = x[idx], bins[idx], rel_obs[idx]
        bs_cell[b] = [circular_mean(rb[(xb == c) & (kb == k)]) if np.any((xb == c) & (kb == k))
                      else np.nan for c, k in cells]
    bs_ind = np.array([[circular_mean(rel_obs[rng.choice(ind_of[tc], ind_of[tc].size)])
                        for tc in ind] for _ in range(n_boot)])

    label = {0: "pre-approach", 1: "post-approach"}
    al = df["GroupAlignment"].to_numpy(float)
    keys = ("mean", "low", "high")

    def where(idx):
        if by == "alignment":
            return {"alignment": float(al[idx].mean())}
        return {"group_direction": float(np.rad2deg(circular_mean(gh[idx])) % 360.0)}

    pop = pd.DataFrame([
        {"Condition": label[c], **where(cell_of[(c, k)]),
         "n": int(cell_of[(c, k)].size),
         "observed": float(np.rad2deg(circular_mean(rel_obs[cell_of[(c, k)]]))),
         **dict(zip([f"boot_{q}" for q in keys], summ(bs_cell[:, i]))),
         **dict(zip([f"ppc_{q}" for q in keys], summ(pp_cell[:, i])))}
        for i, (c, k) in enumerate(cells)])
    indiv = pd.DataFrame([
        {"Track": tracks[t], "Condition": label[c], "n": int(ind_of[(t, c)].size),
         "observed": float(np.rad2deg(circular_mean(rel_obs[ind_of[(t, c)]]))),
         **dict(zip([f"boot_{q}" for q in keys], summ(bs_ind[:, i]))),
         **dict(zip([f"ppc_{q}" for q in keys], summ(pp_ind[:, i])))}
        for i, (t, c) in enumerate(ind)])
    return pop, indiv
