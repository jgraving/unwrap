"""How the fitted response changes with alignment, speed and distance.

For the population, each group and each zebra.
"""
import numpy as np
import pandas as pd

from unwrap.circular import (
    A_of_kappa as _A_of_kappa,
    circ_mod as _circ_mod,
    linear_hdi as _linear_hdi,
    vonmises_pdf,
)

from .models import KAPPA_TERMS, _kappa_of, speed_sq_of
from .step_terms import (
    DENSITY_HALF_WIDTH, SUMMARY_HDI_PROB, SWEPT_PREDICTORS, _alignment_to_z,
    _circ_hdi_centered, _circmean_rows, _draws, _flight_kappa_terms, _level_draws,
    _n_draws, _observation_terms, _speed_override, _speed_terms, _step_kappa_eta,
    _track_draws, _track_kappa_slopes, _window_density, distance_to_z, speed_to_z,
)


def alignment_response(idata, df, *, grid_size=60, hdi_prob=0.9, flight=None):
    """Population-level mean resultant length against group alignment.

    For pre- and post-approach, evaluates the kappa linear predictor of a model with
    ``AlignmentZ`` (and optionally ``Approach:AlignmentZ``) over a grid
    of raw alignment values spanning the data, with the zebra offsets at
    zero. In a pooled fit the curve is that of ``flight``, or with
    ``flight=None`` the equally weighted average over the flights in ``df``
    (:func:`_flight_kappa_terms`). Returns the
    grid and, before and after the approach, the posterior mean and HDI of the mean resultant
    length ``A(kappa)`` of the relative heading (1 = always moves exactly
    with the group). Speed is averaged over the speeds observed in each
    period (:func:`_speed_terms`).
    """
    post = idata.posterior
    a_raw = df["GroupAlignment"].to_numpy(float)
    grid = np.linspace(np.quantile(a_raw, 0.02), np.quantile(a_raw, 0.98), grid_size)
    z = _alignment_to_z(df, grid)

    b0 = _draws(idata, "kappa_Intercept")
    bp = _draws(idata, "kappa_Approach") if "kappa_Approach" in post else 0.0
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = (_draws(idata, "kappa_Approach:AlignmentZ")
           if "kappa_Approach:AlignmentZ" in post else np.zeros_like(b0))
    out = {"grid": grid}
    for label, p in (("pre-approach", 0.0), ("post-approach", 1.0)):
        eta = b0[None, :] + p * np.atleast_1d(bp)[None, :] + z[:, None] * (ba + p * bpa)[None, :]
        R = np.mean([_A_of_kappa(_kappa_of(eta + (t + v)[None, :]))
                     for t in _flight_kappa_terms(idata, df, flight)
                     for v in _speed_terms(idata, df, p)], axis=0)
        hdi = np.array([_linear_hdi(r, hdi_prob) for r in R])
        out[label] = {"mean": R.mean(axis=1), "low": hdi[:, 0], "high": hdi[:, 1]}
    return out


def speed_density_curves(idata, df, *, min_speed=0.03, **kwargs):
    """:func:`predictor_density_curves` for speed."""
    return predictor_density_curves(idata, df, "speed", min_value=min_speed, **kwargs)


def predictor_density_curves(idata, df, predictor="speed", *, n_draws=400, n_steps=300,
                             grid_size=30, n_draws_ind=100, n_steps_ind=60, ind_grid=12,
                             range_q=(0.02, 0.98), ind_range_q=(0.05, 0.95),
                             min_value=0.0, hdi_prob=SUMMARY_HDI_PROB, seed=1):
    """Predictive density at the group direction against speed or neighbor distance.

    The companion of the alignment curves of :func:`approach_effects` and
    :func:`individual_density_curves`, with the speed factor (own speed, its
    square and the neighbors' speed, moved together; :func:`_speed_override`)
    swept over a log-spaced grid and every other predictor at its observed
    values:

    * ``pop``: ``{"pre"/"post": (grid, mean, low, high)}`` for a reference
      zebra (every zebra-level term at zero, not integrated over new
      zebras as in :func:`approach_decomposition`), averaged over up to
      ``n_steps`` observed steps of the period, over the period's speed
      range (``range_q``);
    * ``ind``: ``[(track, "pre"/"post", grid, mean)]``, each zebra's
      posterior-mean curve with its own direction and concentration terms,
      over its own steps and speed range (``ind_range_q``).

    ``predictor`` is a key of :data:`SWEPT_PREDICTORS` (``"speed"``, or
    ``"distance"`` for the neighbor distance, the same way). Values below
    ``min_value`` (for speed, standing) are cut from the grids.
    """
    column, make_override = SWEPT_PREDICTORS[predictor]
    rng = np.random.default_rng(seed)
    S = _n_draws(idata)
    draws = rng.choice(S, size=min(n_draws, S), replace=False)
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")
    b_i, tracks = _track_draws(idata, "1|Track")

    def dens(sub, p, speed, dr, track):
        eta = _step_kappa_eta(idata, sub, dr, track=track,
                              override=make_override(df, speed))
        mu = (b0[dr] + p * b1[dr])[:, None]
        if track:
            j = np.array([tracks.index(t) for t in sub["Track"].astype(str)])
            mu = mu + b_i[dr][:, j]
        return _window_density(mu, _kappa_of(eta)).mean(axis=1)

    def sample(d, n):
        return d if len(d) <= n else d.iloc[np.sort(rng.choice(len(d), n, replace=False))]

    out = {"pop": {}, "ind": []}
    for k, p in (("pre", 0), ("post", 1)):
        d = df[df["Approach"].to_numpy() == p]
        lo, hi = np.quantile(d[column], range_q)
        grid = np.geomspace(max(lo, min_value), hi, grid_size)
        sub = sample(d, n_steps)
        R = np.array([dens(sub, p, v, draws, False) for v in grid])
        h = np.array([_linear_hdi(r, hdi_prob) for r in R])
        out["pop"][k] = (grid, R.mean(axis=1), h[:, 0], h[:, 1])
    dr = draws[:n_draws_ind]
    for t, g in df.groupby("Track", sort=True, observed=True):
        for k, p in (("pre", 0), ("post", 1)):
            d = g[g["Approach"].to_numpy() == p]
            if len(d) < 5:
                continue
            lo, hi = np.quantile(d[column], ind_range_q)
            lo = max(lo, min_value)
            if hi <= lo:
                continue
            grid = np.geomspace(lo, hi, ind_grid)
            sub = sample(d, n_steps_ind)
            out["ind"].append((str(t), k, grid,
                               np.array([dens(sub, p, v, dr, True).mean() for v in grid])))
    return out


def speed_alignment_response(idata, df, *, speeds=(0.1, 0.3, 1.0, 3.0),
                             alignments=(0.2, 0.4, 0.6, 0.8, 0.95),
                             grid_size=60, hdi_prob=0.9, flight=None,
                             range_q=(0.02, 0.98)):
    """Mean resultant length against alignment and speed together.

    Like the locust density x order summary: before and after the
    approach, curves of the population mean resultant length ``A(kappa)``
    against group alignment at fixed speeds (``by_speed``), and against
    speed at fixed alignments (``by_alignment``). Zebra offsets are zero
    and the flights are averaged with equal weight (or ``flight`` alone).
    Each period's curves span that period's observed range (``range_q``
    quantiles) of the swept variable, and only the fixed levels inside the
    period's range are drawn.

    Returns ``{"pre-approach": {...}, "post-approach": {...}}`` with
    ``by_speed`` and ``by_alignment`` lists of
    ``(level, grid, mean, low, high)``.
    """
    post = idata.posterior
    b0 = _draws(idata, "kappa_Intercept")
    bp = _draws(idata, "kappa_Approach") if "kappa_Approach" in post else 0.0
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = (_draws(idata, "kappa_Approach:AlignmentZ")
           if "kappa_Approach:AlignmentZ" in post else np.zeros_like(b0))
    def coef(var):
        return _draws(idata, var) if var in post else np.zeros_like(b0)

    bsp, bpsp = coef("kappa_SpeedZ"), coef("kappa_Approach:SpeedZ")
    bsq, bpsq = coef("kappa_SpeedSq"), coef("kappa_Approach:SpeedSq")
    terms = _flight_kappa_terms(idata, df, flight)

    def curve(z_al, z_sp, p):
        # The other concentration predictors (neighbor speed and distance)
        # averaged over their observed values in the period.
        others = _speed_terms(idata, df, p, exclude=("AlignmentZ", "SpeedZ", "SpeedSq"))
        terms_p = [np.atleast_1d(t) + o for t in terms for o in others]
        # z_al, z_sp: (G,) predictor values along the curve.
        q_sp = speed_sq_of(df, z_sp) if "SpeedSq" in df else np.zeros_like(z_sp)
        eta = (b0 + p * bp)[None, :] + z_al[:, None] * (ba + p * bpa)[None, :] \
            + z_sp[:, None] * (bsp + p * bpsp)[None, :] + q_sp[:, None] * (bsq + p * bpsq)[None, :]
        R = np.mean([_A_of_kappa(_kappa_of(eta + t[None, :]))
                     for t in terms_p], axis=0)                              # (G, S)
        hdi = np.array([_linear_hdi(r, hdi_prob) for r in R])
        return R.mean(axis=1), hdi[:, 0], hdi[:, 1]

    out = {}
    for label, p in (("pre-approach", 0.0), ("post-approach", 1.0)):
        sel = df["Approach"].to_numpy() == p
        a_lo, a_hi = np.quantile(df.loc[sel, "GroupAlignment"], range_q)
        s_lo, s_hi = np.quantile(df.loc[sel, "Speed"], range_q)
        a_grid = np.linspace(a_lo, a_hi, grid_size)
        s_grid = np.geomspace(max(s_lo, 1e-3), s_hi, grid_size)
        by_speed = []
        for v in speeds:
            if s_lo <= v <= s_hi:
                z_sp = np.full(grid_size, float(speed_to_z(df, v)))
                by_speed.append((v, a_grid, *curve(_alignment_to_z(df, a_grid), z_sp, p)))
        by_align = []
        for a in alignments:
            if a_lo <= a <= a_hi:
                z_al = np.full(grid_size, float(_alignment_to_z(df, a)))
                by_align.append((a, s_grid, *curve(z_al, speed_to_z(df, s_grid), p)))
        out[label] = {"by_speed": by_speed, "by_alignment": by_align}
    return out


def resultant_length_table(idata, df, alignments=(0.6, 0.8), *, hdi_prob=0.9,
                           flight=None):
    """Mean resultant length A(kappa) at chosen alignments, before and after.

    The readable version of the concentration coefficients: before and
    after the approach, at each raw group alignment in ``alignments``, the posterior mean and
    HDI of the population-level mean resultant length of the
    heading relative to the group (1 = every step goes the group's way).
    In a pooled fit, for ``flight`` or the average flight (as in
    :func:`alignment_response`), averaged over the speeds observed in each
    period.
    """
    post = idata.posterior
    b0 = _draws(idata, "kappa_Intercept")
    bp = _draws(idata, "kappa_Approach")
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = (_draws(idata, "kappa_Approach:AlignmentZ")
           if "kappa_Approach:AlignmentZ" in post else np.zeros_like(b0))
    rows = []
    for label, p in (("pre-approach", 0.0), ("post-approach", 1.0)):
        for a in alignments:
            z = float(_alignment_to_z(df, a))
            R = np.mean([_A_of_kappa(_kappa_of(b0 + p * bp + z * (ba + p * bpa) + v + t))
                         for t in _flight_kappa_terms(idata, df, flight)
                         for v in _speed_terms(idata, df, p)], axis=0)
            lo, hi = _linear_hdi(R, hdi_prob)
            rows.append({"approach": label, "group alignment": a,
                         "mean resultant length": R.mean(),
                         f"{int(hdi_prob * 100)}% HDI low": lo,
                         f"{int(hdi_prob * 100)}% HDI high": hi})
    return pd.DataFrame(rows)


def observed_alignment_bins(df, n_bins=8):
    """Observed mean resultant length of ``RelHeading`` in alignment bins, before and after the approach."""
    edges = np.quantile(df["GroupAlignment"], np.linspace(0, 1, n_bins + 1))
    rows = []
    for cond, g in df.groupby("Condition", observed=True):
        b = np.clip(np.digitize(g["GroupAlignment"], edges[1:-1]), 0, n_bins - 1)
        for i in range(n_bins):
            r = g["RelHeading"].to_numpy()[b == i]
            if r.size:
                rows.append({"Condition": str(cond),
                             "alignment": float(g["GroupAlignment"].to_numpy()[b == i].mean()),
                             "R": float(np.hypot(np.cos(r).mean(), np.sin(r).mean())),
                             "n": int(r.size)})
    return pd.DataFrame(rows)


def observed_alignment_bins_boot(df, n_bins=8, *, n_boot=1000, hdi_prob=SUMMARY_HDI_PROB,
                                 seed=123, stat="mrl", half_width=None):
    """:func:`observed_alignment_bins` with a hierarchical bootstrap interval.

    Zebras are resampled, then steps within each zebra (as in
    :func:`ppc_stats`), and the interval is the ``hdi_prob`` HDI of the
    replicated statistic. Bins are pooled-alignment quantiles. ``stat`` is
    ``"mrl"`` (mean resultant length of ``RelHeading``) or ``"density"``
    (the share of steps within ``half_width`` of the group direction
    divided by ``2 * half_width``: the observed density at 0 per radian).
    """
    rng = np.random.default_rng(seed)
    half_width = DENSITY_HALF_WIDTH if half_width is None else half_width
    edges = np.quantile(df["GroupAlignment"], np.linspace(0, 1, n_bins + 1))
    b = np.clip(np.digitize(df["GroupAlignment"], edges[1:-1]), 0, n_bins - 1)
    x = df["Approach"].to_numpy()
    rel = df["RelHeading"].to_numpy(float)
    al = df["GroupAlignment"].to_numpy(float)
    tr = df["Track"].astype(str).to_numpy()
    tracks = pd.unique(tr)
    by_track = [np.flatnonzero(tr == t) for t in tracks]

    def R(a):
        if not a.size:
            return np.nan
        if stat == "density":
            return float(np.mean(np.abs(a) < half_width) / (2 * half_width))
        return float(np.hypot(np.cos(a).mean(), np.sin(a).mean()))

    cells = [(c, k) for c in (0, 1) for k in range(n_bins) if np.any((x == c) & (b == k))]
    boot = np.empty((n_boot, len(cells)))
    for i in range(n_boot):
        pick = rng.integers(0, len(tracks), len(tracks))
        idx = np.concatenate([rng.choice(by_track[t], by_track[t].size) for t in pick])
        boot[i] = [R(rel[idx][(x[idx] == c) & (b[idx] == k)]) for c, k in cells]
    rows = []
    for m, (c, k) in enumerate(cells):
        sel = (x == c) & (b == k)
        lo, hi = _linear_hdi(boot[np.isfinite(boot[:, m]), m], hdi_prob)
        rows.append({"Condition": "post-approach" if c else "pre-approach",
                     "alignment": float(al[sel].mean()), "n": int(sel.sum()),
                     "observed": R(rel[sel]), "low": lo, "high": hi})
    return pd.DataFrame(rows)


def approach_effects(idata, df, *, grid_size=50, hdi_prob=SUMMARY_HDI_PROB,
                     range_q=(0.02, 0.98)):
    """The summaries of the main figure's model panels, pooled over flights.

    * ``curves``: population mean resultant length against the other
      zebras' alignment before and after the approach, averaged over the
      flights (equal weight) and over each period's observed speeds, each
      over its own period's alignment range: ``{"pre"/"post": (grid, mean,
      low, high)}``;
    * ``ratio``: ``kappa_post / kappa_pre`` at the same alignment, speed,
      neighbor speed and distance, flight and zebra: ``exp(beta_approach +
      beta_interaction * z)`` times the other approach interactions, averaged
      over the observed post-approach steps, over the post-approach
      alignment range: ``(grid, mean, low, high)``;
    * ``effects``: posterior mean and HDI of the standardized log-kappa
      coefficients, largest first.
    """
    post = idata.posterior
    b0 = _draws(idata, "kappa_Intercept")
    bp = _draws(idata, "kappa_Approach")
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = (_draws(idata, "kappa_Approach:AlignmentZ")
           if "kappa_Approach:AlignmentZ" in post else np.zeros_like(b0))
    terms = _flight_kappa_terms(idata, df)

    def band(R):
        h = np.array([_linear_hdi(R[:, i], hdi_prob) for i in range(R.shape[1])])
        return R.mean(axis=0), h[:, 0], h[:, 1]

    curves = {}
    for k, p in (("pre", 0), ("post", 1)):
        lo, hi = np.quantile(df.loc[df["Approach"] == p, "GroupAlignment"], range_q)
        grid = np.linspace(lo, hi, grid_size)
        z = _alignment_to_z(df, grid)
        eta = (b0 + p * bp)[:, None] + z[None, :] * (ba + p * bpa)[:, None]
        R = np.mean([_A_of_kappa(_kappa_of(eta + (np.atleast_1d(t) + v)[:, None]))
                     for t in terms for v in _speed_terms(idata, df, p)], axis=0)
        curves[k] = (grid, *band(R))
    grid = np.linspace(*np.quantile(df.loc[df["Approach"] == 1, "GroupAlignment"], range_q),
                       grid_size)
    z = _alignment_to_z(df, grid)
    # The approach also changes the other predictors' slopes (their
    # approach interactions), so the ratio is averaged over the observed
    # post-approach values of those predictors.
    post_df = df[df["Approach"].to_numpy() == 1]
    inter = np.zeros((b0.size, len(post_df)))
    for t in KAPPA_TERMS:
        if t != "AlignmentZ" and f"kappa_Approach:{t}" in post and t in df:
            inter = inter + _draws(idata, f"kappa_Approach:{t}")[:, None] \
                * post_df[t].to_numpy(float)
    ratio = (grid, *band(np.exp(bp[:, None] + bpa[:, None] * z[None, :])
                         * np.exp(inter).mean(axis=1)[:, None]))
    del inter
    names = [("Neighbor alignment", "kappa_AlignmentZ"), ("Approach", "kappa_Approach"),
             ("Speed", "kappa_SpeedZ"), ("Neighbor speed", "kappa_NeighborSpeedZ"),
             ("Neighbor distance", "kappa_DistanceZ"),
             ("Approach \u00d7 neighbor alignment", "kappa_Approach:AlignmentZ"),
             ("Approach \u00d7 speed", "kappa_Approach:SpeedZ"),
             ("Approach \u00d7 neighbor speed", "kappa_Approach:NeighborSpeedZ"),
             ("Approach \u00d7 neighbor distance", "kappa_Approach:DistanceZ")]
    effects = []
    for label, var in names:
        if var in post:
            d = _draws(idata, var)
            lo, hi = _linear_hdi(d, hdi_prob)
            effects.append((label, float(d.mean()), lo, hi))
    effects.sort(key=lambda e: -e[1])
    out = {"curves": curves, "ratio": ratio, "effects": effects}

    # Predictive density at the group direction (heading 0), per radian,
    # averaged over flights (their direction and concentration terms) and
    # the period's observed speeds; and the paired post - pre difference.
    b0m = _draws(idata, "Intercept")
    b1m = _draws(idata, "Approach")
    flights = ([str(o) for o in pd.unique(df["Observation"].astype(str))]
               if "Observation" in df else [None])
    if len(terms) != len(flights):
        # A fit without flight terms: one average flight, not one term per
        # flight (averaging over len(flights) would divide the density).
        flights = [None] * len(terms)
    S = b0.size

    def mu_terms(f, p):
        if f is None:
            return 0.0
        t = 0.0
        for name, w in (("Observation", 1.0), ("Observation:Approach", p),
                        ("1|Observation", 1.0)):
            a = _level_draws(post, name, [f], draws=np.arange(S))
            if a is not None:
                t = t + w * a[:, 0]
        return t

    def dens_at0(grid, p):
        z = _alignment_to_z(df, grid)
        eta = (b0 + p * bp)[:, None] + z[None, :] * (ba + p * bpa)[:, None]
        acc = 0.0
        for f, tk in zip(flights, terms):
            mu = (b0m + p * b1m + mu_terms(f, p))[:, None]
            for v in _speed_terms(idata, df, p):
                k = _kappa_of(eta + (np.atleast_1d(tk) + v)[:, None])
                acc = acc + _window_density(mu, k)
        return acc / (len(flights) * len(_speed_terms(idata, df, p)))

    dens = {}
    for k, p in (("pre", 0), ("post", 1)):
        grid = curves[k][0]
        dens[k] = (grid, *band(dens_at0(grid, p)))
    grid = ratio[0]
    out["density"] = dens
    out["density_diff"] = (grid, *band(dens_at0(grid, 1) - dens_at0(grid, 0)))
    return out


def group_summary_stats(idata, df, *, hdi_prob=SUMMARY_HDI_PROB, grid_size=40,
                        flight=None):
    """Group- and individual-level quantities of the "× alignment" model.

    **Directions** are compass bearings, as on the map. A step's predicted
    mean direction is the group direction over that step plus the fitted
    shift (``Intercept`` + ``Approach``) and the zebra's ``1|Track``
    offset. A zebra's direction in a period is the circular mean of that
    over its steps, which is exactly the circular mean of the group
    direction over those steps plus the shift and offset. The group-level
    direction is the circular mean over zebras (each zebra weighted
    equally). Both are per draw, so they carry the posterior uncertainty.
    The observed counterparts are circular means of ``Heading``.

    **Alignment** is the mean resultant length ``A(kappa)`` against group
    alignment: the population curve (zebra offsets at zero) with HDI
    bands, and one posterior-mean curve per zebra (adding its
    ``kappa_1|Track`` offset) over the alignment range it experienced.
    In a pooled fit each zebra's direction and curve also include its
    flight's terms (``Observation``, ``kappa_Observation``), and the
    population curve is that of the flight ``flight``, or the equally
    weighted average over the flights in ``df`` (one flight for the main
    figure). Curves are averaged over the speeds observed in the period
    (each zebra's curve over its own observed speeds).
    """
    b0 = _draws(idata, "Intercept")
    b1 = _draws(idata, "Approach")
    a0 = _draws(idata, "kappa_Intercept")
    a1 = _draws(idata, "kappa_Approach")
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = _draws(idata, "kappa_Approach:AlignmentZ")
    b_i, tracks = _track_draws(idata, "1|Track")
    a_i, tracks_k = _track_draws(idata, "kappa_1|Track")
    if tracks_k != tracks:
        a_i = a_i[:, [tracks_k.index(t) for t in tracks]]
    aZ_i, aP_i = _track_kappa_slopes(idata, tracks)
    nT = len(tracks)
    # Pooled fits: each zebra also carries its flight's terms, and the
    # population curve is that of ``flight`` or of the average flight in df.
    post = idata.posterior
    S = b_i.shape[0]
    if "Observation" in df:
        obs_of = df.groupby(df["Track"].astype(str), observed=True)["Observation"].first()
        labels = obs_of.reindex(tracks).astype(str).to_numpy()
        keep = ~pd.isna(obs_of.reindex(tracks)).to_numpy()
        for name in ("Observation", "1|Observation"):
            t = _level_draws(post, name, labels, draws=np.arange(S))
            if t is not None:
                b_i = b_i + np.where(keep, t, 0.0)
        for name in ("kappa_Observation", "kappa_1|Observation"):
            t = _level_draws(post, name, labels, draws=np.arange(S))
            if t is not None:
                a_i = a_i + np.where(keep, t, 0.0)
    flight_terms = _flight_kappa_terms(idata, df, flight)

    theta = np.linspace(-np.pi, np.pi, 360)
    out = {"nT": nT, "tracks": tracks, "theta": theta}
    kde = {}
    for k, x in (("pre", 0), ("post", 1)):
        gbar = np.full(nT, np.nan)
        emp = np.full(nT, np.nan)
        for j, t in enumerate(tracks):
            d = df[(df["Track"] == t) & (df["Approach"] == x)]
            if len(d):
                gbar[j] = _circmean_rows(d["GroupHeading"].to_numpy())
                emp[j] = _circmean_rows(d["Heading"].to_numpy())
        ok = np.isfinite(gbar)
        mu_i = _circ_mod(gbar[None, ok] + (b0 + x * b1)[:, None] + b_i[:, ok])   # (S, n)
        mu_g = _circmean_rows(mu_i, axis=1)                                      # (S,)
        kde[f"group_{k}"] = np.mean(vonmises_pdf(theta[None, :], mu_g[:, None], 500), axis=0)
        kde[f"ind_{k}"] = np.array([np.mean(vonmises_pdf(theta[None, :], mu_i[:, j][:, None], 300), axis=0)
                                    for j in range(mu_i.shape[1])])
        out[f"mu_group_{k}"] = _circ_hdi_centered(mu_g, prob=hdi_prob)
        out[f"emp_ind_{k}"] = emp[ok]
        out[f"emp_group_{k}"] = float(_circmean_rows(emp[ok]))

        # Alignment curves, over the alignment range of this period (2-98%),
        # so a curve never extends past the alignments observed in it.
        lo, hi = np.quantile(df.loc[df["Approach"] == x, "GroupAlignment"], [0.02, 0.98])
        grid = np.linspace(lo, hi, grid_size)
        z = _alignment_to_z(df, grid)
        eta = (a0 + x * a1)[:, None] + z[None, :] * (ba + x * bpa)[:, None]    # (S, G)
        R = np.mean([_A_of_kappa(_kappa_of(eta + (np.atleast_1d(t) + v)[:, None]))
                     for t in flight_terms for v in _speed_terms(idata, df, x)], axis=0)
        hdi = np.array([_linear_hdi(R[:, g], hdi_prob) for g in range(grid_size)])
        out[f"R_group_{k}"] = {"grid": grid, "mean": R.mean(axis=0),
                               "low": hdi[:, 0], "high": hdi[:, 1]}
        curves, curve_tracks, curve_bands = [], [], []
        for j, t in enumerate(tracks):
            sel = (df["Track"] == t) & (df["Approach"] == x)
            al = df.loc[sel, "GroupAlignment"].to_numpy()
            if al.size < 5:
                continue
            gj = np.linspace(*np.quantile(al, [0.05, 0.95]), grid_size)
            zj = _alignment_to_z(df, gj)
            eta_j = ((a0 + x * a1 + a_i[:, j] + x * aP_i[:, j])[:, None]
                     + zj[None, :] * (ba + x * bpa + aZ_i[:, j])[:, None])
            # Averaged over the zebra's own observed speeds in this period.
            Rj = np.mean([_A_of_kappa(_kappa_of(eta_j + v[:, None]))
                          for v in _speed_terms(idata, df[sel], None, n=10, track=t)], axis=0)
            curves.append((gj, Rj.mean(axis=0)))
            curve_tracks.append(t)
            hj = np.array([_linear_hdi(Rj[:, g], hdi_prob) for g in range(grid_size)])
            curve_bands.append((hj[:, 0], hj[:, 1]))
        out[f"R_ind_{k}"] = curves
        out[f"R_ind_tracks_{k}"] = curve_tracks
        out[f"R_ind_hdi_{k}"] = curve_bands
    top = max(v.max() for v in kde.values())
    for key, v in kde.items():
        out[f"r_{key}"] = 1.0 + v / (top + 1e-12)
    return out


def relative_heading_densities(idata, df, *, n_draws=100, max_steps=3000,
                               n_theta=360, hdi_prob=SUMMARY_HDI_PROB, seed=7,
                               speed=None, alignment=None, distance=None,
                               individuals=True):
    """Predicted headings relative to the group direction, population and per zebra.

    The density of ``RelHeading`` under the "\u00d7 alignment" model before
    and after the approach, averaged over ``n_draws`` posterior draws and
    over the observed steps of the period (their flight, alignment and
    speed), so it is the distribution the model expects for those steps:

    * ``pop_{pre,post}``: zebra offsets at zero (a reference zebra), over up to
      ``max_steps`` sampled steps, with ``mu_pop_*`` the HDI-centred mean
      direction (circular mean over steps, per draw) and ``emp_pop_*`` the
      observed circular mean;
    * ``ind_{pre,post}``: one posterior-mean density per zebra (its
      direction and concentration offsets, over its own steps), with
      ``emp_ind_*`` each zebra's observed circular mean.

    Densities are in radians\u207b\u00b9 over ``theta``. With ``speed`` (m/s)
    every step is evaluated at that speed instead of its own (the zebra's
    and its neighbors', :func:`_speed_override`), and with
    ``alignment`` (the others' mean resultant length, 0-1) at that group
    alignment instead of its own; ``individuals=False`` skips the per-zebra densities.
    """
    from scipy.special import i0e

    rng = np.random.default_rng(seed)
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")
    b_i, tracks = _track_draws(idata, "1|Track")
    draws = rng.choice(b0.size, size=min(n_draws, b0.size), replace=False)
    x = df["Approach"].to_numpy(float)
    override = {}
    if speed is not None:
        override.update({c: float(v) for c, v in _speed_override(df, speed).items()})
    if alignment is not None:
        override["AlignmentZ"] = float(_alignment_to_z(df, alignment))
    if distance is not None:
        override["DistanceZ"] = float(distance_to_z(df, distance))
    tr = df["Track"].astype(str).to_numpy()
    j = np.array([tracks.index(t) for t in tr])
    rel = df["RelHeading"].to_numpy(float)
    mu_obs, _ = _observation_terms(idata.posterior, df, x, draws=draws)
    mu_obs = np.broadcast_to(mu_obs, (draws.size, len(df)))
    d = draws[:, None]
    mu = b0[d] + x * b1[d] + mu_obs                                   # (D, N)
    eta = _step_kappa_eta(idata, df, draws, track=False, override=override)
    # The zebras' own concentration terms (intercept and slopes), per step.
    eta_track = (_step_kappa_eta(idata, df, draws, track=True, override=override) - eta
                 if individuals else None)
    theta = np.linspace(-np.pi, np.pi, n_theta, endpoint=False)

    def dens(m, k):
        """Mean von Mises density over the columns of ``m``/``k`` (D, n)."""
        m, k = m.ravel(), k.ravel()
        out = np.zeros(theta.size)
        for c in range(0, m.size, 20000):
            mm, kk = m[c:c + 20000], k[c:c + 20000]
            out += (np.exp(kk[None, :] * (np.cos(theta[:, None] - mm[None, :]) - 1.0))
                    / (2 * np.pi * i0e(kk[None, :]))).sum(axis=1)
        return out / m.size

    out = {"theta": theta, "tracks": tracks}
    for key, p in (("pre", 0), ("post", 1)):
        rows = np.flatnonzero(x == p)
        pick = rows if rows.size <= max_steps else rng.choice(rows, max_steps, replace=False)
        out[f"pop_{key}"] = dens(mu[:, pick], _kappa_of(eta[:, pick]))
        out[f"mu_pop_{key}"] = _circ_hdi_centered(_circmean_rows(mu[:, rows], axis=1),
                                                  prob=hdi_prob)
        out[f"emp_pop_{key}"] = float(_circmean_rows(rel[rows]))
        if not individuals:
            continue
        ind, emp, kept = [], [], []
        for t in range(len(tracks)):
            sel = rows[j[rows] == t]
            if sel.size < 5:
                continue
            ind.append(dens(mu[:, sel] + b_i[draws, t][:, None],
                            _kappa_of(eta[:, sel] + eta_track[:, sel])))
            emp.append(float(_circmean_rows(rel[sel])))
            kept.append(tracks[t])
        out[f"ind_{key}"] = np.array(ind)
        out[f"emp_ind_{key}"] = np.array(emp)
        out[f"ind_tracks_{key}"] = kept
    return out


#: Predictors :func:`relative_densities_over_range` sweeps: the raw column,
#: the argument of :func:`relative_heading_densities` and the spacing.
_RANGE_PREDICTORS = {"alignment": ("GroupAlignment", np.linspace),
                     "speed": ("Speed", np.geomspace),
                     "distance": ("GroupDistance", np.geomspace)}


def relative_densities_over_range(idata, df, predictor, *, range_q=(0.02, 0.98),
                                  min_value=None, n=3):
    """Population heading densities at ``n`` values across each period's range.

    ``{"pre"/"post": [(value, density), ...]}`` from
    :func:`relative_heading_densities`, with ``predictor`` (``"alignment"``,
    ``"speed"`` or ``"distance"``) at values between the period's ``range_q``
    quantiles (log-spaced for speed and distance; not below ``min_value``)
    and every other predictor at its observed values.
    """
    column, spacing = _RANGE_PREDICTORS[predictor]
    out = {}
    for k, p in (("pre", 0), ("post", 1)):
        lo, hi = np.quantile(df.loc[df["Approach"] == p, column], range_q)
        if min_value is not None:
            lo = max(lo, min_value)
        out[k] = [(float(v), relative_heading_densities(
            idata, df, individuals=False, **{predictor: float(v)})[f"pop_{k}"])
            for v in spacing(lo, hi, n)]
    return out


def individual_density_curves(idata, df, *, n_draws=1000, grid_size=30,
                              n_speed=10, range_q=(0.05, 0.95), seed=11):
    """Each zebra's predictive density at the group direction against alignment.

    Posterior-mean curves (``n_draws`` draws) of the von Mises density around
    heading 0 (per radian) for each zebra, with its direction and
    concentration offsets and its flight's terms, averaged over its own
    observed speeds in the period, over the alignment range it experienced
    there (``range_q``). ``diff`` is its paired post - pre difference over
    its post-approach range. Also returns each zebra's posterior-mean
    concentration offset (``kappa_offset``), its flight, and its steps.
    """

    rng = np.random.default_rng(seed)
    post = idata.posterior
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")
    a0 = _draws(idata, "kappa_Intercept"); a1 = _draws(idata, "kappa_Approach")
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = (_draws(idata, "kappa_Approach:AlignmentZ")
           if "kappa_Approach:AlignmentZ" in post else np.zeros_like(b0))
    b_i, tracks = _track_draws(idata, "1|Track")
    a_i, tracks_k = _track_draws(idata, "kappa_1|Track")
    if tracks_k != tracks:
        a_i = a_i[:, [tracks_k.index(t) for t in tracks]]
    aZ_i, aP_i = _track_kappa_slopes(idata, tracks)
    d = rng.choice(b0.size, size=min(n_draws, b0.size), replace=False)
    S = b0.size
    tr = df["Track"].astype(str).to_numpy()
    out = []
    for j, t in enumerate(tracks):
        sel = tr == t
        if not sel.any():
            continue
        f = str(df.loc[sel, "Observation"].iloc[0]) if "Observation" in df else None
        mu_f, eta_f = 0.0, 0.0
        if f is not None:
            for name in ("Observation", "1|Observation"):
                a = _level_draws(post, name, [f], draws=np.arange(S))
                if a is not None:
                    mu_f = mu_f + a[:, 0]
            for name in ("kappa_Observation", "kappa_1|Observation"):
                a = _level_draws(post, name, [f], draws=np.arange(S))
                if a is not None:
                    eta_f = eta_f + a[:, 0]
        mu_fa = 0.0
        a = _level_draws(post, "Observation:Approach", [f], draws=np.arange(S)) if f else None
        if a is not None:
            mu_fa = a[:, 0]

        def dens(grid, p, rows):
            z = _alignment_to_z(df, grid)
            mu = (b0 + p * b1 + b_i[:, j] + mu_f + p * mu_fa)[d][:, None]
            eta = ((a0 + p * a1 + a_i[:, j] + p * aP_i[:, j] + eta_f)[d][:, None]
                   + z[None, :] * (ba + p * bpa + aZ_i[:, j])[d][:, None])
            sub = df.loc[rows] if np.any(rows) else df
            terms = _speed_terms(idata, sub, None, n=n_speed, track=t)
            acc = 0.0
            for q in terms:
                k = _kappa_of(eta + q[d][:, None])
                acc = acc + _window_density(mu, k)
            return (acc / len(terms)).mean(axis=0)

        rec = {"track": t, "flight": f, "kappa_offset": float(a_i[:, j].mean()),
               "n": int(sel.sum())}
        for k, p in (("pre", 0), ("post", 1)):
            rows = sel & (df["Approach"].to_numpy() == p)
            al = df.loc[rows, "GroupAlignment"].to_numpy()
            if al.size < 5:
                continue
            g = np.linspace(*np.quantile(al, range_q), grid_size)
            rec[k] = (g, dens(g, p, rows))
            if p == 1:
                pre_rows = sel & (df["Approach"].to_numpy() == 0)
                rec["diff"] = (g, rec[k][1] - dens(g, 0, pre_rows if pre_rows.any() else rows))
        out.append(rec)
    return out
