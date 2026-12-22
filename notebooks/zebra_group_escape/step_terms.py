"""Shared building blocks of the zebra summaries.

The per-step mean direction and concentration of a fit, the conversions from
each predictor to the model's scale, the per-zebra and per-observation draws,
and the interval levels every summary uses.
"""
import numpy as np
import pandas as pd

from unwrap.circular import (
    circ_mod as _circ_mod,
    circular_mean as _circ_mean_centered,
    linear_hdi as _linear_hdi,
)

from .models import KAPPA_TERMS, speed_sq_of

# Interval level for the main-figure summaries in summary_stats (panels d and f).
SUMMARY_HDI_PROB = 0.90
# Interval level for the supplementary PPC figure (ppc_bootstrap_stats). The
# paper reports every interval at 90%.
PPC_HDI_PROB = 0.90


def _as_samples(da):
    """Flatten xarray (chain, draw, *levels) into (S, *levels)."""
    vals = da.values
    if vals.ndim == 2:  # (chain, draw)
        c, d = vals.shape
        return vals.reshape(c * d)
    elif vals.ndim == 1:
        return vals
    elif vals.ndim == 3:  # (chain, draw, level)
        c, d, L = vals.shape
        return vals.reshape(c * d, L)
    else:
        raise ValueError(f"Unexpected shape {vals.shape}")


def _circ_hdi_centered(samples, prob=0.95):
    a = np.asarray(samples, float)
    m = _circ_mean_centered(a)
    d = _circ_mod(a - m)
    lo_d, hi_d = _linear_hdi(d, prob)
    lo = float(_circ_mod(m + lo_d))
    hi = float(_circ_mod(m + hi_d))
    return m, lo, hi


def _alignment_to_z(df, alignment):
    """The model's alignment predictor (``AlignmentZ``) at raw group alignments.

    ``AlignmentZ`` standardizes ``LogGroupKappa``, the log of the group's
    concentration ``A^-1(alignment)`` (``data``). The
    standardization is read back from the two columns rather than
    recomputed, so a subset of the fitted table (one flight) keeps the
    fit's scale.
    """
    from . import data as pre
    from unwrap.circular import vonmises_kappa_from_R

    lk = df["LogGroupKappa"].to_numpy(float)
    z = df["AlignmentZ"].to_numpy(float)
    sd = float(np.std(lk) / np.std(z))
    mean = float(lk.mean() - sd * z.mean())
    a = np.clip(np.asarray(alignment, float), *pre.ALIGN_CLIP)
    return (np.log(vonmises_kappa_from_R(a)) - mean) / sd


def _n_draws(idata):
    return idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]


def _term_track_slopes(idata, tracks, term):
    """``(S, len(tracks))`` draws of the per-zebra slope ``kappa_{term}|Track`` (zeros without it)."""
    var = f"kappa_{term}|Track"
    if var not in idata.posterior:
        return np.zeros((_n_draws(idata), len(tracks)))
    a, labels = _track_draws(idata, var)
    return a[:, [labels.index(str(t)) for t in tracks]]


def _adjust_eta(idata, df, *, exclude=("AlignmentZ",), track=None, mean=False):
    """Concentration contribution of the kappa terms not in ``exclude``, at each row.

    For every term of :data:`KAPPA_TERMS` in the fit (other than
    ``exclude``), the population slope plus its approach interaction at
    the row's own ``Approach``, times the row's value; with ``track``, also
    that zebra's own slope on the term. Returns ``(S, n_rows)`` draws, or
    ``(n_rows,)`` at the posterior-mean coefficients with ``mean=True``.
    """
    post = idata.posterior
    x = df["Approach"].to_numpy(float)

    def coef(var):
        d = _draws(idata, var)
        return d.mean() if mean else d[:, None]

    out = np.zeros(len(df)) if mean else np.zeros((_n_draws(idata), len(df)))
    for t in KAPPA_TERMS:
        if t in exclude or f"kappa_{t}" not in post or t not in df:
            continue
        col = df[t].to_numpy(float)
        out = out + coef(f"kappa_{t}") * col
        if f"kappa_Approach:{t}" in post:
            out = out + coef(f"kappa_Approach:{t}") * (x * col)
        if track is not None and f"kappa_{t}|Track" in post:
            sl = _term_track_slopes(idata, [track], t)[:, 0]
            out = out + (sl.mean() if mean else sl[:, None]) * col
    return out


#: Observed steps averaged over when a curve is standardized over the
#: observed values of the other concentration predictors (see
#: :func:`_speed_terms`).
SPEED_NODES = 25


def _speed_terms(idata, df, approach=None, n=SPEED_NODES, *, exclude=("AlignmentZ",),
                 track=None):
    """``(S,)`` adjustment terms at ``n`` observed steps, for standardized curves.

    Curves average the predicted mean resultant length over these, so they
    are standardized over the values of the other concentration predictors
    (own speed, neighbor speed, neighbor distance, with their approach
    interactions; :func:`_adjust_eta`) actually seen together, in the
    period ``approach`` or in all of ``df``, rather than drawn at one
    value. The steps are those at evenly spaced quantiles of their
    posterior-mean adjustment term. With ``track``, the zebra's own slopes
    on those predictors are included.
    """
    sub = df if approach is None else df[df["Approach"].to_numpy() == approach]
    if not len(sub):
        return [np.zeros(_n_draws(idata))]
    c = _adjust_eta(idata, sub, exclude=exclude, track=track, mean=True)
    order = np.argsort(c, kind="stable")
    rows = order[np.minimum((((np.arange(n) + 0.5) / n) * c.size).astype(int), c.size - 1)]
    full = _adjust_eta(idata, sub.iloc[rows], exclude=exclude, track=track)
    return [full[:, k] for k in range(full.shape[1])]


def _step_kappa_eta(idata, df, draws, *, track=True, override=None):
    """``(len(draws), n_steps)`` concentration predictor of every step.

    Intercept, approach, every :data:`KAPPA_TERMS` slope with its approach
    interaction, the flight terms of a pooled fit and, with ``track``, the
    zebra's intercept and slopes (``kappa_1|Track``, ``kappa_Approach|Track``
    and ``kappa_{term}|Track``). ``override`` maps a column to the values
    used instead of the step's own (for example a fixed speed).
    """
    post = idata.posterior
    draws = np.asarray(draws)
    x = df["Approach"].to_numpy(float)
    override = dict(override or {})
    if "SpeedZ" in override and "SpeedSq" in df and "SpeedSq" not in override:
        override["SpeedSq"] = speed_sq_of(df, override["SpeedZ"])
    cols = {t: (np.broadcast_to(np.asarray(override[t], float), (len(df),))
                if t in override else df[t].to_numpy(float))
            for t in KAPPA_TERMS if t in df}

    def v(name):
        return _draws(idata, name)[draws][:, None]

    eta = v("kappa_Intercept") + v("kappa_Approach") * x
    for t, col in cols.items():
        if f"kappa_{t}" in post:
            eta = eta + v(f"kappa_{t}") * col
        if f"kappa_Approach:{t}" in post:
            eta = eta + v(f"kappa_Approach:{t}") * (x * col)
    _, eta_obs = _observation_terms(post, df, x, draws=draws)
    eta = eta + eta_obs
    if track:
        tr = df["Track"].astype(str).to_numpy()
        for name, cov in [("kappa_1|Track", 1.0), ("kappa_Approach|Track", x)] + \
                [(f"kappa_{t}|Track", col) for t, col in cols.items()]:
            if name in post:
                a, labels = _track_draws(idata, name)
                j = np.array([labels.index(t) for t in tr])
                eta = eta + a[draws][:, j] * cov
    return eta


def _draws(idata, var):
    return idata.posterior[var].stack(sample=("chain", "draw")).to_numpy().reshape(-1)


def _flight_kappa_terms(idata, df, flight=None):
    """Draws of each flight's concentration term, for flight-level curves.

    Returns a list of ``(S,)`` arrays (or ``[0.0]`` for a fit without
    flight terms): the flight ``flight`` alone, else every flight in
    ``df``. Curves are averaged over the list, so with several flights they
    describe the average flight, each weighted equally.
    """
    post = idata.posterior
    names = [n for n in ("kappa_Observation", "kappa_1|Observation") if n in post]
    if not names or "Observation" not in df:
        return [0.0]
    flights = [flight] if flight is not None else \
        [str(o) for o in pd.unique(df["Observation"].astype(str))]
    S = post.sizes["chain"] * post.sizes["draw"]
    out = []
    for f in flights:
        t = sum(_level_draws(post, n, [f], draws=np.arange(S))[:, 0] for n in names)
        out.append(t)
    return out


def neighbor_speed_to_z(df, speed):
    """The model's neighbor-speed predictor (``NeighborSpeedZ``) at speeds in m/s."""
    ls = np.log(df["NeighborSpeed"].to_numpy(float))
    z = df["NeighborSpeedZ"].to_numpy(float)
    sd = float(np.std(ls) / np.std(z))
    mean = float(ls.mean() - sd * z.mean())
    return (np.log(np.asarray(speed, float)) - mean) / sd


def distance_to_z(df, distance):
    """The model's neighbor-distance predictor (``DistanceZ``) at distances in m."""
    ld = np.log(df["GroupDistance"].to_numpy(float))
    z = df["DistanceZ"].to_numpy(float)
    sd = float(np.std(ld) / np.std(z))
    mean = float(ld.mean() - sd * z.mean())
    return (np.log(np.asarray(distance, float)) - mean) / sd


#: Predictors swept by :func:`predictor_density_curves`: raw column and the
#: override of the model's predictors at a raw value.
SWEPT_PREDICTORS = {
    "speed": ("Speed", lambda df, v: _speed_override(df, v)),
    "distance": ("GroupDistance", lambda df, v: {"DistanceZ": distance_to_z(df, v)}),
    "alignment": ("GroupAlignment", lambda df, v: {"AlignmentZ": _alignment_to_z(df, v)}),
}


def _speed_override(df, speed):
    """Override of the speed factor at ``speed`` m/s: the zebra's own speed
    (and its square) and its neighbors' speed together, as the decomposition
    moves them (they are correlated 0.81 over all steps)."""
    ov = {"SpeedZ": speed_to_z(df, speed)}
    if "NeighborSpeedZ" in df:
        ov["NeighborSpeedZ"] = neighbor_speed_to_z(df, speed)
    return ov


def speed_to_z(df, speed):
    """The model's speed predictor (``SpeedZ``) at speeds in m/s.

    ``SpeedZ`` standardizes ``log(Speed)``; the standardization is read
    back from the two columns, as in :func:`_alignment_to_z`.
    """
    ls = np.log(df["Speed"].to_numpy(float))
    z = df["SpeedZ"].to_numpy(float)
    sd = float(np.std(ls) / np.std(z))
    mean = float(ls.mean() - sd * z.mean())
    return (np.log(np.asarray(speed, float)) - mean) / sd


#: Half-width of the window around the group direction over which the
#: *observed* density at the group direction is measured (the share of steps
#: in the window per radian, :func:`observed_alignment_bins_boot`): a point
#: has no observed density.
DENSITY_HALF_WIDTH = np.deg2rad(15.0)


def _window_density(mu, kappa):
    """Von Mises density (per radian) at heading 0, the group direction.

    :func:`unwrap.circular.target_density`; ``mu`` and ``kappa`` broadcast.
    """
    from unwrap.circular import target_density

    return target_density(mu, kappa)


def _track_draws(idata, var):
    """``(S, n_tracks)`` draws of a per-zebra term, plus the track labels."""
    da = idata.posterior[var]
    dim = [d for d in da.dims if d not in ("chain", "draw")][0]
    st = da.stack(sample=("chain", "draw")).transpose("sample", dim)
    return st.to_numpy(), [str(t) for t in da[dim].to_numpy()]


def _track_kappa_slopes(idata, tracks):
    """Per-zebra concentration slopes on alignment and the approach.

    ``(S, n_tracks)`` draws of ``kappa_AlignmentZ|Track`` and
    ``kappa_Approach|Track`` in the order of ``tracks``, zeros for a fit
    without them (intercept-only zebra effects).
    """
    out = []
    for var in ("kappa_AlignmentZ|Track", "kappa_Approach|Track"):
        if var in idata.posterior:
            a, labels = _track_draws(idata, var)
            out.append(a[:, [labels.index(t) for t in tracks]])
        else:
            n = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
            out.append(np.zeros((n, len(tracks))))
    return out


def _level_draws(post, name, labels, *, draws=None):
    """Draws of a per-level term (``Observation``, ``1|Observation``, ...) for each step.

    Returns ``(chain, draw, n_steps)`` (or ``(len(draws), n_steps)`` for
    the given stacked sample indices ``draws``) holding each step's level value; levels the term
    does not carry (the reference level of a fixed effect) get zero. Returns
    ``None`` if the fit has no such term, so single-flight fits evaluate as
    before.
    """
    if name not in post:
        return None
    da = post[name]
    dim = [d for d in da.dims if d not in ("chain", "draw")][0]
    if draws is not None:
        da = da.stack(sample=("chain", "draw")).transpose("sample", dim)
    a = da.to_numpy()
    if draws is not None:
        a = a[np.asarray(draws)]
    a = np.concatenate([a, np.zeros(a.shape[:-1] + (1,))], axis=-1)
    levels = [str(t) for t in post[name][dim].to_numpy()]
    idx = np.array([levels.index(str(l)) if str(l) in levels else len(levels)
                    for l in labels])
    return a[..., idx]


def _observation_terms(post, df, x, *, draws=None):
    """Per-step flight terms of the pooled models: ``(mu_add, eta_add)``.

    ``mu_add`` is the flight's direction (``Observation`` and
    ``Observation:Approach`` fixed effects) or its offset from the group
    direction (``1|Observation``); ``eta_add`` is the flight's
    concentration offset (``kappa_Observation`` or ``kappa_1|Observation``). Zero when the fit has
    no flight terms (a single-flight fit) or the table no ``Observation``.
    """
    if "Observation" not in df:
        return 0.0, 0.0
    labels = df["Observation"].astype(str).to_numpy()
    mu_add, eta_add = 0.0, 0.0
    for name, w in (("Observation", 1.0), ("Observation:Approach", x),
                    ("1|Observation", 1.0)):
        a = _level_draws(post, name, labels, draws=draws)
        if a is not None:
            mu_add = mu_add + a * w
    for name in ("kappa_Observation", "kappa_1|Observation"):
        a = _level_draws(post, name, labels, draws=draws)
        if a is not None:
            eta_add = eta_add + a
    return mu_add, eta_add


def _circmean_rows(a, axis=-1):
    """Circular mean along ``axis`` (radians, in ``(-pi, pi]``)."""
    return np.arctan2(np.mean(np.sin(a), axis=axis), np.mean(np.cos(a), axis=axis))
