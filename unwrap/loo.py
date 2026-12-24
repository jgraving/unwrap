"""Model comparison by PSIS leave-one-out cross-validation.

* **Pointwise PSIS-LOO bookkeeping.** :func:`loo_pointwise`,
  :func:`se_of_sum`, :func:`elpd_diff_from_pointwise`,
  :func:`pareto_k_report` and :func:`elpd_by_group` unpack ArviZ 1.x
  pointwise LOO objects (``elpd_i`` / ``pareto_k``; the pre-1.0 ``loo_i``
  key is gone) and do the arithmetic of a model comparison.

* **Comparing models.** :func:`compare_elpd` ranks any number of models
  with paired differences, overall or within treatments or individuals.

* **Leave-one-group-out.** :func:`loo_group_marginal` scores each group
  (an individual, a recording) as a new group: its own direction and
  concentration offsets are integrated over their population distributions
  (:func:`group_marginal_log_likelihood`) and PSIS reweights the full-data
  posterior. Groups with Pareto k above 0.7 are listed, since their scores
  are unreliable.
"""
import arviz as az
import numpy as np
import pandas as pd

from unwrap.vonmises import log_i0
from unwrap.cells import label_cells
from unwrap.group_integral.effects import GroupEffect  # noqa: F401  (public here)
from unwrap.group_integral.normal_direction import normal_direction_integral

__all__ = [
    "loo_pointwise",
    "se_of_sum",
    "elpd_diff_from_pointwise",
    "pareto_k_report",
    "elpd_by_group",
    "compare_elpd",
    "group_marginal_log_likelihood",
    "loo_group_marginal",
    "GroupLOO",
]


# ---------------------------------------------------------------------------
# Pointwise PSIS-LOO bookkeeping (ArviZ 1.x)
# ---------------------------------------------------------------------------
def loo_pointwise(idata, *, var_name=None):
    """PSIS-LOO with the pointwise result unpacked.

    Returns ``(elpd_i, pareto_k, loo)``: the per-observation ELPD and
    Pareto-k as flat arrays, and the full ArviZ LOO object (total ``elpd``,
    ``se``, ...) for callers that want more. ArviZ 1.x reports the
    pointwise ELPD as ``elpd_i``; the pre-1.0 name was ``loo_i``.
    """
    loo = az.loo(idata, pointwise=True, var_name=var_name)
    loo_i = np.asarray(loo.elpd_i).reshape(-1)
    k = np.asarray(loo.pareto_k).reshape(-1)
    return loo_i, k, loo


def se_of_sum(values):
    """Rough SE for a SUM of pointwise values: ``sqrt(n * var(v))``.

    Non-finite entries are dropped; ``nan`` when fewer than two remain.
    """
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    n = v.size
    if n <= 1:
        return np.nan
    return float(np.sqrt(n * np.var(v, ddof=1)))


def elpd_diff_from_pointwise(model_elpd_i, base_elpd_i):
    """Delta-ELPD between two pointwise LOO results and its SE.

    ``model_elpd_i - base_elpd_i`` summed over observations (positive: the
    model is preferred), with the :func:`se_of_sum` standard error.
    """
    diff_i = (np.asarray(model_elpd_i) - np.asarray(base_elpd_i)).reshape(-1)
    return float(diff_i.sum()), se_of_sum(diff_i)


def pareto_k_report(pareto_k, threshold=0.7):
    """Pareto-k diagnostics for a pointwise LOO result.

    Returns ``{"n", "n_gt", "max_k", "mean_excess", "max_excess"}`` where
    the excess quantities are measured above ``threshold`` (0.0 when no
    k exceeds it). Non-finite k values are dropped.
    """
    k = np.asarray(pareto_k, float)
    k = k[np.isfinite(k)]
    if k.size == 0:
        return {"n": 0, "n_gt": 0, "max_k": np.nan, "mean_excess": np.nan, "max_excess": np.nan}

    excess = k - threshold
    gt = excess > 0
    n_gt = int(np.sum(gt))

    if n_gt == 0:
        return {
            "n": int(k.size),
            "n_gt": 0,
            "max_k": float(np.max(k)),
            "mean_excess": 0.0,
            "max_excess": 0.0,
        }

    return {
        "n": int(k.size),
        "n_gt": n_gt,
        "max_k": float(np.max(k)),
        "mean_excess": float(np.mean(excess[gt])),
        "max_excess": float(np.max(excess[gt])),
    }


def elpd_by_group(elpd_i, group):
    """Pointwise ELPD summed within each group (such as an individual).

    ``group`` labels each observation. Returns a Series indexed by the sorted
    labels.
    """
    return pd.Series(np.asarray(elpd_i, float).reshape(-1)).groupby(np.asarray(group)).sum()


#: The columns that :func:`compare_elpd` adds to the labels of the cells.
RESULT_COLUMNS = {"model", "n", "elpd", "se", "delta_elpd", "se_delta", "n_groups",
                  "se_delta_group", "n_better", "pareto_k_max", "n_k_over_threshold"}


def pointwise_scores(result):
    """``(elpd_i, pareto_k)`` of any result :func:`compare_elpd` takes, as a
    Series, labelled when the result says what was left out, and an array or
    ``None``."""
    if hasattr(result, "posterior"):                            # a fit
        elpd_i, pareto_k, _ = loo_pointwise(result)
        return pd.Series(elpd_i), pareto_k
    if isinstance(result, pd.Series):
        return result.astype(float), None
    elpd_i = getattr(result, "elpd_i", result)
    pareto_k = getattr(result, "pareto_k", None)
    index = getattr(result, "groups", result.index if isinstance(result, pd.DataFrame) else None)
    elpd_i = pd.Series(np.asarray(elpd_i, float).reshape(-1), index=index)
    return elpd_i, None if pareto_k is None else np.asarray(pareto_k, float).reshape(-1)


def _in_score_order(labels, index):
    """``labels`` (a Series, or a DataFrame or dict of them) in the order of
    labelled scores, where they are indexed by the same labels."""
    if isinstance(labels, dict):
        return {name: _in_score_order(values, index) for name, values in labels.items()}
    if (isinstance(labels, (pd.Series, pd.DataFrame)) and labels.index.is_unique
            and len(labels) == len(index) and labels.index.isin(index).all()):
        return labels.reindex(index)
    return labels


def _is_indexed(labels):
    """Whether every column of ``labels`` has an index of its own."""
    if isinstance(labels, dict):
        return all(_is_indexed(values) for values in labels.values())
    return labels is None or (isinstance(labels, (pd.Series, pd.DataFrame))
                              and not isinstance(labels.index, pd.RangeIndex))


def compare_elpd(scores, by=None, *, group=None, reference="best", threshold=None):
    """Models compared by ELPD, with paired differences.

    Parameters
    ----------
    scores : dict
        ``{name: result}``. A result is a fit with a pointwise log-likelihood
        (scored by PSIS-LOO), a :class:`GroupLOO`, an ArviZ LOO object, a
        DataFrame with ``elpd_i`` (and ``pareto_k``), or the pointwise ELPD
        itself. All must score the same observations, or the same
        left-out groups. Labelled results are matched by label.
    by : array, Series, DataFrame or dict, optional
        Labels of each observation, such as its treatment or its individual.
        The models are then compared within each cell. When the scores are
        labelled, a Series or DataFrame indexed by the same labels is matched
        to them, and anything else is taken in the order of the first model.
    group : array, optional
        The group of each observation, given like ``by``: the sampling unit,
        such as an individual. Observations of one group are not independent, so the
        standard error over groups
        (``se_delta_group``) is often the larger and the safer one.
    reference : str
        The model that the others are compared with: ``"best"`` (the highest
        ELPD over all observations), a name, or ``"previous"`` for a ladder of
        models, each against the one before it.
    threshold : float, optional
        Pareto k above which a PSIS score is unreliable. By default the
        threshold of a :class:`GroupLOO`, and 0.7 for other results.

    Returns
    -------
    pandas.DataFrame
        One row per model (and cell): ``n`` scores, ``elpd`` and ``se``,
        ``delta_elpd`` against the reference (positive: the model is better)
        with ``se_delta``, and ``n_better``, how many scores (or
        groups, with ``group``) it predicts better. With ``group`` also
        ``n_groups`` and ``se_delta_group``, and with Pareto k values also
        ``pareto_k_max`` and ``n_k_over_threshold``. Ranked by ELPD, or in the
        given order for ``reference="previous"``.
    """
    names = list(scores)
    if not names:
        raise ValueError("no results to compare")
    if reference not in ("best", "previous", *names):
        raise ValueError(f"unknown reference {reference!r}: use 'best', 'previous' or one of {names}")
    elpd, pareto_k, limit, reordered = {}, {}, {}, False
    for name in names:
        elpd[name], pareto_k[name] = pointwise_scores(scores[name])
        own = scores[name].threshold if isinstance(scores[name], GroupLOO) else 0.7
        limit[name] = own if threshold is None else threshold
        if elpd[name].isna().any():
            raise ValueError(f"{name!r} has {int(elpd[name].isna().sum())} missing scores")
        first = elpd[names[0]]
        if elpd[name].size != first.size:
            raise ValueError(f"{name!r} has {elpd[name].size} scores and {names[0]!r} {first.size}")
        if not elpd[name].index.equals(first.index):
            order = elpd[name].index.get_indexer(first.index)
            if (order < 0).any():
                raise ValueError(f"{name!r} scores different groups from {names[0]!r}")
            reordered = True
            elpd[name] = elpd[name].iloc[order]
            if pareto_k[name] is not None:
                pareto_k[name] = pareto_k[name][order]
    elpd = {name: e.to_numpy() for name, e in elpd.items()}
    if reference == "previous":
        base = dict(zip(names, [None, *names]))
    else:
        base = dict.fromkeys(names, max(names, key=lambda name: elpd[name].sum())
                             if reference == "best" else reference)
        names = sorted(names, key=lambda name: -elpd[name].sum())

    if not isinstance(first.index, pd.RangeIndex):
        by, group = _in_score_order(by, first.index), _in_score_order(group, first.index)
        if reordered and not (_is_indexed(by) and _is_indexed(group)):
            raise ValueError("the models list their scores in different orders: index `by` and "
                             "`group` by the labels of the scores")
    if group is not None:
        group = np.asarray(group)
        if group.shape != (first.size,):
            raise ValueError(f"group has shape {group.shape} for {first.size} scores")
        if pd.isna(group).any():
            raise ValueError(f"{int(pd.isna(group).sum())} of {first.size} scores have no group")
    cells = label_cells(by, first.size)
    taken = set(cells[0][0]) & RESULT_COLUMNS
    if taken:
        raise ValueError(f"rename the labels {sorted(taken)}: the table has columns of that name")
    rows = []
    for cell, index in cells:
        for name in names:
            e = elpd[name][index]
            row = {**cell, "model": name, "n": e.size, "elpd": float(e.sum()), "se": se_of_sum(e)}
            if base[name] is None:
                difference = np.full(e.size, np.nan)
            else:
                difference = e - elpd[base[name]][index]
            unit = difference if group is None else elpd_by_group(difference, group[index]).to_numpy()
            compared = base[name] not in (None, name)
            row |= {"delta_elpd": float(difference.sum()),
                    "se_delta": 0.0 if base[name] == name else se_of_sum(difference)}
            if group is not None:
                row |= {"n_groups": unit.size,
                        "se_delta_group": 0.0 if base[name] == name else se_of_sum(unit)}
            row["n_better"] = int((unit > 0).sum()) if compared else 0
            if pareto_k[name] is not None:
                k = pareto_k[name][index]
                row |= {"pareto_k_max": float(np.max(k)),
                        "n_k_over_threshold": int(np.sum(k > limit[name]))}
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Leave-one-group-out by PSIS with the group's own effects integrated out
# ---------------------------------------------------------------------------
_LOG_2PI = float(np.log(2.0 * np.pi))


def _gauss_hermite(n_nodes):
    """Nodes and log weights for E[f(z)], z ~ Normal(0, 1)."""
    z, w = np.polynomial.hermite_e.hermegauss(int(n_nodes))
    return z, np.log(w) - 0.5 * np.log(2.0 * np.pi)


def _per_draw(value, n_draws, name):
    if value is None:
        return None
    v = np.asarray(value, float).reshape(-1)
    if v.size == 1:
        v = np.full(n_draws, float(v[0]))
    if v.size != n_draws:
        raise ValueError(f"{name} must have one value per draw ({n_draws}), got {v.size}")
    return v


# ---------------------------------------------------------------------------
# Adaptive (mode-centred) quadrature over a group's concentration effects
# ---------------------------------------------------------------------------
def _link_derivs(kappa_link):
    """(k, dk/dx, d2k/dx2) as a function of the linear predictor x."""
    from scipy.special import expit

    if kappa_link == "softplus":
        def f(x):
            k = np.logaddexp(0.0, x)
            s = expit(x)
            return k, s, s * (1.0 - s)
    elif kappa_link == "exp":
        def f(x):
            k = np.exp(np.minimum(x, 700.0))
            return k, k, k
    elif kappa_link == "identity":
        def f(x):
            return x, np.ones_like(x), np.zeros_like(x)
    elif callable(kappa_link):
        def f(x, h=1e-4):
            k, kp, km = kappa_link(x), kappa_link(x + h), kappa_link(x - h)
            return k, (kp - km) / (2 * h), (kp - 2 * k + km) / (h * h)
    else:
        raise ValueError(f"unknown kappa_link {kappa_link!r}")
    return f


def _log_i0_ratio(k):
    """log I0(k), A(k) = I1(k)/I0(k) and A'(k) for k >= 0."""
    from scipy.special import i0e, i1e

    e0 = i0e(k)
    A = i1e(k) / e0
    with np.errstate(divide="ignore", invalid="ignore"):
        dA = np.where(k > 1e-6, 1.0 - A / k - A * A, 0.5)
    return np.log(e0) + k, A, dA




def _canonical_signs(V):
    """Flip eigenvector columns (..., d, d) so each one's largest component is positive."""
    i = np.argmax(np.abs(V), axis=-2)[..., None, :]
    return V * np.sign(np.take_along_axis(V, i, axis=-2) + 0.0)


def _sinh_rule(step, reach):
    """Nodes and log weights of the trapezoid rule on u = sinh(t), t = step * i,
    for the integral of f(u) du over |u| <= reach (weight step * cosh(t))."""
    t_max = np.arcsinh(reach)
    i = np.arange(-int(np.ceil(t_max / step)), int(np.ceil(t_max / step)) + 1)
    t = step * i
    return np.sinh(t)[:, None], np.log(step * np.cosh(t))


#: Largest concentration at which a node of the adaptive group integral is
#: evaluated (see ``_adaptive_group_ll``).
_KAPPA_MAX = 1e8


def _qmc_points(n_points, d, df, seed, n_modes):
    """Sobol points of :func:`_defensive_qmc`: Student-t points ``(n, d)``
    for each mode (its own sequence) and standard normal prior points."""
    from scipy.stats import chi2, norm, qmc

    m = int(np.ceil(np.log2(max(int(n_points), 8))))
    m_t = m - int(np.ceil(np.log2(n_modes)))
    t_parts = []
    for i in range(n_modes):
        q = np.clip(qmc.Sobol(d + 1, scramble=True, seed=seed + 2 + i).random_base2(m_t),
                    1e-12, 1 - 1e-12)
        t_parts.append(norm.ppf(q[:, :d]) * np.sqrt(df / chi2.ppf(q[:, d], df))[:, None])
    qp = np.clip(qmc.Sobol(d, scramble=True, seed=seed + 1).random_base2(m - 2), 1e-12, 1 - 1e-12)
    return t_parts, norm.ppf(qp)


def _defensive_qmc(value, modes, sd, n_points, d, df=3.0, seed=0):
    """log of the group integral by defensive importance sampling.

    The proposal is a mixture of a Student-t (``df`` degrees of freedom) on
    each mode found by Newton's method and its curvature (split evenly when
    there are two modes), with ``n_points`` points (rounded up to a power of
    2), and the population (prior) distribution of the effects,
    ``N(0, diag(sd^2))``, with a quarter as many, so the prior's share of
    the mixture is 1/5. Each part (each mode's Student-t and the prior) is
    its own scrambled Sobol sequence (randomized quasi-Monte Carlo), shared
    by every draw and group: alternate points of one sequence are not each
    a balanced set (the even ones all fall in one half of the first
    coordinate), so a mode fed every other point would only be sampled on
    one side. The prior
    part keeps the estimate sound when the integrand has mass away from the
    mode found (a group whose likelihood favours a slope far in the prior's
    tail), and the mode-centred part keeps it precise when the likelihood is
    narrow (Hesterberg 1995, Technometrics 37:185; Owen and Zhou 2000, JASA
    95:135).
    """
    from scipy.special import gammaln, logsumexp

    t_parts, z_p = _qmc_points(n_points, d, df, seed, len(modes))
    n_t, n_p = sum(t.shape[0] for t in t_parts), z_p.shape[0]
    log_share_t, log_share_p = np.log(n_t / (n_t + n_p)), np.log(n_p / (n_t + n_p))
    log_t_const = gammaln((df + d) / 2) - gammaln(df / 2) - 0.5 * d * np.log(df * np.pi)

    s_, G = modes[0][0].shape[:2]
    comps = []
    for theta, _, lam, V in modes:
        L = V / np.sqrt(lam)[..., None, :]                   # theta = mode + L u
        Linv = np.sqrt(lam)[..., :, None] * np.swapaxes(V, -1, -2)
        comps.append((theta, L, Linv, -0.5 * np.sum(np.log(lam), axis=2)))
    log_prior_c = -0.5 * d * np.log(2 * np.pi) - np.sum(np.log(sd), axis=1)[:, None]

    def log_q(node):
        """Mixture density at node (s, G, d)."""
        lp = log_prior_c - 0.5 * np.sum((node / sd[:, None, :]) ** 2, axis=2)
        lt = []
        for theta, _, Linv, ldet in comps:
            u = np.einsum("sgij,sgj->sgi", Linv, node - theta)
            lt.append(log_t_const - 0.5 * (df + d) * np.log1p(np.sum(u ** 2, axis=-1) / df)
                      - ldet)
        lt = logsumexp(np.stack(lt), axis=0) - np.log(len(comps))
        return np.logaddexp(lp + log_share_p, lt + log_share_t)

    terms = []
    for (theta, L, _, _), t_u in zip(comps, t_parts):
        for u in t_u:
            node = theta + np.einsum("sgij,j->sgi", L, u)
            terms.append(value(node) - log_q(node))
    for i in range(n_p):
        node = np.broadcast_to((z_p[i] * sd)[:, None, :], (s_, G, d))
        terms.append(value(node) - log_q(node))
    return logsumexp(np.stack(terms), axis=0) - np.log(n_t + n_p)


def _adaptive_group_ll(c_u, s_u, w_u, e_u, X, starts, sd, kb, link3, *, rule, n_nodes,
                       step, reach, n_qmc=1024, max_iter=60, sd_b=None):
    """log of int exp(l_g(theta)) N(theta | 0, diag(sd^2)) dtheta per draw and group.

    Units ``u`` (observations, or groups with their sufficient statistics)
    contribute ``k_u c_u - w_u (log 2pi + log I0(k_u))`` with
    ``k_u = link(e_u + X_u . theta_g)``. ``c_u``, ``s_u``, ``e_u``: (s, U);
    ``w_u``: (U,); ``X``: (U, d); ``sd``: (s, d); ``kb``: (s,) or None, a von
    Mises direction offset integrated in closed form. ``sd_b``: (s,) or None, a
    Normal one, integrated over the circle. The integral is taken
    around each draw's and group's mode, on the scale of the curvature there
    (adaptive quadrature): ``rule="sinh"``, a trapezoid rule on
    ``theta = mode + L sinh(t)`` (any d, used for one dimension), or
    ``rule="gauss_hermite"``, adaptive Gauss-Hermite with ``n_nodes`` per
    dimension, or ``rule="qmc"``, defensive importance sampling with
    ``n_qmc`` randomized quasi-Monte Carlo points (``_defensive_qmc``),
    whose cost does not grow with the dimension.
    """
    from itertools import product
    from scipy.special import logsumexp

    s, U = e_u.shape
    d = X.shape[1]
    G = starts.size
    seg = lambda a: np.add.reduceat(a, starts, axis=1)  # noqa: E731
    XX = X[:, :, None] * X[:, None, :]                   # (U, d, d)
    grp = np.repeat(np.arange(G), np.diff(np.r_[starts, U]))
    prec = 1.0 / sd ** 2                                  # (s, d)
    log_prior_norm = -0.5 * np.sum(np.log(2 * np.pi * sd ** 2), axis=1)  # (s,)

    def value(theta):
        """Log integrand (likelihood x prior density) at theta (s, G, d)."""
        x = e_u + np.einsum("sud,ud->su", theta[:, grp, :], X)
        k = link3(x)[0]
        li0 = log_i0(k)
        norm = -seg(w_u * (_LOG_2PI + li0))
        if sd_b is not None:
            ll = norm + normal_direction_integral(seg(k * c_u), seg(k * s_u), sd_b[:, None])
        elif kb is None:
            ll = norm + seg(k * c_u)
        else:
            C, Sn = seg(k * c_u) + kb[:, None], seg(k * s_u)
            ll = norm + log_i0(np.hypot(C, Sn)) - log_i0(kb)[:, None]
        ll = ll - 0.5 * np.sum(theta ** 2 * prec[:, None, :], axis=2) + log_prior_norm[:, None]
        # With kappa beyond _KAPPA_MAX the terms k cos(.) and log I0(k)
        # cancel to within rounding (about 2**-52 of k), so the sum is noise
        # that can come out hugely positive. The true log-likelihood there is
        # about -k * sum(1 - cos(.)), far below anything that matters, so such
        # nodes are dropped.
        too_big = seg((k > _KAPPA_MAX).astype(float)) > 0
        return np.where(np.isfinite(ll) & ~too_big, ll, -np.inf)

    def derivs(theta):
        x = e_u + np.einsum("sud,ud->su", theta[:, grp, :], X)
        k, k1, k2 = link3(x)
        li0, A, dA = _log_i0_ratio(k)
        if kb is None and sd_b is None:
            gu = (c_u - w_u * A) * k1
            hu = (c_u - w_u * A) * k2 - w_u * dA * k1 ** 2
            g = seg(gu[..., None] * X)
            H = seg(hu[..., None, None] * XX)
        else:
            g = -seg((w_u * A * k1)[..., None] * X)
            H = -seg((w_u * (A * k2 + dA * k1 ** 2))[..., None, None] * XX)
            C, Sn = seg(k * c_u), seg(k * s_u)
            dC, dS = seg((k1 * c_u)[..., None] * X), seg((k1 * s_u)[..., None] * X)
            d2C = seg((k2 * c_u)[..., None, None] * XX)
            d2S = seg((k2 * s_u)[..., None, None] * XX)
            outer = lambda a, b: a[..., :, None] * b[..., None, :]  # noqa: E731
            if sd_b is not None:
                _, x1, y1, xx, xy, yy = normal_direction_integral(C, Sn, sd_b[:, None],
                                                                  moments=True)
                g = g + x1[..., None] * dC + y1[..., None] * dS
                H = (H + x1[..., None, None] * d2C + y1[..., None, None] * d2S
                     + xx[..., None, None] * outer(dC, dC) + yy[..., None, None] * outer(dS, dS)
                     + xy[..., None, None] * (outer(dC, dS) + outer(dS, dC)))
            else:
                C = C + kb[:, None]
                R = np.maximum(np.hypot(C, Sn), 1e-300)
                dR = (C[..., None] * dC + Sn[..., None] * dS) / R[..., None]
                d2R = (outer(dC, dC) + C[..., None, None] * d2C + outer(dS, dS)
                       + Sn[..., None, None] * d2S - outer(dR, dR)) / R[..., None, None]
                _, AR, dAR = _log_i0_ratio(R)
                g = g + AR[..., None] * dR
                H = H + dAR[..., None, None] * outer(dR, dR) + AR[..., None, None] * d2R
        g = g - theta * prec[:, None, :]
        H = H - prec[:, None, :, None] * np.eye(d)
        # Far from the mode the sums can overflow; fall back on the prior
        # there, so Newton's method steps back towards it.
        bad = ~(np.isfinite(g).all(axis=2) & np.isfinite(H).all(axis=(2, 3)))
        if bad.any():
            g = np.where(bad[..., None], -theta * prec[:, None, :], g)
            H = np.where(bad[..., None, None], -prec[:, None, :, None] * np.eye(d), H)
        return g, H

    def precision(H, floor):
        """Eigen-decomposition of -H with eigenvalues clipped below.

        Each eigenvector's sign is fixed (its largest component positive),
        so the QMC points around the mode do not depend on the sign
        convention of the LAPACK build (or of the JAX backend)."""
        lam, V = np.linalg.eigh(-H)
        return np.maximum(lam, floor[..., None]), _canonical_signs(V)

    floor = 1e-3 * np.min(prec, axis=1)[:, None] * np.ones((1, G))

    def newton(theta):
        """Damped Newton's method for a mode of every (draw, group), from
        ``theta``: a cell whose step does not increase the integrand stays
        put and retries with a quarter of the step."""
        f = value(theta)
        t = np.ones((s, G))
        active = np.ones((s, G), bool)
        for _ in range(max_iter):
            g, H = derivs(theta)
            lam, V = precision(H, floor)
            dirn = np.einsum("sgij,sgj->sgi", V, np.einsum("sgji,sgj->sgi", V, g) / lam)
            # Trust region: no step longer than 4 prior SDs in any direction.
            dirn = np.clip(dirn, -4 * sd[:, None, :], 4 * sd[:, None, :])
            decrement = np.einsum("sgi,sgi->sg", g, dirn)
            active &= decrement > 1e-10
            if not active.any():
                break
            prop = theta + np.where(active, t, 0.0)[..., None] * dirn
            f_new = value(prop)
            ok = active & (f_new >= f - 1e-9 * (1 + np.abs(f)))
            theta = np.where(ok[..., None], prop, theta)
            f = np.where(ok, f_new, f)
            t = np.where(ok, np.minimum(1.0, 2 * t), np.where(active, 0.25 * t, t))
            active &= t > 1e-12
        g, H = derivs(theta)
        lam, V = precision(H, floor)
        return theta, f, lam, V

    # The integrand can have two modes along the first effect (the
    # intercept): a group heading against its predicted direction is
    # explained either by kappa -> 0 or, with a direction offset, by a high
    # kappa about the flipped direction. A coarse scan along that axis, over
    # +-7 prior SDs, finds the two highest peaks; Newton's method refines
    # each, and each mode integrates its share of the integrand under a
    # smooth split at the valley between them.
    zs = np.linspace(-7.0, 7.0, 57)
    scan = np.stack([value(np.concatenate([np.broadcast_to((sd[:, 0] * z)[:, None, None], (s, G, 1)),
                                           np.zeros((s, G, d - 1))], axis=2)) for z in zs])
    peak = np.zeros_like(scan, bool)                       # (Z, s, G) local maxima
    peak[1:-1] = (scan[1:-1] >= scan[:-2]) & (scan[1:-1] >= scan[2:])
    peak[0] = scan[0] >= scan[1]
    peak[-1] = scan[-1] >= scan[-2]
    ranked = np.where(peak, scan, -np.inf)
    first = np.argmax(ranked, axis=0)                      # (s, G)
    ranked2 = ranked.copy()
    np.put_along_axis(ranked2, first[None], -np.inf, axis=0)
    second = np.argmax(ranked2, axis=0)
    has_second = np.isfinite(np.take_along_axis(ranked2, second[None], axis=0)[0])
    second = np.where(has_second, second, first)

    def start(idx):
        th = np.zeros((s, G, d))
        th[..., 0] = sd[:, 0][:, None] * zs[idx]
        return th

    modes = [newton(start(first)), newton(start(second))]
    a1, a2 = modes[0][0][..., 0], modes[1][0][..., 0]
    lo_i, hi_i = np.minimum(first, second), np.maximum(first, second)
    idx = np.arange(zs.size)[:, None, None]
    between = (idx > lo_i) & (idx < hi_i)
    valley_i = np.argmin(np.where(between, scan, np.inf), axis=0)
    valley = sd[:, 0][:, None] * zs[valley_i]
    # Two distinct modes need a scan point between them, and Newton's method
    # must have kept them on either side of it.
    two = (has_second & between.any(axis=0)
           & ((a1 - valley) * (a2 - valley) < 0))
    # The weight must be ~1 at each mode (each mode's nodes do not reach the
    # other's peak), so the split is sharp next to the distances to the
    # valley; the finer step below resolves it where the valley holds mass.
    width = np.maximum(np.minimum(np.abs(a1 - valley), np.abs(a2 - valley)) / 20.0, 1e-12)
    if rule == "qmc":
        return _defensive_qmc(value, modes, sd, n_qmc, d)
    contributions = []
    for m, (theta, f, lam, V) in enumerate(modes):
        L = V / np.sqrt(lam)[..., None, :]                 # theta = mode + L u
        log_det_L = -0.5 * np.sum(np.log(lam), axis=2)    # (s, G)
        if rule == "sinh":
            # Reach out to `reach` prior SDs (plus the mode) in every
            # direction, in units of the narrowest scale, so long tails are
            # covered.
            r = float(np.max((reach * sd.max(axis=1)[:, None] + np.abs(theta).max(axis=2))
                             * np.sqrt(lam.max(axis=2))))
            # The split weight varies on the scale of the distance between
            # the modes, so chunks with two modes use a finer step.
            h = step * (0.4 if two.any() else 1.0)
            u1, lw1 = _sinh_rule(h, min(max(r, 4.0), 1e5))
        elif rule == "gauss_hermite":
            z, lw = _gauss_hermite(n_nodes + (4 if two.any() else 0))
            u1, lw1 = z[:, None], lw + 0.5 * z ** 2 + 0.5 * _LOG_2PI
        else:
            raise ValueError(f"unknown rule {rule!r}")
        nodes = ((u1[list(q), 0], float(np.sum(lw1[list(q)])))
                 for q in product(range(u1.shape[0]), repeat=d))
        # A smooth partition of unity splits the integrand between the two
        # modes: weight sigmoid(+-(valley - theta_0) / width), so each part
        # stays smooth and the rule still converges.
        sign = np.where(theta[..., 0] < valley, 1.0, -1.0)
        terms = []
        for u, lw_q in nodes:
            node = theta + np.einsum("sgij,j->sgi", L, u)
            v = value(node) + lw_q
            part = -np.logaddexp(0.0, -sign * (valley - node[..., 0]) / width)
            terms.append(np.where(two, v + part, v if m == 0 else -np.inf))
        contributions.append(log_det_L + logsumexp(np.stack(terms), axis=0))
    with np.errstate(invalid="ignore"):
        return np.logaddexp(contributions[0], contributions[1])


def _jax_adaptive(kappa_link, float32):
    """The JAX adaptive rule with the NumPy signature, or the NumPy rule (with
    a warning) when JAX is missing or the link is a callable."""
    import warnings

    if not isinstance(kappa_link, str):
        warnings.warn("backend='jax' needs kappa_link by name; using NumPy", stacklevel=3)
        return _adaptive_group_ll
    try:
        from unwrap import _group_loo_jax
    except ImportError:
        warnings.warn("backend='jax' needs JAX (pip install 'unwrap-circular[jax]'); using NumPy",
                      stacklevel=3)
        return _adaptive_group_ll

    def run(c_u, s_u, w_u, e_u, X, starts, sd, kb, link3, **kw):
        return _group_loo_jax.adaptive_group_ll(c_u, s_u, w_u, e_u, X, starts, sd, kb, kappa_link,
                                           dtype="float32" if float32 else "float64", **kw)

    return run


def group_marginal_log_likelihood(y, group, mu, eta, *, direction_kappa=None,
                                  direction_sigma=None, concentration_sigma=None,
                                  concentration_slopes=None,
                                  kappa_link="softplus", n_nodes=40, chunk=256,
                                  method="adaptive", step=0.25, reach=None,
                                  rule=None, n_qmc=None, backend=None, float32=False,
                                  weight_eta=None, uniform=None, effects=None,
                                  effect_cholesky=None, n_t=61, n_b=9, qmc_tol=1e-2,
                                  pair_batch=128, return_info=False):
    """Each group's joint log-likelihood with its own effects integrated out.

    For every posterior draw ``s`` and group ``g`` this returns
    ``log p(y_g | theta_s) = log int prod_j VonMises(y_j | mu_sj + b,
    link(eta_sj + a)) p(b) p(a) db da``: the group's direction offset ``b``
    and concentration offset ``a`` are replaced by their population
    distributions instead of the values fitted to that group. It is the
    predictive density of the group's data as a *new* group, which is what
    leave-one-group-out cross-validation scores.

    Parameters
    ----------
    y : (n,) observed angles in radians.
    group : (n,) group label of each observation.
    mu, eta : (S, n) mean direction and concentration linear predictor
        (before the inverse link) of each observation for each draw,
        **without** the group's own offsets (population-level terms, plus
        any group-level terms of other grouping factors that stay in). A
        ``(S, 1)`` or ``(n,)`` array broadcasts.
    direction_kappa : (S,) or None
        Concentration of a von Mises direction offset,
        ``b ~ VonMises(0, direction_kappa)`` (Bambi's ``1|g_kappa`` with a
        ``CircularUniformPrior``-style von Mises group effect). Integrated
        in closed form: with ``C = sum k_j cos(y_j - mu_j)`` and
        ``S = sum k_j sin(y_j - mu_j)``, the integral over ``b`` is
        ``I0(|(C + direction_kappa, S)|) / I0(direction_kappa)``.
    direction_sigma : (S,) or None
        Standard deviation of a Normal direction offset,
        ``b ~ Normal(0, direction_sigma)`` (Bambi's ``1|g_sigma`` on the
        mean direction). Integrated over the circle on equally spaced
        angles, as many as the group's headings need (in NumPy). Give at
        most one of ``direction_kappa`` and ``direction_sigma``.
    concentration_sigma : (S,) or None
        Standard deviation of a Normal offset on the concentration linear
        predictor, ``a ~ Normal(0, concentration_sigma)`` (Bambi's
        ``kappa_1|g_sigma``). Integrated numerically (see ``method``).
    concentration_slopes : list of ``(sigma, x)`` or None
        Independent Normal group slopes on the concentration linear
        predictor: each adds ``c * x_j`` with ``c ~ Normal(0, sigma)``
        (Bambi's ``kappa_x|g_sigma``), ``sigma`` (S,) and ``x`` (n,) the
        covariate. Integrated jointly with ``concentration_sigma``.
    kappa_link : ``"softplus"``, ``"exp"``, ``"identity"`` or a callable
        Inverse link from ``eta`` to ``kappa``.
    method : ``"adaptive"`` (default) or ``"gauss_hermite"``
        How the concentration effects are integrated. ``"adaptive"`` finds
        the mode of each draw's and group's integrand by Newton's method and
        places the nodes around it on the scale of the curvature there
        (adaptive quadrature; Liu and Pierce 1994, Biometrika 81:624). With
        one concentration effect it uses a trapezoid rule on
        ``a = mode + scale * sinh(t)`` with spacing ``step`` in ``t``,
        reaching ``reach`` prior SDs, which also covers the long tail of the
        integrand towards ``kappa -> 0``; with slopes it uses adaptive
        Gauss-Hermite with ``n_nodes`` per dimension. ``"gauss_hermite"``
        is the earlier rule: ``n_nodes`` Gauss-Hermite nodes per dimension
        spread over the prior. It needs many nodes for groups with many
        observations, whose likelihood is much narrower than the prior
        (on the locust fit, 60 nodes left errors up to 1.9 per draw).
    n_nodes : int
        Gauss-Hermite nodes per dimension (``method="gauss_hermite"``, or
        ``"adaptive"`` with slopes, where 5 to 7 suffice).
    rule : None, ``"sinh"``, ``"gauss_hermite"`` or ``"qmc"``
        The adaptive rule. None picks ``"sinh"`` for one concentration effect
        and ``"gauss_hermite"`` for more. ``"qmc"`` replaces the tensor
        grid (``n_nodes**d`` nodes) by ``n_qmc`` randomized quasi-Monte Carlo
        points from an equal mixture of the population distribution and a
        Student-t around the mode (defensive importance sampling), for four
        or more effects.
    n_qmc : int
        Points of the ``"qmc"`` rule (rounded up to a power of 2).
    step, reach : float
        Spacing and reach of the one-dimensional adaptive rule. The
        defaults are accurate to about 1e-4 per draw; ``step=0.2`` to about
        1e-5.
    chunk : int
        Draws processed at a time (memory is about
        ``chunk * n * 8`` bytes per array, times ``d * d`` for the
        adaptive method with ``d`` concentration effects).
    backend : ``"numpy"`` (default) or ``"jax"``
        ``"jax"`` runs the adaptive rule in JAX, on a GPU when JAX has one
        (install with ``pip install "unwrap-circular[jax]"``, or JAX's CUDA build for
        a GPU). It is the same algorithm and agrees with NumPy to rounding
        in float64. Other rules, and a callable ``kappa_link``, run in
        NumPy, and so does ``direction_sigma``. Without JAX it warns and falls back on NumPy. The draws run
        on the device in batches of one size, started from the device's free
        memory and the problem size. A batch that runs out of device memory
        is retried at half the size (a ``MemoryError`` if not even one draw
        fits), and the size that fits is kept for later chunks and calls in
        the session. Each batch size and node count compiles once (10 to
        45 s on a GPU), so the first call is the slow one.
    float32 : bool
        With ``backend="jax"``, compute in single precision: several times
        faster on consumer GPUs, at an ELPD error of about 1e-3 (default
        False, double precision).

    weight_eta : (S, n) or (S, n, K) array or None
        Mixture logits, without the group's own effects. With one von Mises
        component it makes the likelihood a von Mises-uniform mixture,
        ``w VonMises(y | mu, kappa) + (1 - w) / (2 pi)`` with
        ``w = sigmoid(weight_eta)``. With ``K`` components (``mu`` and
        ``eta`` of shape (S, n, K)) the weights are the softmax of the K
        logits, plus a uniform component with logit 0 if ``uniform``.
    uniform : bool or None
        Add a uniform component. Default: True with one component and
        ``weight_eta``, otherwise False.
    effects : list of :class:`GroupEffect` or None
        The group's effects, for any combination the other arguments do not
        cover: direction, concentration and mixture-weight effects of any
        component, as intercepts or slopes on a covariate, with Normal (or,
        for a direction intercept, von Mises) populations. The scalar
        arguments ``direction_kappa``, ``direction_sigma``,
        ``concentration_sigma`` and ``concentration_slopes`` are added to
        this list. See "General group effects" below.
    effect_cholesky : (S, En, En) array or None
        Cholesky factor of the covariance of the Normal effects, in the
        order they are listed, for correlated effects within a group (an
        ``lkj`` prior). None: independent, with the effects' ``sigma``.
    n_t, n_b, qmc_tol, pair_batch, return_info :
        General group effects only: outer nodes per axis and inner
        Gauss-Hermite nodes of the nested rule, the largest acceptable
        difference between the two quasi-Monte Carlo point sets, (draw,
        group) pairs per compiled batch, and whether to return a third
        value, a dict with the rule used and its diagnostics.

    General group effects
    ---------------------
    The original path above covers a single von Mises likelihood with
    a direction offset and concentration intercept and slopes. Anything else
    (``effects``, ``weight_eta``, several components) goes through
    :mod:`unwrap.group_integral`, which takes the integral numerically
    around each draw's and group's mode, found by a coarse scan and Newton's
    method (Liu and Pierce 1994, Biometrika 81:624):

    * up to 3 effects, with at most 2 direction and 2 other effects: the
      nested rule. A trapezoid rule on ``a = mode + s sinh(t)`` over the
      concentration and weight effects (``n_t`` nodes per axis, reaching
      ``reach`` population SDs, default 7), which covers the long tail where
      a mixture weight goes to 1 or the concentration to 0, and at each of
      those nodes adaptive Gauss-Hermite (``n_b`` nodes) over the direction
      effects around their conditional mode. On the bat vMU (three
      effects, up to 614 observations per group) it is within 2e-3 per draw
      of a brute-force grid.
    * more effects: defensive importance sampling with randomized
      quasi-Monte Carlo points (``n_qmc``, default 4096) from a Student-t on
      the mode mixed with the population distribution, run on two
      independent point sets. It warns, and ``info["qmc_max_diff"]``
      reports the largest per-draw difference between the two sets; raise
      ``n_qmc`` if it exceeds ``qmc_tol``.

    The JAX backend (``backend="jax"``, the default for these when JAX is
    installed) compiles each batch and runs on a GPU; ``float32=True``
    integrates in single precision after refining the mode in double
    precision, and redoes any pair that comes out non-finite in double precision.
    The NumPy backend runs the same code, with finite-difference
    derivatives, and is much slower.

    Crossed grouping factors are integrated one factor at a time: pass the
    fitted effects of the other factors inside ``mu``, ``eta`` and
    ``weight_eta``.

    Returns
    -------
    ll : (S, G) array
    labels : (G,) sorted unique group labels, the column order of ``ll``.
    info : dict, with ``return_info=True``.
    """
    general = (effects is not None or weight_eta is not None
               or np.ndim(mu) == 3 or np.ndim(eta) == 3)
    if general:
        return _general_group_ll(
            y, group, mu, eta, weight_eta=weight_eta, uniform=uniform, effects=effects,
            effect_cholesky=effect_cholesky, direction_kappa=direction_kappa,
            direction_sigma=direction_sigma, concentration_sigma=concentration_sigma,
            concentration_slopes=concentration_slopes, kappa_link=kappa_link, backend=backend,
            float32=float32, rule=rule, n_t=n_t, reach=7.0 if reach is None else reach, n_b=n_b,
            n_qmc=4096 if n_qmc is None else n_qmc, qmc_tol=qmc_tol, pair_batch=pair_batch,
            return_info=return_info)
    reach = 10.0 if reach is None else reach
    n_qmc = 1024 if n_qmc is None else n_qmc
    backend = "numpy" if backend is None else backend
    from scipy.special import logsumexp

    if direction_kappa is not None and direction_sigma is not None:
        raise ValueError("give at most one of direction_kappa and direction_sigma")
    if callable(kappa_link):
        link = kappa_link
    elif kappa_link == "softplus":
        link = lambda x: np.logaddexp(0.0, x)  # noqa: E731
    elif kappa_link == "exp":
        link = np.exp
    elif kappa_link == "identity":
        link = lambda x: x  # noqa: E731
    else:
        raise ValueError(f"unknown kappa_link {kappa_link!r}")

    y = np.asarray(y, float).reshape(-1)
    n = y.size
    labels, codes = np.unique(np.asarray(group).reshape(-1), return_inverse=True)
    if codes.size != n:
        raise ValueError("group must have one label per observation")
    order = np.argsort(codes, kind="stable")
    starts = np.r_[0, np.flatnonzero(np.diff(codes[order])) + 1]
    y = y[order]

    def as_2d(a, name):
        a = np.asarray(a, float)
        if a.ndim == 1:
            a = a[None, :]
        if a.ndim != 2 or a.shape[1] not in (1, n):
            raise ValueError(f"{name} must have shape (S, n), (S, 1) or (n,)")
        return a if a.shape[1] == 1 else a[:, order]

    mu = as_2d(mu, "mu")
    eta = as_2d(eta, "eta")
    S = max(mu.shape[0], eta.shape[0])
    for a, name in ((mu, "mu"), (eta, "eta")):
        if a.shape[0] not in (1, S):
            raise ValueError(f"{name} has {a.shape[0]} draws, expected {S}")
    kb = _per_draw(direction_kappa, S, "direction_kappa")
    sd_b = _per_draw(direction_sigma, S, "direction_sigma")
    sd_a = _per_draw(concentration_sigma, S, "concentration_sigma")
    z, logw = _gauss_hermite(n_nodes)
    slopes = []
    for sd_c, x_c in (concentration_slopes or ()):
        x_c = np.asarray(x_c, float).reshape(-1)
        if x_c.size != n:
            raise ValueError("each slope covariate needs one value per observation")
        slopes.append((_per_draw(sd_c, S, "concentration slope sigma"), x_c[order]))
    # Quadrature grid over the concentration effects: (Q, d) nodes, (Q,) log
    # weights; d counts the intercept (if any) and the slopes.
    dims_q = ([None] if sd_a is not None else []) + slopes
    adaptive = method == "adaptive" and bool(dims_q)
    # The fixed grid is only needed without the adaptive rule (it has
    # n_nodes**d nodes, which with several slopes would not fit in memory).
    if dims_q and not adaptive:
        grids = np.meshgrid(*([z] * len(dims_q)), indexing="ij")
        za = np.stack([g.reshape(-1) for g in grids], axis=1)
        lw = np.meshgrid(*([logw] * len(dims_q)), indexing="ij")
        logwa = np.sum([g.reshape(-1) for g in lw], axis=0)
    else:
        za, logwa = np.zeros((1, 0)), np.zeros(1)

    # When every predictor is constant within each group (group-level
    # covariates only; equal to 1e-12, to allow for rounding in how they were
    # computed), the sums over a group's observations reduce exactly to its
    # count and its sums of cos y and sin y.
    rep = np.repeat(starts, np.diff(np.r_[starts, n]))
    constant = not slopes and all(
        a.shape[1] == 1 or np.allclose(a, a[:, rep], rtol=1e-12, atol=1e-12)
        for a in (mu, eta))
    if method not in ("adaptive", "gauss_hermite"):
        raise ValueError(f"unknown method {method!r}")
    if backend not in ("numpy", "jax"):
        raise ValueError(f"unknown backend {backend!r}")
    adaptive_ll = _adaptive_group_ll
    if adaptive:
        link3 = _link_derivs(kappa_link)
        if backend == "jax" and sd_b is None:
            adaptive_ll = _jax_adaptive(kappa_link, float32)
    if constant:
        n_g = np.diff(np.r_[starts, n]).astype(float)
        cy = np.add.reduceat(np.cos(y), starts)
        sy = np.add.reduceat(np.sin(y), starts)
        mu = mu if mu.shape[1] == 1 else mu[:, starts]
        eta = eta if eta.shape[1] == 1 else eta[:, starts]

    out = np.empty((S, labels.size))
    for c0 in range(0, S, int(chunk)):
        sl = slice(c0, min(S, c0 + int(chunk)))
        s = sl.stop - sl.start
        width = labels.size if constant else n
        m = np.broadcast_to(mu[sl] if mu.shape[0] > 1 else mu, (s, width))
        e = np.broadcast_to(eta[sl] if eta.shape[0] > 1 else eta, (s, width))
        if constant:
            cm, sm = np.cos(m), np.sin(m)
            cos_r, sin_r = cy * cm + sy * sm, sy * cm - cy * sm
        else:
            r = y[None, :] - m
            cos_r, sin_r = np.cos(r), np.sin(r)
        if adaptive:
            sd = np.stack([sd_a[sl] if dim is None else dim[0][sl] for dim in dims_q], axis=1)
            if constant:
                X, w_u, st = np.ones((labels.size, 1)), n_g, np.arange(labels.size)
            else:
                X = np.stack([np.ones(n) if dim is None else dim[1] for dim in dims_q], axis=1)
                w_u, st = np.ones(n), starts
            out[sl] = adaptive_ll(
                cos_r, sin_r, w_u, np.array(e, float), X, st, sd,
                None if kb is None else kb[sl], link3,
                rule=rule or ("sinh" if len(dims_q) == 1 else "gauss_hermite"),
                n_nodes=n_nodes, step=step, reach=reach, n_qmc=n_qmc,
                **({} if sd_b is None else {"sd_b": sd_b[sl]}))
            continue
        per_a = np.empty((len(za), s, labels.size))
        for q, zq in enumerate(za):
            ee = e
            for d_i, dim in enumerate(dims_q):
                if dim is None:
                    ee = ee + (sd_a[sl] * zq[d_i])[:, None]
                else:
                    ee = ee + (dim[0][sl] * zq[d_i])[:, None] * dim[1][None, :]
            k = link(ee)
            if constant:
                C, Sn = k * cos_r, k * sin_r
                norm = -n_g * (_LOG_2PI + log_i0(k))
            else:
                C = np.add.reduceat(k * cos_r, starts, axis=1)
                Sn = np.add.reduceat(k * sin_r, starts, axis=1)
                norm = -np.add.reduceat(_LOG_2PI + log_i0(k), starts, axis=1)
            if kb is not None:
                k0 = kb[sl, None]
                ll = norm + log_i0(np.hypot(C + k0, Sn)) - log_i0(k0)
            elif sd_b is not None:
                ll = norm + normal_direction_integral(C, Sn, sd_b[sl, None])
            else:
                ll = norm + C
            per_a[q] = ll
        out[sl] = logsumexp(per_a + logwa[:, None, None], axis=0)
    if return_info:
        return out, labels, {"rule": "adaptive" if adaptive else method}
    return out, labels


def _as_draws_obs_comp(a, S, n, name):
    """(S, n, K) float array from (S, n, K), (S, n), (S, 1) or (n,)."""
    a = np.asarray(a, float)
    if a.ndim == 1:
        a = a[None, :]
    if a.ndim == 2:
        a = a[:, :, None]
    if a.ndim != 3 or a.shape[1] not in (1, n) or a.shape[0] not in (1, S):
        raise ValueError(f"{name} must have shape (S, n, K), (S, n), (S, 1) or (n,)")
    return np.broadcast_to(a, (S, n, a.shape[2])).copy()


def _general_group_ll(y, group, mu, eta, *, weight_eta, uniform, effects, effect_cholesky,
                      direction_kappa, direction_sigma, concentration_sigma,
                      concentration_slopes, kappa_link, backend, float32, rule, n_t, reach,
                      n_b, n_qmc, qmc_tol, pair_batch, return_info):
    """:func:`group_marginal_log_likelihood` for general group effects."""
    import warnings
    from unwrap.group_integral import marginal_log_likelihood

    if not isinstance(kappa_link, str):
        raise ValueError("general group effects need kappa_link by name")
    if direction_kappa is not None and direction_sigma is not None:
        raise ValueError("give at most one of direction_kappa and direction_sigma")
    y = np.asarray(y, float).reshape(-1)
    n = y.size
    if np.asarray(group).reshape(-1).size != n:
        raise ValueError("group must have one label per observation")
    S = max(np.atleast_2d(np.asarray(a)).shape[0] if np.ndim(a) > 1 else 1
            for a in (mu, eta) + (() if weight_eta is None else (weight_eta,)))
    mu = _as_draws_obs_comp(mu, S, n, "mu")
    eta = _as_draws_obs_comp(eta, S, n, "eta")
    K = max(mu.shape[2], eta.shape[2])
    mu = np.broadcast_to(mu, (S, n, K)).copy()
    eta = np.broadcast_to(eta, (S, n, K)).copy()
    logit = None
    if weight_eta is not None:
        logit = np.broadcast_to(_as_draws_obs_comp(weight_eta, S, n, "weight_eta"), (S, n, K)).copy()
    if uniform is None:
        uniform = K == 1 and logit is not None

    eff = []
    if direction_kappa is not None:
        eff.append(GroupEffect("mu", kappa=direction_kappa))
    if direction_sigma is not None:
        eff.append(GroupEffect("mu", sigma=direction_sigma))
    if concentration_sigma is not None:
        eff.append(GroupEffect("kappa", sigma=concentration_sigma))
    for sd_c, x_c in (concentration_slopes or ()):
        eff.append(GroupEffect("kappa", x=x_c, sigma=sd_c))
    eff += list(effects or ())
    scales = {}
    for i, e in enumerate(eff):
        if e.x is not None and np.asarray(e.x).reshape(-1).size != n:
            raise ValueError(f"{e.label}: x needs one value per observation")
        scales[i] = _per_draw(e.kappa if e.circular else e.sigma, S, e.label)
    if backend is None:
        try:
            import jax  # noqa: F401
            backend = "jax"
        except ImportError:
            warnings.warn("general group effects run much faster with JAX "
                          "(pip install 'unwrap-circular[jax]'); using NumPy", stacklevel=3)
            backend = "numpy"
    ll, labels, info = marginal_log_likelihood(
        y, group, mu, eta, logit, eff, scales, effect_cholesky, uniform=uniform,
        kappa_link=kappa_link, backend=backend, float32=float32, rule=rule, n_t=n_t,
        reach=reach, n_b=n_b, n_qmc=n_qmc, qmc_tol=qmc_tol, pair_batch=pair_batch)
    return (ll, labels, info) if return_info else (ll, labels)


class GroupLOO:
    """Result of :func:`loo_group_marginal`.

    Attributes: ``elpd`` and ``se`` (sum over groups and its SE),
    ``elpd_i`` and ``pareto_k`` (per group), ``groups`` (labels),
    ``threshold``, ``needs_refit`` (labels with ``pareto_k > threshold``,
    whose PSIS score is unreliable), ``log_lik`` (``(chain, draw, group)``
    DataArray), ``loo`` (the ArviZ PSIS result) and ``info`` (the
    integration rule and its diagnostics).
    """

    def __init__(self, elpd_i, pareto_k, groups, log_lik, loo, threshold):
        self.elpd_i = np.asarray(elpd_i, float)
        self.pareto_k = np.asarray(pareto_k, float)
        self.groups = np.asarray(groups)
        self.log_lik = log_lik
        self.loo = loo
        self.threshold = float(threshold)
        self.info = {}

    @property
    def elpd(self):
        return float(self.elpd_i.sum())

    @property
    def se(self):
        return se_of_sum(self.elpd_i)

    @property
    def needs_refit(self):
        return self.groups[self.pareto_k > self.threshold]

    def __repr__(self):
        return (f"GroupLOO(elpd={self.elpd:.2f}, se={self.se:.2f}, groups={self.groups.size}, "
                f"pareto_k>{self.threshold:g}: {self.needs_refit.size})")


def _posterior_value(idata, value, *, sample_dims):
    if isinstance(value, str):
        value = idata.posterior[value]
    if hasattr(value, "dims") and "chain" in getattr(value, "dims", ()):
        rest = [d for d in value.dims if d not in ("chain", "draw")]
        value = value.transpose("chain", "draw", *rest)
    a = np.asarray(value, float)
    nc, nd = sample_dims
    if a.ndim >= 2 and a.shape[:2] == (nc, nd):
        a = a.reshape(nc * nd, *a.shape[2:])
    return a


def _per_observation(idata, value, dims):
    """Draws of a parameter of the observations. A parameter without predictors
    has one value per draw, ``(chain, draw)``, which holds for every
    observation: ``(S, 1)``, not one value per observation."""
    constant = (value in idata.posterior and idata.posterior[value].ndim == 2
                if isinstance(value, str) else np.shape(value) == dims)
    value = _posterior_value(idata, value, sample_dims=dims)
    return value.reshape(-1, 1) if constant else value


def loo_group_marginal(idata, group, *, mu, eta=None, kappa=None, y=None, var_name=None,
                       direction_kappa=None, direction_sigma=None,
                       concentration_sigma=None, concentration_slopes=None,
                       kappa_link="softplus", n_nodes=40,
                       threshold=0.7, chunk=256, method="adaptive", step=0.25, reach=None,
                       rule=None, n_qmc=None, backend=None, float32=False,
                       weight_eta=None, uniform=None, effects=None, effect_cholesky=None,
                       n_t=61, n_b=9, qmc_tol=1e-2, pair_batch=128):
    """PSIS leave-one-group-out with each group's own effects integrated out.

    Scores every group (such as an individual or a recording) as if it had
    been left out of the fit and predicted as a new group: its direction
    and concentration offsets are integrated over their population
    distributions (:func:`group_marginal_log_likelihood`), and Pareto
    smoothed importance sampling reweights the full-data posterior towards
    the fit without that group. One full fit replaces one refit per group.
    Groups with ``pareto_k > threshold`` are listed in
    ``result.needs_refit``: their PSIS scores are unreliable, so treat them
    with caution, and refit without such a group if its score matters.

    Parameters
    ----------
    idata : arviz.InferenceData
        The full-data fit. Supplies the chain and draw layout, ``y`` (from
        ``observed_data[var_name]``) when ``y`` is not given, and posterior
        variables named by string arguments.
    group : (n,) group label of each observation.
    mu : (chain, draw, n) mean direction without the group's offsets. This and
        the parameters below may also be ``(chain, draw)``, the same for every
        observation, as Bambi gives a parameter without predictors.
    eta, kappa : (chain, draw, n) concentration without the group's
        offsets, as the linear predictor ``eta`` or as ``kappa`` (converted
        with the inverse of ``kappa_link``). Give one.
    direction_kappa, direction_sigma, concentration_sigma :
        Posterior variable names or ``(chain, draw)`` arrays of the
        population scale of each offset; see
        :func:`group_marginal_log_likelihood`.
    concentration_slopes : list of ``(sigma, x)``
        Group slopes on the concentration: ``sigma`` a posterior variable
        name or ``(chain, draw)`` array, ``x`` the (n,) covariate; see
        :func:`group_marginal_log_likelihood`.
    method, n_nodes, step, reach, rule, n_qmc, chunk :
        Quadrature over the concentration effects; see
        :func:`group_marginal_log_likelihood`.
    backend, float32 :
        ``backend="jax"`` runs the adaptive rule in JAX (GPU if available);
        see :func:`group_marginal_log_likelihood`.
    weight_eta, uniform, effects, effect_cholesky, n_t, n_b, qmc_tol, pair_batch :
        General group effects (mixtures, slopes and correlated effects);
        see :func:`group_marginal_log_likelihood`. ``weight_eta`` and
        ``effect_cholesky`` may be posterior variable names, and so may the
        ``sigma`` and ``kappa`` of each :class:`GroupEffect`. The rule used
        and its diagnostics are in ``result.info``.

    Arrays may be NumPy arrays, ``(chain, draw, ...)`` DataArrays or
    already flattened ``(chain * draw, ...)``. For a Bambi model,
    ``model.predict(idata, kind="response_params",
    include_group_specific=False, inplace=False)`` gives ``mu`` and
    ``kappa`` without group-level terms.

    Returns
    -------
    GroupLOO
    """
    post = idata.posterior
    nc, nd = int(post.sizes["chain"]), int(post.sizes["draw"])
    dims = (nc, nd)
    if (eta is None) == (kappa is None):
        raise ValueError("give exactly one of eta and kappa")
    if y is None:
        obs = idata.observed_data
        name = var_name or list(obs.data_vars)[0]
        y = obs[name].values
    mu_a = _per_observation(idata, mu, dims)
    if kappa is not None:
        k = _per_observation(idata, kappa, dims)
        if kappa_link == "softplus":
            from unwrap.link.numpy import inverse_softplus
            eta_a = inverse_softplus(k)
        elif kappa_link == "exp":
            eta_a = np.log(k)
        elif kappa_link == "identity":
            eta_a = k
        else:
            raise ValueError("pass eta, not kappa, with a custom kappa_link")
    else:
        eta_a = _per_observation(idata, eta, dims)
    scales = {}
    for key, v in (("direction_kappa", direction_kappa), ("direction_sigma", direction_sigma),
                   ("concentration_sigma", concentration_sigma)):
        scales[key] = None if v is None else _posterior_value(idata, v, sample_dims=dims)

    slopes = None
    if concentration_slopes:
        slopes = [(_posterior_value(idata, sd, sample_dims=dims), x)
                  for sd, x in concentration_slopes]
    if effects is not None:
        from dataclasses import replace

        def resolved(v):
            return None if v is None else _posterior_value(idata, v, sample_dims=dims)

        effects = [replace(e, sigma=resolved(e.sigma), kappa=resolved(e.kappa)) for e in effects]
    if weight_eta is not None:
        weight_eta = _per_observation(idata, weight_eta, dims)
    if effect_cholesky is not None:
        effect_cholesky = _posterior_value(idata, effect_cholesky, sample_dims=dims)
    ll, labels, info = group_marginal_log_likelihood(
        y, group, mu_a, eta_a, kappa_link=kappa_link, n_nodes=n_nodes, chunk=chunk,
        concentration_slopes=slopes, method=method, step=step, reach=reach,
        rule=rule, n_qmc=n_qmc, backend=backend, float32=float32, weight_eta=weight_eta,
        uniform=uniform, effects=effects, effect_cholesky=effect_cholesky, n_t=n_t, n_b=n_b,
        qmc_tol=qmc_tol, pair_batch=pair_batch, return_info=True, **scales)
    import xarray as xr

    ll_da = xr.DataArray(ll.reshape(nc, nd, labels.size), dims=("chain", "draw", "group"),
                         coords={"group": labels})
    tmp = az.from_dict({"posterior": {"_": np.zeros((nc, nd))},
                        "log_likelihood": {"group": ll_da.values}},
                       dims={"group": ["group"]}, coords={"group": labels})
    elpd_i, k, loo = loo_pointwise(tmp, var_name="group")
    out = GroupLOO(elpd_i, k, labels, ll_da, loo, threshold)
    out.info = info
    return out
