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
  are unreliable. :func:`psis_group_loo` does the PSIS part for a
  log-likelihood of the groups that you computed yourself.
"""
from dataclasses import replace

import arviz as az
import numpy as np
import pandas as pd
import xarray as xr

from unwrap.cells import label_cells
from unwrap.group_integral.effects import GroupEffect  # noqa: F401  (public here)
from unwrap.group_integral.general import general_log_likelihood
from unwrap.group_integral.single_vonmises import single_vonmises_log_likelihood
from unwrap.link.numpy import inverse_softplus

__all__ = [
    "loo_pointwise",
    "se_of_sum",
    "elpd_diff_from_pointwise",
    "pareto_k_report",
    "elpd_by_group",
    "compare_elpd",
    "group_marginal_log_likelihood",
    "loo_group_marginal",
    "psis_group_loo",
    "relative_efficiency",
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
        if not np.isfinite(elpd[name]).all():
            raise ValueError(f"{name!r} has {int((~np.isfinite(elpd[name])).sum())} infinite scores")
        if not elpd[name].index.is_unique:
            repeated = elpd[name].index[elpd[name].index.duplicated()].unique()
            raise ValueError(f"{name!r} lists {len(repeated)} labels more than once, such as "
                             f"{repeated[0]!r}")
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

    Most models need only the data, the scales of the group's effects and
    the link. The remaining arguments tune the numerical integral, and their
    defaults suit most fits.

    Crossed grouping factors are integrated one factor at a time: pass the
    fitted effects of the other factors inside ``mu``, ``eta`` and
    ``weight_eta``.

    Parameters
    ----------
    y : (n,) observed angles in radians.
    group : (n,) group label of each observation.
    mu, eta : (S, n) mean direction and concentration linear predictor
        (before the inverse link) of each observation for each draw,
        **without** the group's own offsets (population-level terms, plus
        any group-level terms of other grouping factors that stay in). A
        ``(S, 1)`` or ``(n,)`` array broadcasts. ``(S, n, K)`` for a mixture
        of ``K`` von Mises components.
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
        ``kappa_1|g_sigma``).
    concentration_slopes : list of ``(sigma, x)`` or None
        Independent Normal group slopes on the concentration linear
        predictor: each adds ``c * x_j`` with ``c ~ Normal(0, sigma)``
        (Bambi's ``kappa_x|g_sigma``), ``sigma`` (S,) and ``x`` (n,) the
        covariate. Integrated jointly with ``concentration_sigma``.
    kappa_link : ``"softplus"``, ``"exp"``, ``"identity"`` or a callable
        Inverse link from ``eta`` to ``kappa``. General group effects need a
        name.
    effects : list of :class:`GroupEffect` or None
        General group effects, for any combination the four arguments above
        do not cover: direction, concentration and mixture-weight effects of
        any component, as intercepts or slopes on a covariate, with Normal
        (or, for a direction intercept, von Mises) populations. The four
        arguments above are added to this list.
    effect_cholesky : (S, En, En) array or None
        Cholesky factor of the covariance of the Normal effects, in the
        order they are listed, for correlated effects within a group (an
        ``lkj`` prior). None: independent, with the effects' ``sigma``.
    weight_eta : (S, n) or (S, n, K) array or None
        Mixture logits, without the group's own effects. With one von Mises
        component it makes the likelihood a von Mises-uniform mixture,
        ``w VonMises(y | mu, kappa) + (1 - w) / (2 pi)`` with
        ``w = sigmoid(weight_eta)``. With ``K`` components the weights are
        the softmax of the K logits, plus a uniform component with logit 0
        if ``uniform``.
    uniform : bool or None
        Add a uniform component. Default: True with one component and
        ``weight_eta``, otherwise False.
    backend : ``"numpy"``, ``"jax"`` or None
        ``"jax"`` runs on a GPU when JAX has one (install with
        ``pip install "unwrap-circular[jax]"``, or JAX's CUDA build for a
        GPU). It agrees with NumPy to rounding in float64. With one von Mises
        component, ``direction_sigma`` always runs in NumPy. None is NumPy for one von
        Mises component, and JAX when installed for general group effects,
        where NumPy is much slower. Without JAX, ``"jax"`` with one von Mises
        component warns and falls back on NumPy. The first call compiles
        (10 to 45 s on a GPU), so it is the slow one.
    float32 : bool
        With JAX, compute in single precision: several times faster on
        consumer GPUs, at an ELPD error of about 1e-3 (default False,
        double precision). General group effects still refine the mode in
        double precision, and redo any pair that comes out non-finite.
    method, rule, n_nodes, step, reach, n_qmc, chunk :
        The integral for one von Mises component; see Notes.
    rule, n_t, reach, n_b, n_qmc, qmc_tol, pair_batch :
        The integral for general group effects; see Notes.
    return_info : bool
        Also return a dict with the rule used and its diagnostics.

    Returns
    -------
    ll : (S, G) array
    labels : (G,) sorted unique group labels, the column order of ``ll``.
    info : dict, with ``return_info=True``.

    Notes
    -----
    **One von Mises component** with a direction offset and concentration
    effects (:mod:`unwrap.group_integral.single_vonmises`).
    ``method="adaptive"`` (default) finds the mode of each draw's and group's
    integrand by Newton's method and places the nodes around it on the scale
    of the curvature there (Liu and Pierce 1994, Biometrika 81:624), by
    ``rule``:

    * ``"sinh"``, the default for one concentration effect: a trapezoid rule
      on ``a = mode + scale * sinh(t)`` with spacing ``step`` in ``t``,
      reaching ``reach`` prior SDs (default 10), which also covers the long
      tail of the integrand towards ``kappa -> 0``. The defaults are accurate
      to about 1e-4 per draw, and ``step=0.2`` to about 1e-5.
    * ``"gauss_hermite"``, the default with slopes: ``n_nodes`` nodes per
      dimension, where 5 to 7 suffice.
    * ``"qmc"``, for four or more effects: ``n_qmc`` (default 1024, rounded
      up to a power of 2) randomized quasi-Monte Carlo points from a
      Student-t around the mode mixed with the population distribution
      (defensive importance sampling).

    ``method="gauss_hermite"`` is the earlier rule, ``n_nodes`` nodes per
    dimension spread over the prior. It needs many nodes for groups with many
    observations, whose likelihood is much narrower than the prior (on the
    locust fit, 60 nodes left errors up to 1.9 per draw). ``chunk`` draws are processed
    at a time: memory is about ``chunk * n * 8`` bytes per array, times
    ``d * d`` for the adaptive method with ``d`` concentration effects. JAX
    batches the draws by the device's free memory instead, and halves a batch
    that does not fit.

    **General group effects**, whenever ``effects``, ``weight_eta`` or several
    components are given (:mod:`unwrap.group_integral.engine`). The integral
    is taken around each draw's and group's mode, by ``rule``:

    * ``"nested"``, the default up to 3 effects, with at most 2 direction and
      2 other effects: a trapezoid rule on ``a = mode + s sinh(t)`` over the
      concentration and weight effects (``n_t`` nodes per axis, reaching
      ``reach`` population SDs, default 7), which covers the long tail where
      a mixture weight goes to 1 or the concentration to 0, and at each of
      those nodes adaptive Gauss-Hermite (``n_b`` nodes) over the direction
      effects around their conditional mode. On the bat vMU (three
      effects, up to 614 observations per group) it is within 2e-3 per draw
      of a brute-force grid.
    * ``"qmc"``, the default for more effects: importance sampling as above
      with ``n_qmc`` points (default 4096), run on two independent point
      sets. ``info["qmc_max_diff"]`` is the largest per-draw difference
      between the two sets, with a warning if it exceeds ``qmc_tol``; raise
      ``n_qmc`` then.

    ``pair_batch`` (draw, group) pairs are computed per compiled batch.
    """
    if direction_kappa is not None and direction_sigma is not None:
        raise ValueError("give at most one of direction_kappa and direction_sigma")
    simple_effects = dict(
        direction_kappa=direction_kappa, direction_sigma=direction_sigma,
        concentration_sigma=concentration_sigma, concentration_slopes=concentration_slopes)
    general = (effects is not None or weight_eta is not None
               or np.ndim(mu) == 3 or np.ndim(eta) == 3)
    if general:
        ll, labels, info = general_log_likelihood(
            y, group, mu, eta, **simple_effects, weight_eta=weight_eta, uniform=uniform,
            effects=effects, effect_cholesky=effect_cholesky, kappa_link=kappa_link,
            backend=backend, float32=float32, rule=rule, n_t=n_t,
            reach=7.0 if reach is None else reach, n_b=n_b,
            n_qmc=4096 if n_qmc is None else n_qmc, qmc_tol=qmc_tol, pair_batch=pair_batch)
    else:
        ll, labels, info = single_vonmises_log_likelihood(
            y, group, mu, eta, **simple_effects, kappa_link=kappa_link, method=method, rule=rule,
            n_nodes=n_nodes, step=step, reach=10.0 if reach is None else reach,
            n_qmc=1024 if n_qmc is None else n_qmc, chunk=chunk, backend=backend or "numpy",
            float32=float32)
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

    def __init__(self, elpd_i, pareto_k, groups, log_lik, loo, threshold, info=None):
        self.elpd_i = np.asarray(elpd_i, float)
        self.pareto_k = np.asarray(pareto_k, float)
        self.groups = np.asarray(groups)
        self.log_lik = log_lik
        self.loo = loo
        self.threshold = float(threshold)
        self.info = info or {}

    @property
    def elpd(self):
        """ELPD summed over the groups."""
        return float(self.elpd_i.sum())

    @property
    def se(self):
        """Standard error of ``elpd``."""
        return se_of_sum(self.elpd_i)

    @property
    def needs_refit(self):
        """Groups whose Pareto k is above the threshold."""
        return self.groups[self.pareto_k > self.threshold]

    def __repr__(self):
        return (f"GroupLOO(elpd={self.elpd:.2f}, se={self.se:.2f}, groups={self.groups.size}, "
                f"pareto_k>{self.threshold:g}: {self.needs_refit.size})")


def relative_efficiency(log_lik):
    """Relative efficiency of the likelihood draws of each group: their
    effective sample size over the number of draws, as ``loo::relative_eff``
    in R. ``log_lik`` is ``(chain, draw, group)``. PSIS smooths a longer tail
    of the importance weights when the draws are autocorrelated."""
    log_lik = np.asarray(log_lik, float)
    if log_lik.shape[0] == 1:  # as ArviZ, which needs chains to estimate it
        return np.ones(log_lik.shape[2])
    likelihood = np.exp(log_lik - log_lik.max(axis=(0, 1), keepdims=True))
    ess = az.ess(xr.DataArray(likelihood, dims=("chain", "draw", "group")), method="mean")
    return np.asarray(ess) / (log_lik.shape[0] * log_lik.shape[1])


def psis_group_loo(log_lik, groups, *, threshold=0.7, info=None):
    """PSIS leave-one-group-out from the log-likelihood of each group.

    Parameters
    ----------
    log_lik : (chain, draw, group) array
        Log-likelihood of all of a group's observations together, with the
        group's own effects integrated out, as from
        :func:`group_marginal_log_likelihood` with the chains kept apart.
    groups : (group,) labels.
    threshold : float
        Pareto k above which a group's score counts as unreliable.
    info : dict, optional
        Kept as ``result.info``.

    Returns
    -------
    GroupLOO
        Each group is smoothed with the :func:`relative_efficiency` of its
        own likelihood, which is in ``result.info["r_eff"]``.
    """
    groups = np.asarray(groups)
    log_lik = xr.DataArray(np.asarray(log_lik, float), dims=("chain", "draw", "group"),
                           coords={"group": groups})
    r_eff = relative_efficiency(log_lik)
    smoothed = [log_lik.isel(group=[i]).azstats.psislw(r_eff=float(r), dim=["chain", "draw"])
                for i, r in enumerate(r_eff)]  # ArviZ negates the log-likelihood itself
    log_weights, pareto_k = (xr.concat(parts, dim="group") for parts in zip(*smoothed))
    by_group = az.from_dict({"posterior": {"_": np.zeros(log_lik.shape[:2])},
                             "log_likelihood": {"group": log_lik.values}},
                            dims={"group": ["group"]}, coords={"group": groups})
    loo = az.loo(by_group, pointwise=True, var_name="group", reff=float(r_eff.mean()),
                 log_weights=log_weights, pareto_k=pareto_k)
    return GroupLOO(loo.elpd_i, loo.pareto_k, groups, log_lik, loo, threshold,
                    {**(info or {}), "r_eff": r_eff})


def _posterior_value(idata, value):
    """``value`` with one row per draw, (S, ...): a posterior variable name, a
    ``(chain, draw, ...)`` array, or an array that is flat already. None stays
    None."""
    if value is None:
        return None
    if isinstance(value, str):
        value = idata.posterior[value]
    if "chain" in getattr(value, "dims", ()):
        value = value.transpose("chain", "draw", ...)
    a = np.asarray(value, float)
    sizes = idata.posterior.sizes
    if a.ndim >= 2 and a.shape[:2] == (sizes["chain"], sizes["draw"]):
        a = a.reshape(-1, *a.shape[2:])
    return a


def _per_observation(idata, value):
    """Draws of a parameter of the observations, (S, n) or (S, n, K). A
    parameter without predictors has one value per draw, ``(chain, draw)``,
    which holds for every observation: (S, 1)."""
    if value is None:
        return None
    if isinstance(value, str) and value in idata.posterior:
        constant = idata.posterior[value].ndim == 2
    else:
        sizes = idata.posterior.sizes
        constant = np.shape(value) == (sizes["chain"], sizes["draw"])
    draws = _posterior_value(idata, value)
    return draws.reshape(-1, 1) if constant else draws


def _concentration_predictor(kappa, kappa_link):
    """The linear predictor of ``kappa``: the inverse of ``kappa_link``."""
    if kappa_link == "softplus":
        return inverse_softplus(kappa)
    if kappa_link == "exp":
        return np.log(kappa)
    if kappa_link == "identity":
        return kappa
    raise ValueError("pass eta, not kappa, with a custom kappa_link")


def loo_group_marginal(idata, group, *, mu, eta=None, kappa=None, y=None, var_name=None,
                       direction_kappa=None, direction_sigma=None,
                       concentration_sigma=None, concentration_slopes=None,
                       kappa_link="softplus", weight_eta=None, effects=None,
                       effect_cholesky=None, threshold=0.7, **options):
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

    Every value with one entry per draw may be a posterior variable name, a
    ``(chain, draw, ...)`` DataArray or NumPy array, or already flattened
    ``(chain * draw, ...)``. For a Bambi model,
    ``model.predict(idata, kind="response_params",
    include_group_specific=False, inplace=False)`` gives ``mu`` and
    ``kappa`` without group-level terms.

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
        Population scale of each offset, one value per draw.
    concentration_slopes : list of ``(sigma, x)``
        Group slopes on the concentration: ``sigma`` one value per draw and
        ``x`` the (n,) covariate.
    kappa_link : ``"softplus"``, ``"exp"``, ``"identity"`` or a callable
        Inverse link from ``eta`` to ``kappa``.
    weight_eta, effects, effect_cholesky :
        General group effects (mixtures, slopes and correlated effects). The
        ``sigma`` and ``kappa`` of each :class:`GroupEffect` may be posterior
        variable names.
    threshold : float
        Pareto k above which a group's score counts as unreliable.
    **options :
        Every other argument of :func:`group_marginal_log_likelihood`, which
        describes them: ``uniform``, ``backend`` and ``float32``, and the
        settings of the integral (``method``, ``rule``, ``n_nodes``, ...).

    Returns
    -------
    GroupLOO
        With the integration rule and its diagnostics in ``result.info``.
    """
    if (eta is None) == (kappa is None):
        raise ValueError("give exactly one of eta and kappa")
    if y is None:
        obs = idata.observed_data
        y = obs[var_name or list(obs.data_vars)[0]].values

    def per_draw(value):
        return _posterior_value(idata, value)

    eta = (_per_observation(idata, eta) if kappa is None
           else _concentration_predictor(_per_observation(idata, kappa), kappa_link))
    if effects is not None:
        effects = [replace(e, sigma=per_draw(e.sigma), kappa=per_draw(e.kappa)) for e in effects]
    ll, labels, info = group_marginal_log_likelihood(
        y, group, _per_observation(idata, mu), eta, kappa_link=kappa_link,
        direction_kappa=per_draw(direction_kappa), direction_sigma=per_draw(direction_sigma),
        concentration_sigma=per_draw(concentration_sigma),
        concentration_slopes=[(per_draw(sd), x) for sd, x in concentration_slopes or ()],
        weight_eta=_per_observation(idata, weight_eta), effects=effects,
        effect_cholesky=per_draw(effect_cholesky), return_info=True, **options)

    sizes = idata.posterior.sizes
    return psis_group_loo(ll.reshape(sizes["chain"], sizes["draw"], labels.size), labels,
                          threshold=threshold, info=info)
