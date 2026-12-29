"""Model comparison by leave-one-out cross-validation (LOO).

LOO measures how well a model predicts data that were not used to fit it, as the
expected log predictive density (ELPD). Pareto smoothed importance sampling
(PSIS) estimates it from one fit. PSIS also gives a Pareto k for every score,
and scores with a k above 0.7 are unreliable.

- One observation left out at a time: :func:`loo_pointwise`.
- One group left out at a time, such as an individual or a recording:
  :func:`loo_group_marginal`. This measures how well a model predicts a new group.
  The group's own offsets are integrated out over their population distributions
  (:func:`group_marginal_log_likelihood`).
- Any number of models in one table, with paired differences:
  :func:`compare_elpd`.
"""
from dataclasses import replace

import arviz as az
import numpy as np
import pandas as pd
import xarray as xr

from unwrap.cells import label_cells
from unwrap.integrals.effects import GroupEffect
from unwrap.integrals.general import general_log_likelihood
from unwrap.integrals.vonmises import single_vonmises_log_likelihood
from unwrap.link.numpy import inverse_softplus

__all__ = [
    "compare_elpd",
    "loo_pointwise",
    "loo_group_marginal",
    "GroupLOO",
    "group_marginal_log_likelihood",
    "GroupEffect",
    "psis_group_loo",
    "elpd_by_group",
    "elpd_diff_from_pointwise",
    "se_of_sum",
    "pareto_k_report",
    "relative_efficiency",
]


# ---------------------------------------------------------------------------
# Pointwise PSIS-LOO bookkeeping (ArviZ 1.x)
# ---------------------------------------------------------------------------
def loo_pointwise(idata, *, var_name=None):
    """Leave-one-out cross-validation by PSIS, one score per observation.

    Parameters
    ----------
    idata : DataTree
        A fit with the group ``log_likelihood``, which
        :func:`unwrap.posterior.graph_log_likelihood` adds.
    var_name : str, optional
        Name of the response in ``log_likelihood``, if there are several.

    Returns
    -------
    elpd_i : numpy.ndarray
        The ELPD of each observation.
    pareto_k : numpy.ndarray
        The Pareto k of each observation.
    loo : arviz.ELPDData
        The complete result of ``az.loo``, with the total ``elpd`` and its standard
        error ``se``.

    See Also
    --------
    compare_elpd : Compare the scores of several models.
    pareto_k_report : Summarize the values of Pareto k.
    loo_group_marginal : Leave out one group at a time.

    Examples
    --------
    >>> from unwrap.loo import loo_pointwise, pareto_k_report
    >>> elpd_i, pareto_k, loo = loo_pointwise(idata)  # doctest: +SKIP
    >>> pareto_k_report(pareto_k)                     # doctest: +SKIP
    """
    loo = az.loo(idata, pointwise=True, var_name=var_name)
    loo_i = np.asarray(loo.elpd_i).reshape(-1)
    k = np.asarray(loo.pareto_k).reshape(-1)
    return loo_i, k, loo


def se_of_sum(values):
    """Standard error of a sum of pointwise values.

    It equals ``sqrt(n * variance)``, as for the total ELPD.

    Parameters
    ----------
    values : array_like
        The values. Missing and infinite values are left out.

    Returns
    -------
    float
        The standard error, or NaN for fewer than two values.

    Examples
    --------
    >>> from unwrap.loo import se_of_sum
    >>> round(se_of_sum([-1.2, -0.8, -2.0, -1.1]), 3)
    1.025
    """
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    n = v.size
    if n <= 1:
        return np.nan
    return float(np.sqrt(n * np.var(v, ddof=1)))


def elpd_diff_from_pointwise(model_elpd_i, base_elpd_i):
    """Difference in ELPD between two models, with its standard error.

    The standard error is that of the paired differences, which is smaller than the
    error of either total when both models find the same observations hard to
    predict.

    Parameters
    ----------
    model_elpd_i, base_elpd_i : array_like
        The ELPD of each observation under the model and under the model to compare
        it with, for the same observations in the same order.

    Returns
    -------
    difference : float
        The sum of the differences. It is positive if the model predicts better.
    se : float
        Its standard error.

    See Also
    --------
    compare_elpd : The same for several models, with labels and groups.

    Examples
    --------
    >>> from unwrap.loo import elpd_diff_from_pointwise
    >>> difference, se = elpd_diff_from_pointwise([-1.0, -0.5, -2.0], [-1.5, -0.9, -2.1])
    >>> round(difference, 2), round(se, 2)
    (1.0, 0.36)
    """
    diff_i = (np.asarray(model_elpd_i) - np.asarray(base_elpd_i)).reshape(-1)
    return float(diff_i.sum()), se_of_sum(diff_i)


def _unreliable(pareto_k, threshold):
    """True where Pareto k is above the threshold, infinite or missing."""
    return ~(np.asarray(pareto_k, float) <= threshold)


def pareto_k_report(pareto_k, threshold=0.7):
    """Summarize the Pareto k of a leave-one-out result.

    Parameters
    ----------
    pareto_k : array_like
        The Pareto k of each score. It is missing (NaN) if it could not be estimated.
        The score is then not checked, so it counts as unreliable.
    threshold : float
        The value above which a score is unreliable.

    Returns
    -------
    dict
        ``n``, the number of scores; ``n_gt``, how many are unreliable: above the
        threshold, infinite or missing; ``n_missing``, how many of these are missing;
        ``max_k``, the largest value; and ``mean_excess`` and ``max_excess``, by how
        much those above the threshold exceed it, or 0 if there are none. Missing
        values are left out of the last three, which are NaN if all are missing.

    See Also
    --------
    loo_pointwise : Scores and Pareto k of a fit.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.loo import pareto_k_report
    >>> report = pareto_k_report([0.1, 0.3, 0.2, 0.9, np.nan])
    >>> report["n_gt"], report["n_missing"], report["max_k"]
    (2, 1, 0.9)
    """
    k = np.asarray(pareto_k, float).reshape(-1)
    known = k[~np.isnan(k)]
    report = {"n": int(k.size), "n_gt": int(_unreliable(k, threshold).sum()),
              "n_missing": int(k.size - known.size)}
    if known.size == 0:
        return report | {"max_k": np.nan, "mean_excess": np.nan, "max_excess": np.nan}
    excess = known[known > threshold] - threshold
    return report | {"max_k": float(known.max()),
                     "mean_excess": float(excess.mean()) if excess.size else 0.0,
                     "max_excess": float(excess.max()) if excess.size else 0.0}


def elpd_by_group(elpd_i, group):
    """Sum pointwise ELPD within each group.

    Parameters
    ----------
    elpd_i : array_like
        The ELPD of each observation.
    group : array_like
        The group of each observation, such as its individual.

    Returns
    -------
    pandas.Series
        One sum per group, indexed by the sorted labels.

    Notes
    -----
    These sums still come from leaving out one observation at a time, with the rest
    of the group in the fit. To score a whole group that was left out, use
    :func:`loo_group_marginal`.

    Examples
    --------
    >>> from unwrap.loo import elpd_by_group
    >>> elpd_by_group([-1.0, -0.5, -2.0], ["a", "a", "b"]).to_dict()
    {'a': -1.5, 'b': -2.0}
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
    """Compare models by ELPD, with paired differences.

    Parameters
    ----------
    scores : dict
        The result of each model under its name. A result is a fit with a pointwise
        log-likelihood (scored by :func:`loo_pointwise`), a :class:`GroupLOO`, an
        ArviZ LOO object, a DataFrame with the column ``elpd_i`` (and ``pareto_k``)
        or the pointwise ELPD itself. All models must score the same observations or
        the same left-out groups. Results with labels are matched by label.
    by : array_like, pandas.Series, pandas.DataFrame or dict, optional
        Labels of each score, such as its treatment. The models are then compared
        within each combination of labels. If the scores have labels, a Series or
        DataFrame indexed by them is matched. Anything else is taken in the order of
        the first model.
    group : array_like, optional
        The group of each score: the sampling unit, such as an individual, given
        like ``by``. Observations of one group are not independent, so the standard
        error over groups is often the larger one, and the safer one to report.
    reference : str
        The model that the others are compared with: ``"best"`` for the one with the
        highest ELPD over all observations, the name of a model, or ``"previous"`` to
        compare each model with the one before it.
    threshold : float, optional
        Pareto k above which a score is unreliable. The default is the threshold of
        a :class:`GroupLOO` and 0.7 for other results.

    Returns
    -------
    pandas.DataFrame
        One row per model, or per combination of labels and model:

        - ``n``: number of scores;
        - ``elpd``, ``se``: the summed ELPD and its standard error;
        - ``delta_elpd``, ``se_delta``: the difference from the reference and its
          standard error. A positive difference means a better model;
        - ``n_groups``, ``se_delta_group``: with ``group``, the number of groups and
          the standard error over groups;
        - ``n_better``: how many scores, or groups, the model predicts better than
          the reference;
        - ``pareto_k_max``, ``n_k_over_threshold``: if the results have Pareto k, the
          largest (NaN if one is missing) and how many are above the threshold or missing.

        The rows are ranked by ELPD, or in the given order for
        ``reference="previous"``.

    Raises
    ------
    ValueError
        If the models score different observations, a score is missing or infinite,
        or the labels do not match.

    See Also
    --------
    loo_group_marginal : Scores of left-out groups.
    elpd_diff_from_pointwise : The difference between two models as two numbers.

    Examples
    --------
    Three individuals with two headings each:

    >>> import numpy as np
    >>> from unwrap.loo import compare_elpd
    >>> scores = {"constant": np.array([-1.9, -1.7, -1.8, -2.0, -1.6, -1.8]),
    ...           "treatment": np.array([-1.2, -1.0, -1.9, -1.8, -1.1, -1.4])}
    >>> table = compare_elpd(scores, group=["a", "a", "b", "b", "c", "c"])
    >>> columns = ["model", "elpd", "delta_elpd", "se_delta", "se_delta_group", "n_better"]
    >>> print(table[columns].round(2).to_string(index=False))
        model  elpd  delta_elpd  se_delta  se_delta_group  n_better
    treatment  -8.4         0.0      0.00            0.00         0
     constant -10.8        -2.4      0.76            1.14         0
    """
    names = list(scores)
    if not names:
        raise ValueError("no results to compare")
    if reference not in ("best", "previous", *names):
        raise ValueError(f"unknown reference {reference!r}: use 'best', 'previous' or one of {names}")
    elpd, pareto_k, limit, reordered = {}, {}, {}, False
    for name in names:
        elpd[name], pareto_k[name] = pointwise_scores(scores[name])
        fit_threshold = scores[name].threshold if isinstance(scores[name], GroupLOO) else 0.7
        limit[name] = fit_threshold if threshold is None else threshold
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
                        "n_k_over_threshold": int(_unreliable(k, limit[name]).sum())}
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
    r"""Log-likelihood of each group, with the group's own effects integrated out.

    For every posterior draw and group, it is the log density of all observations of
    the group together when its direction offset ``b`` and concentration offset ``a``
    are unknown and follow their population distributions:

    .. math::

        \log p(y_g \mid \theta) = \log \int\!\!\int \prod_{j} \text{VonMises}\bigl(y_j \mid
        \mu_j + b,\ \text{link}(\eta_j + a)\bigr)\, p(b)\, p(a)\, db\, da

    This is the predictive density of the data as a new group, which leave-one-group-out
    cross-validation scores. Most models need only the data, the scales of the group's
    effects and the link. The remaining arguments control the numerical integral, and
    their defaults suit most fits.

    Parameters
    ----------
    y : array_like
        Observed headings in radians, one per observation.
    group : array_like
        Group of each observation.
    mu : array_like
        Mean direction of each observation in each draw, in radians, without the
        offsets of its group: ``(draws, observations)``, or
        ``(draws, observations, K)`` for a mixture of ``K`` von Mises components. The
        shapes ``(draws, 1)`` and ``(observations,)`` are broadcast.
    eta : array_like
        Linear predictor of the concentration, before the inverse link, without the
        offsets of the group, in the same shape.
    direction_kappa : array_like, optional
        Concentration of a von Mises distribution of direction offsets, one value per
        draw (``1|group_kappa`` in Bambi).
    direction_sigma : array_like, optional
        Standard deviation of a Normal distribution of direction offsets, one value
        per draw (``1|group_sigma`` in Bambi). Give at most one of the two.
    concentration_sigma : array_like, optional
        Standard deviation of Normal offsets on the linear predictor of the
        concentration, one value per draw (``kappa_1|group_sigma`` in Bambi).
    concentration_slopes : list of tuple, optional
        Independent Normal slopes of the groups on the linear predictor of the
        concentration: pairs of the standard deviation, one value per draw, and the
        predictor, one value per observation.
    kappa_link : str or callable
        Inverse link from ``eta`` to the concentration: ``"softplus"``, ``"exp"``,
        ``"identity"`` or a function. General effects need a name.
    n_nodes : int
        Nodes per dimension of ``rule="gauss_hermite"``. With slopes, 5 to 7 are
        enough.
    chunk : int
        Number of draws to compute at once in NumPy.
    method : {'adaptive', 'gauss_hermite'}
        Whether to place the nodes around the mode of each integrand, or to spread them
        over the population distribution. The second needs many nodes for groups with
        many observations.
    step : float
        Spacing of the nodes of ``rule="sinh"``.
    reach : float, optional
        How far the nodes of the ``"sinh"`` and ``"nested"`` rules reach, in standard
        deviations of the population distribution. The default is 10 and 7.
    rule : {'sinh', 'gauss_hermite', 'qmc', 'nested'}, optional
        The integration rule. By default it is chosen by the number and the kind of the
        effects (see Notes).
    n_qmc : int, optional
        Number of points of ``rule="qmc"``. The default is 1024, and 4096 with
        ``effects``.
    backend : {'numpy', 'jax'}, optional
        ``"jax"`` runs on a GPU if there is one, and needs
        ``pip install "unwrap-circular[jax]"``. By default, one von Mises component is
        computed in NumPy, and general effects in JAX if it is installed, because NumPy
        is much slower for them.
    float32 : bool
        Compute in single precision with JAX. It is several times faster on most GPUs
        and has an error of about 1e-3 in ELPD.
    weight_eta : array_like, optional
        Logit of the mixture weight, without the effects of the group. With one von
        Mises component, it makes the likelihood a von Mises-uniform mixture. With
        ``K`` components, the shape is ``(draws, observations, K)`` and the weights are
        the softmax of the logits.
    uniform : bool, optional
        Add a uniform component with the logit 0. The default adds it for one component
        with ``weight_eta``, and not otherwise.
    effects : list of GroupEffect, optional
        General effects of the group, for any combination that the arguments above do
        not cover, such as effects on a mixture weight. The effects given by those
        arguments are added to the list.
    effect_cholesky : array_like, optional
        Cholesky factor of the covariance of the Normal effects, in the order they are
        listed, for correlated effects: ``(draws, effects, effects)``. Without it, the
        effects are independent.
    n_t : int
        Nodes per concentration or weight effect of ``rule="nested"``.
    n_b : int
        Nodes per direction effect of ``rule="nested"``.
    qmc_tol : float
        Warn if the results of two sets of points of ``rule="qmc"`` differ by more than
        this in a draw. Increase ``n_qmc`` then.
    pair_batch : int
        Number of pairs of a draw and a group to compute at once, for general effects.
    return_info : bool
        Also return the rule and its diagnostics.

    Returns
    -------
    log_likelihood : numpy.ndarray
        One value per draw and group, ``(draws, groups)``.
    labels : numpy.ndarray
        The sorted labels of the groups, in the order of the columns.
    info : dict
        The rule that was used and its diagnostics, only with ``return_info=True``.

    Raises
    ------
    ValueError
        If both ``direction_kappa`` and ``direction_sigma`` are given.

    See Also
    --------
    loo_group_marginal : Leave-one-group-out from a fit, which calls this function.
    psis_group_loo : The scores from these log-likelihoods.
    unwrap.families.MarginalVonMises : Fit a model with the direction integrated out.

    Notes
    -----
    **Crossed grouping factors** are integrated one factor at a time. Pass the fitted
    effects of the other factors inside ``mu``, ``eta`` and ``weight_eta``.

    **Direction offsets of one von Mises component.** A von Mises offset has an exact
    integral, a ratio of Bessel functions. A Normal offset is integrated over equally
    spaced angles.

    **Concentration effects of one von Mises component.** The mode of each integrand is
    found by Newton's method, and the nodes are placed around it on the scale of the
    curvature (`Liu and Pierce 1994 <https://doi.org/10.1093/biomet/81.3.624>`_):

    - ``"sinh"``, the default for one effect, is a trapezoid rule whose nodes are spaced
      further apart away from the mode, so that they cover the long tail towards a
      concentration of zero. Its error is about 1e-4 per draw, and about 1e-5 with
      ``step=0.2``.
    - ``"gauss_hermite"``, the default with slopes, uses ``n_nodes`` nodes per
      dimension.
    - ``"qmc"``, for four or more effects, is importance sampling with quasi-Monte Carlo
      points from a Student t distribution around the mode, mixed with the population
      distribution.

    **General effects**, for a mixture or with ``effects``:

    - ``"nested"``, the default for up to three effects, uses the trapezoid rule over the
      concentration and weight effects and Gauss-Hermite nodes over the direction
      effects.
    - ``"qmc"``, the default for more, is importance sampling as above with two
      independent sets of points. ``info["qmc_max_diff"]`` is the largest difference
      between them.

    The memory for ``chunk`` draws is about ``8 * chunk * observations`` bytes per array.
    JAX chooses the number of draws by the free memory of the device. Its first call
    compiles, which takes 10 to 45 s on a GPU.

    Examples
    --------
    Two groups, two draws, and offsets of the groups in direction and concentration:

    >>> import numpy as np
    >>> from unwrap.loo import group_marginal_log_likelihood
    >>> y = np.radians([10, 25, 15, -40, -60])
    >>> group = np.array(["a", "a", "a", "b", "b"])
    >>> mu, eta = np.zeros((2, 1)), np.full((2, 1), 4.0)
    >>> log_likelihood, labels = group_marginal_log_likelihood(
    ...     y, group, mu, eta, direction_kappa=[5.0, 6.0], concentration_sigma=[1.0, 0.8])
    >>> labels
    array(['a', 'b'], dtype='<U1')
    >>> log_likelihood.round(2)
    array([[-1.63, -2.25],
           [-1.58, -2.31]])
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
    """The result of leave-one-group-out cross-validation.

    :func:`loo_group_marginal` and :func:`psis_group_loo` return it, and
    :func:`compare_elpd` takes it.

    Attributes
    ----------
    elpd : float
        The ELPD summed over the groups.
    se : float
        Its standard error.
    elpd_i : numpy.ndarray
        The ELPD of each group.
    pareto_k : numpy.ndarray
        The Pareto k of each group.
    groups : numpy.ndarray
        The labels of the groups.
    threshold : float
        The Pareto k above which a score is unreliable.
    needs_refit : numpy.ndarray
        The labels of the groups whose Pareto k is above the threshold or missing.
        Their scores need a refit without the group.
    log_lik : xarray.DataArray
        The log-likelihood of each group in each draw, ``(chain, draw, group)``.
    loo : arviz.ELPDData
        The result of ``az.loo``.
    info : dict
        The integration rule and its diagnostics.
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
        """The ELPD summed over the groups."""
        return float(self.elpd_i.sum())

    @property
    def se(self):
        """Standard error of ``elpd``."""
        return se_of_sum(self.elpd_i)

    @property
    def needs_refit(self):
        """Labels of the groups whose Pareto k is above the threshold or missing."""
        return self.groups[_unreliable(self.pareto_k, self.threshold)]

    def __repr__(self):
        return (f"GroupLOO(elpd={self.elpd:.2f}, se={self.se:.2f}, groups={self.groups.size}, "
                f"pareto_k>{self.threshold:g}: {self.needs_refit.size})")


def relative_efficiency(log_lik):
    """Relative efficiency of the draws of each group's likelihood.

    This is the effective sample size of the likelihood divided by the number of
    draws. PSIS smooths a longer tail of the importance weights if the draws are
    autocorrelated.

    Parameters
    ----------
    log_lik : array_like
        The log-likelihood, ``(chain, draw, group)``.

    Returns
    -------
    numpy.ndarray
        One value per group. With a single chain, it is 1.

    See Also
    --------
    psis_group_loo : Uses it for every group.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.loo import relative_efficiency
    >>> draws = np.random.default_rng(1).normal(size=(4, 500, 2))
    >>> relative_efficiency(draws).shape
    (2,)
    """
    log_lik = np.asarray(log_lik, float)
    if log_lik.shape[0] == 1:  # as ArviZ, which needs chains to estimate it
        return np.ones(log_lik.shape[2])
    likelihood = np.exp(log_lik - log_lik.max(axis=(0, 1), keepdims=True))
    ess = az.ess(xr.DataArray(likelihood, dims=("chain", "draw", "group")), method="mean")
    return np.asarray(ess) / (log_lik.shape[0] * log_lik.shape[1])


def psis_group_loo(log_lik, groups, *, threshold=0.7, info=None):
    """Leave-one-group-out by PSIS, from the log-likelihood of each group.

    Use it for a log-likelihood that you computed yourself. For a fit of a von Mises
    model, :func:`loo_group_marginal` computes the log-likelihood too.

    Parameters
    ----------
    log_lik : array_like
        Log-likelihood of all observations of a group together, with the group's own
        effects integrated out, ``(chain, draw, group)``.
    groups : array_like
        Labels of the groups.
    threshold : float
        Pareto k above which a score is unreliable.
    info : dict, optional
        Kept as ``info`` in the result.

    Returns
    -------
    GroupLOO
        The scores. ``result.info["r_eff"]`` is the :func:`relative_efficiency` of each
        group, which the smoothing uses.

    See Also
    --------
    group_marginal_log_likelihood : The log-likelihood with the effects integrated out.
    compare_elpd : Compare the results of several models.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.loo import psis_group_loo
    >>> rng = np.random.default_rng(1)
    >>> log_lik = rng.normal([-5.0, -8.0, -6.0], 0.3, size=(4, 500, 3))
    >>> result = psis_group_loo(log_lik, ["a", "b", "c"])
    >>> result.groups[result.pareto_k > result.threshold].size
    0
    >>> result.elpd_i.round(1)
    array([-5. , -8. , -6.1])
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
    """Leave-one-group-out by PSIS, with the group's own effects integrated out.

    Every group, such as an individual or a recording, is scored as if it had been left
    out of the fit and predicted as a new group. Its offsets are integrated over their
    population distributions (:func:`group_marginal_log_likelihood`), and PSIS reweights
    the posterior of the full fit. One fit then replaces one refit per group.

    Parameters
    ----------
    idata : DataTree
        The fit to all data.
    group : array_like
        Group of each observation.
    mu : str or array_like
        Mean direction of each observation without the offsets of its group,
        ``(chain, draw, observations)``, or ``(chain, draw)`` without predictors. This
        argument and the ones below take the name of a posterior variable, an array or a
        DataArray, or draws that are joined to one axis.
    eta : str or array_like, optional
        Linear predictor of the concentration without the offsets of the group. Give
        either ``eta`` or ``kappa``.
    kappa : str or array_like, optional
        The concentration instead of its linear predictor.
    y : array_like, optional
        The headings. The default takes them from ``idata.observed_data``.
    var_name : str, optional
        Name of the response in ``idata.observed_data``, if there are several.
    direction_kappa, direction_sigma, concentration_sigma : str or array_like, optional
        Population scale of the offsets, one value per draw, as in
        :func:`group_marginal_log_likelihood`.
    concentration_slopes : list of tuple, optional
        Slopes of the groups on the concentration: pairs of the standard deviation, one
        value per draw, and the predictor, one value per observation.
    kappa_link : str or callable
        Inverse link from ``eta`` to the concentration: ``"softplus"``, ``"exp"``,
        ``"identity"`` or a function.
    weight_eta : str or array_like, optional
        Logit of the mixture weight, for a mixture.
    effects : list of GroupEffect, optional
        General effects of the group. Their ``sigma`` and ``kappa`` may be names of
        posterior variables.
    effect_cholesky : str or array_like, optional
        Cholesky factor of the covariance of correlated effects.
    threshold : float
        Pareto k above which a score is unreliable.
    **options
        Other arguments of :func:`group_marginal_log_likelihood`, such as ``backend``,
        ``float32`` and the settings of the integral.

    Returns
    -------
    GroupLOO
        One score per group, with Pareto k. The groups in ``result.needs_refit`` have
        unreliable scores.

    Raises
    ------
    ValueError
        If not exactly one of ``eta`` and ``kappa`` is given.

    See Also
    --------
    compare_elpd : Compare the results of several models.
    loo_pointwise : Leave out one observation at a time.

    Notes
    -----
    For a Bambi model, ``model.predict`` with ``include_group_specific=False`` gives
    ``mu`` and ``kappa`` without the offsets of the groups.

    Examples
    --------
    A model with ``heading ~ treatment + (1|individual)`` and
    ``kappa ~ treatment + (1|individual)``:

    >>> from unwrap.loo import loo_group_marginal
    >>> population = model.predict(  # doctest: +SKIP
    ...     idata, kind="response_params", include_group_specific=False, inplace=False)
    >>> result = loo_group_marginal(  # doctest: +SKIP
    ...     idata, data["individual"], mu=population.posterior["mu"],
    ...     kappa=population.posterior["kappa"], direction_kappa="1|individual_kappa",
    ...     concentration_sigma="kappa_1|individual_sigma")
    >>> result.needs_refit  # doctest: +SKIP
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
