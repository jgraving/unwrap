"""Inference helpers shared by the fitted example notebooks.

Two families that the study scripts each reimplemented:

* **Response parameters and log-likelihoods of Bambi fits.**
  :func:`graph_response_params` and :func:`graph_log_likelihood` are thin
  wrappers around Bambi's ``model.predict(kind="response_params")`` and
  ``model.compute_log_likelihood``, which are correct for the von Mises
  family from Bambi 0.22 (bambinos/bambi#1085). They began as workarounds
  for the bug in which ``predict(kind="response_params")`` applied the
  von Mises *mean* link to every component, so ``kappa`` came back as a
  wrapped angle (bambinos/bambi#1084). :func:`graph_free_rvs` prepares a
  fit for direct evaluation of its PyMC graph (``pm.compute_deterministics``
  or ``pm.compute_log_likelihood``): it rebuilds dropped non-centred
  offsets and converts the intercepts of models with centred predictors
  back to the graph's scale. :func:`crosscheck_vonmises_loglike` checks
  response parameters against a stored log-likelihood.

* **Pointwise PSIS-LOO bookkeeping.** :func:`loo_pointwise`,
  :func:`se_of_sum`, :func:`elpd_diff_from_pointwise`,
  :func:`pareto_k_report` and :func:`aggregate_by_group` wrap ArviZ 1.x
  pointwise LOO objects (``elpd_i`` / ``pareto_k``; the pre-1.0 ``loo_i``
  key is gone) and provide the standard-error, delta-ELPD, Pareto-k and
  per-group aggregation arithmetic used by every model comparison.
"""
import numpy as np
import arviz as az
import pymc as pm
from scipy.stats import vonmises

__all__ = [
    "graph_free_rvs",
    "graph_response_params",
    "graph_log_likelihood",
    "crosscheck_vonmises_loglike",
    "loo_pointwise",
    "se_of_sum",
    "elpd_diff_from_pointwise",
    "pareto_k_report",
    "aggregate_by_group",
]


# ---------------------------------------------------------------------------
# Graph evaluation for Bambi fits (bambinos/bambi#1084 workaround)
# ---------------------------------------------------------------------------
def _centred_intercepts(ds, model):
    """Intercepts of ``ds`` converted to the scale of Bambi's PyMC graph.

    With ``center_predictors=True`` (Bambi's default) the graph multiplies
    the common-term coefficients by mean-centred predictors, and after
    sampling Bambi rewrites each stored intercept as
    ``Intercept - mean(X) @ coefs`` so it matches the uncentred data
    (``bambi.backend.pymc``). Evaluating the graph against the stored
    posterior then shifts every linear predictor by ``-mean(X) @ coefs``.
    This adds ``mean(X) @ coefs`` back, exactly undoing Bambi's rewrite.
    Returns ``{intercept_name: DataArray}`` for the intercepts that change.
    """
    from bambi.utils import get_aliased_name

    if not getattr(model, "center_predictors", False):
        return {}
    out = {}
    for component in model.backend.distributional_components.values():
        bmb_component = component.component
        if not (bmb_component.intercept_term and bmb_component.common_terms):
            continue
        X = np.asarray(component.design_matrix_without_intercept, float)
        X = X.reshape(X.shape[0], -1)
        names = [get_aliased_name(t) for t in bmb_component.common_terms.values()]
        name = get_aliased_name(bmb_component.intercept_term)
        # One (chain, draw, columns) block per term, in design-matrix order
        # (a categorical term contributes one column per level), as Bambi
        # stacks them when it rewrites the intercept.
        coefs = np.concatenate(
            [np.asarray(ds[n].transpose("chain", "draw", ...), float).reshape(
                ds.sizes["chain"], ds.sizes["draw"], -1) for n in names],
            axis=-1)
        if coefs.shape[-1] != X.shape[1]:
            raise ValueError(
                f"cannot re-centre {name!r}: {X.shape[1]} predictor columns "
                f"for {coefs.shape[-1]} coefficients")
        shift = coefs @ X.mean(axis=0)
        intercept = ds[name].transpose("chain", "draw", ...)
        if intercept.ndim != 2:
            raise ValueError(f"cannot re-centre {name!r} with dims {intercept.dims}")
        out[name] = intercept + shift
    return out


def graph_free_rvs(idata, model):
    """The fit result with a posterior group the PyMC graph can evaluate.

    Two Bambi storage conventions differ from the graph:

    * **Non-centred group effects.** In the PyMC graph the free RVs are
      ``*_sigma`` (scale) and ``*_offset`` (factor), but bambi stores the
      transformed centred effects and the ``*_sigma`` scales and drops the
      ``*_offset`` factors. The graph computes ``effect = sigma * offset``
      exactly (sigma scalar per draw, offset one factor per group), hence
      ``offset = effect / sigma`` (0 where sigma is 0).
    * **Centred predictors.** With ``center_predictors=True`` (Bambi's
      default) the stored intercepts are on the uncentred scale while the
      graph uses centred predictors, so they are converted back (see
      :func:`_centred_intercepts`). Without this, ``mu`` and ``kappa``
      evaluated from the graph are wrong for any model with an intercept
      and a common term.

    ``pm.compute_deterministics`` and ``pm.compute_log_likelihood`` evaluate
    the graph against every free RV, so pass them this result. Its
    intercepts are on the graph's scale: use it for graph evaluation only,
    never for summaries (use :func:`graph_log_likelihood` to attach a
    log-likelihood to the original fit).
    """
    posterior = idata.posterior
    missing = [
        rv.name
        for rv in model.backend.model.free_RVs
        if rv.name not in posterior.data_vars
    ]
    ds = posterior.to_dataset()
    recentred = _centred_intercepts(ds, model)
    if not missing and not recentred:
        return idata
    aug = idata.copy(deep=False)
    for name, values in recentred.items():
        ds[name] = values.transpose(*ds[name].dims)
    for name in missing:
        sigma = ds[name.replace("_offset", "_sigma")]
        effect = ds[name[:-len("_offset")]]
        # The graph computes effect = sigma * offset (sigma scalar per
        # draw, offset one factor per group), so the offset carries the
        # group dimension of the centered effect.
        e = np.asarray(effect)
        s = np.asarray(sigma).reshape(np.asarray(sigma).shape + (1,) * (e.ndim - np.asarray(sigma).ndim))
        offset = np.divide(e, s, out=np.zeros(e.shape), where=s != 0)
        ds[name] = (tuple(effect.dims), offset)
    aug["posterior"] = ds
    return aug


def graph_log_likelihood(idata, model, *, progressbar=False):
    """Attach the pointwise log-likelihood of a Bambi fit.

    The replacement for ``idata_kwargs={"log_likelihood": True}``. For a
    ``bambi.Model`` this is a thin wrapper around Bambi's own
    ``model.compute_log_likelihood`` (correct for the von Mises family
    since Bambi 0.22, including centred predictors); otherwise
    ``pm.compute_log_likelihood`` runs on :func:`graph_free_rvs`. Either
    way only the ``log_likelihood`` group is added, to a shallow copy of
    ``idata`` whose posterior is left as stored. Returns that copy.
    """
    if _is_bambi_model(model):
        tmp = idata.copy(deep=False)
        model.compute_log_likelihood(tmp, inplace=True)
        ll = tmp["log_likelihood"]
    else:
        ll = pm.compute_log_likelihood(
            graph_free_rvs(idata, model),
            model=model.backend.model,
            extend_inferencedata=False,
            progressbar=progressbar,
        )
    out = idata.copy(deep=False)
    out["log_likelihood"] = ll
    return out


def _is_bambi_model(model):
    try:
        import bambi as bmb
    except ImportError:  # pragma: no cover - bambi is a dependency
        return False
    return isinstance(model, bmb.Model)


def graph_response_params(idata, model, var_names, *, progressbar=False):
    """Response parameters (e.g. ``["mu", "kappa"]``) of a Bambi fit.

    For a ``bambi.Model`` this is a thin wrapper around Bambi's own
    ``model.predict(idata, kind="response_params")``, which applies each
    component's actual link and handles centred predictors and dropped
    non-centred offsets (correct for the von Mises family since Bambi
    0.22, bambinos/bambi#1085). It runs on a shallow copy, so ``idata`` is
    not modified. For any other object with a ``backend.model`` PyMC model
    the named deterministics are evaluated on the graph over
    :func:`graph_free_rvs`.

    Returns ``{name: DataArray}`` with ``(chain, draw, ...obs)`` dimensions
    and asserts that every value is finite.
    """
    if _is_bambi_model(model):
        tmp = idata.copy(deep=False)
        model.predict(tmp, kind="response_params", inplace=True)
        params = {name: tmp.posterior[name] for name in var_names}
    else:
        params = pm.compute_deterministics(
            graph_free_rvs(idata, model),
            var_names=list(var_names),
            model=model.backend.model,
            progressbar=progressbar,
        )
    for name, da in params.items():
        if not np.isfinite(da.values).all():
            raise AssertionError(f"non-finite values in graph response parameter {name!r}")
    return params


def _to_obs_values(da, obs_ll):
    """Values of a ``(chain, draw, *obs)`` parameter aligned with the
    rows of the stored log-likelihood.

    Bambi names the observation dimension identically in the posterior
    and the log-likelihood group, so a transpose lines things up when the
    order differs elsewhere; if the names differ at all (e.g. a pure PyMC
    model), the positional order is the same ``(chain, draw, *obs)`` and
    the values need no transpose.
    """
    if tuple(da.dims) == tuple(obs_ll.dims):
        return da.transpose(*obs_ll.dims).values
    if set(da.dims) == set(obs_ll.dims):
        return da.transpose(*obs_ll.dims).values
    return da.values


def crosscheck_vonmises_loglike(idata, mu, kappa, theta, *, response,
                                rtol=1e-10, atol=1e-10):
    """Assert graph response parameters against bambi's stored log-likelihood.

    ``mu`` and ``kappa`` are ``(chain, draw, n_obs)`` parameters (e.g. from
    :func:`graph_response_params`); ``theta`` are the observed angles in
    the same row order; ``response`` is the name of the observed variable
    inside ``idata.log_likelihood``. The von Mises log-density of the
    observations under the graph parameters must equal the log-likelihood
    stored during fitting to floating-point precision, so the cross-check
    proves both that the graph evaluation used the right links and that
    the posterior and the stored log-likelihood agree.

    Returns the expected log-likelihood array (post-assertion).
    """
    obs_ll = idata.log_likelihood[response]
    expected = vonmises.logpdf(
        np.asarray(theta, float),
        kappa=_to_obs_values(kappa, obs_ll),
        loc=_to_obs_values(mu, obs_ll),
    )
    np.testing.assert_allclose(expected, obs_ll.values, rtol=rtol, atol=atol)
    return expected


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


def aggregate_by_group(values_i, se_i, group, n_groups):
    """Sum pointwise values within groups and combine their SEs.

    ``group`` maps each observation to a dense code in ``0..n_groups-1``;
    returns ``(group_vals, group_ses)`` with the SEs combined as
    ``sqrt(sum(se_i^2))``.
    """
    values_i = np.asarray(values_i, float)
    se_i = np.asarray(se_i, float)
    group = np.asarray(group, int)
    val = np.zeros(n_groups, dtype=float)
    se = np.zeros(n_groups, dtype=float)
    for g in range(n_groups):
        mask = group == g
        val[g] = values_i[mask].sum()
        se[g] = float(np.sqrt(np.sum(se_i[mask] ** 2)))
    return val, se
