"""Posterior draws as arrays, and the response parameters of a Bambi fit.

:func:`stack_draws` and :func:`stack_posterior_1d` turn a posterior variable
into an array. :func:`graph_response_params` and :func:`graph_log_likelihood`
give each observation's ``mu`` and ``kappa`` and its log-likelihood, through
Bambi's own ``predict`` and ``compute_log_likelihood``.
:func:`graph_free_rvs` prepares a fit for direct evaluation of its PyMC graph
(``pm.compute_deterministics`` or ``pm.compute_log_likelihood``): it rebuilds
the non-centred offsets that Bambi drops and moves the intercepts of models
with centred predictors to the graph's scale.
:func:`crosscheck_vonmises_loglike` checks response parameters against a
stored log-likelihood.
"""
import gc

import numpy as np
import pymc as pm
import xarray as xr
from scipy.stats import vonmises

__all__ = [
    "stack_draws",
    "stack_posterior_1d",
    "graph_response_params",
    "graph_log_likelihood",
    "graph_free_rvs",
    "crosscheck_vonmises_loglike",
]


def stack_draws(da, idx=None):
    """Posterior variable ``da`` as a float array with the draws of all chains
    along the first axis and its other dimensions after it.

    ``idx`` selects draws before the array is copied, so a long
    per-observation posterior is never copied whole.
    """
    draws = da.stack(sample=("chain", "draw"))
    if idx is not None:
        draws = draws.isel(sample=idx)
    return draws.transpose("sample", ...).values.astype(float)


def stack_posterior_1d(post, name):
    """Flatten an arviz posterior variable to a 1-D ``(chain*draw)`` array.

    ``post`` is the ``idata.posterior`` xarray; missing variables raise
    ``KeyError`` so a typo cannot silently zero out a panel.
    """
    if name not in post.data_vars:
        raise KeyError(f"Missing posterior variable '{name}'.")
    return post[name].stack(sample=("chain", "draw")).values.astype(float)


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


def graph_log_likelihood(idata, model, *, chunk=250, progressbar=False):
    """Attach the pointwise log-likelihood of a Bambi fit.

    The replacement for ``idata_kwargs={"log_likelihood": True}``. For a
    ``bambi.Model`` this is a thin wrapper around Bambi's own
    ``model.compute_log_likelihood`` (correct for the von Mises family
    since Bambi 0.22, including centred predictors); otherwise
    ``pm.compute_log_likelihood`` runs on :func:`graph_free_rvs`. Either
    way only the ``log_likelihood`` group is added, to a shallow copy of
    ``idata`` whose posterior is left as stored. Returns that copy.

    Parameters
    ----------
    chunk : int or None
        Posterior draws evaluated per call, one chain at a time. Bambi
        materialises every linear predictor and response parameter as a
        ``(chain, draw, obs)`` array before evaluating the density, so
        evaluating all draws at once needs several times the memory of the
        result (over 31 GB for the 8000-draw zebra fits). Chunking bounds
        that working memory to about ``chunk * n_obs`` per array and gives
        the same values. ``None`` evaluates every draw in one call.
    """
    if chunk is not None and int(chunk) < 1:
        raise ValueError(f"chunk must be a positive integer or None, got {chunk!r}")
    if _is_bambi_model(model):
        def evaluate(part):
            tmp = part.copy(deep=False)
            model.compute_log_likelihood(tmp, inplace=True)
            return tmp["log_likelihood"].to_dataset()
    else:
        def evaluate(part):
            ll = pm.compute_log_likelihood(
                graph_free_rvs(part, model),
                model=model.backend.model,
                extend_inferencedata=False,
                progressbar=progressbar,
            )
            return ll.to_dataset() if hasattr(ll, "to_dataset") else ll

    post = idata.posterior.to_dataset()
    n_chain, n_draw = post.sizes["chain"], post.sizes["draw"]
    if chunk is None or int(chunk) >= n_draw:
        ll = evaluate(idata)
    else:
        # Chunks are written into one preallocated array per variable, so
        # the result is never held twice (as chunks and as their concat).
        step = int(chunk)
        ll = None
        for c in range(n_chain):
            for d0 in range(0, n_draw, step):
                part = idata.copy(deep=False)
                part["posterior"] = post.isel(chain=slice(c, c + 1),
                                              draw=slice(d0, d0 + step))
                res = evaluate(part)
                if ll is None:
                    ll = res.isel(chain=[0] * n_chain, draw=[0] * n_draw)
                    ll = ll.assign_coords(chain=post["chain"].values,
                                          draw=post["draw"].values)
                for name, da in res.data_vars.items():
                    da = da.transpose("chain", "draw", ...)
                    target = ll[name].transpose("chain", "draw", ...)
                    target.values[c:c + 1, d0:d0 + da.sizes["draw"]] = da.values
                # Each call leaves its compiled graph, with the chunk's
                # intermediates folded in as constants, in reference cycles;
                # without a collection they pile up across chunks and the
                # peak is close to the unchunked one.
                del part, res
                gc.collect()
    out = idata.copy(deep=False)
    out["log_likelihood"] = ll
    return out


def _is_bambi_model(model):
    try:
        import bambi as bmb
    except ImportError:  # pragma: no cover - bambi is a dependency
        return False
    return isinstance(model, bmb.Model)


def broadcast_draws(*values):
    """Parameters as arrays of one shape, with the observations last.

    xarray values, such as those of :func:`graph_response_params`, are matched
    by dimension name, so a concentration without predictors, ``(chain,
    draw)``, fits a mean direction with an observation dimension. Plain arrays
    and numbers follow NumPy's rules.
    """
    if any(isinstance(value, xr.DataArray) for value in values):
        if any(np.ndim(value) and not isinstance(value, xr.DataArray) for value in values):
            raise TypeError("mix of xarray values and plain arrays: use one or the other")
        values = xr.broadcast(*(value if isinstance(value, xr.DataArray) else xr.DataArray(value)
                                for value in values))
        first = [dim for dim in ("chain", "draw") if dim in values[0].dims]
        values = [value.transpose(*first, ...) for value in values]
    return np.broadcast_arrays(*(np.asarray(value, float) for value in values))


def graph_response_params(idata, model, var_names, *, chunk=None, progressbar=False):
    """Response parameters (e.g. ``["mu", "kappa"]``) of a Bambi fit.

    For a ``bambi.Model`` this is a thin wrapper around Bambi's own
    ``model.predict(idata, kind="response_params")``, which applies each
    component's actual link and handles centred predictors and dropped
    non-centred offsets (correct for the von Mises family since Bambi
    0.22, bambinos/bambi#1085). It runs on a shallow copy, so ``idata`` is
    not modified. For any other object with a ``backend.model`` PyMC model
    the named deterministics are evaluated on the graph over
    :func:`graph_free_rvs`.

    ``chunk`` evaluates that many posterior draws per call, one chain at a
    time, with the same values. Bambi holds several ``(chain, draw, obs)``
    arrays at once, which can exceed the memory for a long fit to many
    observations. ``None`` evaluates every draw in one call.

    Returns ``{name: DataArray}`` with ``(chain, draw, ...obs)`` dimensions
    and asserts that every value is finite.
    """
    if chunk is not None and int(chunk) < 1:
        raise ValueError(f"chunk must be a positive integer or None, got {chunk!r}")
    n_chain, n_draw = idata.posterior.sizes["chain"], idata.posterior.sizes["draw"]
    if chunk is not None and int(chunk) < n_draw:
        step = int(chunk)
        post = idata.posterior.to_dataset()
        # Written into one preallocated array per parameter, so the result is
        # never held twice.
        out = {}
        for c in range(n_chain):
            for d0 in range(0, n_draw, step):
                part = idata.copy(deep=False)
                part["posterior"] = post.isel(chain=[c], draw=slice(d0, d0 + step))
                params = graph_response_params(part, model, var_names, progressbar=progressbar)
                for name, da in params.items():
                    da = da.transpose("chain", "draw", ...)
                    if name not in out:
                        coords = {k: v for k, v in da.coords.items()
                                  if not {"chain", "draw"} & set(v.dims) and k not in ("chain", "draw")}
                        coords.update(chain=post["chain"].values, draw=post["draw"].values)
                        out[name] = xr.DataArray(np.empty((n_chain, n_draw) + da.shape[2:]),
                                                 dims=da.dims, coords=coords, name=name)
                    out[name].values[c, d0:d0 + step] = da.values[0]
                del part, params, da
                gc.collect()
        return out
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
    the values need no transpose. A parameter without predictors, ``(chain,
    draw)``, is the same for every observation.
    """
    if set(da.dims) == {"chain", "draw"}:
        values = da.transpose("chain", "draw").values
        return values.reshape(values.shape + (1,) * (obs_ll.ndim - 2))
    if tuple(da.dims) == tuple(obs_ll.dims):
        return da.transpose(*obs_ll.dims).values
    if set(da.dims) == set(obs_ll.dims):
        return da.transpose(*obs_ll.dims).values
    return da.values


def crosscheck_vonmises_loglike(idata, mu, kappa, theta, *, response,
                                rtol=1e-10, atol=1e-10):
    """Assert graph response parameters against bambi's stored log-likelihood.

    ``mu`` and ``kappa`` are ``(chain, draw, n_obs)`` parameters (e.g. from
    :func:`graph_response_params`), or ``(chain, draw)`` for one without
    predictors; ``theta`` are the observed angles in
    the same row order; ``response`` is the name of the observed variable
    inside ``idata.log_likelihood``. The von Mises log-density of the
    observations under the graph parameters must equal the log-likelihood
    stored during fitting to floating-point precision, so the cross-check
    proves both that the graph evaluation used the right links and that
    the posterior and the stored log-likelihood agree.

    Returns the expected log-likelihood array (post-assertion).
    """
    obs_ll = idata.log_likelihood[response]
    expected = vonmises.logpdf(np.asarray(theta, float), kappa=_to_obs_values(kappa, obs_ll),
                               loc=_to_obs_values(mu, obs_ll))
    np.testing.assert_allclose(expected, obs_ll.values, rtol=rtol, atol=atol)
    return expected
