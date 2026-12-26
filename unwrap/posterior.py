"""Posterior draws as arrays, and the predicted parameters of a Bambi fit.

:func:`graph_response_params` gives ``mu`` and ``kappa`` of every observation,
and :func:`graph_log_likelihood` adds the log-likelihood to a fit. Both call
Bambi and work in chunks of draws when the full result needs too much memory.
:func:`stack_draws` and :func:`stack_posterior_1d` turn posterior variables into
NumPy arrays.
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
    """Turn a posterior variable into an array with all draws along the first axis.

    Parameters
    ----------
    da : xarray.DataArray
        The variable, with the dimensions ``chain`` and ``draw``.
    idx : array_like of int or slice, optional
        Draws to select from the chains joined end to end. They are selected before
        the array is copied, which saves memory for a variable with one value per
        observation.

    Returns
    -------
    numpy.ndarray
        The draws of all chains along the first axis and the other dimensions after
        it.

    See Also
    --------
    stack_posterior_1d : The same for a variable with one number per draw, by name.

    Examples
    --------
    >>> import numpy as np, xarray as xr
    >>> from unwrap.posterior import stack_draws
    >>> mu = xr.DataArray(np.zeros((4, 1000, 20)), dims=("chain", "draw", "observation"))
    >>> stack_draws(mu).shape
    (4000, 20)
    >>> stack_draws(mu, idx=slice(0, 100)).shape
    (100, 20)
    """
    draws = da.stack(sample=("chain", "draw"))
    if idx is not None:
        draws = draws.isel(sample=idx)
    return draws.transpose("sample", ...).values.astype(float)


def stack_posterior_1d(post, name):
    """Turn a posterior variable with one number per draw into a 1-D array.

    Parameters
    ----------
    post : xarray.Dataset or DataTree
        The posterior, such as ``idata.posterior``.
    name : str
        Name of the variable.

    Returns
    -------
    numpy.ndarray
        The draws of all chains, end to end.

    Raises
    ------
    KeyError
        If the posterior has no such variable.

    See Also
    --------
    stack_draws : For variables with more dimensions.

    Examples
    --------
    >>> import numpy as np, xarray as xr
    >>> from unwrap.posterior import stack_posterior_1d
    >>> posterior = xr.Dataset({"kappa": (("chain", "draw"), np.ones((4, 1000)))})
    >>> stack_posterior_1d(posterior, "kappa").shape
    (4000,)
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
    """Convert a Bambi fit so that its PyMC graph can be evaluated on it.

    ``pm.compute_deterministics`` and ``pm.compute_log_likelihood`` need a value of
    every free random variable of the graph, on the scale of the graph. A Bambi fit
    differs from that in two ways, and this function undoes both.

    Parameters
    ----------
    idata : DataTree
        The fit, as Bambi returned it.
    model : bambi.Model
        The model of the fit.

    Returns
    -------
    DataTree
        A fit for the evaluation of the graph only. Do not summarize it, because its
        intercepts are on the scale of the graph. If nothing has to be converted, it
        is ``idata`` itself.

    See Also
    --------
    graph_response_params : Predicted parameters, without this step.
    graph_log_likelihood : The log-likelihood, without this step.

    Notes
    -----
    The two differences are:

    - **Non-centered group effects.** The graph has a scale (``*_sigma``) and
      standardized offsets (``*_offset``) and multiplies them. Bambi stores the
      products and the scales, but not the offsets. They are computed as the product
      divided by the scale.
    - **Centered predictors.** With ``center_predictors=True``, the default, the
      graph uses predictors minus their means. Bambi converts the intercepts to the
      original predictors after sampling. They are converted back. Without this step,
      ``mu`` and ``kappa`` from the graph are wrong for every model that has an
      intercept and a predictor.

    Examples
    --------
    >>> import pymc as pm
    >>> from unwrap.posterior import graph_free_rvs
    >>> values = pm.compute_deterministics(  # doctest: +SKIP
    ...     graph_free_rvs(idata, model), var_names=["mu"], model=model.backend.model)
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
    """Add the log-likelihood of every observation to a fit.

    Use it instead of ``idata_kwargs={"log_likelihood": True}`` in ``model.fit``,
    which needs much more memory for a large data set. For a Bambi model it calls
    ``model.compute_log_likelihood``.

    Parameters
    ----------
    idata : DataTree
        The fit.
    model : bambi.Model
        The model of the fit. For any other object with a PyMC model as
        ``backend.model``, ``pm.compute_log_likelihood`` runs on
        :func:`graph_free_rvs`.
    chunk : int, optional
        Number of posterior draws to evaluate at once, one chain at a time. The
        values do not depend on it. ``None`` evaluates all draws in one call.
    progressbar : bool
        Show the progress of PyMC. It has no effect for a Bambi model.

    Returns
    -------
    DataTree
        A copy of ``idata`` with the group ``log_likelihood``. The posterior is
        unchanged.

    Raises
    ------
    ValueError
        If ``chunk`` is below 1.

    See Also
    --------
    unwrap.loo.loo_pointwise : Leave-one-out cross-validation, which needs it.
    graph_response_params : The predicted parameters.

    Notes
    -----
    Bambi holds several arrays of the shape ``(chain, draw, observation)`` while it
    computes the log-likelihood. Evaluating all draws at once needs several times
    the memory of the result, over 31 GB for 8000 draws of a large data set. In
    chunks, each of these arrays has about ``chunk`` times the number of
    observations.

    Examples
    --------
    >>> from unwrap.posterior import graph_log_likelihood
    >>> idata = model.fit()                         # doctest: +SKIP
    >>> idata = graph_log_likelihood(idata, model)  # doctest: +SKIP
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
    """Broadcast parameters to one shape, with the observations last.

    Parameters
    ----------
    *values : array_like or xarray.DataArray
        The parameters. xarray values are matched by the names of their dimensions,
        so a concentration without predictors, ``(chain, draw)``, fits a mean
        direction with observations. Arrays and numbers follow the rules of NumPy.

    Returns
    -------
    tuple of numpy.ndarray
        The parameters in one shape.

    Raises
    ------
    TypeError
        If xarray values and plain arrays are mixed.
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
    """Predict the parameters of every observation from a fit.

    For a Bambi model it calls ``model.predict(idata, kind="response_params")``,
    which applies the links and the offsets of the groups.

    Parameters
    ----------
    idata : DataTree
        The fit. It is not changed.
    model : bambi.Model
        The model of the fit. For any other object with a PyMC model as
        ``backend.model``, the variables are computed by
        ``pm.compute_deterministics``.
    var_names : list of str
        The parameters, such as ``["mu", "kappa"]``.
    chunk : int, optional
        Number of posterior draws to evaluate at once, one chain at a time, to
        save memory. The values do not depend on it. The default evaluates all draws
        in one call.
    progressbar : bool
        Show the progress of PyMC. It has no effect for a Bambi model.

    Returns
    -------
    dict of str to xarray.DataArray
        Each parameter with the dimensions ``chain``, ``draw`` and that of the
        observations. A parameter without predictors has no observations.

    Raises
    ------
    ValueError
        If ``chunk`` is below 1.
    AssertionError
        If a value is not finite.

    See Also
    --------
    stack_draws : Join the chains into one array.
    unwrap.population.SimulatedGroups : Predictions for groups that were not in the
        data.

    Notes
    -----
    The mean direction is not wrapped. Wrap it with :func:`unwrap.circular.wrap_pi`
    before you report it.

    Examples
    --------
    >>> from unwrap.posterior import graph_response_params
    >>> params = graph_response_params(idata, model, ["mu", "kappa"])  # doctest: +SKIP
    >>> params["kappa"].mean(("chain", "draw"))                        # doctest: +SKIP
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
    """Check predicted parameters against the stored log-likelihood of a fit.

    The von Mises log density of the observations at ``mu`` and ``kappa`` has to
    equal the log-likelihood that was stored with the fit. If it does, the predicted
    parameters have the right links and belong to the same posterior draws.

    Parameters
    ----------
    idata : DataTree
        A fit with the group ``log_likelihood``.
    mu, kappa : xarray.DataArray
        The predicted parameters, from :func:`graph_response_params`.
    theta : array_like
        The observed headings in radians, in the order of the rows of the data.
    response : str
        Name of the response in ``idata.log_likelihood``.
    rtol, atol : float
        Relative and absolute tolerance.

    Returns
    -------
    numpy.ndarray
        The log density of every observation in every draw.

    Raises
    ------
    AssertionError
        If the two differ by more than the tolerance.

    Examples
    --------
    >>> from unwrap.posterior import crosscheck_vonmises_loglike
    >>> loglike = crosscheck_vonmises_loglike(  # doctest: +SKIP
    ...     idata, params["mu"], params["kappa"], data["heading"], response="heading")
    """
    obs_ll = idata.log_likelihood[response]
    expected = vonmises.logpdf(np.asarray(theta, float), kappa=_to_obs_values(kappa, obs_ll),
                               loc=_to_obs_values(mu, obs_ll))
    np.testing.assert_allclose(expected, obs_ll.values, rtol=rtol, atol=atol)
    return expected
