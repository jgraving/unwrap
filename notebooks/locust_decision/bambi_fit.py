"""The saved fits as fits of the notebook's Bambi models.

The published fits were sampled from the PyMC models in ``models.py``. The
notebook writes the same models in Bambi. :func:`load_fit` first checks that
the two have the same joint log density, and then gives the saved draws the
names that Bambi uses, so nothing is sampled again.

:func:`component_parameters` turns a Bambi fit into the parameters that the
tables and figures read: the mean direction, concentration and mixture weight
of each component, for the population and for each locust.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

from unwrap import cache
from unwrap.circular import wrap_pi
from unwrap.link.numpy import softplus
from unwrap.mixture import sort_vonmises_mixture
from unwrap.posterior import graph_log_likelihood

from . import fit, models

#: Bambi name -> (PyMC name, component), for every free variable of the two
#: models. The component is None for a variable without a component axis.
PYMC_NAMES = {
    "bimodal": {
        "Intercept": ("mu_pop_unsorted", 0),
        "mu2_Intercept": ("mu_pop_unsorted", 1),
        "1|animal_id": ("mu_unsorted", 0),
        "mu2_1|animal_id": ("mu_unsorted", 1),
        "1|animal_id_kappa": ("mu_kappa_unsorted", 0),
        "mu2_1|animal_id_kappa": ("mu_kappa_unsorted", 1),
        "kappa1_Intercept": ("kappa_log_pop_unsorted", 0),
        "kappa2_Intercept": ("kappa_log_pop_unsorted", 1),
        "kappa1_1|animal_id_offset": ("kappa_log_unsorted", 0),
        "kappa2_1|animal_id_offset": ("kappa_log_unsorted", 1),
        "kappa1_1|animal_id_sigma": ("kappa_sigma_unsorted", 0),
        "kappa2_1|animal_id_sigma": ("kappa_sigma_unsorted", 1),
        "w_Intercept": ("weights_logit_pop_unsorted", None),
        "w_1|animal_id_offset": ("weights_logit_unsorted", None),
        "w_1|animal_id_sigma": ("logit_sigma", None),
    },
    "unimodal": {
        "Intercept": ("mu_pop", None),
        "1|animal_id": ("mu_raw", None),
        "1|animal_id_kappa": ("mu_kappa", None),
        "kappa_Intercept": ("kappa_log_pop", None),
        "kappa_1|animal_id_offset": ("kappa_log", None),
        "kappa_1|animal_id_sigma": ("kappa_sigma", None),
    },
}


def in_bambi_names(kind, values):
    """``values`` (PyMC name -> array) under the names of the Bambi model."""
    return {name: np.asarray(values[theirs]) if k is None else np.asarray(values[theirs])[..., k]
            for name, (theirs, k) in PYMC_NAMES[kind].items()}


def joint_log_density(model):
    """Joint log density of a PyMC model as a function of its free variables
    on their own scale."""
    logp = model.compile_logp(jacobian=False)

    def evaluate(values):
        point = {}
        for rv in model.free_RVs:
            value = model.rvs_to_values[rv]
            transform = model.rvs_to_transforms[rv]
            x = np.asarray(values[rv.name], float)
            if transform is not None:
                x = transform.forward(x, *rv.owner.inputs).eval()
            point[value.name] = x
        return float(logp(point))
    return evaluate


def check_same_model(kind, model, df, *, n_points=3, seed=0):
    """Raise ``ValueError`` unless the Bambi ``model`` is the PyMC model that
    the saved fit was sampled from: the same free variables and the same joint
    log density at ``n_points`` draws from the prior."""
    import pymc as pm

    if not model.built:
        model.build()
    ours = model.backend.model
    theirs = {"bimodal": models.build_bimodal, "unimodal": models.build_unimodal}[kind](df)
    names = {rv.name for rv in ours.free_RVs}
    if names != set(PYMC_NAMES[kind]):
        raise ValueError(f"free variables differ: {sorted(names ^ set(PYMC_NAMES[kind]))}")
    free = [rv.name for rv in theirs.free_RVs]
    points = pm.draw([theirs[name] for name in free], draws=n_points, random_seed=seed)
    our_density, their_density = joint_log_density(ours), joint_log_density(theirs)
    for i in range(n_points):
        values = {name: draws[i] for name, draws in zip(free, points)}
        a, b = our_density(in_bambi_names(kind, values)), their_density(values)
        if not np.isclose(a, b, rtol=1e-9, atol=1e-6):
            raise ValueError(f"log density differs: {a} vs {b}")


def to_bambi(kind, idata, model):
    """The draws of a saved PyMC fit under the names, dimensions and
    coordinates of the Bambi ``model``.

    PyMC stores each locust's effect on the concentration and on the weight in
    units of the between-individual SD. Bambi stores the effect itself, so those
    are multiplied by the SD.
    """
    if not model.built:
        model.build()
    graph, post = model.backend.model, idata["posterior"]
    renamed = in_bambi_names(kind, {v: post[v].transpose("chain", "draw", ...).values
                                    for v, _ in PYMC_NAMES[kind].values()})
    coords = {"chain": post["chain"].values, "draw": post["draw"].values}
    draws = {}
    for name, values in renamed.items():
        if name.endswith("_offset"):
            name = name.removesuffix("_offset")
            values = values * renamed[f"{name}_sigma"][..., None]
        dims = graph.named_vars_to_dims.get(name, ())
        coords.update({dim: list(graph.coords[dim]) for dim in dims})
        draws[name] = (("chain", "draw", *dims), values)
    groups = {"posterior": xr.Dataset(draws, coords=coords, attrs=dict(post.attrs)),
              "sample_stats": idata["sample_stats"].to_dataset()}
    return xr.DataTree.from_dict(groups)


def load_fit(kind, model, df, fit_fn=None):
    """The fit of the notebook's Bambi ``model``, with the log-likelihood of
    every heading. ``kind`` is ``"bimodal"`` or ``"unimodal"``.

    By default these are the saved draws (:func:`to_bambi`), after
    :func:`check_same_model`. With ``UNWRAP_PY_FIT_CACHE=1``, ``fit_fn()``
    samples the model on a cache miss. The two components of the mixture are
    sorted by the population's direction in every draw.
    """
    check_same_model(kind, model, df)
    if cache.enabled():
        name = f"{fit.FITS[kind]}_bambi"
        idata = cache.load_or_fit(name, fit_fn, meta={**fit.meta(kind), "model": name},
                                      label=f"direction {kind} fit in Bambi ({name})",
                                      data=df[fit.FIT_COLUMNS])
    else:
        idata = to_bambi(kind, fit.load_pinned(kind, df=df), model)
    if kind == "bimodal":
        idata = sort_vonmises_mixture(idata)
    return graph_log_likelihood(idata, model)


def component_parameters(idata):
    """The mixture's parameters as the tables and figures read them: ``mu``,
    ``kappa`` and ``weights`` of the two components, for each locust and (with
    ``_pop``) for the population, and the spread between individuals. Names end in
    ``_sorted`` because the components of ``idata`` are sorted.

    A fit of the one-direction model gets ``mu`` and ``kappa`` of each locust,
    and the population's parameters.
    The result keeps the sampler statistics and the log-likelihood.
    """
    post = idata["posterior"]
    mixture = "mu2_Intercept" in post

    def draws(name):
        return post[name].transpose("chain", "draw", ...).values

    def per_individual(prefix):
        return draws(f"{prefix}Intercept")[..., None] + draws(f"{prefix}1|animal_id")

    def pair(function):
        return np.stack([function("", "kappa1_"), function("mu2_", "kappa2_")], axis=-1)

    if mixture:
        logit, logit_pop = per_individual("w_"), draws("w_Intercept")
        values = {
            "mu_pop_sorted": pair(lambda mu, kappa: wrap_pi(draws(f"{mu}Intercept"))),
            "mu_kappa_sorted": pair(lambda mu, kappa: draws(f"{mu}1|animal_id_kappa")),
            "mu_sorted": pair(lambda mu, kappa: wrap_pi(per_individual(mu))),
            "kappa_pop_sorted": pair(lambda mu, kappa: softplus(draws(f"{kappa}Intercept"))),
            "kappa_sigma_sorted": pair(lambda mu, kappa: draws(f"{kappa}1|animal_id_sigma")),
            "kappa_sorted": pair(lambda mu, kappa: softplus(per_individual(kappa))),
            "weights_pop_sorted": component_weights(logit_pop),
            "weights_sorted": component_weights(logit),
            "logit_sigma": draws("w_1|animal_id_sigma"),
        }
    else:
        values = {
            "mu_pop": wrap_pi(draws("Intercept")),
            "mu_kappa": draws("1|animal_id_kappa"),
            "mu": wrap_pi(per_individual("")),
            "kappa_log_pop": draws("kappa_Intercept"),
            "kappa_sigma": draws("kappa_1|animal_id_sigma"),
            "kappa": softplus(per_individual("kappa_")),
        }
    coords = {"chain": post["chain"].values, "draw": post["draw"].values}
    parameters = xr.Dataset(
        {name: (("chain", "draw", *[f"{name}_dim_{i}" for i in range(v.ndim - 2)]), v)
         for name, v in values.items()}, coords=coords)
    return xr.DataTree.from_dict(
        {"posterior": parameters,
         **{group: idata[group].to_dataset() for group in ("sample_stats", "log_likelihood")
            if group in idata.children}})


def component_weights(logit):
    """Mixture weights of both components, from the logit of component 1's."""
    from scipy.special import expit

    return np.stack([expit(logit), expit(-logit)], axis=-1)
