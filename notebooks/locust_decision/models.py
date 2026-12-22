"""The two locust decision models of ``locust_decision.ipynb``.

The notebook builds its models here and prints this source, and
``figures.py`` rebuilds the same graphs to score the cached
draws, so the paper figure and the notebook cannot drift apart.

* ``build_bimodal``: a hierarchical two-component von Mises mixture per
  animal, components sorted by the wrapped population means so the
  labelling agrees across chains. Every sorted quantity ends in ``_sorted``
  and every label-dependent one in ``_unsorted``; only the sorted ones are
  checked for convergence (:func:`gated_parameters`) or reported;
* ``build_unimodal``: a hierarchical von Mises with one component per animal.

Both use the identity mean link (the individual means are stored wrapped to [-pi, pi) for
reporting only) and the softplus concentration link.
"""
from __future__ import annotations

import numpy as np
import pymc as pm
import pytensor.tensor as pt

from unwrap.link.pymc import circular_modulo

__all__ = ["build_bimodal", "build_unimodal", "build_models",
           "gated_parameters", "mixture_gate", "name_sorted"]

#: The bimodal model's sorted quantities, without their ``_sorted`` suffix.
SORTED = ("mu_pop", "mu_kappa", "mu", "kappa_pop", "kappa_sigma", "kappa",
          "weights_pop", "weights")
#: Parameters of the bimodal model that do not depend on the component
#: labels: swapping the components flips the sign of the weights' logits,
#: which leaves their between-animal SD unchanged.
LABEL_FREE = ("logit_sigma",)


def inverse_softplus(x):
    return pt.log(pt.exp(x) - 1)


def sort(x, sort_idx):
    """Reorder the last (component) axis; works for shape (2,) or (..., 2)."""
    return pt.take(x, sort_idx, axis=-1)


def _observations(df):
    directions = df["direction"].values
    individuals = df["animal_id"].values.astype(np.int32)
    return directions, individuals, df["animal_id"].nunique()


def build_bimodal(df):
    """Two von Mises components per animal (the notebook's cell 10 model)."""
    directions, individuals, n_ind = _observations(df)
    with pm.Model() as model:
        # Population means; the sort index comes once from the wrapped means,
        # so the component order is canonical on the circle even when chains
        # settle in different 2*pi classes of the unwrapped means.
        mu_pop_unsorted = pm.VonMises("mu_pop_unsorted", mu=0, kappa=1e-6, shape=(2,))
        sort_idx = pt.argsort(circular_modulo(mu_pop_unsorted))
        pm.Deterministic("mu_pop_sorted", sort(mu_pop_unsorted, sort_idx))
        # Concentration of the individual means around each population mean.
        mu_kappa_unsorted = pm.LogNormal("mu_kappa_unsorted", mu=np.log(30.0), sigma=0.1,
                                         shape=(2,))
        pm.Deterministic("mu_kappa_sorted", sort(mu_kappa_unsorted, sort_idx))
        # Individual means (identity link: the sum needs no wrapping).
        mu_unsorted = (pm.VonMises("mu_unsorted", mu=0, kappa=mu_kappa_unsorted,
                                   shape=(n_ind, 2)) + mu_pop_unsorted)
        eta_mu = sort(mu_unsorted, sort_idx)
        pm.Deterministic("mu_sorted", circular_modulo(eta_mu))
        # Population and individual concentration (softplus link).
        kappa_log_pop_unsorted = pm.Normal("kappa_log_pop_unsorted", mu=inverse_softplus(2.0),
                                           sigma=0.5, shape=(2,))
        pm.Deterministic("kappa_pop_sorted", sort(pt.softplus(kappa_log_pop_unsorted), sort_idx))
        kappa_sigma_unsorted = pm.HalfNormal("kappa_sigma_unsorted", sigma=1.5, shape=(2,))
        pm.Deterministic("kappa_sigma_sorted", sort(kappa_sigma_unsorted, sort_idx))
        kappa_log_unsorted = (pm.Normal("kappa_log_unsorted", mu=0, sigma=1.0, shape=(n_ind, 2))
                              * kappa_sigma_unsorted + kappa_log_pop_unsorted)
        kappa = pm.Deterministic("kappa_sorted", sort(pt.softplus(kappa_log_unsorted), sort_idx))
        # Mixture weights, sorted with the components.
        weights_logit_pop = pm.Normal("weights_logit_pop_unsorted", mu=0, sigma=0.5)
        weights_pop_unsorted = pm.math.sigmoid(pt.stack([weights_logit_pop, -weights_logit_pop]))
        pm.Deterministic("weights_pop_sorted", sort(weights_pop_unsorted, sort_idx))
        logit_sigma = pm.HalfNormal("logit_sigma", sigma=3.0)
        weights_logit = (pm.Normal("weights_logit_unsorted", mu=0, sigma=1.0, shape=(n_ind,))
                         * logit_sigma + weights_logit_pop)
        weights_unsorted = pm.math.sigmoid(pt.stack([weights_logit, -weights_logit], axis=-1))
        weights = pm.Deterministic("weights_sorted", sort(weights_unsorted, sort_idx))
        # Likelihood.
        components = pm.VonMises.dist(mu=eta_mu[individuals], kappa=kappa[individuals])
        pm.Mixture("directions_obs", w=weights[individuals], comp_dists=components,
                   observed=directions)
    return model


def gated_parameters(posterior):
    """Names of the bimodal model's parameters to check for convergence: the
    ``*_sorted`` ones and :data:`LABEL_FREE`.

    The two components are exchangeable, so chains can settle with them in
    either order, and the R-hat of a ``*_unsorted`` parameter measures which
    order each chain picked, not mixing. A variable that is neither sorted,
    unsorted nor label-free raises ``ValueError``, so that a new or renamed
    parameter cannot be checked, or skipped, by accident.
    """
    names = [str(v) for v in posterior.data_vars]
    unknown = [n for n in names
               if not n.endswith(("_sorted", "_unsorted")) and n not in LABEL_FREE]
    if unknown:
        raise ValueError("bimodal model variables without a _sorted or _unsorted suffix: "
                         f"{unknown}")
    missing = [n for n in [f"{v}_sorted" for v in SORTED] + list(LABEL_FREE) if n not in names]
    if missing:
        raise ValueError(f"bimodal model variables missing from the posterior: {missing}")
    return [n for n in names if not n.endswith("_unsorted")]


def mixture_gate(trace_bimodal, *, max_r_hat=1.01, min_ess_bulk=400):
    """The convergence gate of the mixture fit, on its identified quantities.

    Circular R-hat and ESS (``circ_diag="circular"``, the R twin's centred
    circular diagnostics on circular-mean-centred wrapped deviations) for the
    directions. Only the ``*_sorted`` quantities and the label-free
    ``logit_sigma`` are gated (:func:`gated_parameters`): the two
    components are exchangeable, so independent chains can settle with them
    in either order, and the R-hat of an ``*_unsorted`` parameter measures
    which order each chain picked, not mixing.

    Prints the evidence (number of gated quantities, worst R-hat and bulk
    ESS) and returns the quantities that fail.
    """
    from unwrap.circular import circular_summary

    names = gated_parameters(trace_bimodal.posterior)
    gated = circular_summary(trace_bimodal, var_names=names,
                             circ_var_names=["mu_pop_sorted", "mu_sorted"],
                             circ_diag="circular")
    failed = gated.loc[(gated["r_hat"] > max_r_hat) | (gated["ess_bulk"] < min_ess_bulk)]
    print(f"[gate] {len(gated)} identified quantities: "
          f"r_hat_max={gated['r_hat'].max():.4f} @{gated['r_hat'].idxmax()} "
          f"ess_bulk_min={gated['ess_bulk'].min():.0f} @{gated['ess_bulk'].idxmin()} "
          f"failed={len(failed)}")
    return failed


def name_sorted(idata):
    """``idata`` with the bimodal model's variables named as the model names
    them now.

    The saved fits were sampled when the sorted quantities had no suffix
    (``mu_pop`` for ``mu_pop_sorted``) and the population weight's logit had
    no ``_unsorted``. The draws are unchanged. Fits of other models, and fits
    that already have the new names, are returned as they are.
    """
    post = idata["posterior"]
    post = post.to_dataset() if hasattr(post, "to_dataset") else post
    if "mu_pop_unsorted" not in post or "mu_pop_sorted" in post:
        return idata
    names = {v: f"{v}_sorted" for v in SORTED}
    names["weights_logit_pop"] = "weights_logit_pop_unsorted"
    dims = {d: f"{names[v]}_dim_{d.rsplit('_', 1)[1]}" for v in names if v in post
            for d in post[v].dims if str(d).startswith(f"{v}_dim_")}
    out = idata.copy()
    out["posterior"] = type(idata["posterior"])(
        post.rename({k: v for k, v in {**names, **dims}.items() if k in post.variables or k in post.dims}))
    return out


def build_unimodal(df):
    """One von Mises per animal (the notebook's cell 14 model)."""
    directions, individuals, n_ind = _observations(df)
    with pm.Model() as model:
        mu_pop = pm.VonMises("mu_pop", mu=0.0, kappa=1e-6)
        mu_kappa = pm.LogNormal("mu_kappa", mu=np.log(30.0), sigma=0.1)
        mu_raw = pm.VonMises("mu_raw", mu=0.0, kappa=mu_kappa, shape=n_ind)
        eta_mu = mu_raw + mu_pop  # identity link; "mu" is wrapped for reporting
        pm.Deterministic("mu", circular_modulo(eta_mu))
        kappa_log_pop = pm.Normal("kappa_log_pop", mu=inverse_softplus(2.0), sigma=0.5)
        kappa_sigma = pm.HalfNormal("kappa_sigma", sigma=1.5)
        kappa_log = (pm.Normal("kappa_log", mu=0.0, sigma=1.0, shape=n_ind)
                     * kappa_sigma + kappa_log_pop)
        kappa = pm.Deterministic("kappa", pt.softplus(kappa_log))
        pm.VonMises("directions_obs", mu=eta_mu[individuals], kappa=kappa[individuals],
                    observed=directions)
    return model


def build_models(df):
    """Both models, ``(bimodal, unimodal)``."""
    return build_bimodal(df), build_unimodal(df)


def check_same_model(model, reference, *, n_points=3, seed=0):
    """Raise ``ValueError`` unless ``model`` is the same PyMC model as ``reference``.

    The notebook writes the mixture out; this checks it against the model the
    pinned fit was sampled from: the same free, observed and deterministic
    variables with the same shapes, and the same joint log density at the
    initial point and at ``n_points`` random points around it.
    """
    def names(m, kind):
        return sorted(v.name for v in getattr(m, kind))

    for kind in ("free_RVs", "observed_RVs", "deterministics"):
        if names(model, kind) != names(reference, kind):
            raise ValueError(f"{kind} differ: {names(model, kind)} vs {names(reference, kind)}")
    start = model.initial_point(random_seed=seed)
    ref_start = reference.initial_point(random_seed=seed)
    for name in start:
        if np.shape(start[name]) != np.shape(ref_start[name]):
            raise ValueError(f"{name} has shape {np.shape(start[name])}, "
                             f"expected {np.shape(ref_start[name])}")
    logp, ref_logp = model.compile_logp(), reference.compile_logp()
    rng = np.random.default_rng(seed)
    points = [start] + [{k: v + rng.normal(scale=0.3, size=np.shape(v)) for k, v in start.items()}
                        for _ in range(n_points)]
    for point in points:
        a, b = float(logp(point)), float(ref_logp(point))
        if not np.isclose(a, b, rtol=1e-9, atol=1e-6):
            raise ValueError(f"log density differs: {a} vs {b}")
