"""The two locust decision models of ``locust_decision.ipynb``.

The published fits were sampled from these PyMC models, and ``figures.py``
rebuilds them to score the saved draws. The notebook writes the same models in
Bambi, and ``bambi_fit.py`` checks that they are the same before it loads a fit.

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
           "convergence", "gated_parameters", "mixture_gate", "name_sorted",
           "one_direction_gate"]

#: The bimodal model's sorted quantities, without their ``_sorted`` suffix.
SORTED = ("mu_pop", "mu_kappa", "mu", "kappa_pop", "kappa_sigma", "kappa",
          "weights_pop", "weights")
#: Prior SD of the log concentration of the locusts' directions around the
#: population's. Both models converge with 0.3 at the study's seed, but the
#: one-direction model only just (it misses R-hat 1.01 at one of four seeds).
#: With 0.1 that model does not converge (R-hat 1.54), and with 0.5 both
#: narrowly miss the sampling checks (``checks/direction_prior.py``).
DIRECTION_SD = 0.3
#: The same prior, as it is recorded with a fit.
DIRECTION_PRIOR = f"concentration of the individual directions LogNormal(log(30), {DIRECTION_SD})"

#: Parameters of the bimodal model that do not depend on the component
#: labels: swapping the components flips the sign of the weights' logits,
#: which leaves their between-animal SD unchanged.
LABEL_FREE = ("logit_sigma",)


def inverse_softplus(x):
    return pt.log(pt.exp(x) - 1)


def sort(x, sort_idx):
    """Reorder the last (component) axis; works for shape (2,) or (..., 2)."""
    return pt.take(x, sort_idx, axis=-1)


def observations(df):
    directions = df["direction"].values
    individuals = df["animal_id"].values.astype(np.int32)
    return directions, individuals, df["animal_id"].nunique()


def build_bimodal(df):
    """Two von Mises components per animal (``locust_direction_bimodal``)."""
    directions, individuals, n_ind = observations(df)
    with pm.Model() as model:
        # Population means; the sort index comes once from the wrapped means,
        # so the component order is canonical on the circle even when chains
        # settle in different 2*pi classes of the unwrapped means.
        mu_pop_unsorted = pm.VonMises("mu_pop_unsorted", mu=0, kappa=1e-6, shape=(2,))
        sort_idx = pt.argsort(circular_modulo(mu_pop_unsorted))
        pm.Deterministic("mu_pop_sorted", sort(mu_pop_unsorted, sort_idx))
        # Concentration of the individual means around each population mean.
        mu_kappa_unsorted = pm.LogNormal("mu_kappa_unsorted", mu=np.log(30.0), sigma=DIRECTION_SD,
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


def convergence(idata, kind="bimodal", *, max_r_hat=1.01, min_ess=400):
    """:func:`unwrap.diagnostics.check_convergence` of a fit of ``kind``
    (``"bimodal"`` or ``"unimodal"``): R-hat, bulk and tail ESS and
    divergences, with the directions measured on the circle. The mixture is
    checked on :func:`gated_parameters`, the one-direction model on every
    parameter."""
    from unwrap.diagnostics import check_convergence

    if kind == "bimodal":
        angles, names = ["mu_pop_sorted", "mu_sorted"], gated_parameters(idata.posterior)
    else:
        angles = [v for v in ("mu_pop", "mu_raw", "mu") if v in idata.posterior]
        names = None
    return check_convergence(idata, angles, var_names=names, max_rhat=max_r_hat,
                             min_ess=min_ess)


def mixture_gate(trace_bimodal, *, max_r_hat=1.01, min_ess=400):
    """The convergence gate of the mixture fit, on its identified quantities.

    Circular R-hat and ESS for the directions. Only the ``*_sorted`` quantities and the label-free
    ``logit_sigma`` are gated (:func:`gated_parameters`): the two
    components are exchangeable, so independent chains can settle with them
    in either order, and the R-hat of an ``*_unsorted`` parameter measures
    which order each chain picked, not mixing.

    Prints the check and returns the quantities that fail.
    """
    check = convergence(trace_bimodal, max_r_hat=max_r_hat, min_ess=min_ess)
    print(check)
    return check.failed


def one_direction_gate(trace_unimodal, *, max_r_hat=1.01, min_ess=400):
    """The convergence gate of the one-direction fit, on every parameter.
    Prints the check and returns the quantities that fail."""
    check = convergence(trace_unimodal, "unimodal", max_r_hat=max_r_hat, min_ess=min_ess)
    print(check)
    return check.failed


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
    """One von Mises per animal (``locust_direction_unimodal``)."""
    directions, individuals, n_ind = observations(df)
    with pm.Model() as model:
        mu_pop = pm.VonMises("mu_pop", mu=0.0, kappa=1e-6)
        mu_kappa = pm.LogNormal("mu_kappa", mu=np.log(30.0), sigma=DIRECTION_SD)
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
