"""The three regressions of the periwinkle rotation example.

Each model regresses the heading on ``log_distance`` (log1p of the distance
moved); they differ only in how they treat the angle:

* ``vm_identity``: von Mises with the identity mean link (the likelihood is
  periodic in mu, so no wrapping link is needed) and a circular-uniform
  intercept prior;
* ``vm_tan2``: von Mises with the bounded 2arctan mean link,
  mu = 2 arctan(eta), which keeps mu inside (-pi, pi) and so depends on
  where the origin of the angles is;
* ``gaussian``: a Normal regression that treats the angles as linear.

The concentration of both von Mises models has no predictors, so it is a
single parameter with Bambi's default HalfStudentT prior and no
concentration link is involved (the house softplus link of AGENTS.md would
apply only to a regression on kappa). Every prior other than the identity-link intercept is a
Bambi default, as in the published figure. The models are returned unbuilt
and unfitted (``fit.py`` samples or loads them).
"""
from __future__ import annotations

import bambi as bmb
import numpy as np
from pytensor import tensor as pt

import unwrap  # noqa: F401  (registers the vonmises family for Bambi)
from unwrap.prior import CircularUniformPrior

#: model keys, in figure order
MODELS = ("vm_identity", "vm_tan2", "gaussian")
LABELS = {
    "vm_identity": "von Mises\n(identity)",
    "vm_tan2": "von Mises\n(2·arctan)",
    "gaussian": "Normal\n(identity)",
}
PREDICTOR = "log_distance"


# Bambi 0.21 dropped its ``tan_2`` von Mises link (and unwrap deliberately
# registers none), so the 2arctan link is built the way unwrap.link.bambi
# builds its own entries: NumPy link and inverse plus the PyTensor inverse.
def two_arctan_linkinv(eta):
    """eta -> mu."""
    return 2 * np.arctan(eta)


def two_arctan_link(mu):
    """mu -> eta."""
    return np.tan(mu / 2)


def two_arctan_linkinv_pytensor(eta):
    return 2 * pt.arctan(eta)


TWO_ARCTAN = bmb.Link(name="2arctan", link=two_arctan_link,
                      linkinv=two_arctan_linkinv, linkinv_backend=two_arctan_linkinv_pytensor)


def build(name, df, response):
    """The model ``name`` (one of :data:`MODELS`) of ``response`` on
    :data:`PREDICTOR`."""
    formula = bmb.Formula(f"{response} ~ {PREDICTOR}")
    if name == "vm_identity":
        return bmb.Model(formula, df, family="vonmises", link={"mu": "identity"},
                         priors={"Intercept": CircularUniformPrior()})
    if name == "vm_tan2":
        return bmb.Model(formula, df, family="vonmises", link={"mu": TWO_ARCTAN})
    if name == "gaussian":
        return bmb.Model(formula, df)
    raise ValueError(f"unknown model {name!r}; expected one of {MODELS}")


def mean_direction(name, intercept, slope, x):
    """The model's mean direction at predictor values ``x``.

    ``intercept`` and ``slope`` are posterior draws (any matching shape);
    the result has their shape plus a trailing axis over ``x``. Bambi stores
    the intercept for the uncentred predictor, so this is the linear
    predictor at the raw ``log_distance`` passed through the mean link.
    """
    eta = (np.asarray(intercept)[..., None]
           + np.asarray(slope)[..., None] * np.asarray(x, float))
    return two_arctan_linkinv(eta) if name == "vm_tan2" else eta


def model_table():
    """What varies between the three models: family, mean link and priors.

    Each regresses the heading on :data:`PREDICTOR`, and each is fitted in
    both frames (the recorded headings and the headings rotated by pi/2).
    """
    import pandas as pd

    return pd.DataFrame([
        {"model": "vm_identity", "family": "von Mises", "mean link": "identity",
         "priors": "circular-uniform intercept; Bambi defaults otherwise"},
        {"model": "vm_tan2", "family": "von Mises", "mean link": "2 arctan (bounded)",
         "priors": "Bambi defaults"},
        {"model": "gaussian", "family": "Normal", "mean link": "identity",
         "priors": "Bambi defaults (scaled to each frame's response)"},
    ])
