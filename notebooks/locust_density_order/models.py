"""The models of the locust density-order study.

``locust_density_order.ipynb``, ``fit.py`` and ``figures.py`` build the
models from here, so they cannot drift apart:

* :func:`screening_model`: one circular observation per animal (its mean
  step direction), ``mu`` and ``kappa`` on ``t_density * t_order``;
* :func:`hierarchical_model`: the step-level hierarchical model with a
  concentration random intercept per animal, for each of the five
  candidate right-hand sides in :data:`MODELS` (the final fit is the
  ``t_density * t_order`` one).
"""
from __future__ import annotations

from math import pi

import bambi as bmb
import numpy as np

from unwrap.link import BAMBI_LINKS, inverse_softplus
from unwrap.link.bambi import softplus


def screening_model(screen_df):
    """Individual-level screening model: mu and kappa both depend on the
    interaction of the two predictors (uncentered, no random effects);
    links and priors from unwrap."""
    formula = bmb.Formula("y ~ t_density * t_order",
                          "kappa ~ t_density * t_order")

    priors = {
        # mu parameters (circular)
        "Intercept":  bmb.Prior("VonMises", mu=0.0, kappa=1e-6),                      # U(-pi, pi]
        "t_density": bmb.Prior("Normal", mu=0.0, sigma=0.5*pi),   # slope priors on mu
        "t_order":   bmb.Prior("Normal", mu=0.0, sigma=0.5*pi),
        "t_density:t_order": bmb.Prior("Normal", mu=0.0, sigma=0.5*pi),

        # kappa parameters (on pre-link scale)
        "kappa": {
            "Intercept": bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=1.0),  # baseline kappa=1
            "t_density": bmb.Prior("Normal", mu=0.0, sigma=1.0),
            "t_order":   bmb.Prior("Normal", mu=0.0, sigma=1.0),
            "t_density:t_order":   bmb.Prior("Normal", mu=0.0, sigma=1.0),
        },
    }

    return bmb.Model(
        formula=formula,
        data=screen_df,
        family="vonmises",
        priors=priors,
        link={"mu": "identity", "kappa": softplus},
        center_predictors=False,
    )


#: Candidate specifications: (name, right-hand side). Each uses its terms
#: in both the direction and the concentration submodel.
MODELS = [
    ("Intercept-only", ""),
    ("Density", "t_density"),
    ("Order", "t_order"),
    ("Density + Order", "t_density + t_order"),
    ("Density × Order", "t_density * t_order"),
]

#: Slope priors (direction, concentration) of each population-level term.
SLOPE_PRIORS = {
    "t_density": (0.5 * np.pi, 0.6),
    "t_order": (0.5 * np.pi, 0.6),
    "t_density:t_order": (0.25 * np.pi, 0.4),
}

def _terms(rhs):
    terms = [t.strip() for t in rhs.split("+") if t.strip()]
    out = []
    for t in terms:
        if "*" in t:
            a, b = [x.strip() for x in t.split("*")]
            out += [a, b, f"{a}:{b}"]
        else:
            out.append(t)
    return out


def hierarchical_model(df, rhs="t_density * t_order"):
    """The step-level hierarchical model: population direction and
    concentration on ``rhs``, plus a concentration random intercept per
    individual (``1 | animal_id``). Priors as described in the notebook."""
    from pymc.distributions.transforms import LogExpM1

    mu_priors = {"Intercept": bmb.Prior("VonMises", mu=0.0, kappa=3.0)}
    k_priors = {
        "Intercept": bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=0.5),
        "1|animal_id": bmb.Prior(
            "Normal", mu=0.0,
            sigma=bmb.Prior("Normal", mu=inverse_softplus(1.0), sigma=0.3,
                            transform=LogExpM1())),
    }
    for term in _terms(rhs):
        s_mu, s_k = SLOPE_PRIORS[term]
        mu_priors[term] = bmb.Prior("Normal", mu=0.0, sigma=s_mu)
        k_priors[term] = bmb.Prior("Normal", mu=0.0, sigma=s_k)
    rhs = rhs or "1"
    model = bmb.Model(
        formula=bmb.Formula(f"y ~ {rhs}", f"kappa ~ {rhs} + (1 | animal_id)"),
        data=df,
        family="vonmises",
        priors={**mu_priors, "kappa": k_priors},
        link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
        center_predictors=True,
        categorical="animal_id",
        dropna=True,
    )
    model.build()
    return model
