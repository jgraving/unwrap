"""The models of the locust marching study.

``locust_marching.ipynb``, ``fit.py`` and ``figures.py`` build the
models from here, so they cannot drift apart:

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
    "t_density": (0.5 * np.pi, 2.0),
    "t_order": (0.5 * np.pi, 2.0),
    "t_density:t_order": (0.25 * np.pi, 2.0),
}
#: Scale of the HalfNormal prior on the between-animal SD of the
#: concentration intercepts.
SIGMA_PRIOR = 2.0
#: The concentration priors, recorded in the metadata of every fit. Until
#: jgraving/unwrap#563 the slopes had Normal(0, 0.6) priors (interaction 0.4)
#: and the SD a Normal(0.54, 0.3) one, which lay far below their posteriors.
KAPPA_PRIORS = (f"slopes Normal(0, {SLOPE_PRIORS['t_order'][1]:g}), interaction "
                f"Normal(0, {SLOPE_PRIORS['t_density:t_order'][1]:g}), "
                f"between-animal SD HalfNormal({SIGMA_PRIOR:g})")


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
    mu_priors = {"Intercept": bmb.Prior("VonMises", mu=0.0, kappa=3.0)}
    k_priors = {
        "Intercept": bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=0.5),
        "1|animal_id": bmb.Prior(
            "Normal", mu=0.0,
            sigma=bmb.Prior("HalfNormal", sigma=SIGMA_PRIOR)),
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


def candidate_table():
    """What varies between the candidates: one row per model.

    Every candidate uses the same right-hand side in the direction and the
    concentration submodel, and adds a concentration random intercept per
    individual (``1 | animal_id``); the table lists the population terms and
    their slope priors (direction, concentration; ``SLOPE_PRIORS``).
    """
    import pandas as pd

    rows = []
    for name, rhs in MODELS:
        terms = _terms(rhs)
        rows.append({
            "model": name,
            "population terms (mu and kappa)": rhs or "intercept only",
            "slope priors (mu; kappa)": "; ".join(
                f"{t}: N(0, {SLOPE_PRIORS[t][0]:.3g}); N(0, {SLOPE_PRIORS[t][1]:.3g})"
                for t in terms) or "-",
        })
    return pd.DataFrame(rows)
