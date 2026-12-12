"""The models of the beetle light-pollution study.

``beetle_light_pollution.ipynb``, ``fit.py`` and ``figures.py`` build the
models from here, so they cannot drift apart:

* :func:`treatment_model`: direction and concentration on ``Light``, with a
  baseline and a light response per beetle;
* :func:`baseline_model`: the same model without any light term (each
  beetle keeps its own bearing and concentration).

Both are returned unbuilt and unfitted (``fit.py`` samples or loads them).
"""
from __future__ import annotations

import bambi as bmb
import numpy as np

from unwrap.link.bambi import LINKS
from unwrap.link.numpy import inverse_softplus


def treatment_priors():
    """Priors of the treatment model (Bambi names)."""
    return {
        # Fixed effects for mu:
        "Intercept": bmb.Prior("VonMises", mu=0, kappa=1e-6),
        "Light": bmb.Prior("VonMises", mu=0, kappa=2.0),
        # Individual-level effects for mu (high shrinkage):
        "1|Individual": bmb.Prior(
            "VonMises", mu=0, kappa=bmb.Prior("LogNormal", mu=np.log(30), sigma=0.5)
        ),
        "Light|Individual": bmb.Prior(
            "VonMises", mu=0, kappa=bmb.Prior("LogNormal", mu=np.log(30), sigma=0.5)
        ),
        # Priors for the kappa model:
        "kappa": {
            # Fixed effects for kappa:
            "Intercept": bmb.Prior("Normal", mu=inverse_softplus(5.0), sigma=1.0),
            "Light": bmb.Prior("Normal", mu=0, sigma=1.0),
            # Individual-level effects for kappa (non-centered; the
            # sigma * offset reparameterization removes the divergent
            # transitions of the centered fit):
            "1|Individual": bmb.Prior(
                "Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=1.0), noncentered=True
            ),
            "Light|Individual": bmb.Prior(
                "Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=1.0), noncentered=True
            ),
        },
    }


def treatment_model(df):
    """Direction and concentration with a population and a per-beetle
    baseline and light response (von Mises, identity and softplus links)."""
    formula = bmb.Formula(
        "HeadingRadians ~ Light + (1 + Light|Individual)",
        "kappa ~ Light + (1 + Light|Individual)",
    )
    return bmb.Model(
        formula,
        df,
        family="vonmises",
        priors=treatment_priors(),
        link={"mu": "identity", "kappa": LINKS["softplus"]},
        noncentered=False,
        center_predictors=False,
        dropna=True,
    )


def baseline_model(df):
    """The treatment model's priors without the light terms."""
    formula = bmb.Formula(
        "HeadingRadians ~ 1 + (1|Individual)",
        "kappa ~ 1 + (1|Individual)",
    )
    treat = treatment_priors()
    priors = {
        "Intercept": treat["Intercept"],
        "1|Individual": treat["1|Individual"],
        "kappa": {
            "Intercept": treat["kappa"]["Intercept"],
            "1|Individual": treat["kappa"]["1|Individual"],
        },
    }
    return bmb.Model(
        formula,
        df,
        family="vonmises",
        priors=priors,
        link={"mu": "identity", "kappa": LINKS["softplus"]},
        noncentered=False,
        center_predictors=False,
        dropna=True,
    )
