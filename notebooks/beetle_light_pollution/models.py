"""The models of the beetle light-pollution study.

``beetle_light_pollution.ipynb``, ``fit.py`` and ``figures.py`` build the
models from here, so they cannot drift apart:

* :func:`treatment_model`: direction and concentration on ``Light``. Each
  beetle has its own direction offset in each condition, from a von Mises
  population with its own concentration per condition, and a baseline and
  a light response in concentration;
* :func:`additive_offsets_model`: the earlier treatment model, whose
  light-on direction offset is the beetle's baseline offset plus an
  independent light offset. Its between-beetle agreement with the light on,
  ``A(k_1) * A(k_Light)``, can never exceed the light-off ``A(k_1)``, so it
  cannot describe beetles converging on the lamp; kept for the comparison;
* :func:`baseline_model`: no light term (each beetle keeps its own bearing
  and concentration).

Both are returned unbuilt and unfitted (``fit.py`` samples or loads them).
"""
from __future__ import annotations

import bambi as bmb
import numpy as np

from unwrap.link.bambi import LINKS
from unwrap.link.numpy import inverse_softplus


#: Per-beetle direction offsets: von Mises around zero with a concentration
#: near 30 (strong shrinkage). The tight prior is needed: with
#: LogNormal(log 5, 1) the per-condition fit fails (1,933 divergences, R-hat
#: 1.55; jgraving/unwrap#523).
def _direction_offsets():
    return bmb.Prior("VonMises", mu=0,
                     kappa=bmb.Prior("LogNormal", mu=np.log(30), sigma=0.5))


def _concentration_priors():
    return {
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
    }


def with_condition_indicators(df):
    """``df`` with the condition indicators ``off = 1 - Light`` and
    ``on = Light`` that select each per-condition direction offset."""
    out = df.copy()
    out["off"] = 1 - out["Light"].astype(int)
    out["on"] = out["Light"].astype(int)
    return out


def treatment_priors():
    """Priors of the treatment model (Bambi names)."""
    return {
        # Fixed effects for mu:
        "Intercept": bmb.Prior("VonMises", mu=0, kappa=1e-6),
        "Light": bmb.Prior("VonMises", mu=0, kappa=2.0),
        # One direction offset per beetle and condition, each condition with
        # its own concentration (off|Individual_kappa, on|Individual_kappa):
        "off|Individual": _direction_offsets(),
        "on|Individual": _direction_offsets(),
        "kappa": _concentration_priors(),
    }


def treatment_model(df):
    """Direction and concentration on ``Light`` (von Mises, identity and
    softplus links), with a direction offset per beetle and condition."""
    formula = bmb.Formula(
        "HeadingRadians ~ Light + (0 + off|Individual) + (0 + on|Individual)",
        "kappa ~ Light + (1 + Light|Individual)",
    )
    return bmb.Model(
        formula,
        with_condition_indicators(df),
        family="vonmises",
        priors=treatment_priors(),
        link={"mu": "identity", "kappa": LINKS["softplus"]},
        noncentered=False,
        center_predictors=False,
        dropna=True,
    )


def additive_offsets_priors():
    """Priors of :func:`additive_offsets_model` (the earlier treatment model)."""
    return {
        "Intercept": bmb.Prior("VonMises", mu=0, kappa=1e-6),
        "Light": bmb.Prior("VonMises", mu=0, kappa=2.0),
        "1|Individual": _direction_offsets(),
        "Light|Individual": _direction_offsets(),
        "kappa": _concentration_priors(),
    }


def additive_offsets_model(df):
    """The earlier treatment model: a baseline direction offset per beetle
    plus an independent light offset with the light on."""
    formula = bmb.Formula(
        "HeadingRadians ~ Light + (1 + Light|Individual)",
        "kappa ~ Light + (1 + Light|Individual)",
    )
    return bmb.Model(
        formula,
        df,
        family="vonmises",
        priors=additive_offsets_priors(),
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
    treat = additive_offsets_priors()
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
