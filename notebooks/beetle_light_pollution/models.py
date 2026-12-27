"""The models of the beetle light-pollution study.

``beetle_light_pollution.ipynb``, ``fit.py`` and ``figures.py`` build the
models from here, so they cannot drift apart:

* :func:`treatment_model`: direction and concentration on ``Light``. With
  the light off each beetle has its own direction (circular uniform prior,
  no shared mean); with the light on each beetle's direction is a von Mises
  offset around a light-on population direction. Concentration has a
  baseline and a light response, each with per-beetle offsets;
* :func:`additive_offsets_model`: the earlier treatment model, whose
  light-on direction offset is the beetle's baseline offset plus an
  independent light offset. The mean resultant length between individuals with the
  light on, ``A(k_1) * A(k_Light)``, can never exceed the light-off ``A(k_1)``, so it
  cannot describe beetles converging on the lamp; kept for the comparison;
* :func:`pooled_offsets_model`: the light-off directions pooled too, around
  a light-off population direction; kept for the comparison;
* :func:`baseline_model`: no light term (each beetle keeps its own bearing
  and concentration).

Pooling the light-off directions too (a von Mises population per
condition) needs a tight offset hyperprior to sample, and that prior pulls
the light-off between-individual concentration up (mean resultant length 0.70 at the
population level against 0.24 across the fitted beetles); the unpooled light-off model samples cleanly and scores
better by leave-one-beetle-out ELPD (+8.5, SE 4.4; jgraving/unwrap#523).

All are returned unbuilt and unfitted (``fit.py`` samples or loads them).
"""
from __future__ import annotations

import bambi as bmb
import numpy as np

from unwrap.link.bambi import LINKS
from unwrap.link.numpy import inverse_softplus


#: Per-beetle direction offsets: von Mises around zero with a concentration
#: near 30 (strong shrinkage). The tight prior is needed: with
#: LogNormal(log 5, 1) the pooled per-condition fits fail (1,933 and 1,866
#: divergences, R-hat 1.55 and 1.50; jgraving/unwrap#523,
#: ``checks/direction_prior.py``).
def direction_offsets(median=30, sigma=0.5):
    return bmb.Prior("VonMises", mu=0,
                     kappa=bmb.Prior("LogNormal", mu=np.log(median), sigma=sigma))


#: A circular-uniform direction (von Mises with negligible concentration).
def uniform_direction():
    return bmb.Prior("VonMises", mu=0, kappa=1e-6)


def default_concentration_priors():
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
    ``on = Light``."""
    out = df.copy()
    out["off"] = 1 - out["Light"].astype(int)
    out["on"] = out["Light"].astype(int)
    return out


def treatment_priors():
    """Priors of the treatment model (Bambi names)."""
    return {
        # Light on: the population direction and each beetle's offset from it
        # (concentration on|Individual_kappa).
        "on": uniform_direction(),
        "on|Individual": direction_offsets(),
        # Light off: each beetle's own direction, unpooled.
        "off:Individual": uniform_direction(),
        "kappa": default_concentration_priors(),
    }


def treatment_model(df, *, concentration_priors=None, concentration_link="softplus"):
    """Direction and concentration on ``Light`` (von Mises, identity and
    softplus links): a free direction per beetle with the light off, and
    pooled per-beetle offsets around a population direction with it on.

    ``concentration_priors`` and ``concentration_link`` (``"log"``) replace
    the study's own for the check in ``checks/link.py``."""
    priors = treatment_priors()
    if concentration_priors is not None:
        priors["kappa"] = concentration_priors
    link = LINKS["softplus"] if concentration_link == "softplus" else concentration_link
    formula = bmb.Formula(
        "HeadingRadians ~ 0 + on + off:Individual + (0 + on|Individual)",
        "kappa ~ Light + (1 + Light|Individual)",
    )
    return bmb.Model(
        formula,
        with_condition_indicators(df),
        family="vonmises",
        priors=priors,
        link={"mu": "identity", "kappa": link},
        noncentered=False,
        center_predictors=False,
        dropna=True,
    )


def pooled_offsets_priors():
    """Priors of :func:`pooled_offsets_model` (Bambi names)."""
    return {
        "Intercept": uniform_direction(),
        "Light": bmb.Prior("VonMises", mu=0, kappa=2.0),
        # One direction offset per beetle and condition, each condition with
        # its own concentration (off|Individual_kappa, on|Individual_kappa):
        "off|Individual": direction_offsets(),
        "on|Individual": direction_offsets(),
        "kappa": default_concentration_priors(),
    }


def pooled_offsets_model(df):
    """The treatment model with the light-off directions pooled too: a
    direction offset per beetle and condition around the population direction
    of that condition, each condition with its own concentration. Kept for
    the comparison (jgraving/unwrap#523)."""
    formula = bmb.Formula(
        "HeadingRadians ~ Light + (0 + off|Individual) + (0 + on|Individual)",
        "kappa ~ Light + (1 + Light|Individual)",
    )
    return bmb.Model(
        formula,
        with_condition_indicators(df),
        family="vonmises",
        priors=pooled_offsets_priors(),
        link={"mu": "identity", "kappa": LINKS["softplus"]},
        noncentered=False,
        center_predictors=False,
        dropna=True,
    )


def additive_offsets_priors():
    """Priors of :func:`additive_offsets_model` (the earlier treatment model)."""
    return {
        "Intercept": uniform_direction(),
        "Light": bmb.Prior("VonMises", mu=0, kappa=2.0),
        "1|Individual": direction_offsets(),
        "Light|Individual": direction_offsets(),
        "kappa": default_concentration_priors(),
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
