"""Development check (jgraving/unwrap#523): parameterisations of the
per-condition direction offsets that do not pull the light-off agreement up.

* ``cell``: cell means, ``0 + off + on`` population directions (each
  circular uniform) with per-condition offsets, so the light-on direction
  no longer depends on a poorly identified light-off one;
* ``cell_weak``: ``cell`` with the weak LogNormal(log 5, 1) offset
  hyperprior (one change from ``cell``);
* ``free_off``: no pooling with the light off (a circular-uniform direction
  per beetle) and the light-on offsets pooled around a light-on population
  direction.

Concentration is the treatment model's in all three.
"""
from __future__ import annotations

import bambi as bmb
import numpy as np

from unwrap.link.bambi import LINKS

from . import models

UNIFORM = dict(mu=0, kappa=1e-6)
VARIANTS = ("cell", "cell_weak", "free_off")


def _offsets(log_median, sigma):
    return bmb.Prior("VonMises", mu=0, kappa=bmb.Prior("LogNormal", mu=log_median, sigma=sigma))


def build(name, df):
    kappa = models._concentration_priors()
    if name in ("cell", "cell_weak"):
        lm, sd = (np.log(30), 0.5) if name == "cell" else (np.log(5), 1.0)
        mu = "HeadingRadians ~ 0 + off + on + (0 + off|Individual) + (0 + on|Individual)"
        priors = {"off": bmb.Prior("VonMises", **UNIFORM), "on": bmb.Prior("VonMises", **UNIFORM),
                  "off|Individual": _offsets(lm, sd), "on|Individual": _offsets(lm, sd)}
    elif name == "free_off":
        mu = "HeadingRadians ~ 0 + on + off:Individual + (0 + on|Individual)"
        priors = {"on": bmb.Prior("VonMises", **UNIFORM),
                  "off:Individual": bmb.Prior("VonMises", **UNIFORM),
                  "on|Individual": _offsets(np.log(30), 0.5)}
    else:
        raise ValueError(name)
    priors["kappa"] = kappa
    return bmb.Model(bmb.Formula(mu, "kappa ~ Light + (1 + Light|Individual)"),
                     models.with_condition_indicators(df), family="vonmises", priors=priors,
                     link={"mu": "identity", "kappa": LINKS["softplus"]},
                     noncentered=False, center_predictors=False, dropna=True)
