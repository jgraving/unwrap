"""The models of the locust marching study.

``locust_marching.ipynb``, ``fit.py`` and ``figures.py`` build the
models from here, so they cannot drift apart:

* :func:`mean_direction_model`: one mean direction per animal, so the
  concentration is how closely the animals agree with each other;
* :func:`hierarchical_model`: the step-level hierarchical model with a
  concentration random intercept per animal, for each of the five
  candidate right-hand sides in :data:`MODELS` (the final fit is the
  ``t_density * t_order`` one). Animals under one stimulus share a mean
  direction, so the concentration mixes how concentrated an animal's
  headings are with how closely the animals agree;
* :func:`individual_direction_model`: the same with a mean direction for
  each animal, still a Bambi formula, and one agreement between the animals'
  mean directions for all stimuli or one for each order level;
* :func:`own_direction_model`: the full model in PyMC, in which the
  agreement depends on density and order like the concentration does.
"""
from __future__ import annotations

from math import pi

import bambi as bmb
import numpy as np
import pandas as pd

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


#: The priors of the agreement between animals in :func:`own_direction_model`,
#: recorded in the metadata of its fits.
AGREEMENT_PRIORS = ("intercept Normal(inverse_softplus(2), 1), slopes and interaction "
                    f"Normal(0, {SLOPE_PRIORS['t_order'][1]:g})")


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


def mean_direction_model(means):
    """Density x order on the direction and concentration of one mean
    direction per animal (``posthoc.mean_direction_table``). There is one
    observation per animal, so there are no random effects."""
    mu_priors = {"Intercept": bmb.Prior("VonMises", mu=0.0, kappa=3.0)}
    k_priors = {"Intercept": bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=1.0)}
    for term, (s_mu, s_k) in SLOPE_PRIORS.items():
        mu_priors[term] = bmb.Prior("Normal", mu=0.0, sigma=s_mu)
        k_priors[term] = bmb.Prior("Normal", mu=0.0, sigma=s_k)
    model = bmb.Model(
        bmb.Formula("y ~ t_density * t_order", "kappa ~ t_density * t_order"),
        data=means,
        family="vonmises",
        priors={**mu_priors, "kappa": k_priors},
        link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
        center_predictors=True,
    )
    model.build()
    return model


#: Scale of the HalfNormal prior on the agreement ``kappa_mu`` of
#: :func:`individual_direction_model`.
AGREEMENT_SCALE = 5.0


def order_groups(df):
    """``df`` with the columns that give each order level its own group-level
    term: for level ``j``, ``is_Lj`` is 1 for the animals tested at that level
    and 0 for the others, and ``locust_Lj`` holds the animal, or ``none`` for
    the others. Each animal was tested at one level, so ``(0 + is_Lj |
    locust_Lj)`` adds one offset for each animal and no empty ones except
    ``none``. Returns ``(df, levels)``."""
    order = df["t_order"].round(6)
    levels = [f"L{j}" for j in range(order.nunique())]
    code = np.searchsorted(np.unique(order), order)
    df = df.copy()
    for j, level in enumerate(levels):
        here = code == j
        df[f"is_{level}"] = here.astype(float)
        df[f"locust_{level}"] = pd.Categorical(
            np.where(here, df["animal_id"].astype(str), "none"))
    return df, levels


def individual_direction_model(df, by_order=False):
    """The step-level Bambi model with a mean direction for each animal::

        y     ~ 0 + (1 | animal_id)
        kappa ~ t_density * t_order + (1 | animal_id)

    The group-level term of ``y`` has a von Mises prior, so the animals' mean
    directions come from vonMises(mu, kappa_mu), with ``mu`` the population
    mean direction and ``kappa_mu`` how closely they agree. There is one
    ``kappa_mu`` for all stimuli, because a formula cannot put predictors on
    the concentration of a group-level effect.

    ``by_order=True`` uses one term per order level (:func:`order_groups`)
    instead, so each level has its own ``kappa_mu``. The population mean
    direction is then the march direction, 0.

    The formula has no intercept for ``y``. With one, the intercept and the
    mean of the animals' offsets can shift against each other, and the fits
    failed the gate (R-hat 1.036, bulk ESS 226)."""
    terms = _terms("t_density * t_order")
    agreement = bmb.Prior("HalfNormal", sigma=AGREEMENT_SCALE)
    if by_order:
        df, levels = order_groups(df)
        groups = [f"is_{v}|locust_{v}" for v in levels]
        rhs = "0 + " + " + ".join(f"(0 + is_{v} | locust_{v})" for v in levels)
        direction = {g: bmb.Prior("VonMises", mu=0.0, kappa=agreement) for g in groups}
    else:
        levels, rhs = [], "0 + (1 | animal_id)"
        direction = {"1|animal_id": bmb.Prior(
            "VonMises", mu=bmb.Prior("VonMises", mu=0.0, kappa=3.0), kappa=agreement)}
    model = bmb.Model(
        bmb.Formula(f"y ~ {rhs}", "kappa ~ t_density * t_order + (1 | animal_id)"),
        data=df,
        family="vonmises",
        priors={**direction, "kappa": {
            "Intercept": bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=0.5),
            **{t: bmb.Prior("Normal", mu=0.0, sigma=SLOPE_PRIORS[t][1]) for t in terms},
            "1|animal_id": bmb.Prior(
                "Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=SIGMA_PRIOR),
                noncentered=True)}},
        link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
        center_predictors=True,
        noncentered=False,  # Bambi has no non-centred form of a von Mises prior
        categorical=["animal_id", *(f"locust_{v}" for v in levels)],
        dropna=True,
    )
    model.build()
    return model


#: The predictors of :func:`own_direction_model`, in the order of its slopes.
TERMS = ["t_density", "t_order", "t_density:t_order"]


def animal_predictors(df, terms=TERMS):
    """One row per animal with its predictors ``terms``, centred on their means over
    the steps, as Bambi centres them in :func:`hierarchical_model`."""
    x = df.groupby("animal_id", observed=True)[["t_density", "t_order"]].first()
    x["t_density:t_order"] = x["t_density"] * x["t_order"]
    n = df.groupby("animal_id", observed=True).size()
    return x[list(terms)] - np.average(x[list(terms)], axis=0, weights=n)


def own_direction_model(df, rhs="t_density * t_order", integrate=False):
    """The step-level model with a direction of its own for each animal::

        direction_i ~ vonMises(mu, kappa_mu(x_i))
        y_it        ~ vonMises(direction_i, kappa_i)

    ``kappa_i`` is how concentrated animal ``i``'s headings are around its own
    mean direction and ``kappa_mu`` how closely the animals' mean directions
    agree. Both depend on ``rhs``, one of the
    right-hand sides in :data:`MODELS`. A Bambi formula cannot put predictors on the
    concentration of a group-level effect, so this one is written in PyMC.

    ``integrate=False`` samples every animal's direction. The study reports
    this version. ``integrate=True`` is a faster way to fit the same model:
    the directions integrate out exactly. With ``C`` and ``S`` the sums of the
    cosines and sines of an animal's ``n`` headings, the likelihood of all its
    headings is

        I0(|kappa (C, S) + kappa_mu (cos mu, sin mu)|)
        / ((2 pi I0(kappa))^n I0(kappa_mu)),

    so there is one term per animal instead of one per heading. The other
    parameters keep their names, and ``posthoc.own_directions`` draws the
    directions afterwards."""
    import pymc as pm
    import pytensor.tensor as pt

    terms = _terms(rhs)
    X = animal_predictors(df, terms)
    animal = X.index.get_indexer(df["animal_id"])

    def effect(name):
        if not terms:
            return 0.0
        slope = pm.Normal(f"{name}_slope", 0.0, SLOPE_PRIORS["t_order"][1], dims="term")
        return pt.dot(X.to_numpy(), slope)

    def log_i0(x):
        return pt.log(pt.ive(0, x)) + x

    with pm.Model(coords={"locust": X.index.astype(str), "term": terms}) as model:
        # how concentrated each animal's headings are around its own mean direction
        kappa_intercept = pm.Normal("kappa_intercept", inverse_softplus(2.0), 0.5)
        eta = kappa_intercept + effect("kappa")
        sigma = pm.HalfNormal("sigma", SIGMA_PRIOR)
        z = pm.Normal("z", 0.0, 1.0, dims="locust")
        kappa = pt.softplus(eta + sigma * z)

        # how closely the animals' directions agree
        kmu_intercept = pm.Normal("kmu_intercept", inverse_softplus(2.0), 1.0)
        kappa_mu = pt.softplus(kmu_intercept + effect("kmu"))

        mu = pm.VonMises("mu", 0.0, 3.0)
        if integrate:
            n = np.bincount(animal)
            C, S = (np.bincount(animal, f(df["y"])) for f in (np.cos, np.sin))
            length = pt.sqrt((kappa * C + kappa_mu * pt.cos(mu)) ** 2
                             + (kappa * S + kappa_mu * pt.sin(mu)) ** 2 + 1e-12)
            pm.Potential("headings", log_i0(length) - log_i0(kappa_mu)
                         - n * (log_i0(kappa) + np.log(2 * np.pi)))
        else:
            direction = pm.VonMises("direction", mu, kappa_mu, dims="locust")
            pm.VonMises("y", direction[animal], kappa[animal], observed=df["y"].to_numpy())
    return model


def candidate_table():
    """What varies between the candidates: one row per model.

    Every candidate uses the same right-hand side in the direction and the
    concentration submodel, and adds a concentration random intercept per
    individual (``1 | animal_id``); the table lists the population terms and
    their slope priors (direction, concentration; ``SLOPE_PRIORS``).
    """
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
