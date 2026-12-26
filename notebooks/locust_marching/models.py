"""The models of the locust marching study.

``locust_marching.ipynb``, ``fit.py`` and ``figures.py`` build the
models from here, so they cannot drift apart:

* :func:`mean_direction_model`: one mean direction per animal, so its
  concentration is the between-animal concentration;
* :func:`individual_direction_model`: every step, with a mean direction and
  a concentration for each animal, as a Bambi formula. The between-animal
  concentration, ``kappa_mu``, is one value for all stimuli or one for each
  order level;
* :func:`direction_agreement_model`: the full model in PyMC, in which the
  between-animal concentration depends on density and order like the
  within-animal concentration does, for each of the five right-hand sides in :data:`MODELS`.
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

#: Slope priors (direction, concentration) of each population-level term of
#: :func:`mean_direction_model`, with the softplus link on the concentration.
#: :func:`direction_agreement_model` has the same priors on ``kappa_mu``.
SLOPE_PRIORS = {
    "t_density": (0.5 * np.pi, 2.0),
    "t_order": (0.5 * np.pi, 2.0),
    "t_density:t_order": (0.25 * np.pi, 2.0),
}
#: ``kappa``, how concentrated an animal's headings are around its own mean
#: direction, has a log link in the models of every heading. Held-out animals
#: are predicted better than with softplus (jgraving/unwrap#578), while the
#: concentration ``kappa_mu`` between animals is described better by softplus.
#: Priors on the log scale: SD of the intercept, which is centred on log(2),
#: SD of the slopes and interaction, and scale of the HalfNormal prior on the
#: between-animal SD.
KAPPA_INTERCEPT_SD, KAPPA_SLOPE_SD, SIGMA_PRIOR = 0.5, 1.0, 1.0
#: The concentration priors, recorded in the metadata of every fit: of the
#: models of every heading, and of :func:`mean_direction_model`.
KAPPA_PRIORS = (f"log link, intercept Normal(log(2), {KAPPA_INTERCEPT_SD:g}), slopes and "
                f"interaction Normal(0, {KAPPA_SLOPE_SD:g}), "
                f"between-animal SD HalfNormal({SIGMA_PRIOR:g})")
MEAN_DIRECTION_PRIORS = (f"slopes Normal(0, {SLOPE_PRIORS['t_order'][1]:g}), interaction "
                         f"Normal(0, {SLOPE_PRIORS['t_density:t_order'][1]:g})")


#: The priors of the between-animal concentration in :func:`direction_agreement_model`,
#: recorded in the metadata of its fits.
AGREEMENT_PRIORS = ("intercept Normal(inverse_softplus(2), 1), slopes and interaction "
                    f"Normal(0, {SLOPE_PRIORS['t_order'][1]:g})")


def formula_terms(rhs):
    terms = [t.strip() for t in rhs.split("+") if t.strip()]
    out = []
    for t in terms:
        if "*" in t:
            a, b = [x.strip() for x in t.split("*")]
            out += [a, b, f"{a}:{b}"]
        else:
            out.append(t)
    return out


def mean_direction_model(means):
    """Density x order on the direction and concentration of one mean
    direction per animal (``data.mean_direction_table``). There is one
    observation per animal, so there are no individual-level effects."""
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


#: Scale of the HalfNormal prior on the between-animal concentration of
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


def individual_direction_model(df, by_order=False, centred=False):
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
    failed the gate (R-hat 1.036, bulk ESS 226).

    ``centred=True`` samples the animals' offsets on ``kappa`` directly
    instead of standardized (``parameterization_tests.py``)."""
    terms = formula_terms("t_density * t_order")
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
            "Intercept": bmb.Prior("Normal", mu=np.log(2.0), sigma=KAPPA_INTERCEPT_SD),
            **{t: bmb.Prior("Normal", mu=0.0, sigma=KAPPA_SLOPE_SD) for t in terms},
            "1|animal_id": bmb.Prior(
                "Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=SIGMA_PRIOR),
                noncentered=not centred)}},
        link={"mu": "identity", "kappa": "log"},
        center_predictors=True,
        noncentered=False,  # Bambi has no non-centred form of a von Mises prior
        categorical=["animal_id", *(f"locust_{v}" for v in levels)],
        dropna=True,
    )
    model.build()
    return model


#: The predictors of :func:`direction_agreement_model`, in the order of its slopes.
TERMS = ["t_density", "t_order", "t_density:t_order"]


def animal_predictors(df, terms=TERMS):
    """One row per animal with its predictors ``terms``, centred on their means over
    the steps, as Bambi centres them."""
    x = df.groupby("animal_id", observed=True)[["t_density", "t_order"]].first()
    x["t_density:t_order"] = x["t_density"] * x["t_order"]
    n = df.groupby("animal_id", observed=True).size()
    return x[list(terms)] - np.average(x[list(terms)], axis=0, weights=n)


def direction_agreement_model(df, rhs="t_density * t_order", integrate=True, centred=False):
    """The step-level model with a direction of its own for each animal::

        direction_i ~ vonMises(mu, kappa_mu(x_i))
        y_it        ~ vonMises(direction_i, kappa_i)

    ``kappa_i`` is how concentrated animal ``i``'s headings are around its own
    mean direction and ``kappa_mu`` how closely the animals' mean directions
    agree. Both depend on ``rhs``, one of the
    right-hand sides in :data:`MODELS`, ``kappa`` with a log link and
    ``kappa_mu`` with softplus. A Bambi formula cannot put predictors on the
    concentration of a group-level effect, so this one is written in PyMC.

    ``integrate=False`` samples every animal's direction. ``integrate=True``,
    the version the study reports, is the same model and samples far more
    efficiently: the directions integrate out exactly. With ``C`` and ``S`` the sums of the
    cosines and sines of an animal's ``n`` headings, the likelihood of all its
    headings is

        I0(|kappa (C, S) + kappa_mu (cos mu, sin mu)|)
        / ((2 pi I0(kappa))^n I0(kappa_mu)),

    so there is one term per animal instead of one per heading. The other
    parameters keep their names, and ``posthoc.individual_directions`` draws the
    directions afterwards.

    ``centred=True`` samples each animal's ``log_kappa`` around its linear
    predictor instead of the standardized offset ``z``, which is then computed
    from it. It is the same model in another parameterization
    (``parameterization_tests.py``)."""
    import pymc as pm
    import pytensor.tensor as pt

    from unwrap.distributions import log_i0

    terms = formula_terms(rhs)
    X = animal_predictors(df, terms)
    animal = X.index.get_indexer(df["animal_id"])

    def effect(name, sd):
        if not terms:
            return 0.0
        slope = pm.Normal(f"{name}_slope", 0.0, sd, dims="term")
        return pt.dot(X.to_numpy(), slope)

    with pm.Model(coords={"locust": X.index.astype(str), "term": terms}) as model:
        # how concentrated each animal's headings are around its own mean direction
        kappa_intercept = pm.Normal("kappa_intercept", np.log(2.0), KAPPA_INTERCEPT_SD)
        eta = kappa_intercept + effect("kappa", KAPPA_SLOPE_SD)
        sigma = pm.HalfNormal("sigma", SIGMA_PRIOR)
        if centred:
            log_kappa = pm.Normal("log_kappa", eta, sigma, dims="locust")
            pm.Deterministic("z", (log_kappa - eta) / sigma, dims="locust")
            kappa = pt.exp(log_kappa)
        else:
            z = pm.Normal("z", 0.0, 1.0, dims="locust")
            kappa = pt.exp(eta + sigma * z)

        # how closely the animals' directions agree
        kmu_intercept = pm.Normal("kmu_intercept", inverse_softplus(2.0), 1.0)
        kappa_mu = pt.softplus(kmu_intercept + effect("kmu", SLOPE_PRIORS["t_order"][1]))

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


