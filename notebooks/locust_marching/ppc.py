"""Posterior predictive checks: the observed statistics beside simulated ones."""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi
from unwrap.predictive import alignment

from .direction_agreement import fitted_animals


def individual_ppc(df, idata, n_draws=400, seed=2025, ci=0.90):
    """Posterior predictive check of the alignment of each animal.

    Compares the mean cosine of its headings with simulated headings of the same
    animal: as many as observed, from its fitted mean direction and concentration.
    One row per animal, with its ``density`` and ``order``, the ``observed`` value
    and the ``mean``, ``low`` and ``high`` (HDI) of ``n_draws`` simulations."""
    animals, direction, kappa = fitted_animals(idata, df)
    headings = {str(animal): y.to_numpy() for animal, y in df.groupby("animal_id", observed=True)["y"]}
    rng = np.random.default_rng(seed)
    draws = rng.choice(len(direction), min(n_draws, len(direction)), replace=False)
    rows = []
    for j, animal in enumerate(animals.itertuples(index=False)):
        observed = headings[str(animal.animal_id)]
        simulated = alignment(rng.vonmises(direction[draws, j, None], kappa[draws, j, None],
                                           (draws.size, observed.size)))
        low, high = linear_hdi(simulated, ci)
        rows.append({"animal_id": animal.animal_id, "density": float(animal.density),
                     "order": float(animal.order), "observed": float(alignment(observed)),
                     "mean": simulated.mean(), "low": low, "high": high})
    return pd.DataFrame(rows)


def condition_summaries(z, n, condition, min_steps=10):
    """Three summaries of the headings in each condition.

    ``z`` is the mean vector of each animal's headings, (..., animal), measured
    from the direction of the group, ``n`` its number of headings and
    ``condition`` its condition, numbered from 0. Returns a dict of arrays (...,
    condition):

    * ``within``: the mean resultant length of an animal's headings, averaged over
      the animals with at least ``min_steps`` headings;
    * ``between``: the mean resultant length of the animals' mean directions;
    * ``alignment``: the mean cosine of an animal's headings, averaged over animals.
    """
    out = {"within": [], "between": [], "alignment": []}
    for c in range(condition.max() + 1):
        here = condition == c
        out["within"].append(np.abs(z[..., here & (n >= min_steps)]).mean(-1))
        out["between"].append(np.abs((z[..., here] / np.abs(z[..., here])).mean(-1)))
        out["alignment"].append(z[..., here].real.mean(-1))
    return {name: np.stack(values, -1) for name, values in out.items()}


def condition_ppc(idata, df, n_draws=1000, min_steps=10, ci=0.9, seed=2025):
    """Posterior predictive check of each condition, with animals drawn from the population.

    For each of ``n_draws`` posterior draws, simulates a new experiment from
    the density x order fit ``idata``: as many animals in each condition and as
    many headings for each as in ``df``, every animal with a new mean direction
    and a new concentration from the population. The summaries of the simulated
    headings (:func:`condition_summaries`) are then comparable with those of the
    data. One row per ``summary`` (``within``, ``between`` or ``alignment``) and
    condition, with the ``observed`` value and the ``mean``, ``low`` and ``high``
    of the simulations."""
    from .direction_agreement import direction_agreement_eta

    rng = np.random.default_rng(seed)
    post = idata.posterior
    animals = df.assign(z=np.exp(1j * df["y"])).groupby("animal_id", observed=True).agg(
        z=("z", "mean"), n=("z", "size"), density=("density", "first"), order=("order", "first"))
    conditions = animals.groupby(["density", "order"])
    condition, n = conditions.ngroup().to_numpy(), animals["n"].to_numpy()
    draws = rng.choice(post.sizes["chain"] * post.sizes["draw"], n_draws, replace=False)
    sigma, mu = (post[name].values.reshape(-1, 1)[draws] for name in ("sigma", "mu"))
    kappa = np.exp(direction_agreement_eta(idata, df, "kappa")[draws]
                   + sigma * rng.normal(size=(n_draws, len(n))))
    kappa_mu = np.logaddexp(0.0, direction_agreement_eta(idata, df, "kmu")[draws])
    direction = rng.vonmises(mu, kappa_mu)
    animal, first = np.repeat(np.arange(len(n)), n), np.r_[0, np.cumsum(n)[:-1]]
    z = np.empty(direction.shape, complex)
    for s in range(n_draws):
        z[s] = np.add.reduceat(
            np.exp(1j * rng.vonmises(direction[s, animal], kappa[s, animal])), first) / n
    observed = condition_summaries(animals["z"].to_numpy(), n, condition, min_steps)
    simulated = condition_summaries(z, n, condition, min_steps)
    keys = conditions.size().index.to_frame(index=False)
    tables = []
    for summary, reps in simulated.items():
        low, high = linear_hdi(reps, ci, axis=0)
        tables.append(keys.assign(summary=summary, observed=observed[summary], mean=reps.mean(0),
                                  low=low, high=high))
    return pd.concat(tables, ignore_index=True)
