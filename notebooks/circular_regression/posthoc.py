"""Calculations on the fits of the circular_regression example.

* :func:`estimates_table`: the estimates of a fit in words and readable
  units, next to the values that generated the data;
* :func:`observed_table`: the observed mean direction and mean resultant
  length at each cue strength;
* :func:`predictive_density`: the posterior predictive density of a heading;
* :func:`replicated_vectors`: mean vectors of groups simulated from a fit.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.circular import circular_mean, resultant_length
from unwrap.intervals import circ_hdi_centered, linear_hdi, linear_hdi_mean
from unwrap.vonmises import vonmises_pdf


def interval_text(mean, low, high, digits, unit=""):
    """``mean [low, high]`` as text."""
    mean, low, high = (f"{v:.{digits}f}{unit}".replace("-", "\u2212") for v in (mean, low, high))
    return f"{mean} [{low}, {high}]"


def estimates_table(rows, prob=0.90):
    """Posterior mean and 90% HDI of each row, as a table.

    ``rows`` is a list of ``(description, draws, true value, kind, name)``.
    ``kind`` is ``"direction"`` (radians, summarized on the circle and shown
    in degrees), ``"rotation"`` (radians, shown in degrees) or ``"number"``. A true value
    of None is shown as "changes with the cue"."""
    out = []
    for description, draws, truth, kind, name in rows:
        draws = np.asarray(draws).ravel()
        if kind == "direction":
            values, unit = np.degrees(circ_hdi_centered(draws, prob)), "\u00b0"
        elif kind == "rotation":
            values, unit = np.degrees(linear_hdi_mean(draws, hdi_prob=prob)), "\u00b0"
        else:
            values, unit = linear_hdi_mean(draws, hdi_prob=prob), ""
        digits = 2 if kind == "number" else 0
        if truth is None:
            truth = "changes with the cue"
        else:
            truth = f"{truth if kind == 'number' else np.degrees(truth):.{digits}f}{unit}"
        out.append({"Parameter": description,
                    "Estimate [90% HDI]": interval_text(*values, digits, unit),
                    "True value": truth.replace("-", "\u2212"),
                    "Name in the code": name})
    return pd.DataFrame(out).set_index("Parameter")


def observed_table(data):
    """Observed mean direction and mean resultant length per cue strength."""
    return pd.DataFrame([
        {"Cue strength, x": cue, "Animals": len(rows),
         "Mean direction (\u00b0)": np.degrees(circular_mean(rows["y"].to_numpy())).round(),
         "Mean resultant length": round(float(resultant_length(rows["y"].to_numpy())), 2)}
        for cue, rows in data.groupby("x")
    ]).set_index("Cue strength, x")


def predictive_density(theta, mu, kappa, prob=0.90, kernel=None):
    """Mean over the posterior draws of the von Mises density at ``theta``,
    and its pointwise 90% HDI. ``mu`` and ``kappa`` hold one value per draw.

    ``kernel`` smooths each density with a von Mises kernel of this concentration,
    for a comparison with a kernel density of the data (``vonmises_kde``), which is
    wider than the distribution of the data."""
    mu, kappa = np.asarray(mu)[:, None], np.asarray(kappa)[:, None]
    if kernel is None:
        density = vonmises_pdf(theta[None, :], mu, kappa)
    else:
        around = np.linspace(-np.pi, np.pi, 180, endpoint=False)
        weights = vonmises_pdf(around[:, None], theta, kernel) * 2 * np.pi / len(around)
        density = vonmises_pdf(around[None, :], mu, kappa) @ weights
    low, high = linear_hdi(density, prob, axis=0)
    return density.mean(axis=0), low, high


def replicated_vectors(mu, kappa, n_animals, n_replicates=400, seed=0):
    """Mean vectors (complex) of simulated groups of ``n_animals`` headings.

    ``mu`` and ``kappa`` are draws by cue strength. Each replicate uses one
    posterior draw for all cue strengths. Returns replicates by cue strength."""
    rng = np.random.default_rng(seed)
    chosen = rng.choice(len(mu), size=n_replicates, replace=False)
    headings = rng.vonmises(mu[chosen, :, None], kappa[chosen, :, None],
                            size=(n_replicates, mu.shape[1], n_animals))
    return np.exp(1j * headings).mean(axis=2)
