"""Classical circular tests, for a comparison with the models.

The formulas are those of Batschelet (1981), Zar (2010), Mardia and Jupp (2000)
and Jammalamadaka and SenGupta (2001). The R version uses the package circular
where it has the test, and ``tests/test_classical_tests.py`` compares
the results. Angles are in radians.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from unwrap.circular import circular_mean, resultant_length, wrap_pi
from unwrap.vonmises import concentration_from_resultant_length


def rayleigh_test(y):
    """Are the headings uniform? ``(z, p)`` with the approximation of Zar (2010),
    as in CircStat's ``circ_rtest``."""
    n = len(y)
    length = n * resultant_length(y)
    p = np.exp(np.sqrt(1 + 4 * n + 4 * (n**2 - length**2)) - (1 + 2 * n))
    return length**2 / n, min(float(p), 1.0)


def v_test(y, expected=0.0):
    """Are the headings uniform, against an alternative with the mean direction
    ``expected``? ``(V, p)``, where V is the component of the mean vector toward the
    expected direction. The p-value is that of CircStat's ``circ_vtest``."""
    v = resultant_length(y) * np.cos(circular_mean(y) - expected)
    return v, float(stats.norm.sf(v * np.sqrt(2 * len(y))))


def mean_direction_interval(y, level=0.90):
    """Confidence interval of the mean direction, ``(mean, low, high)``, as in
    CircStat's ``circ_confmean``. The one-sample test of the mean direction
    (``circ_mtest``) rejects a direction outside this interval."""
    n, r = len(y), float(resultant_length(y))
    c = stats.chi2.ppf(level, 1)
    if r <= np.sqrt(c / (2 * n)):
        raise ValueError("The headings are too dispersed for a confidence interval.")
    if r < 0.9:
        t = np.sqrt(2 * n * (2 * (n * r)**2 - n * c) / (4 * n - c))
    else:
        t = np.sqrt(n**2 - (n**2 - (n * r)**2) * np.exp(c / n))
    mean, half = float(circular_mean(y)), float(np.arccos(t / (n * r)))
    return mean, mean - half, mean + half


def watson_williams_test(a, b):
    """Do two groups with the same concentration have the same mean direction?
    ``(F, p)``."""
    n = len(a) + len(b)
    lengths = len(a) * resultant_length(a) + len(b) * resultant_length(b)
    together = n * resultant_length(np.concatenate([a, b]))
    kappa = concentration_from_resultant_length(lengths / n)
    f = (1 + 3 / (8 * kappa)) * (n - 2) * (lengths - together) / (n - lengths)
    return float(f), float(stats.f.sf(f, 1, n - 2))


def watson_u2_test(a, b):
    """Do two groups come from the same distribution? ``(U2, p)`` with the
    asymptotic p-value. It responds to any difference."""
    n, m = len(a), len(b)
    order = np.argsort(np.concatenate([a, b]) % (2 * np.pi))
    from_a = order < n
    d = np.cumsum(from_a) / n - np.cumsum(~from_a) / m
    u2 = n * m / (n + m)**2 * np.sum((d - d.mean())**2)
    k = np.arange(1, 51)
    p = 2 * np.sum((-1.0)**(k - 1) * np.exp(-2 * (k * np.pi)**2 * u2))
    return float(u2), float(np.clip(p, 0, 1))


def wallraff_test(a, b):
    """Are two groups equally dispersed? Kruskal-Wallis test of the angular
    distances of the headings from their group's mean direction, ``(H, p)``."""
    result = stats.kruskal(*(np.abs(wrap_pi(y - circular_mean(y))) for y in (a, b)))
    return float(result.statistic), float(result.pvalue)


def hotelling_test(vectors):
    """Is the average of these vectors zero? ``vectors`` are complex, one per
    individual, such as its mean vector. ``(F, p)``."""
    xy = np.column_stack([np.real(vectors), np.imag(vectors)])
    n = len(xy)
    t2 = n * xy.mean(axis=0) @ np.linalg.solve(np.cov(xy, rowvar=False), xy.mean(axis=0))
    f = (n - 2) / (2 * (n - 1)) * t2
    return float(f), float(stats.f.sf(f, 2, n - 2))


def circular_linear_correlation(y, x):
    """Correlation between a direction and a number, ``(rho, p)``, as in
    CircStat's ``circ_corrcl``."""
    c, s = np.cos(y), np.sin(y)
    xc, xs, cs = (np.corrcoef(*pair)[0, 1] for pair in ((x, c), (x, s), (c, s)))
    rho2 = (xc**2 + xs**2 - 2 * xc * xs * cs) / (1 - cs**2)
    return float(np.sqrt(rho2)), float(stats.chi2.sf(len(y) * rho2, 2))


def circular_circular_correlation(a, b):
    """Correlation between two directions, ``(rho, p)``, as in CircStat's
    ``circ_corrcc`` and ``cor.circular`` in R."""
    sa, sb = np.sin(a - circular_mean(a)), np.sin(b - circular_mean(b))
    rho = np.sum(sa * sb) / np.sqrt(np.sum(sa**2) * np.sum(sb**2))
    z = np.sqrt(len(a) * np.mean(sa**2) * np.mean(sb**2) / np.mean(sa**2 * sb**2)) * rho
    return float(rho), float(2 * stats.norm.sf(abs(z)))


def rao_spacing_test(y, simulations=20_000, seed=0):
    """Are the headings uniform? Rao's test of the gaps between neighboring
    headings, ``(U in degrees, p)`` with a simulated p-value."""
    def statistic(angles):
        angles = np.sort(angles % (2 * np.pi), axis=-1)
        gaps = np.diff(angles, axis=-1, append=angles[..., :1] + 2 * np.pi)
        return np.degrees(np.abs(gaps - 2 * np.pi / angles.shape[-1]).sum(axis=-1) / 2)

    u = statistic(np.asarray(y))
    null = statistic(np.random.default_rng(seed).uniform(0, 2 * np.pi, (simulations, len(y))))
    return float(u), float((1 + np.sum(null >= u)) / (simulations + 1))


def p_text(p):
    """A p-value as text."""
    return "< 0.001" if p < 0.001 else f"{p:.3f}"


def results_table(**results):
    """Results of tests as a table. Each argument is ``name=(statistic, p)``, and
    underscores in the name become spaces."""
    return pd.DataFrame([
        {"Test": name.replace("_", " "), "Statistic": round(float(value), 2), "p": p_text(p)}
        for name, (value, p) in results.items()]).set_index("Test")
