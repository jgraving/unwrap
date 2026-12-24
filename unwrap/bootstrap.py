"""Bootstraps of headings: one sample, or individuals and then their steps."""

import numpy as np

from unwrap.circular import circ_mod

__all__ = [
    "bootstrap_statistic",
    "resample_groups",
    "bootstrap_track_condition",
    "hierarchical_bootstrap_group",
    "sorted_groups",
]


def bootstrap_statistic(values, statistic, B, seed=0):
    """``B`` bootstrap replicates of ``statistic`` over one sample of ``values``.

    Each replicate resamples the values with replacement and stores what
    ``statistic`` returns, a number or an array.
    """
    rng = np.random.default_rng(seed)
    values = np.asarray(values)
    return np.array([statistic(values[rng.integers(0, len(values), size=len(values))])
                     for _ in range(B)])


def resample_groups(groups, rng):
    """One replicate of the two-level bootstrap: individuals, then their steps.

    ``groups`` holds one array per individual. Draws as many individuals as
    there are, with replacement, and resamples the values within each one.
    Returns the resampled arrays, one per drawn individual, so the caller
    decides whether to pool the steps or to average over individuals.
    """
    picks = rng.integers(0, len(groups), size=len(groups))
    return [g[rng.integers(0, len(g), size=len(g))] if len(g) else g
            for g in (groups[i] for i in picks)]


def bootstrap_track_condition(y, B=1200, seed=0):
    """Nonparametric bootstrap of ``(mu, R)`` for one track's heading vector.

    Returns two ``(B,)`` arrays of bootstrapped circular means and mean
    resultant lengths; empty ``y`` yields empty arrays.
    """
    y = np.asarray(y, float)
    if y.size == 0:
        return np.array([]), np.array([])
    zbar = bootstrap_statistic(np.exp(1j * y), np.mean, B, seed)
    return circ_mod(np.angle(zbar)), np.abs(zbar)


def hierarchical_bootstrap_group(df, B=1500, seed=123, *, group="Track",
                                 condition="PostStimulus",
                                 heading="HeadingRadians",
                                 names=("pre", "post")):
    """Two-level (individual -> step) bootstrap of group-level summaries.

    Expects a long DataFrame with the individual's id in ``group``, a 0/1
    ``condition`` and the ``heading`` in radians. ``names`` label conditions
    0 and 1 in the result. Each replicate resamples individuals with
    replacement AND resamples the heading steps inside each chosen
    individual, then reports per condition:

    * group mean direction (angle of the mean of individual mean phasors), and
    * group alignment ``R`` (mean resultant length of the individual mean
      directions, i.e. alignment between individuals).

    Individuals whose resampled step vector averages to zero are skipped.
    Returns a dict with ``mu_<name>`` and ``R_<name>`` (each ``B``) and
    the ``tracks`` ordering used.
    """
    rng = np.random.default_rng(seed)
    ids = df[group].astype(str)
    tracks = sorted_groups(ids)
    steps = [[np.exp(1j * df.loc[(ids == t) & (df[condition] == c), heading]
                     .dropna().to_numpy(float)) for c in (0, 1)]
             for t in tracks]

    out = {f"{stat}_{name}": np.full(B, np.nan) for stat in ("mu", "R") for name in names}
    for b in range(B):
        directions = ([], [])
        for i in rng.integers(0, len(tracks), size=len(tracks)):
            for z, units in zip(steps[i], directions):
                if z.size:
                    zbar = z[rng.integers(0, z.size, size=z.size)].mean()
                    if np.abs(zbar) > 0:
                        units.append(zbar / np.abs(zbar))
        for name, units in zip(names, directions):
            if units:
                zG = np.mean(units)
                out[f"mu_{name}"][b] = circ_mod(np.angle(zG))
                out[f"R_{name}"][b] = np.abs(zG)
    return {**out, "tracks": tracks}


def sorted_groups(x):
    """Unique group ids, numerically sorted where possible, else lexicographic."""
    import pandas as pd

    vals = pd.Series(x).dropna().astype(str).unique().tolist()
    try:
        return sorted(vals, key=lambda v: float(v))
    except (TypeError, ValueError):
        return sorted(vals)
