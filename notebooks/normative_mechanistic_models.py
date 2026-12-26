"""Simulations of the normative_mechanistic example notebook.

Nothing here is fitted to data. The module holds the five small models of the
page and the tables that summarize them:

- a policy that steers toward a goal (:func:`simulate_paths`),
- a belief about the current heading, updated from self-motion and a landmark
  (:func:`simulate_cues`, :func:`circular_kalman`),
- a ring attractor that carries the same belief (:func:`ring_attractor`),
- a spin model that chooses between goals (:func:`spin_agent`),
- headings toward one of two goals (:func:`goal_mixture`).

The figures are in ``normative_mechanistic_plots.py``. Angles are in radians,
0 to the right and counterclockwise, unless a name or a column says otherwise.
"""
import numpy as np
import pandas as pd
from scipy.optimize import brentq

from unwrap.circular import wrap_pi
from unwrap.vonmises import (
    concentration_from_resultant_length,
    resultant_length_from_concentration,
    vonmises_pdf,
)


def unit(angle):
    """Unit vector(s) ``(cos angle, sin angle)``."""
    return np.stack([np.cos(angle), np.sin(angle)], axis=-1)


# ---------------------------------------------------------------------------
# Steering toward a goal
# ---------------------------------------------------------------------------
def goal_direction(position, target):
    """Direction from one or more positions to the target."""
    d = np.asarray(target) - position
    return np.arctan2(d[..., 1], d[..., 0])


def policy_outlines(kappas, mu, ring_radius=1.75, height=1.0):
    """Von Mises densities drawn outward from a ring, each scaled to the same
    maximum. Returns the angles and one array of radii per concentration."""
    angles = np.linspace(0, 2 * np.pi, 1024, endpoint=False)
    radii = []
    for kappa in kappas:
        density = vonmises_pdf(angles, mu, float(kappa)).astype(np.float32)
        spread = density.max() - density.min() + 1e-12
        radii.append(ring_radius + height * (density - density.min()) / spread)
    return angles, radii


def simulate_paths(kappa, seed, start, target, n_paths=10, n_steps=300,
                   step_length=0.15):
    """Paths of an animal that aims at the target again before every step.

    Each heading is a draw from a von Mises distribution around the direction
    of the target. Returns positions of shape ``(n_steps + 1, n_paths, 2)``.
    """
    rng = np.random.default_rng(seed)
    positions = np.empty((n_steps + 1, n_paths, 2), dtype=np.float32)
    positions[0] = start
    for t in range(n_steps):
        heading = rng.vonmises(goal_direction(positions[t], target), float(kappa),
                               size=n_paths).astype(np.float32)
        positions[t + 1] = positions[t] + unit(heading) * step_length
    return positions


def path_table(paths, kappas, target, radius=1.0):
    """How directly the paths of each concentration reach the target."""
    rows = []
    for kappa, positions in zip(kappas, paths):
        near = np.hypot(*np.moveaxis(positions - target, -1, 0)) <= radius
        arrival = np.where(near.any(axis=0), near.argmax(axis=0), np.inf)
        median = np.median(arrival)
        rows.append({
            "κ": float(kappa),
            "Mean resultant length": float(resultant_length_from_concentration(float(kappa))),
            "Paths that reach the target": f"{np.isfinite(arrival).sum()} of {len(arrival)}",
            "Median number of steps": f"{median:.0f}" if np.isfinite(median) else "–"})
    return pd.DataFrame(rows).set_index("κ")


# ---------------------------------------------------------------------------
# A belief about the current heading
# ---------------------------------------------------------------------------
#: Time step of the simulation, and the periods with a visible landmark.
DT = 0.1
N_STEPS = 600
KAPPA_SELF_MOTION = 20.0   # the error of self-motion grows by DT / KAPPA_SELF_MOTION per step
KAPPA_LANDMARK = 5.0       # reliability of the landmark, per unit of time
START_HEADING, START_KAPPA = np.pi / 2, 5.0

_TABLE_KAPPA = np.geomspace(1e-8, 1e4, 20001)
_TABLE_LENGTH = resultant_length_from_concentration(_TABLE_KAPPA)


def concentration_lookup(length):
    """Concentration for each mean resultant length, interpolated from a fine
    table. For many values this is much faster than
    :func:`unwrap.vonmises.concentration_from_resultant_length`."""
    return np.exp(np.interp(length, _TABLE_LENGTH, np.log(_TABLE_KAPPA)))


def landmark_visible():
    """Whether the landmark is visible at each step: until 15 and from 35 to 45."""
    visible = np.zeros(N_STEPS, bool)
    visible[:150] = visible[350:450] = True
    return visible


def simulate_cues(seed, n_runs=1):
    """A heading that turns smoothly at random, and the two cues to it.

    Returns a dictionary with the true ``heading``, the noisy turning speed
    from ``self_motion`` and the direction of the ``landmark``, each of shape
    ``(n_runs, N_STEPS)``.
    """
    rng = np.random.default_rng(seed)
    turning = np.zeros((n_runs, N_STEPS))
    for i in range(1, N_STEPS):
        turning[:, i] = (turning[:, i - 1] * (1 - 0.5 * DT)
                         + 0.3 * np.sqrt(DT) * rng.standard_normal(n_runs))
    heading = START_HEADING + np.cumsum(turning * DT, axis=1)
    noise = rng.standard_normal(turning.shape) / np.sqrt(KAPPA_SELF_MOTION * DT)
    landmark = heading + rng.vonmises(0.0, KAPPA_LANDMARK * DT, turning.shape)
    return {"heading": heading, "self_motion": turning + noise, "landmark": landmark}


def circular_kalman(cues, visible):
    """The belief about the heading after each step: its mean direction and
    its concentration, each of shape ``(n_runs, N_STEPS)``."""
    self_motion, landmark = cues["self_motion"], cues["landmark"]
    mu = np.full(len(self_motion), START_HEADING)
    kappa = np.full(len(self_motion), START_KAPPA)
    shrink = np.exp(-DT / (2 * KAPPA_SELF_MOTION))
    mus, kappas = np.empty_like(self_motion), np.empty_like(self_motion)
    for i in range(self_motion.shape[1]):
        # Predict: turn with the self-motion signal and lose some certainty.
        mu = mu + self_motion[:, i] * DT
        kappa = concentration_lookup(resultant_length_from_concentration(kappa) * shrink)
        # Update: add the vector of the landmark to the vector of the belief.
        if visible[i]:
            belief = (kappa[:, None] * unit(mu)
                      + KAPPA_LANDMARK * DT * unit(landmark[:, i]))
            mu, kappa = np.arctan2(belief[:, 1], belief[:, 0]), np.hypot(*belief.T)
        mus[:, i], kappas[:, i] = mu, kappa
    return mus, kappas


def certainty_table(cues, mu, kappa, visible, times=(15, 25, 35, 45)):
    """The certainty of the belief and the actual errors over all runs."""
    rows = []
    for time in times:
        i = round(time / DT) - 1
        error = wrap_pi(mu[:, i] - cues["heading"][:, i])
        rows.append({
            "Time": time,
            "Landmark": "visible" if visible[i] else "not visible",
            "Certainty of the belief, κ": np.median(kappa[:, i]),
            "Concentration of the errors, κ":
                float(concentration_from_resultant_length(np.abs(np.exp(1j * error).mean()))),
            "Median absolute error (°)": np.degrees(np.median(np.abs(error)))})
    return pd.DataFrame(rows).set_index("Time")


# ---------------------------------------------------------------------------
# A ring attractor
# ---------------------------------------------------------------------------
N_NEURONS = 64
PREFERRED = np.linspace(0, 2 * np.pi, N_NEURONS, endpoint=False)
TONIC_INPUT, BASELINE_RATE = 10.0, 20.0


def population_vector(rates):
    """First trigonometric moment of the activity: its angle is the position
    of the bump, and its length the amplitude of the bump."""
    return (2.0 / N_NEURONS) * rates @ unit(PREFERRED)


def ring_attractor(self_motion, landmark, visible, substeps=10):
    """Firing rates ``(n_steps, N_NEURONS)`` of a ring of neurons that receives
    the same two cues as the filter, and their population vectors."""
    difference = PREFERRED[:, None] - PREFERRED[None, :]
    excitation = 0.5 / N_NEURONS + (2.0 / N_NEURONS) * np.cos(difference)
    rotation = (2.0 / N_NEURONS) * np.sin(difference)
    rate = BASELINE_RATE + START_KAPPA * np.cos(PREFERRED - START_HEADING)
    rates = np.empty((len(self_motion), N_NEURONS))
    for i in range(len(self_motion)):
        cue = KAPPA_LANDMARK * np.cos(PREFERRED - landmark[i]) if visible[i] else 0.0
        for _ in range(substeps):
            amplitude = np.hypot(*population_vector(rate))
            change = (-rate + excitation @ rate + self_motion[i] * (rotation @ rate)
                      - amplitude / KAPPA_SELF_MOTION * (rate - rate.mean())
                      + cue + TONIC_INPUT)
            rate = rate + DT / substeps * change
        rates[i] = rate
    return rates, population_vector(rates)


def ring_table(mu, kappa, vectors, visible, times=(15, 25, 35, 45)):
    """The belief of the filter next to the bump of the ring attractor."""
    rows = []
    for time in times:
        i = round(time / DT) - 1
        rows.append({
            "Time": time,
            "Landmark": "visible" if visible[i] else "not visible",
            "Mean direction of the filter (°)": np.degrees(wrap_pi(mu[i])),
            "Position of the bump (°)": np.degrees(np.arctan2(vectors[i, 1], vectors[i, 0])),
            "Certainty of the filter, κ": kappa[i],
            "Amplitude of the bump": np.hypot(*vectors[i])})
    return pd.DataFrame(rows).set_index("Time")


# ---------------------------------------------------------------------------
# A spin model with two targets
# ---------------------------------------------------------------------------
TARGETS = np.array([[-1.0, 5.0], [1.0, 5.0]])
SPIN_START = np.array([0.0, 2.0])


def coupling(angle, nu):
    """How strongly two units support each other (positive) or inhibit each
    other (negative), by the angle between the directions they point in."""
    return np.cos(np.pi * (np.abs(angle) / np.pi) ** nu)


def spin_agent(rng, nu, temperature=0.25, units_per_target=30, speed=0.01,
               max_steps=4000, stop_distance=0.1):
    """One path of an agent whose units vote for one of the targets.

    Before each step, every unit is updated once on average (Metropolis
    updates). The agent then moves along the sum of the active units.
    """
    k = len(TARGETS)
    n = k * units_per_target
    pool = np.repeat(np.arange(k), units_per_target)
    active = (rng.random(n) < 0.5).astype(float)
    position = SPIN_START.copy()
    path = [position]
    for _ in range(max_steps):
        to_target = TARGETS - position
        if np.hypot(*to_target.T).min() < stop_distance:
            break
        bearing = np.arctan2(to_target[:, 1], to_target[:, 0])
        J = coupling(wrap_pi(bearing[:, None] - bearing[None, :]), nu)[pool][:, pool]
        np.fill_diagonal(J, 0.0)
        for i in rng.integers(n, size=n):
            energy_change = -(1 - 2 * active[i]) * (2 * k / n) * (J[i] @ active)
            if energy_change <= 0 or rng.random() < np.exp(-energy_change / temperature):
                active[i] = 1 - active[i]
        position = position + (speed / n) * (active @ unit(bearing)[pool])
        path.append(position)
    return np.array(path)


def split_angle(path, distance=0.1):
    """Angle between the targets (degrees), seen from the point where the path
    first leaves the midline by ``distance``."""
    off = np.flatnonzero(np.abs(path[:, 0]) > distance)
    if not len(off):
        return np.nan
    d = TARGETS - path[off[0]]
    return np.degrees(np.arccos(d[0] @ d[1] / np.prod(np.hypot(*d.T))))


def simulate_spin(nu, seed, n_paths=20):
    """Paths of the spin model for one exponent ``nu``, and where they split."""
    rng = np.random.default_rng(seed)
    paths = [spin_agent(rng, nu) for _ in range(n_paths)]
    splits = np.array([split_angle(path) for path in paths])
    return {"nu": nu, "paths": paths, "splits": splits, "split": np.nanmedian(splits),
            "kernel_zero": 180 * 2 ** (-1 / nu)}


def split_table(results):
    """Where the paths split, for each exponent."""
    return pd.DataFrame([{
        "ν": r["nu"],
        "Units inhibit each other above (°)": round(r["kernel_zero"]),
        "Median angle at the split (°)": round(r["split"]),
        "Range (°)": f"{np.nanmin(r['splits']):.0f} to {np.nanmax(r['splits']):.0f}",
        "Paths to the right target":
            f"{sum(p[-1, 0] > 0 for p in r['paths'])} of {len(r['paths'])}",
    } for r in results]).set_index("ν")


# ---------------------------------------------------------------------------
# Headings toward one of two goals
# ---------------------------------------------------------------------------
ANGLES = np.linspace(-np.pi, np.pi, 4096, endpoint=False)


def goal_mixture(separation, kappa):
    """Density of headings at :data:`ANGLES` toward two equally likely goals
    that are ``separation`` apart."""
    return 0.5 * (vonmises_pdf(ANGLES, -separation / 2, kappa)
                  + vonmises_pdf(ANGLES, separation / 2, kappa))


def fit_von_mises(density):
    """Mean direction and concentration of the single von Mises distribution
    that fits a density at :data:`ANGLES` best (maximum likelihood)."""
    moment = (density * np.exp(1j * ANGLES)).sum() * (ANGLES[1] - ANGLES[0])
    return np.angle(moment), float(concentration_from_resultant_length(np.abs(moment)))


def two_peak_separation(kappa):
    """Separation of two goals above which the mixture has two peaks."""
    half = brentq(lambda a: kappa * np.sin(a) ** 2 - np.cos(a), 1e-9, np.pi / 2)
    return 2 * half


def mixture_table(separations, fits, kappa):
    """The single von Mises distribution fitted to the mixture, next to the
    combination of two cues about one heading."""
    return pd.DataFrame([{
        "Angle between the goals (°)": round(np.degrees(s)),
        "Peaks": 2 if s > two_peak_separation(kappa) else 1,
        "Fitted mean direction (°)": round(np.degrees(mu)) + 0,
        "Fitted κ": fitted,
        "κ of two combined cues": 2 * kappa * np.cos(s / 2),
    } for s, (mu, fitted) in zip(separations, fits)]).set_index("Angle between the goals (°)")
