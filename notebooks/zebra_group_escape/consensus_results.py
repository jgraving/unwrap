"""Results of the fits of :mod:`consensus`: estimates, the split of the approach effect,
response curves and the concentrations."""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi
from unwrap.vonmises import vonmises_pdf

from .consensus import (
    CONCENTRATIONS, FULL_MODEL, PREDICTORS, draws_of, group_vector_of, individual_coefficients,
    linear_predictors, population, population_coefficients, sum_of_vectors, unit,
)
from .data import alignment_predictor

#: Probability of the intervals in every summary.
SUMMARY_HDI_PROB = 0.90


def density_at_neighbor_direction(mu, kappa):
    """Von Mises density (per radian) of a heading in the neighbor direction. ``mu`` is relative
    to that direction."""
    return vonmises_pdf(0.0, mu, kappa)


def summary_rows(draws, prob=SUMMARY_HDI_PROB):
    """Mean, HDI and probability of a positive value of each entry of ``{quantity: draws}``."""
    return pd.DataFrame([{"quantity": name, "mean": float(v.mean()),
                          **dict(zip(("lo", "hi"), linear_hdi(v, prob))),
                          "probability_above_0": float((v > 0).mean())} for name, v in draws.items()])


def coefficient_table(idata, model=FULL_MODEL):
    """The population coefficients (log scale) and their SDs between individuals, and
    ``kappa_group`` of every flight before and after the approach (at the average speed)."""
    d = {f"{name}_{term}": draws_of(idata, f"{name}_{term}") for name, term in model.coefficients()}
    d.update({f"{name}_{term}_sd": draws_of(idata, f"{name}_{term}_sd")
              for name, term in model.coefficients() if model.differs(name, term)})
    if model.kappa_group is not None:
        vector = draws_of(idata, "group_vector")
        for k, label in enumerate(idata.posterior["flight_approach"].to_numpy()):
            d[f"kappa_group, {label}"] = np.hypot(vector[:, k, 0], vector[:, k, 1])
        if model.group_speed:
            d["kappa_group_FocalSpeed"] = draws_of(idata, "kappa_group_FocalSpeed")
    return summary_rows(d)


#: The mediators of the approach effect, and their columns. The speed of the focal individual
#: and that of its neighbors change together.
MEDIATORS = {"Speed": ("FocalSpeed", "FocalSpeedSquared", "NeighborSpeed"),
             "Neighbor distance": ("NeighborDistance",),
             "Neighbor alignment": ("NeighborAlignment",)}
PREVIOUS, GROUP = "Previous heading", "Group mean direction"


def mediators_of(model):
    """``{mediator: columns}`` of the mediators in a model."""
    used = {t for name in CONCENTRATIONS for t in model.predictors(name)}
    out = {name: [c for c in columns if c in used] for name, columns in MEDIATORS.items()}
    out = {name: columns for name, columns in out.items() if columns}
    if model.kappa_previous is not None:
        out[PREVIOUS] = ["RelativePreviousHeading"]
    return out


def split_approach(idata, df, model=FULL_MODEL, *, n_draws=400, n_pairs=20_000, seed=0):
    """The approach effect on the density at the neighbor direction, split into its parts.

    The split is that of the study (:func:`unwrap.mediation.split_effect`) for individuals
    drawn from the population, a new one for each pair of steps and posterior draw. ``Direct`` is
    what the measured mediators do not explain: the change in both concentrations and that in
    the group mean direction, which the model estimates for each flight before and after it. In every
    pair, the group mean direction changes together with the approach, from that of the step
    before to that of the step after it, each with ``kappa_group`` at the speed of its own step.

    Returns the split, the responses with the group mean direction as a factor of its own, and a
    function with the mean directions (relative to the neighbors) and concentrations of the steps
    with a set of factors after the approach."""
    from copy import copy

    from unwrap.mediation import EffectSplit, split_effect

    rng = np.random.default_rng(seed)
    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    draws = rng.choice(total, min(n_draws, total), replace=False)
    b = population_coefficients(idata, draws, n_pairs, rng, model)
    # the vector of the group mean direction at every step, relative to its neighbor
    # direction; group_step says which step the vector is taken from
    steps = df.reset_index(drop=True).assign(group_step=np.arange(len(df)))
    group_vector = group_vector_of(idata, df, draws) * unit(-df["NeighborDirection"])
    has_group = model.kappa_group is not None

    def parameters(table):
        table = table.assign(NeighborDirection=0.0, PreviousHeading=table.get("RelativePreviousHeading", 0.0))
        V = sum_of_vectors(b, table, model, group_vector[:, table["group_step"].to_numpy(int)] if has_group else 0.0)
        return np.angle(V), np.abs(V)

    mediators = mediators_of(model)
    if has_group:
        mediators[GROUP] = ["group_step"]
    columns = [c for cs in mediators.values() for c in cs]
    split = split_effect(lambda table: density_at_neighbor_direction(*parameters(table)).mean(1),
                         steps[["Approach", *columns]], "Approach", mediators, n_pairs=n_pairs, seed=rng)

    def both(factors):
        """The group mean direction changes with the approach."""
        return frozenset(factors) | ({GROUP} if has_group and "Direct" in factors else set())

    measured = copy(split.pairs)
    measured.mediators = mediators_of(model)
    merged = EffectSplit({S - {GROUP}: r for S, r in split.responses.items() if S == both(S - {GROUP})}, measured)
    return merged, split.responses, lambda factors: parameters(split.pairs.table(both(factors)))


def approach_effect(idata, df, model=FULL_MODEL, *, prob=SUMMARY_HDI_PROB, **settings):
    """Mean and HDI of the parts of :func:`split_approach`. The last two rows are the effect
    with the previous heading, or also the group mean direction, as before the approach."""
    split, responses, _ = split_approach(idata, df, model, **settings)
    everything = frozenset(split.contributions)
    rows = {**split.contributions, "Total": split.total, "Before the approach": split.control,
            "After the approach": split.treated,
            "Without the change in previous heading": split.responses[everything - {PREVIOUS}] - split.control,
            "Without the change in previous heading and group mean direction":
                responses[everything - {PREVIOUS, GROUP}] - split.control}
    return summary_rows(rows, prob)


def approach_decomposition(idata, df, model=FULL_MODEL, *, prob=SUMMARY_HDI_PROB, n_theta=181, **settings):
    """The parts of :func:`split_approach` for the figures: the
    density at the neighbor direction (``R``) and the distribution of the relative headings
    (``density``) before the approach, with the direct effect alone, and after the approach, and
    the contributions (``contrib``)."""
    split, _, parameters = split_approach(idata, df, model, **settings)
    theta = np.linspace(-np.pi, np.pi, n_theta)
    states = {"before": frozenset(), "direct": frozenset({"Direct"}), "after": frozenset(split.contributions)}
    some = (slice(None, None, 4), slice(None, None, 40))
    return {"R": {k: (float(split.responses[c].mean()), *linear_hdi(split.responses[c], prob))
                  for k, c in states.items()},
            "contrib": split.table(prob), "theta": theta, "stat": "density",
            "density": {k: average_density(*(v[some] for v in parameters(c)), theta)
                        for k, c in states.items()}}


def concentration_effect(idata, df, model=FULL_MODEL, *, n_draws=1000, prob=SUMMARY_HDI_PROB):
    """The approach effect on ``kappa_neighbor`` and ``kappa_previous``, on the log scale, and its
    split into the mediators.

    For the average individual and the predictors of the steps before and after the approach.
    ``kappa before`` and ``kappa after`` are the geometric means over those steps. The log
    concentrations are linear in the predictors, so the mean predictors give the exact split."""
    from unwrap.mediation import split_effect

    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    draws = np.linspace(0, total - 1, min(n_draws, total)).astype(int)
    b, tables = population(idata, draws, model)[0][:, None], []
    for name in CONCENTRATIONS:
        if getattr(model, name) is None:
            continue
        predictors = model.predictors(name)
        mediators = {k: [c for c in columns if c in predictors] for k, columns in mediators_of(model).items()}
        mediators = {k: columns for k, columns in mediators.items() if columns}

        def response(table, name=name):
            full = table.reindex(columns=[*PREDICTORS, "FocalSpeedSquared"], fill_value=0.0)
            return np.broadcast_to(linear_predictors(b, full, model)[name], (len(b), len(table))).mean(-1)

        if mediators:
            means = df.groupby("Approach", as_index=False)[predictors].mean()
            split = split_effect(response, means, "Approach", mediators, n_pairs=1)
            parts, before, after = split.contributions, split.control, split.treated
        else:
            before, after = (response(pd.DataFrame({"Approach": [a]})) for a in (0.0, 1.0))
            parts = {"Direct": after - before}
        rows = {**parts, "Total": after - before, "kappa before": model.concentration(before),
                "kappa after": model.concentration(after)}
        tables.append(summary_rows(rows, prob).assign(concentration=name))
    return pd.concat(tables, ignore_index=True)


# --- tables and figures of the study ----------------------------------------

TERM_NAMES = {"Intercept": "before the approach", "Approach": "change with the approach",
              "FocalSpeed": "focal speed", "NeighborAlignment": "neighbor alignment",
              "NeighborSpeed": "neighbor speed", "NeighborDistance": "neighbor distance"}


def estimates(idata, model=FULL_MODEL):
    """:func:`coefficient_table` with a description of each parameter."""
    words = {"kappa_group_FocalSpeed": "log kappa_group: focal speed"}
    for name, term in model.coefficients():
        slope = TERM_NAMES[term.removeprefix("Approach:")]
        what = f"change in the slope of {slope}" if ":" in term else slope
        words[f"{name}_{term}"] = f"log {name}: {what}"
        words[f"{name}_{term}_sd"] = f"log {name}: {what}, SD between individuals"

    def describe(quantity):
        if not quantity.startswith("kappa_group, "):
            return words[quantity]
        flight, approach = quantity.removeprefix("kappa_group, observation").split(", ")
        return f"kappa_group, flight {flight}, {('before', 'after')[int(approach)]}"

    table = coefficient_table(idata, model)
    table.insert(0, "parameter", [describe(q) for q in table["quantity"]])
    table["quantity"] = table["quantity"].str.replace("^kappa_group, .*", "length of group_vector", regex=True)
    return (table.rename(columns={"lo": "low", "hi": "high", "quantity": "name in the code"})
            .set_index("parameter")[["mean", "low", "high", "name in the code"]])


def individual_concentrations(idata, df, model=FULL_MODEL, n_draws=400):
    """``kappa_neighbor`` and ``kappa_previous`` of every individual before and after the approach:
    the geometric mean over its steps (posterior mean of the log), and its number of steps."""
    b, individuals = individual_coefficients(idata, model)
    draws = np.linspace(0, len(b) - 1, min(n_draws, len(b))).astype(int)
    rows = []
    for (individual, approach), d in df.groupby([df["Individual"].astype(str), "Approach"]):
        eta = linear_predictors(b[draws][:, [individuals.index(individual)]], d, model)
        rows.append({"Individual": individual, "Flight": str(d["Flight"].iloc[0]), "Approach": int(approach),
                     "steps": len(d), **{k: float(model.concentration(np.mean(v))) for k, v in eta.items()}})
    return pd.DataFrame(rows)


def standardized_at(df, predictor, values):
    """The standardized ``predictor`` at measured ``values`` (m/s, m, or the alignment R).

    The mean and SD of the standardization are read back from the two columns of ``df``, so a
    part of the fitted table, such as one flight, keeps the scale of the fit."""
    column, scale = {"FocalSpeed": ("FocalSpeed_mps", np.log), "NeighborSpeed": ("NeighborSpeed_mps", np.log),
                     "NeighborDistance": ("NeighborDistance_m", np.log),
                     "NeighborAlignment": ("NeighborAlignment_R", alignment_predictor)}[predictor]
    measured, z = scale(df[column].to_numpy(float)), df[predictor].to_numpy(float)
    sd = measured.std() / z.std()
    return (scale(np.asarray(values, float)) - (measured.mean() - sd * z.mean())) / sd


#: The predictors of the response curves: the measured column, the spacing of the grid, and the
#: predictors of the model that are set (the speed of the focal individual and of its neighbors
#: change together).
CURVE_PREDICTORS = {
    "speed": ("FocalSpeed_mps", np.geomspace, ("FocalSpeed", "NeighborSpeed")),
    "distance": ("NeighborDistance_m", np.geomspace, ("NeighborDistance",)),
    "alignment": ("NeighborAlignment_R", np.linspace, ("NeighborAlignment",))}


def predictors_at(df, predictor, value):
    """The columns of the model when a predictor of :data:`CURVE_PREDICTORS` has a measured value."""
    return {c: standardized_at(df, c, value) for c in CURVE_PREDICTORS[predictor][2]}


def relative_parameters(idata, steps, draws, b, model=FULL_MODEL, override=None):
    """Mean direction relative to the neighbor direction, and concentration, ``(draws, steps)``.

    ``b`` are the coefficients, ``(draws, steps or 1, coefficients)``. ``override`` sets columns to
    other values; the previous heading and the group mean direction keep their angles to the neighbors."""
    steps = steps.assign(**(override or {}))
    group_vector = group_vector_of(idata, steps, draws) * unit(-steps["NeighborDirection"])
    V = sum_of_vectors(b, steps.assign(NeighborDirection=0.0, PreviousHeading=steps["RelativePreviousHeading"]),
                       model, group_vector)
    return np.angle(V), np.abs(V)


def some_draws(idata, n, rng):
    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    return rng.choice(total, min(n, total), replace=False)


def some_rows(d, n, rng):
    return d if len(d) <= n else d.iloc[np.sort(rng.choice(len(d), n, replace=False))]


def density_curves(idata, df, predictor, model=FULL_MODEL, *, each_individual=True, n_draws=400, n_steps=300, grid_size=30,
                   n_draws_ind=100, n_steps_ind=60, ind_grid=12, range_q=(0.02, 0.98),
                   ind_range_q=(0.05, 0.95), min_speed=0.03, prob=SUMMARY_HDI_PROB, seed=1):
    """Predictive density at the neighbor direction against speed, distance or alignment.

    ``pop``: ``{"before"/"after": (grid, mean, low, high)}`` for a typical individual (every
    individual-level effect at 0), averaged over observed steps before or after the approach, which keep their other values.
    ``ind``: ``[(individual, "before"/"after", grid, mean)]`` for every individual over its own steps."""
    column, space, _ = CURVE_PREDICTORS[predictor]
    rng = np.random.default_rng(seed)
    b, individuals = individual_coefficients(idata, model)
    draws = rng.choice(len(b), min(n_draws, len(b)), replace=False)
    typical = population(idata, draws, model)[0][:, None]

    def grid_of(d, q, n):
        lo, hi = np.quantile(d[column], q)
        return space(max(lo, min_speed) if predictor == "speed" else lo, hi, n)

    def curve(d, dr, coefficients, grid):
        return np.array([density_at_neighbor_direction(*relative_parameters(idata, d, dr, coefficients, model, predictors_at(df, predictor, v))).mean(1)
                         for v in grid])

    out = {"pop": {}, "ind": []}
    for key, p in (("before", 0), ("after", 1)):
        d = df[df["Approach"] == p]
        grid = grid_of(d, range_q, grid_size)
        y = curve(some_rows(d, n_steps, rng), draws, typical, grid)
        out["pop"][key] = (grid, y.mean(1), *linear_hdi(y, prob, axis=1))
    dr = draws[:n_draws_ind]
    for (individual, p), d in df.groupby([df["Individual"].astype(str), "Approach"]) if each_individual else ():
        if len(d) >= 5:
            grid = grid_of(d, ind_range_q, ind_grid)
            if grid[-1] > grid[0]:
                y = curve(some_rows(d, n_steps_ind, rng), dr, b[dr][:, [individuals.index(individual)]], grid)
                out["ind"].append((individual, "after" if p else "before", grid, y.mean(1)))
    return out


def average_density(mu, kappa, theta):
    """Mean von Mises density over all entries of ``mu`` and ``kappa``, at each ``theta``."""
    return np.array([vonmises_pdf(t, mu, kappa).mean() for t in theta])


def relative_densities(idata, df, predictor, model=FULL_MODEL, *, n=3, n_draws=100, n_steps=500, n_theta=180,
                       range_q=(0.02, 0.98), min_speed=0.03, seed=7):
    """Predicted headings relative to the neighbors at ``n`` values across the range before and after the approach:
    ``{"theta", "before"/"after": [(value, density), ...]}``, for the curves of :func:`density_curves`."""
    column, space, _ = CURVE_PREDICTORS[predictor]
    rng = np.random.default_rng(seed)
    draws = some_draws(idata, n_draws, rng)
    typical = population(idata, draws, model)[0][:, None]
    out = {"theta": np.linspace(-np.pi, np.pi, n_theta, endpoint=False)}
    for key, p in (("before", 0), ("after", 1)):
        d = df[df["Approach"] == p]
        lo, hi = np.quantile(d[column], range_q)
        steps = some_rows(d, n_steps, rng)
        out[key] = [(float(v), average_density(
            *relative_parameters(idata, steps, draws, typical, model, predictors_at(df, predictor, v)), out["theta"]))
            for v in space(max(lo, min_speed) if predictor == "speed" else lo, hi, n)]
    return out


def joint_density(idata, df, x, y, model=FULL_MODEL, *, grid_size=30, n_draws=200, n_steps=200, range_q=(0.01, 0.99),
                  hull_q=0.02, min_speed=0.03, seed=3):
    """Predictive density at the neighbor direction over a grid of two predictors, in the format
    of :func:`joint_density.joint_density_grid` (for a typical individual; ``inside`` is the region
    that holds 98% of the steps before or after the approach)."""
    from .joint_density import steps_region

    rng = np.random.default_rng(seed)
    draws = some_draws(idata, n_draws, rng)
    typical, out = population(idata, draws, model)[0][:, None], {}
    for key, p in (("before", 0), ("after", 1)):
        d = df[df["Approach"] == p]
        steps, grids = some_rows(d, n_steps, rng), []
        for name in (x, y):
            column, space, _ = CURVE_PREDICTORS[name]
            lo, hi = np.quantile(d[column], range_q)
            grids.append(space(max(lo, min_speed) if name == "speed" else lo, hi, grid_size))
        density = np.array([[density_at_neighbor_direction(*relative_parameters(
            idata, steps, draws, typical, model, {**predictors_at(df, x, v), **predictors_at(df, y, w)})).mean() for v in grids[0]]
            for w in grids[1]])
        out[key] = {"x": grids[0], "y": grids[1], "density": density,
                    "inside": steps_region(d, x, y, *grids, hull_q=hull_q, rng=rng)}
    return out
