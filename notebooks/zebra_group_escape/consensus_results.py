"""Results of the consensus fits of :mod:`consensus`: estimates, the split of the approach
effect, response curves and the concentration on each direction."""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi
from unwrap.vonmises import vonmises_pdf

from .consensus import (
    NEIGHBOR_TERMS, PARTS, SPEC, Spec, course_of, draws_of, log_concentrations, population,
    population_coefficients, resultant, unit, zebra_coefficients,
)
from .step_terms import SUMMARY_HDI_PROB, distance_to_z, speed_override, window_density


def summary_rows(draws, prob=SUMMARY_HDI_PROB):
    """Mean, HDI and probability of a positive value of each entry of ``{quantity: draws}``."""
    return pd.DataFrame([{"quantity": name, "mean": float(v.mean()),
                          **dict(zip(("lo", "hi"), linear_hdi(v, prob))),
                          "probability_above_0": float((v > 0).mean())} for name, v in draws.items()])


def coefficient_table(idata, spec=Spec()):
    """The population coefficients (log scale) and their SDs between zebras, and the length
    of the group directions (at the average speed)."""
    d = {f"{p}_{t}": draws_of(idata, f"{p}_{t}") for p, t in spec.coefficients()}
    d.update({f"{p}_{t}_sd": draws_of(idata, f"{p}_{t}_sd") for p, t in spec.coefficients() if spec.varies(t)})
    if spec.course:
        c = draws_of(idata, "course_vector")
        for k, label in enumerate(idata.posterior["course"].to_numpy()):
            d[f"course length, {label}"] = np.hypot(c[:, k, 0], c[:, k, 1])
        if spec.course_speed:
            d["course_SpeedZ"] = draws_of(idata, "course_SpeedZ")
    return summary_rows(d)


def mediators_of(spec):
    """The factors of the approach effect besides the approach itself, and their columns."""
    out = {}
    if spec.nbr:
        out.update({"Speed": ["SpeedZ", "NeighborSpeedZ"], "Neighbor distance": ["DistanceZ"]})
    if spec.each_neighbor:
        out["Neighbor alignment"] = ["GroupAlignment"]
    if spec.own is not None:
        out[OWN] = ["OwnRel"]
    if spec.course:
        out[COURSE] = ["course_step"]
    return out


OWN, COURSE = "Own previous heading", "Group direction"


def split_approach(idata, df, spec=Spec(), *, n_draws=400, n_pairs=20_000, seed=0):
    """The approach effect on the density at the neighbor direction, split into its parts.

    The split is that of the study (:func:`unwrap.mediation.split_effect`) for zebras
    drawn from the population, a new one for each pair of steps and posterior draw. ``Direct`` is the change in both concentrations that the
    predictors do not explain. The approach also changes where a zebra was heading before the
    step, and the group direction. Neither is following, so both are mediators.
    The group direction has the strength that it has at the speed of its own step.

    Returns the split and a function with the mean directions (relative to the neighbors) and
    concentrations of a table of steps."""
    from unwrap.mediation import split_effect

    rng = np.random.default_rng(seed)
    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    draws = rng.choice(total, min(n_draws, total), replace=False)
    b = population_coefficients(idata, draws, n_pairs, rng, spec)
    # every step's group direction relative to its neighbor direction; course_step is its row
    steps = df.reset_index(drop=True).assign(course_step=np.arange(len(df)))
    course = course_of(idata, df, draws) * unit(-df["GroupHeading"]) if spec.course else None

    def parameters(table):
        table = table.assign(GroupHeading=0.0, PreviousHeading=table.get("OwnRel", 0.0))
        c = course[:, table["course_step"].to_numpy(int)] if spec.course else 0.0
        V = resultant(b, table, spec, c)
        return np.angle(V), np.abs(V)

    mediators = mediators_of(spec)
    columns = [c for cs in mediators.values() for c in cs]
    split = split_effect(lambda table: window_density(*parameters(table)).mean(1),
                         steps[["Approach", *columns]], "Approach", mediators, n_pairs=n_pairs, seed=rng)
    return split, parameters


def approach_effect(idata, df, spec=Spec(), *, prob=SUMMARY_HDI_PROB, **settings):
    """Mean and HDI of the parts of :func:`split_approach`. ``Without own heading and shared
    direction`` is the effect with both as before the approach."""
    split, _ = split_approach(idata, df, spec, **settings)
    everything = frozenset(split.contributions)
    rows = {**split.contributions, "Total": split.total, "Before the approach": split.control,
            "After the approach": split.treated,
            "Without own heading": split.responses[everything - {OWN}] - split.control,
            "Without own heading and group direction":
                split.responses[everything - {OWN, COURSE}] - split.control}
    return summary_rows(rows, prob)


def approach_decomposition(idata, df, spec=SPEC, *, prob=SUMMARY_HDI_PROB, n_theta=181, **settings):
    """:func:`split_approach` in the format of :func:`posthoc.approach_decomposition`: the
    density at the neighbor direction (``R``) and the distribution of the relative headings
    (``density``) before the approach, with the direct effect alone, and after the approach, and
    the contributions (``contrib``)."""
    split, parameters = split_approach(idata, df, spec, **settings)
    theta = np.linspace(-np.pi, np.pi, n_theta)
    states = {"pre": frozenset(), "direct": frozenset({"Direct"}), "post": frozenset(split.contributions)}
    some = (slice(None, None, 4), slice(None, None, 40))
    return {"R": {k: (float(split.responses[c].mean()), *linear_hdi(split.responses[c], prob))
                  for k, c in states.items()},
            "contrib": split.table(prob), "theta": theta, "stat": "density",
            "density": {k: average_density(*(v[some] for v in parameters(split.pairs.table(c))), theta)
                        for k, c in states.items()}}


def weight_effect(idata, df, spec=SPEC, *, n_draws=1000, prob=SUMMARY_HDI_PROB):
    """The approach effect on each concentration, on the log scale, and its split.

    For the average zebra and the predictors of the steps of each period. ``kappa before``
    and ``kappa after`` are the geometric means over those steps. The log concentrations are
    linear in the predictors, so the mean predictors of each period give the exact split."""
    from unwrap.mediation import split_effect

    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    draws = np.linspace(0, total - 1, min(n_draws, total)).astype(int)
    b, tables = population(idata, draws, spec)[0][:, None], []
    for part, name in PARTS.items():
        if getattr(spec, part) is None:
            continue
        terms = list(getattr(spec, part))
        mediators = {k: [c for c in v if c in terms] for k, v in mediators_of(spec).items()}
        mediators = {k: v for k, v in mediators.items() if v}

        def response(table, part=part):
            full = table.reindex(columns=["Approach", *NEIGHBOR_TERMS], fill_value=0.0)
            return np.broadcast_to(log_concentrations(b, full, spec)[part], (len(b), len(table))).mean(-1)

        if mediators:
            means = df.groupby("Approach", as_index=False)[terms].mean()
            split = split_effect(response, means, "Approach", mediators, n_pairs=1)
            parts, before, after = split.contributions, split.control, split.treated
        else:
            before, after = (response(pd.DataFrame({"Approach": [a]})) for a in (0.0, 1.0))
            parts = {"Direct": after - before}
        rows = {**parts, "Total": after - before, "kappa before": np.exp(before), "kappa after": np.exp(after)}
        tables.append(summary_rows(rows, prob).assign(part=name))
    return pd.concat(tables, ignore_index=True)


# --- tables and figures of the study ----------------------------------------

TERM_NAMES = {"SpeedZ": "focal speed", "NeighborSpeedZ": "neighbors' speed", "DistanceZ": "neighbor distance"}


def estimates(idata, spec=SPEC):
    """:func:`coefficient_table` with a description of each parameter."""
    def words(name):
        if name.startswith("course length, "):
            return f"Group direction, {name.split(', ', 1)[1]}: concentration"
        if name == "course_SpeedZ":
            return "Group direction: focal speed"
        part, term = name.split("_", 1)
        sd = term.endswith("_sd")
        term = term.removesuffix("_sd")
        what = {"Intercept": "before the approach", "Approach": "change with the approach"}.get(term)
        if what is None:
            slope = TERM_NAMES[term.removeprefix("Approach:")]
            what = f"change in the slope of {slope}" if ":" in term else slope
        head = "Following" if part == "nbr" else "Persistence"
        return f"{head}: {what}" + (", SD between individuals" if sd else "")

    table = coefficient_table(idata, spec)
    table.insert(0, "parameter", [words(q) for q in table["quantity"]])
    table["quantity"] = table["quantity"].str.replace("^course length, .*", "length of course_vector", regex=True)
    return (table.rename(columns={"lo": "low", "hi": "high", "quantity": "name in the code"})
            .set_index("parameter")[["mean", "low", "high", "name in the code"]])


def group_direction_table(idata, prob=SUMMARY_HDI_PROB):
    """The estimates of :func:`models.group_direction_model`: the group direction of each
    flight and period (compass degrees), and the concentration on the log scale."""
    from unwrap.circular import circular_mean
    from unwrap.link.numpy import circular_modulo

    name = "Observation:Condition"
    directions = draws_of(idata, name)
    rows = []
    for k, label in enumerate(idata.posterior[name][idata.posterior[name].dims[-1]].to_numpy()):
        mean = circular_mean(directions[:, k])
        v = np.rad2deg(mean % (2 * np.pi) + circular_modulo(directions[:, k] - mean))
        label = str(label).replace("pre-approach", "before").replace("post-approach", "after")
        rows.append((f"Group direction, {label} (compass degrees)", float(v.mean()), *linear_hdi(v, prob), name))
    for term, words in {"Intercept": "before the approach", "Approach": "change with the approach",
                        "1|Track_sigma": "before the approach, SD between individuals",
                        "Approach|Track_sigma": "change with the approach, SD between individuals"}.items():
        v = draws_of(idata, f"kappa_{term}")
        rows.append((f"Concentration: {words}", float(v.mean()), *linear_hdi(v, prob), f"kappa_{term}"))
    return pd.DataFrame(rows, columns=["parameter", "mean", "low", "high", "name in the code"]).set_index("parameter")


def individual_concentrations(idata, df, spec=SPEC, n_draws=400):
    """Following and persistence of every zebra in each period: the geometric mean over its
    steps (posterior mean of the log), and its number of steps."""
    b, tracks = zebra_coefficients(idata, spec)
    draws = np.linspace(0, len(b) - 1, min(n_draws, len(b))).astype(int)
    rows = []
    for (track, period), d in df.groupby([df["Track"].astype(str), "Approach"]):
        eta = log_concentrations(b[draws][:, [tracks.index(track)]], d, spec)
        rows.append({"Track": track, "Observation": str(d["Observation"].iloc[0]), "Approach": int(period),
                     "steps": len(d), **{PARTS[p]: float(np.exp(np.mean(v))) for p, v in eta.items()}})
    return pd.DataFrame(rows)


#: The raw column of each predictor of the response curves, its scale, and the columns of
#: the model at a raw value (speed sets the zebra's and its neighbors' speed together).
CURVE_PREDICTORS = {
    "speed": ("Speed", np.geomspace, speed_override),
    "distance": ("GroupDistance", np.geomspace, lambda df, v: {"DistanceZ": distance_to_z(df, v)}),
    "alignment": ("GroupAlignment", np.linspace, lambda df, v: {"GroupAlignment": v})}


def relative_parameters(idata, steps, draws, b, spec=SPEC, override=None):
    """Mean direction relative to the neighbor direction, and concentration, ``(draws, steps)``.

    ``b`` are the coefficients, ``(draws, steps or 1, coefficients)``. ``override`` sets columns to
    other values; the previous heading and the group direction keep their angles to the neighbors."""
    steps = steps.assign(**(override or {}))
    course = course_of(idata, steps, draws) * unit(-steps["GroupHeading"])
    V = resultant(b, steps.assign(GroupHeading=0.0, PreviousHeading=steps["OwnRel"]), spec, course)
    return np.angle(V), np.abs(V)


def some_draws(idata, n, rng):
    total = draws_of(idata, "nbr_Intercept").size
    return rng.choice(total, min(n, total), replace=False)


def some_rows(d, n, rng):
    return d if len(d) <= n else d.iloc[np.sort(rng.choice(len(d), n, replace=False))]


def density_curves(idata, df, predictor, spec=SPEC, *, individuals=True, n_draws=400, n_steps=300, grid_size=30,
                   n_draws_ind=100, n_steps_ind=60, ind_grid=12, range_q=(0.02, 0.98),
                   ind_range_q=(0.05, 0.95), min_speed=0.03, prob=SUMMARY_HDI_PROB, seed=1):
    """Predictive density at the neighbor direction against speed, distance or alignment.

    ``pop``: ``{"pre"/"post": (grid, mean, low, high)}`` for a typical zebra (every zebra-level
    effect at 0), averaged over observed steps of the period, which keep their other values.
    ``ind``: ``[(track, "pre"/"post", grid, mean)]`` for every zebra over its own steps."""
    column, space, at = CURVE_PREDICTORS[predictor]
    rng = np.random.default_rng(seed)
    b, tracks = zebra_coefficients(idata, spec)
    draws = rng.choice(len(b), min(n_draws, len(b)), replace=False)
    typical = population(idata, draws, spec)[0][:, None]

    def grid_of(d, q, n):
        lo, hi = np.quantile(d[column], q)
        return space(max(lo, min_speed) if predictor == "speed" else lo, hi, n)

    def curve(d, dr, coefficients, grid):
        return np.array([window_density(*relative_parameters(idata, d, dr, coefficients, spec, at(df, v))).mean(1)
                         for v in grid])

    out = {"pop": {}, "ind": []}
    for key, p in (("pre", 0), ("post", 1)):
        d = df[df["Approach"] == p]
        grid = grid_of(d, range_q, grid_size)
        y = curve(some_rows(d, n_steps, rng), draws, typical, grid)
        out["pop"][key] = (grid, y.mean(1), *linear_hdi(y, prob, axis=1))
    dr = draws[:n_draws_ind]
    for (track, p), d in df.groupby([df["Track"].astype(str), "Approach"]) if individuals else ():
        if len(d) >= 5:
            grid = grid_of(d, ind_range_q, ind_grid)
            if grid[-1] > grid[0]:
                y = curve(some_rows(d, n_steps_ind, rng), dr, b[dr][:, [tracks.index(track)]], grid)
                out["ind"].append((track, "post" if p else "pre", grid, y.mean(1)))
    return out


def average_density(mu, kappa, theta):
    """Mean von Mises density over all entries of ``mu`` and ``kappa``, at each ``theta``."""
    return np.array([vonmises_pdf(t, mu, kappa).mean() for t in theta])


def relative_densities(idata, df, predictor, spec=SPEC, *, n=3, n_draws=100, n_steps=500, n_theta=180,
                       range_q=(0.02, 0.98), min_speed=0.03, seed=7):
    """Predicted headings relative to the neighbors at ``n`` values across each period's range:
    ``{"theta", "pre"/"post": [(value, density), ...]}``, for the curves of :func:`density_curves`."""
    column, space, at = CURVE_PREDICTORS[predictor]
    rng = np.random.default_rng(seed)
    draws = some_draws(idata, n_draws, rng)
    typical = population(idata, draws, spec)[0][:, None]
    out = {"theta": np.linspace(-np.pi, np.pi, n_theta, endpoint=False)}
    for key, p in (("pre", 0), ("post", 1)):
        d = df[df["Approach"] == p]
        lo, hi = np.quantile(d[column], range_q)
        steps = some_rows(d, n_steps, rng)
        out[key] = [(float(v), average_density(
            *relative_parameters(idata, steps, draws, typical, spec, at(df, v)), out["theta"]))
            for v in space(max(lo, min_speed) if predictor == "speed" else lo, hi, n)]
    return out


def joint_density(idata, df, x, y, spec=SPEC, *, grid_size=30, n_draws=200, n_steps=200, range_q=(0.01, 0.99),
                  hull_q=0.02, min_speed=0.03, seed=3):
    """Predictive density at the neighbor direction over a grid of two predictors, in the format
    of :func:`joint_density.joint_density_grid` (for a typical zebra; ``inside`` is the region
    that holds 98% of the steps of the period)."""
    from .joint_density import steps_region

    rng = np.random.default_rng(seed)
    draws = some_draws(idata, n_draws, rng)
    typical, out = population(idata, draws, spec)[0][:, None], {}
    for key, p in (("pre", 0), ("post", 1)):
        d = df[df["Approach"] == p]
        steps, grids = some_rows(d, n_steps, rng), []
        for name in (x, y):
            column, space, _ = CURVE_PREDICTORS[name]
            lo, hi = np.quantile(d[column], range_q)
            grids.append(space(max(lo, min_speed) if name == "speed" else lo, hi, grid_size))
        at_x, at_y = (CURVE_PREDICTORS[name][2] for name in (x, y))
        density = np.array([[window_density(*relative_parameters(
            idata, steps, draws, typical, spec, {**at_x(df, v), **at_y(df, w)})).mean() for v in grids[0]]
            for w in grids[1]])
        out[key] = {"x": grids[0], "y": grids[1], "density": density,
                    "inside": steps_region(d, x, y, *grids, hull_q=hull_q, rng=rng)}
    return out
