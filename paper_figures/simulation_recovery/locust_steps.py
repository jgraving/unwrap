"""How the steps of the simulated locusts compare with those of the real ones.

Usage::

    python paper_figures/simulation_recovery/locust_steps.py fit
    python paper_figures/simulation_recovery/locust_steps.py figure --output-dir DIR \\
        --font-dir /path/to/arial-fonts

``fit`` searches, from four starting points each, for two sets of values, by comparing simulated
locusts with the data at each order and each density:

* ``scenarios.LOCUST_TURNS``: the speed and damping of
  :func:`simulation_recovery.scenarios.wandering_headings`, and how they change with density and
  order, from the residual autocorrelation 1 to 3 steps apart, its SD between locusts and the
  turning-angle correlation;
* the values of κ in ``scenarios.LOCUST_TRUTH``, from the mean and SD between locusts of the
  observed mean resultant length of each locust's headings.

``figure`` draws ``simulation_locust_steps`` (PDF and PNG) and writes its values to
``simulation_locust_steps.csv``. It also shows two measures that ``fit`` does not use: the
difference between the first and second half of each walk, and the mean resultant length of the
locusts' observed mean directions. If real locusts changed their direction during a walk, their
halves would differ more than those of simulated locusts, which keep one mean direction.
"""
from __future__ import annotations

import argparse
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPTS = Path(__file__).resolve().parents[1]
for folder in (SCRIPTS.parent / "notebooks", SCRIPTS):  # notebooks/ holds locust_marching
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))

from simulation_recovery import scenarios  # noqa: E402
from simulation_recovery.figures import DARK, GREY, OUT, style_axes  # noqa: E402
from simulation_recovery.scenario_figures import PETROL, panel_label, title  # noqa: E402
from unwrap.autocorrelation import Steps, pearson, turn_products  # noqa: E402

LAGS = np.arange(1, 16)
#: Locusts with fewer pairs of turns, or steps, are left out of the averages over locusts.
MIN_TURN_PAIRS, MIN_STEPS, MIN_STEPS_HALVES = 10, 20, 30
SUBCOMMANDS = ("fit", "figure")


def locust_steps():
    """The headings, density and order that the study's models are fitted to."""
    from locust_marching import fit
    from unwrap import cache, pinned

    root = pinned.fetch(fit.PIN_CACHE, fit.PIN_ROWS_SHA256, fit.ROWS_REVISION, download=True,
                        repo=pinned.FITS_REPO)
    return cache.load_data_rows(root / next(iter(fit.PIN_ROWS_SHA256)))


def locust_sums(df):
    """Per locust, everything that :func:`measures` needs, so that locusts can be resampled."""
    y, code = df["y"].to_numpy(float), df["animal_id"].cat.codes.to_numpy()
    steps = Steps(code)
    n = np.bincount(code)
    heading = np.exp(1j * y)
    residual = heading - (steps.sum(heading) / n)[code]
    squares = steps.sum(np.abs(residual) ** 2)
    products, pairs = np.empty((2, len(LAGS), len(n)))
    for row, lag in enumerate(LAGS):
        i, j = steps.pairs(lag)
        products[row] = steps.sum((residual[i] * residual[j].conj()).real, i)
        pairs[row] = np.bincount(code[i], minlength=len(n))
    turns = turn_products(y, steps)
    first = np.arange(len(y)) - np.r_[0, np.cumsum(n)[:-1]][code] < (n // 2)[code]
    halves = [steps.sum(np.where(part, heading, 0)) / np.maximum(np.bincount(code, part), 1)
              for part in (first, ~first)]
    with np.errstate(divide="ignore", invalid="ignore"):
        return {"products": products, "pairs": pairs, "squares": squares, "n": n,
                "mean": steps.sum(heading) / n,
                "own": np.where(n >= MIN_STEPS, products[0] / pairs[0] / (squares / n), np.nan),
                "turn": np.where(turns[0] >= MIN_TURN_PAIRS, pearson(*turns), np.nan),
                "halves": np.where(n >= MIN_STEPS_HALVES, np.abs(halves[0] - halves[1]), np.nan),
                "angle": np.where(n >= MIN_STEPS_HALVES,
                                  np.degrees(np.abs(np.angle(halves[0] * halves[1].conj()))), np.nan)}


def measures(sums, rows=slice(None)):
    """The measures over the locusts ``rows``."""
    s = {name: values[..., rows] for name, values in sums.items()}
    autocorrelation = (s["products"].sum(-1) / s["pairs"].sum(-1)) / (s["squares"].sum() / s["n"].sum())
    return {**{f"autocorrelation_{lag}": v for lag, v in zip(LAGS, autocorrelation)},
            "turning_angle_correlation": np.nanmean(s["turn"]), "sd_between_locusts": np.nanstd(s["own"]),
            "difference_of_halves": np.nanmean(s["halves"]), "angle_of_halves": np.nanmedian(s["angle"]),
            "headings": np.abs(s["mean"]).mean(), "sd_of_headings": np.abs(s["mean"]).std(),
            "directions": np.abs(np.mean(s["mean"] / np.abs(s["mean"])))}


def by_condition(sums, density, order, names):
    """The measures ``names`` for each order and each density, ``(12, names)``."""
    rows = [np.isclose(values, level) for values in (order, density) for level in np.unique(values.round(4))]
    return np.array([[measures(sums, r)[name] for name in names] for r in rows])


def simulate(seed, steps="like the locusts", copies=1, **values):
    """:func:`locust_sums` of ``copies`` simulated datasets, with effects of density and order
    on both concentrations. ``values`` are the arguments ``turns`` and ``true_values`` of
    ``scenarios.simulate_locust_directions``."""
    rng = np.random.default_rng(seed)
    cell = {"truth": "both", "steps": steps}
    parts = [locust_sums(scenarios.simulate_locust_directions(cell, rng, **values)[0])
             for _ in range(copies)]
    return {name: np.concatenate([p[name] for p in parts], axis=-1) for name in parts[0]}


def as_turns(x):
    return {"turns": {"speed": tuple(x[:3]), "damping": tuple(x[3:6]), "sd": abs(x[6])}}


def as_concentration(x):
    return {"true_values": {**scenarios.LOCUST_TRUTH, "kappa_intercept": x[0],
                            "kappa_slope": tuple(x[1:4]), "sigma": abs(x[4])}}


#: What ``fit`` searches for: the measures it compares, the function that turns the numbers into
#: arguments of :func:`simulate`, the first steps of the search and the starting points.
SEARCHES = {
    "turns": (["autocorrelation_1", "autocorrelation_2", "autocorrelation_3",
               "turning_angle_correlation", "sd_between_locusts"], as_turns,
              [0.15, 0.1, 0.1, 0.3, 0.25, 0.25, 0.08],
              [[0.62, 0.10, 0.17, 1.7, 0.0, 0.45, 0.25], [0.65, 0.05, 0.10, 1.7, 0.3, 0.30, 0.25],
               [0.60, 0.15, 0.20, 1.5, -0.2, 0.50, 0.20], [0.70, 0.0, 0.15, 2.0, 0.2, 0.40, 0.30]]),
    "concentration": (["headings", "sd_of_headings"], as_concentration, [0.4, 0.2, 0.4, 0.2, 0.3],
                      [[0.5, 0.19, 0.85, 0.4, 0.68], [0.0, 0.2, 1.5, 0.4, 0.8],
                       [0.2, 0.1, 1.2, 0.3, 1.0], [-0.3, 0.2, 2.0, 0.3, 0.7]])}


def fit_values(search, start, evaluations=170):
    """Nelder-Mead from ``start``. Returns the distance (sum of squared differences from the
    data in standard errors, over the measures at 6 orders and 6 densities) and the values."""
    from scipy.optimize import minimize

    names, arguments, first_steps, _ = SEARCHES[search]
    design = pd.read_csv(scenarios.LOCUST_DESIGN)
    density, order = design["t_density"].to_numpy(), design["t_order"].to_numpy()
    data = locust_sums(locust_steps())
    target = by_condition(data, density, order, names)
    rng = np.random.default_rng(1)
    resampled = []
    for _ in range(300):
        pick = rng.integers(0, len(design), len(design))
        resampled.append(by_condition({k: v[..., pick] for k, v in data.items()}, density[pick],
                                      order[pick], names))
    se = np.std(resampled, axis=0)

    def distance(x, seed=5, copies=3):
        found = by_condition(simulate(seed, copies=copies, **arguments(x)),
                             np.tile(density, copies), np.tile(order, copies), names)
        return np.sum(((found - target) / se) ** 2)

    start = np.array(start)
    simplex = np.vstack([start, start + np.diag(first_steps)])
    best = minimize(distance, start, method="Nelder-Mead",
                    options={"maxfev": evaluations, "initial_simplex": simplex})
    return distance(best.x, seed=99, copies=20), best.x


#: Panels of the figure: title, measure, label of the y axis. The first is over the steps
#: apart, the others over order.
PANELS = [("Residual autocorrelation", None, "Correlation"),
          ("Residual autocorrelation\nof successive steps", "autocorrelation_1", "Correlation"),
          ("Turning-angle correlation", "turning_angle_correlation", "Correlation"),
          ("First and second half\nof a walk", "difference_of_halves", "Difference of mean vectors"),
          ("Observed headings\nof each locust", "headings", "Mean resultant length"),
          ("Observed mean directions\nof the locusts", "directions", "Mean resultant length")]


def comparison(datasets=100, resamples=1000):
    """One row per source (the data and the two kinds of simulated steps), order (NaN for all
    locusts) and measure: the mean over simulated datasets and their central 90%, or the value
    of the data and its bootstrap interval over locusts."""
    order = pd.read_csv(scenarios.LOCUST_DESIGN)["t_order"].to_numpy()
    data = locust_sums(locust_steps())
    rng = np.random.default_rng(0)
    picks = [rng.integers(0, len(order), len(order)) for _ in range(resamples)]
    simulated = {steps: [simulate(1000 + seed, steps=steps) for seed in range(datasets)]
                 for steps in scenarios.LOCUST_STEPS}
    rows = []
    for level in (np.nan, *np.unique(order)):
        at = np.ones(len(order), bool) if np.isnan(level) else np.isclose(order, level)
        for source, values in [("data", [measures(data, p[at[p]]) for p in picks])] + [
                (steps, [measures(s, at) for s in sets]) for steps, sets in simulated.items()]:
            table = pd.DataFrame(values)
            center = measures(data, at) if source == "data" else table.mean()
            rows += [{"source": source, "order": (level + 1) / 2, "measure": m, "value": center[m],
                      "lo": table[m].quantile(0.05), "hi": table[m].quantile(0.95)} for m in table]
    return pd.DataFrame(rows)


def steps_figure(table):
    import matplotlib as mpl
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 3, figsize=(6.2, 4.0))
    fig.subplots_adjust(left=0.075, right=0.99, top=0.86, bottom=0.09, wspace=0.36, hspace=0.62)
    looks = {"independent": (GREY, "simulated, independent steps"),
             "like the locusts": (PETROL, "simulated, correlated steps"), "data": (DARK, "real locusts")}
    for ax, letter, (text, measure, ylabel) in zip(axes.flat, "abcdef", PANELS):
        for source, (color, _) in looks.items():
            rows = table[table["source"] == source]
            if measure is None:
                rows = rows[rows["order"].isna()].set_index("measure").loc[
                    [f"autocorrelation_{lag}" for lag in LAGS]]
                x = LAGS
            else:
                rows = rows[rows["order"].notna() & (rows["measure"] == measure)]
                x = rows["order"]
            if source == "data":
                ax.errorbar(x, rows["value"], [rows["value"] - rows["lo"], rows["hi"] - rows["value"]],
                            color=color, fmt="o-", ms=2.4, lw=0.7, elinewidth=0.7)
            else:
                ax.fill_between(x, rows["lo"], rows["hi"], color=color, alpha=0.25, lw=0)
                ax.plot(x, rows["value"], color=color, lw=1.1)
        style_axes(ax)
        title(ax, text)
        panel_label(ax, letter, x=-0.1, y=1.03)
        ax.set_ylabel(ylabel, fontsize=6.5, labelpad=1)
        ax.set_xlabel("Steps apart" if measure is None else "Order", fontsize=6.5, labelpad=1)
        ax.set_xticks([1, 5, 10, 15] if measure is None else [0, 0.5, 1])
        if letter in "ef":
            ax.set_ylim(0, 1)
        elif letter == "d":
            ax.set_ylim(0, None)
        else:
            ax.axhline(0, color=GREY, lw=0.6, zorder=0)
    handles = [mpl.lines.Line2D([], [], color=color, lw=1.1, marker="o" if source == "data" else None,
                                ms=2.4, label=label) for source, (color, label) in looks.items()]
    fig.legend(handles=handles[::-1], loc="upper left", bbox_to_anchor=(0.05, 1.0), ncol=3, fontsize=6.5,
               frameon=False, columnspacing=1.6)
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("command", choices=SUBCOMMANDS)
    ap.add_argument("--font-dir", type=Path, default=None)
    ap.add_argument("--output-dir", type=Path, default=OUT)
    a = ap.parse_args()
    if a.command == "fit":
        tasks = [(name, start) for name, search in SEARCHES.items() for start in search[-1]]
        with Pool() as pool:
            found = pool.starmap(fit_values, tasks, chunksize=1)
        for name in SEARCHES:
            print(name)
            for distance, x in sorted((f for t, f in zip(tasks, found) if t[0] == name), key=lambda f: f[0]):
                print(f"  distance {distance:.1f}: {x.round(2).tolist()}")
        return
    import matplotlib as mpl
    from unwrap.plots import resolve_fonts
    from unwrap.plots.export import save_pdf

    resolve_fonts(a.font_dir)
    mpl.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "axes.unicode_minus": True})
    table = comparison()
    a.output_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(a.output_dir / "simulation_locust_steps.csv", index=False, float_format="%.4g")
    fig = steps_figure(table)
    save_pdf(fig, a.output_dir / "simulation_locust_steps.pdf")
    fig.savefig(a.output_dir / "simulation_locust_steps.png", dpi=300)


if __name__ == "__main__":
    main()
