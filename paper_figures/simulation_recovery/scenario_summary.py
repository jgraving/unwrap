"""Tables of the results of ``scenarios.py``.

    python paper_figures/simulation_recovery/scenario_summary.py --runs DIR \\
        [--refits DIR1 DIR2] [--output-dir OUT]

Reads the JSON file of every dataset in ``DIR/<study>`` and writes, one row per
condition:

* ``scenario_checks.csv``: how many fits passed the convergence checks;
* ``scenario_parameters.csv``: coverage of the 90% intervals, bias, and the actual
  error relative to the posterior SD, over the datasets whose fit passed, and over all;
* ``scenario_selection.csv``: how often each candidate was ranked first, and by how
  much, over the datasets on which every compared candidate passed, and over all.

``--refits`` names the runs of ``scenarios.py --refit``, in the order of their
attempts. The two last tables then have a third set of rows, ``refitted``: a dataset
on which a model that can describe it failed the checks is replaced by the first
attempt on which all such models passed.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPTS = Path(__file__).resolve().parents[1]
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from simulation_recovery.figures import OUT, binom_se, passed  # noqa: E402
from simulation_recovery.scenarios import STUDIES  # noqa: E402


def load(runs):
    """The results of every dataset, without repeats."""
    files = {p.name: p for study in STUDIES for p in sorted((Path(runs) / study).glob("*.json"))}
    return [json.loads(p.read_text()) for p in files.values()]


def adequate_fits(entry):
    """The names in ``fits`` of the models that can describe the dataset. The others
    miss a feature of the data, or have a component that the data do not show."""
    lacking = {"individual_directions": {"shared direction"}}.get(entry["study"], set())
    if entry["study"] in ("two_directions", "part_directed"):
        lacking = set(entry["fits"]) - {entry["cell"]["truth"]}
    return [name for name in entry["fits"] if name not in lacking]


def with_refits(entries, refits):
    """``entries`` with failed datasets replaced by their first attempt that passed."""
    def good(entry):
        return all(passed(entry["fits"][name]) for name in adequate_fits(entry))

    attempts = [{(e["study"], e["cell_index"], e["rep"]): e for e in load(d)} for d in refits]
    out = []
    for e in entries:
        key = (e["study"], e["cell_index"], e["rep"])
        again = [] if good(e) else [a[key] for a in attempts if key in a and good(a[key])]
        out.append(again[0] if again else e)
    return out


def fit_of(params_name, study):
    """The name in ``fits`` of the fit that ``params_name`` describes."""
    return {"few_individuals": f"treatment, {params_name}",
            "correlated_steps": f"x, {params_name}"}.get(study, params_name)


def fits_compared(loo_name, study, models):
    """The names in ``fits`` of the candidates in one comparison."""
    if study == "few_individuals":
        return [f"{m}, {loo_name}" for m in models]
    if study == "correlated_steps":
        return [f"{m}, {loo_name.split(', ')[1]}" for m in models]
    return list(models)


def tables(entries):
    """``(checks, parameters, selection)``, one row per dataset and item."""
    checks, params, selection = [], [], []
    for e in entries:
        study = e["study"]
        key = {"study": study, "condition": e["cell_index"], "rep": e["rep"]}
        ok = {name: passed(f) for name, f in e["fits"].items()}
        checks += [{**key, "fit": name, "passed": ok[name], **f} for name, f in e["fits"].items()]
        for fit, values in e["params"].items():
            params += [{**key, "fit": fit, "parameter": p, "passed": ok[fit_of(fit, study)], **v}
                       for p, v in values.items()]
        for name, kinds in e["loo"].items():
            for kind, rows in kinds.items():
                models = [r["model"] for r in rows]
                good = all(ok[f] for f in fits_compared(name, study, models))
                # The standard error over individuals has a separate column.
                selection += [{**key, "comparison": name, "unit": kind, "passed": good,
                               "best": models[0], **r,
                               "se_delta": r.get("se_delta_group", r["se_delta"])} for r in rows]
    return tuple(pd.DataFrame(t) for t in (checks, params, selection))


def summarise_checks(checks):
    by = checks.groupby(["study", "condition", "fit"], sort=False)
    return by.agg(datasets=("passed", "size"), passed=("passed", "sum"),
                  worst_rhat=("max_rhat", "max"), divergent_fits=("divergences", lambda d: (d > 0).sum()),
                  median_seconds=("seconds", "median")).reset_index()


def summarise_parameters(params):
    """Angles are in radians. ``error_over_sd`` is the root mean squared error over
    the root mean squared posterior SD: 1 when the posterior states its uncertainty
    correctly, above 1 when it is too narrow."""
    rows = []
    for which, table in (("passed", params[params["passed"]]), ("all", params)):
        for key, g in table.groupby(["study", "condition", "fit", "parameter"], sort=False):
            n, coverage = len(g), g["covered"].mean()
            rows.append(dict(zip(("study", "condition", "fit", "parameter"), key)) | {
                "true": g["true"].iloc[0], "datasets": n, "coverage": coverage,
                "coverage_se": binom_se(coverage, n), "bias": g["error"].mean(),
                "bias_se": g["error"].std(ddof=1) / np.sqrt(n),
                "rmse": np.sqrt((g["error"] ** 2).mean()),
                "posterior_sd": np.sqrt((g["sd"] ** 2).mean()), "fits": which})
    out = pd.DataFrame(rows)
    return out.assign(error_over_sd=out["rmse"] / out["posterior_sd"])


def summarise_selection(selection):
    """``ranked_first`` counts the datasets with this model on top. ``clearly_first``
    counts those in which it also leads the second model by more than two standard
    errors, which is when a study would report a preference."""
    runner_up = (selection[selection["model"] != selection["best"]]
                 .sort_values("delta_elpd", ascending=False)
                 .drop_duplicates(["study", "condition", "rep", "comparison", "unit"]))
    runner_up = runner_up.assign(clear=-runner_up["delta_elpd"] > 2 * runner_up["se_delta"])
    keys = ["study", "condition", "rep", "comparison", "unit"]
    table = selection.merge(runner_up[keys + ["clear"]], on=keys, how="left")
    table["first"] = table["model"] == table["best"]
    table["clear"] = table["clear"].eq(True) & table["first"]
    rows = []
    for which, t in (("passed", table[table["passed"]]), ("all", table)):
        s = t.groupby(["study", "condition", "comparison", "unit", "model"], sort=False).agg(
            datasets=("first", "size"), ranked_first=("first", "sum"), clearly_first=("clear", "sum"),
            median_delta_elpd=("delta_elpd", "median"), median_se=("se_delta", "median"))
        rows.append(s.reset_index().assign(fits=which))
    return pd.concat(rows, ignore_index=True)


def with_conditions(table):
    """The factors of each condition as columns, from the design."""
    cells = pd.DataFrame([{"study": s, "condition": c, "design": ", ".join(f"{k}={v}" for k, v in cell.items())}
                          for s, (_, design) in STUDIES.items() for c, cell in enumerate(design)])
    return cells.merge(table, on=["study", "condition"])


def write_tables(entries, refits, output_dir):
    """Write the three tables. ``refits`` are the folders of the refits, in order."""
    output_dir.mkdir(parents=True, exist_ok=True)
    checks, params, selection = tables(entries)
    parameters, selected = [summarise_parameters(params)], [summarise_selection(selection)]
    if refits:
        _, params, selection = tables(with_refits(entries, refits))
        for out, table in ((parameters, summarise_parameters(params)),
                           (selected, summarise_selection(selection))):
            out.append(table[table["fits"] == "passed"].assign(fits="refitted"))
    for name, table in (("checks", summarise_checks(checks)),
                        ("parameters", pd.concat(parameters)), ("selection", pd.concat(selected))):
        path = output_dir / f"scenario_{name}.csv"
        with_conditions(table).to_csv(path, index=False, float_format="%.5g")
        print(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", type=Path, required=True)
    ap.add_argument("--refits", type=Path, nargs="*", default=[])
    ap.add_argument("--output-dir", type=Path, default=OUT)
    a = ap.parse_args()
    write_tables(load(a.runs), a.refits, a.output_dir)


if __name__ == "__main__":
    main()
