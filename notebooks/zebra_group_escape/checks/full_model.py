"""Do the results of the full model depend on its parts, or on choices made before fitting it?

Every variant (:data:`VARIANTS`) fits the full model (:data:`consensus.FULL_MODEL`) with one thing
changed, with the priors, sampler settings and seed of the study:

* ``without_previous_heading`` and the others in :data:`WITHOUT_ONE`: the model without one
  feature (:data:`consensus.WITHOUT`);
* ``k2`` ... ``k12``, ``all``: the number of nearest neighbors that the neighbor direction,
  alignment, speed and distance come from (3 in the study). ``heading3`` takes only the
  neighbor direction from the three nearest, and the rest from all;
* ``half_second_before`` and ``previous_step``: the neighbors and the focal speed are measured in
  the last half second before the step, or during the previous step, instead of during the step;
* ``alignment_r``: the alignment of the neighbors is the mean resultant length R of their
  headings (0 to 1), instead of their angular spread;
* ``speed_squared``: adds the square of the focal speed to ``kappa_neighbor`` and ``kappa_previous``;
* ``softplus``: a softplus link for ``kappa_neighbor`` and ``kappa_previous`` (:class:`SoftplusModel`);
* ``shift10cm``: 0.1 m instead of 0.05 m added to the displacement of each neighbor;
* ``step2m``: steps of 2 m instead of 5 m;
* ``every2_0`` ... ``every8_7``: every second, fourth or eighth step, from each starting step.
  The previous heading stays that of the step right before.

``study`` is the full model itself. The variants with the same held-out headings (all but
``every*`` and ``step2m``) are compared by leave-one-individual-out ELPD.

Each variant writes its files to ``--out`` and is skipped if ``gate_<variant>.json`` exists. A
saved fit is not sampled again, so a stopped run continues where it was, and the variants can be
split between machines::

    python notebooks/zebra_group_escape/checks/full_model.py run --out DIR --only k2 k4 ...
    python notebooks/zebra_group_escape/checks/full_model.py collect --out DIR
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import asdict, dataclass, replace
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

from unwrap.link import inverse_softplus
from unwrap.loo import compare_elpd
from zebra_group_escape import data
from zebra_group_escape.consensus import (
    FULL_MODEL, SAMPLING, SEED, WITHOUT, HeadingModel, build_model, gate, group_loo, sample,
    step_parameters, with_code_names,
)
from zebra_group_escape.consensus_results import approach_effect, coefficient_table, concentration_effect

RESULTS = Path(__file__).parent / "results" / "full_model"


@dataclass(frozen=True)
class SoftplusModel(HeadingModel):
    """A softplus instead of a log link for ``kappa_neighbor`` and ``kappa_previous``.

    The priors imply similar concentrations as those of the study: the intercept is centered where
    the concentration is 2, and every scale is :data:`PRIOR_SCALE` times as wide."""

    def prior(self, term):
        mean, sd, sd_between = super().prior(term)
        mean = inverse_softplus(2.0) if term == "Intercept" else mean
        return mean, sd * PRIOR_SCALE, sd_between * PRIOR_SCALE

    def concentration(self, eta, lib=np):
        return lib.maximum(eta, 0) + lib.log1p(lib.exp(-abs(eta)))

    def concentration_slope(self, eta, lib=np):
        return 1 / (1 + lib.exp(-eta))


#: The prior scales of the softplus model relative to those of the log link.
PRIOR_SCALE = 5.0

WITHOUT_ONE = {name.lower().replace(" ", "_"): model for name, model in WITHOUT.items()}
#: The variants with another model than :data:`consensus.FULL_MODEL`.
CHANGED_MODELS = {
    **WITHOUT_ONE,
    "softplus": SoftplusModel(**asdict(FULL_MODEL)),
    "speed_squared": replace(
        FULL_MODEL,
        kappa_neighbor="Approach * (FocalSpeed + FocalSpeedSquared + NeighborAlignment + NeighborSpeed"
                       " + NeighborDistance) + (Approach | Individual)",
        kappa_previous="Approach * (FocalSpeed + FocalSpeedSquared) + (Approach | Individual)")}
#: The variants with other steps or other measurements of them.
NEIGHBORS = {**{f"k{k}": k for k in (2, 4, 6, 8, 12)}, "all": "all"}
MEASURED_BEFORE = ("half_second_before", "previous_step")
THINNED = {f"every{n}_{start}": (n, start) for n in (2, 4, 8) for start in range(n)}

#: The variants whose held-out headings are those of the study, and all variants.
COMPARED = ("study", *WITHOUT_ONE, *NEIGHBORS, "heading3", *MEASURED_BEFORE, "alignment_r",
            "speed_squared", "softplus", "shift10cm")
VARIANTS = (*COMPARED, "step2m", *THINNED)
#: Convergence criteria of every fit.
MAX_RHAT, MIN_ESS = 1.01, 400


# --- the steps of each variant ------------------------------------------------


def position_in_sequence(df):
    """The position of each step in its uninterrupted sequence of steps, from 0."""
    individual, start, end = (df[c].to_numpy() for c in ("Individual", "FrameStart", "FrameEnd"))
    new = np.r_[True, (individual[1:] != individual[:-1]) | (start[1:] != end[:-1])]
    return df.groupby(np.cumsum(new)).cumcount().to_numpy()


def measured_before(df, when, data_root=None):
    """``df`` with the neighbors and the focal speed measured in the last half second before each
    step (``"half_second_before"``) or during the previous step (``"previous_step"``)."""
    seconds, tables = 0.5, []
    for flight in data.FLIGHTS:
        individuals, positions, bearings, segments, approach = data.flight_arrays(flight, data_root)
        steps = df[df["Flight"].astype(str) == flight]
        row = np.array([individuals.index(i) for i in steps["Individual"].astype(str)])
        end = steps["FrameStart"].to_numpy(int)
        if when == "previous_step":
            # every step of df directly follows another one
            start = steps["PreviousFrameStart"].to_numpy(int)
            distance, duration = data.STEP_LENGTH_M, np.maximum((end - start) / data.FPS, 1 / data.FPS)
            speed = distance / duration
        else:
            start = end - round(seconds * data.FPS)
            if (start < 0).any() or (segments[row, start] != segments[row, end]).any() or (
                    approach[start] != approach[end]).any():
                raise ValueError("a step has no uninterrupted half second before it")
            distance = np.hypot(*(positions[row, end] - positions[row, start]).T)
            speed = [data.shifted_geometric_speed([d], seconds) for d in distance]
        window = steps[["Individual"]].assign(FrameStart=start, FrameEnd=end)
        measures = data.neighbor_features(individuals, positions, window, bearings=bearings, k=data.NEIGHBOR_K)
        tables.append(steps.assign(FocalSpeed_mps=speed, **measures[list(data.NEIGHBOR_FEATURES)]))
    df = pd.concat(tables).loc[df.index]
    for heading in ("Heading", "PreviousHeading"):
        df[f"Relative{heading}"] = data.wrap_pi(df[heading] - df["NeighborDirection"])
    return data.with_predictors(df)


def step_table(variant, data_root=None):
    """The steps that ``variant`` is fitted to, with their predictors."""
    settings = {"data_root": data_root}
    if variant in NEIGHBORS:
        settings["neighbor_k"] = NEIGHBORS[variant]
    elif variant == "heading3":
        settings["neighbor_k"] = "all"
    elif variant == "step2m":
        settings["step_length"] = 2.0
    usual = data.NEIGHBOR_DISPLACEMENT_SHIFT_M
    try:
        if variant == "shift10cm":
            data.NEIGHBOR_DISPLACEMENT_SHIFT_M = 0.1
        steps = data.build_step_table(**settings)
    finally:
        data.NEIGHBOR_DISPLACEMENT_SHIFT_M = usual
    if variant == "heading3":
        steps["NeighborDirection"] = data.build_step_table(data_root=data_root)["NeighborDirection"].to_numpy()
    df = data.with_previous_heading(steps)
    if variant in MEASURED_BEFORE:
        before = steps.set_index(["Individual", "Step"])["FrameStart"]
        df["PreviousFrameStart"] = before.reindex(list(zip(df["Individual"], df["Step"] - 1))).to_numpy(int)
        df = measured_before(df, variant, data_root)
    elif variant == "alignment_r":
        df["NeighborAlignment"] = data.standardize(df["NeighborAlignment_R"])
    elif variant == "speed_squared":
        df["FocalSpeedSquared"] = data.standardize(df["FocalSpeed"] ** 2)
    elif variant in THINNED:
        every, start = THINNED[variant]
        df = df[position_in_sequence(df) % every == start].reset_index(drop=True)
    return df


# --- fits and summaries ---------------------------------------------------------


def left_over_correlation(idata, df, model=FULL_MODEL, lags=range(1, 6), n_draws=300):
    """Correlation between steps that the fit does not explain, by lag."""
    from unwrap.autocorrelation import Steps, expected_vector, residual_autocorrelation

    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    draws = np.linspace(0, total - 1, n_draws).astype(int)
    steps = Steps(df["Individual"].astype(str), sequence=df["Approach"], position=df["Step"])
    return residual_autocorrelation(
        df["Heading"], expected_vector(*step_parameters(idata, df, draws, model)), steps, lags)


def run(out, variant, data_root=None, sampling=None):
    """Fit one variant and write its summaries."""
    import arviz as az

    start, out = time.time(), Path(out)
    model, df = CHANGED_MODELS.get(variant, FULL_MODEL), step_table(variant, data_root)
    settings = {**SAMPLING, "random_seed": SEED, **(sampling or {})}
    saved = out / f"fit_{variant}.nc"
    if not saved.exists():
        sample(build_model(df, model), **settings).to_netcdf(saved)
    idata = with_code_names(az.from_netcdf(saved))
    checks = {"steps": len(df), "individuals": int(df["Individual"].nunique()), **gate(idata), **settings,
              "seconds": round(time.time() - start)}
    checks["passed"] = bool(checks["divergences"] == 0 and checks["max_r_hat"] <= MAX_RHAT
                            and checks["min_ess_bulk"] >= MIN_ESS)
    tables = {"parameters": coefficient_table(idata, model), "concentrations": concentration_effect(idata, df, model),
              "effect": approach_effect(idata, df, model)}
    if variant not in THINNED:  # steps in a thinned table do not follow each other
        tables["correlation"] = left_over_correlation(idata, df, model)
    for name, table in tables.items():
        table.to_csv(out / f"{name}_{variant}.csv", index=False)
    if variant in COMPARED:
        group_loo(idata, df, model).to_csv(out / f"loio_{variant}.csv")
    # written last: a variant with this file is complete
    (out / f"gate_{variant}.json").write_text(json.dumps(checks, indent=2, default=float) + "\n")
    print(f"{variant}: {checks}\n{tables['effect'].round(3).to_string()}", flush=True)


def collect(out, results=RESULTS):
    """Put the files of ``out`` into one table per summary, and compare the ELPDs."""
    out, results = Path(out), Path(results)
    results.mkdir(parents=True, exist_ok=True)
    done = [v for v in VARIANTS if (out / f"gate_{v}.json").exists()]
    pd.DataFrame([{"variant": v, **json.loads((out / f"gate_{v}.json").read_text())} for v in done]
                 ).to_csv(results / "gates.csv", index=False)
    for name in ("parameters", "concentrations", "effect", "correlation"):
        tables = [pd.read_csv(out / f"{name}_{v}.csv").assign(variant=v) for v in done
                  if (out / f"{name}_{v}.csv").exists()]
        pd.concat(tables).round(5).set_index("variant").to_csv(results / f"{name}.csv")
    scores = {v: pd.read_csv(out / f"loio_{v}.csv", index_col="Individual", dtype={"Individual": str})
              for v in done if v in COMPARED}
    table = compare_elpd({v: s["elpd_i"] for v, s in scores.items()}, reference="study").set_index("model")
    table["pareto_k_above_0.7"] = [" ".join(scores[v].index[scores[v]["pareto_k"] > 0.7]) for v in table.index]
    table.round(3).rename_axis("variant").to_csv(results / "comparison.csv")
    print(table.round(2).to_string())


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("stage", choices=("run", "collect"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--only", nargs="+", choices=VARIANTS, default=list(VARIANTS))
    p.add_argument("--data-root", default=None)
    p.add_argument("--draws", type=int, default=None, help="fewer draws and tuning steps, for a test run")
    a = p.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    if a.stage == "collect":
        return collect(a.out)
    for variant in a.only:
        if not (a.out / f"gate_{variant}.json").exists():
            run(a.out, variant, a.data_root, None if a.draws is None else {"draws": a.draws, "tune": a.draws})


if __name__ == "__main__":
    main()
