"""Does the 2arctan link depend on the rotation if the baseline direction is outside it?

The study's 2arctan model has its intercept inside the link, as brms does by
default and Bambi did before version 0.17: ``mu = 2 arctan(a + b x)``. Fisher
and Lee (1992) add a baseline direction outside the link instead:
``mu = mu0 + 2 arctan(b x)``. This check fits both forms to the recorded and to
the rotated headings, with four random seeds each:

* ``inside``: the intercept inside the link. ``2 arctan(a)`` has a circular-uniform
  prior, so that its prior is the same as that of the baseline direction below;
* ``outside, x = 0 at 0 cm``: the baseline is the direction at a distance of 0 cm;
* ``outside, x = 0 at the mean``: the baseline is the direction at the mean of
  ``log_distance``.

Answer: rotating the headings changes the estimates with the intercept inside the
link, and does not with the baseline outside it and x = 0 at the mean. With x = 0 at
0 cm, no fit converges in either frame.

The slope and the concentration have the priors of the study's 2arctan model.
Write ``results/baseline_direction_fits.csv`` (convergence) and
``results/baseline_direction_estimates.csv`` (mean directions, rotated back)::

    python notebooks/periwinkle_rotation/checks/baseline_direction.py
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pymc as pm
from pytensor import tensor as pt

STUDY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STUDY.parent))

from unwrap.diagnostics import check_convergence  # noqa: E402
from unwrap.distributions import CircularUniform  # noqa: E402
from unwrap.intervals import circ_hdi_centered  # noqa: E402

from periwinkle_rotation import data, fit, models, posthoc  # noqa: E402

RESULTS = Path(__file__).parent / "results"
MODELS = ("inside", "outside, x = 0 at 0 cm", "outside, x = 0 at the mean")
SEEDS = (42, 43, 44, 45)
DISTANCES = (5, 20, 100)  # cm


def reference_priors(df, response):
    """Prior arguments of the slope and the concentration in the study's
    2arctan model (Bambi's defaults)."""
    model = models.build("vm_tan2", df, response)
    model.build()
    slope = model.components["mu"].common_terms[models.PREDICTOR].prior
    kappa = model.constant_components["kappa"].prior
    assert (slope.name, kappa.name) == ("Normal", "HalfStudentT"), (slope, kappa)
    return ({k: float(np.squeeze(v)) for k, v in slope.args.items()},
            {k: float(np.squeeze(v)) for k, v in kappa.args.items()})


def predictor_zero(name, df):
    """Value of ``log_distance`` at which the model's predictor is 0."""
    return 0.0 if name == "outside, x = 0 at 0 cm" else float(df[models.PREDICTOR].mean())


def build(name, df, response):
    slope_prior, kappa_prior = reference_priors(df, response)
    x = df[models.PREDICTOR].to_numpy() - predictor_zero(name, df)
    with pm.Model() as model:
        baseline = CircularUniform("baseline")
        slope = pm.Normal("slope", **slope_prior)
        kappa = pm.HalfStudentT("kappa", **kappa_prior)
        if name == "inside":
            mu = 2 * pt.arctan(pt.tan(baseline / 2) + slope * x)
        else:
            mu = baseline + 2 * pt.arctan(slope * x)
        pm.VonMises("heading", mu=mu, kappa=kappa, observed=df[response].to_numpy())
    return model


def mean_direction(name, idata, df, distances):
    """Draws ``(n_draws, len(distances))`` of the mean direction, in radians."""
    baseline = posthoc.parameter_draws(idata, "baseline").reshape(-1, 1)
    slope = posthoc.parameter_draws(idata, "slope").reshape(-1, 1)
    x = np.log1p(np.asarray(distances, float)) - predictor_zero(name, df)
    if name == "inside":
        return 2 * np.arctan(np.tan(baseline / 2) + slope * x)
    return baseline + 2 * np.arctan(slope * x)


def main():
    df = data.load_model_table()
    fits, estimates = [], []
    for name in MODELS:
        for frame, response in data.FRAMES.items():
            for seed in SEEDS:
                with build(name, df, response):
                    idata = pm.sample(**fit.SAMPLER, cores=fit.CORES, random_seed=seed,
                                      progressbar=False)
                check = check_convergence(
                    idata, ["baseline"], var_names=["baseline", "slope", "kappa"],
                    max_rhat=posthoc.RHAT_MAX, min_ess=posthoc.ESS_MIN, min_ess_tail=0)
                row = {"model": name, "headings": frame, "seed": seed}
                fits.append(row | {"rhat_max": round(check.max_rhat, 4),
                                   "rhat_param": check.max_rhat_param,
                                   "ess_bulk_min": round(check.min_ess_bulk, 1),
                                   "divergences": check.divergences, "passed": check.passed})
                print(fits[-1], flush=True)
                draws = mean_direction(name, idata, df, DISTANCES) - posthoc.frame_offset(frame)
                for distance, values in zip(DISTANCES, draws.T):
                    mean, low, high = np.degrees(circ_hdi_centered(values, 0.9))
                    estimates.append(row | {"distance_cm": distance, "mean_deg": round(mean, 2),
                                            "hdi_low_deg": round(low, 2),
                                            "hdi_high_deg": round(high, 2)})
    RESULTS.mkdir(exist_ok=True)
    pd.DataFrame(fits).to_csv(RESULTS / "baseline_direction_fits.csv", index=False)
    pd.DataFrame(estimates).to_csv(RESULTS / "baseline_direction_estimates.csv", index=False)
    print(pd.DataFrame(estimates).to_string(index=False))


if __name__ == "__main__":
    main()
