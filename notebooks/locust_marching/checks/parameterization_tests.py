"""Why do the locust models with sampled mean directions mix slowly?

Answer: mostly because of how each locust's concentration was written. Sampling
its log concentration directly, not a standardized offset, raises the smallest
effective sample size from between 1,009 and 1,780 to between 5,689 and 8,112,
with the same estimates.

The data, model, priors, links, seed and sampler settings are those of the
study's fits (``fit.py``). Only the parameterization changes, so the posterior
is the same. Nothing here is used by the notebook, and nothing is pinned.

* ``centred:<rhs>``: ``models.direction_agreement_model(df, rhs, centred=True)``
  samples each locust's log concentration directly, not a standardized offset;
* ``bambi-centred:shared`` / ``bambi-centred:by_order``: the two Bambi models
  with centred offsets on the concentration;
* ``winding``: the density-only model as in the study, keeping the
  unconstrained direction. PyMC samples a direction on the whole real line and
  wraps it, so nothing stops a chain from going round the circle;
* ``normal:<rhs>`` / ``normal-centred:<rhs>``: each direction is the angle of
  a 2-D normal vector, which cannot wind. These use 1,000 draws a chain, as
  the integrated fits do; every other sampler setting is the same.

::

    python notebooks/locust_marching/checks/parameterization_tests.py fit "centred:t_density" --fits DIR
    python notebooks/locust_marching/checks/parameterization_tests.py report --fits DIR --output FILE.json
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import xarray as xr

from unwrap.circular import circular_mean, wrap_pi
from unwrap.diagnostics import circular_summary
from unwrap.link.numpy import inverse_softplus

from locust_marching import fit, models, posthoc
from locust_marching.checks.integrated_directions import sampling

TESTS = ([f"centred:{rhs}" for _, rhs in models.MODELS]
         + ["bambi-centred:shared", "bambi-centred:by_order", "winding"]
         + [f"{kind}:{rhs}" for kind in ("normal", "normal-centred") for _, rhs in models.MODELS])
WINDING_RHS = "t_density"


def tag(test):
    kind, _, arg = test.partition(":")
    arg = arg.replace(" ", "").replace("*", "x").replace("+", "p") or "intercept"
    return kind if kind == "winding" else f"{kind}_{arg}"


def normal_direction_model(df, rhs, centred):
    """``direction_agreement_model`` with each direction as the angle of a 2-D
    standard normal vector. That angle is uniform, whatever the length, so the
    von Mises log density added as a potential is the exact prior."""
    import pymc as pm
    import pytensor.tensor as pt

    terms = models.formula_terms(rhs)
    X = models.animal_predictors(df, terms)
    animal = X.index.get_indexer(df["animal_id"])

    def effect(name, sd):
        return pt.dot(X.to_numpy(), pm.Normal(f"{name}_slope", 0.0, sd, dims="term")) if terms else 0.0

    coords = {"locust": X.index.astype(str), "term": terms, "axis": ["cos", "sin"]}
    with pm.Model(coords=coords) as model:
        eta = (pm.Normal("kappa_intercept", np.log(2.0), models.KAPPA_INTERCEPT_SD)
               + effect("kappa", models.KAPPA_SLOPE_SD))
        sigma = pm.HalfNormal("sigma", models.SIGMA_PRIOR)
        if centred:
            log_kappa = pm.Normal("log_kappa", eta, sigma, dims="locust")
            pm.Deterministic("z", (log_kappa - eta) / sigma, dims="locust")
        else:
            log_kappa = eta + sigma * pm.Normal("z", 0.0, 1.0, dims="locust")
        kappa_mu = pt.softplus(pm.Normal("kmu_intercept", inverse_softplus(2.0), 1.0)
                               + effect("kmu", models.SLOPE_PRIORS["t_order"][1]))
        mu = pm.VonMises("mu", 0.0, 3.0)
        v = pm.Normal("vector", 0.0, 1.0, dims=("locust", "axis"))
        direction = pm.Deterministic("direction", pt.arctan2(v[:, 1], v[:, 0]), dims="locust")
        pm.Potential("direction_prior", pm.logp(pm.VonMises.dist(mu, kappa_mu), direction))
        pm.VonMises("y", direction[animal], pt.exp(log_kappa)[animal],
                    observed=df["y"].to_numpy())
    return model


def run(test, directory):
    """Sample ``test`` and store it, unless it is already there."""
    path = Path(directory) / f"{tag(test)}.nc"
    if path.exists():
        print(f"{path} exists")
        return
    df = fit.load_steps()
    kind, _, arg = test.partition(":")
    settings = fit.sampler_settings(fit.direction_agreement_name("", False))
    start = time.time()
    if kind == "bambi-centred":
        model = models.individual_direction_model(df, arg == "by_order", centred=True)
        idata = fit.uncentre_intercepts(model, fit.fit_hierarchical(model, seed=fit.SEED,
                                                                    sampler=settings))
        post = idata.posterior.to_dataset()
        # posthoc.standard_names reads the standardized offsets
        post["kappa_1|animal_id_offset"] = (post["kappa_1|animal_id"]
                                            / post["kappa_1|animal_id_sigma"])
        idata["posterior"] = xr.DataTree(post)
        stats = idata.sample_stats.to_dataset()
        idata = posthoc.standard_names(idata, df)
        idata["sample_stats"] = xr.DataTree(stats)
    else:
        extra = {}
        if kind == "winding":
            model, extra = models.direction_agreement_model(df, WINDING_RHS, integrate=False), {"store_unconstrained": True}
        elif kind == "centred":
            model = models.direction_agreement_model(df, arg, integrate=False, centred=True)
        else:
            model, extra = normal_direction_model(df, arg, kind == "normal-centred"), {"draws": 1000}
        idata = fit.fit_hierarchical(model, seed=fit.SEED, sampler={**settings, **extra})
    idata.attrs["minutes"] = round((time.time() - start) / 60, 1)
    Path(directory).mkdir(parents=True, exist_ok=True)
    idata.to_netcdf(path)
    print(test, idata.attrs["minutes"], "min", posthoc.sampling_gates(idata), flush=True)


def reference(test, df):
    """The pinned fit of the same model."""
    kind, _, arg = test.partition(":")
    if kind == "bambi-centred":
        name = fit.INDIVIDUAL_DIRECTION_BY_ORDER if arg == "by_order" else fit.INDIVIDUAL_DIRECTION
    else:
        name = fit.direction_agreement_name(WINDING_RHS if kind == "winding" else arg, False)
    idata = fit.load_pinned(name, meta=fit.step_meta(name), data=df[fit.FIT_COLUMNS])
    if kind == "bambi-centred":
        stats = idata.sample_stats.to_dataset()
        idata = posthoc.standard_names(idata, df)
        idata["sample_stats"] = xr.DataTree(stats)
    return name, idata


def population(idata):
    return circular_summary(
        idata, circ_var_names=[v for v in ("mu",) if v in idata.posterior],
        var_names=[v for v in idata.posterior.data_vars
                   if idata.posterior[v].sizes.get("locust") is None])


def step_size(idata):
    x = idata.sample_stats["step_size_bar"].values[:, -1]
    return {"mean": round(float(x.mean()), 4), "per_chain": np.round(x, 4).tolist()}


def winding(idata, df):
    """How far each locust's unconstrained direction travels, per chain.

    ``turns`` is the range of a chain in units of 2 pi. The circular SD
    describes the wrapped direction, and is what the linear SD of the
    unconstrained one would be close to without winding."""
    x = unconstrained_direction(idata)  # (chain, draw, locust)
    turns = np.ptp(x, axis=1) / (2 * np.pi)
    wrapped = idata.posterior["direction"].values
    assert np.allclose(np.cos(x), np.cos(wrapped), atol=1e-6)
    R = np.abs(np.exp(1j * wrapped).mean((0, 1)))
    circ_sd = np.sqrt(-2 * np.log(R))
    within = np.sqrt(x.var(1).mean(0))  # what a chain's mass matrix sees
    n = df.groupby("animal_id", observed=True).size().to_numpy()
    worst = turns.max(0)
    rows = [{"locust": str(l), "steps": int(k), "max_range_turns": round(float(t), 3),
             "variance_within_chains": round(float(w**2), 4), "circular_sd": round(float(c), 4),
             "sd_ratio": round(float(w / c), 3)}
            for l, k, t, w, c in zip(idata.posterior["locust"].values, n, worst, within, circ_sd)]
    return {"n_locusts": len(rows),
            "n_range_over_half_a_turn": int((worst > 0.5).sum()),
            "n_range_over_one_turn": int((worst > 1).sum()),
            "n_range_over_two_turns": int((worst > 2).sum()),
            "largest_range_turns": round(float(worst.max()), 2),
            "n_linear_sd_over_1.1_circular_sd": int((within > 1.1 * circ_sd).sum()),
            "locusts": sorted(rows, key=lambda r: -r["max_range_turns"])}


def unconstrained_direction(idata):
    """The unconstrained ``direction`` that nutpie stored, (chain, draw, locust)."""
    for group in idata.children:
        for v in idata[group].data_vars:
            if "unconstrained" in group and str(v).startswith("direction"):
                return idata[group][v].values
    raise KeyError(f"no unconstrained direction in {list(idata.children)}")


def report(directory):
    df = fit.load_steps()
    out = {"fits_revision": fit.PIN_REVISION, "seed": fit.SEED,
           "settings": fit.sampler_settings(fit.direction_agreement_name("", False)),
           "note": "Tests of parameterization. Not used in the study and not pinned.",
           "tests": {}}
    for test in TESTS:
        path = Path(directory) / f"{tag(test)}.nc"
        if not path.exists():
            continue
        idata = xr.open_datatree(path).load()
        name, ref = reference(test, df)
        a, b = population(idata), population(ref)
        d = a["mean"] - b["mean"]
        if "mu" in d.index:
            d["mu"] = wrap_pi(circular_mean(idata.posterior["mu"].values)
                              - circular_mean(ref.posterior["mu"].values))
        shift = d / b["sd"]
        out["tests"][test] = {
            "minutes": idata.attrs.get("minutes"), "step_size": step_size(idata),
            **sampling(idata), "pinned_fit": name,
            "pinned": {"step_size": step_size(ref), **sampling(ref)},
            "shift_in_pinned_sd": {k: round(float(v), 4) for k, v in shift.items()},
            "largest_shift_in_pinned_sd": round(float(shift.abs().max()), 4)}
        if test == "winding":
            out["tests"][test]["winding"] = winding(idata, df)
    integrated = fit.direction_agreement_name("t_density * t_order", True)
    ref = fit.load_pinned(integrated, meta=fit.step_meta(integrated), data=df[fit.FIT_COLUMNS])
    out["integrated_density_x_order"] = {"step_size": step_size(ref)}
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("fit")
    p.add_argument("test", choices=TESTS)
    p.add_argument("--fits", type=Path, required=True)
    p = sub.add_parser("report")
    p.add_argument("--fits", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.command == "fit":
        run(args.test, args.fits)
        return 0
    out = report(args.fits)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
