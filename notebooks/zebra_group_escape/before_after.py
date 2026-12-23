"""Before and after the approach: a simple model of the zebras' step headings.

A trial model that describes the marginal compass headings of the 5 m steps
(``Heading`` of :func:`data.build_zebra_step_table`) before and after the
approach, without the neighbors, for zebra i in flight f and period p::

    direction_ip ~ vonMises(mu_fp, kappa_mu_p)
    Heading_ipt  ~ vonMises(direction_ip, kappa_ip)
    log(kappa_ip) = a_p + u_i + v_i * Approach

* ``mu_fp``: the mean direction of the zebras of one flight in one period. It
  is a fixed effect for each flight, because compass directions have no common
  reference across flights;
* ``kappa_mu_p``: how closely the zebras' mean directions agree (between
  zebras);
* ``kappa_ip``: how concentrated a zebra's steps are around its own mean
  direction (within zebras).

As a Bambi formula::

    Heading ~ 0 + Cell + (0 + Before | Track) + (0 + After | Track)
    kappa   ~ Approach + (1 + Approach | Track)

with ``Cell`` the flight and period. Each zebra has a separate direction in
each period, and the concentration of the von Mises prior on those offsets
from ``mu_fp`` is ``kappa_mu_p``. The first zebra example had one offset for
both periods plus a second offset for the turn, and derived the agreement
from them; here it is a parameter of each period.

``by_flight`` is the check that also gives every flight its own ``kappa_mu``
and ``kappa`` (one group-level term per flight and period, :func:`cell_groups`).

Run as a script, it fits the main model and its checks and saves the fits,
the sampling checks and the summaries::

    python notebooks/zebra_group_escape/before_after.py --out DIR [--data-root DIR] [--only NAME ...]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from unwrap.circular import A_of_kappa, circ_mean, linear_hdi, wrap_pi

SEED = 42
HDI_PROB = 0.9
#: The sampler settings of the study's other models (``models.MODEL_SAMPLING``).
SAMPLING = {"tune": 2000, "draws": 2000, "chains": 4, "target_accept": 0.95}
GATES = {"max_rhat": 1.01, "min_ess": 400, "max_divergences": 0}

FLIGHTS = ("066", "074", "083", "088")
PERIODS = ("pre", "post")
CELLS = [f"{f}_{p}" for f in FLIGHTS for p in PERIODS]

#: Priors on the agreement between zebras, ``kappa_mu``. ``main`` is centred
#: on 2 with a wide spread (90% between 0.07 and 54) and is the same before
#: and after. The others are the checks: ``locust`` is the prior of the locust
#: marching Bambi models, and ``original`` the one of the first zebra example,
#: which puts 90% of its mass between 13 and 68 (mean resultant length 0.96
#: to 0.99), so it assumes close agreement.
AGREEMENT_PRIORS = {
    "main": ("LogNormal", {"mu": float(np.log(2.0)), "sigma": 2.0}),
    "locust": ("HalfNormal", {"sigma": 5.0}),
    "original": ("LogNormal", {"mu": float(np.log(30.0)), "sigma": 0.5}),
}

#: ``name -> (agreement prior, every n-th step, by flight)``.
FITS = {
    "main": ("main", 1, False),
    "by_flight": ("main", 1, True),
    "every_2nd_step": ("main", 2, False),
    "every_5th_step": ("main", 5, False),
    "locust_prior": ("locust", 1, False),
    "original_prior": ("original", 1, False),
}


def cell_groups(df, every=1):
    """The columns the model reads, from every ``every``-th step of each zebra
    in each period. For each flight and period ``c``, ``in_c`` is 1 for its
    steps and ``zebra_c`` holds the zebra, or ``none`` for the other steps, so
    ``(0 + in_c | zebra_c)`` gives each zebra one direction per period."""
    d = df[["Track", "Observation", "Step", "Approach", "Heading"]].copy()
    d["Track"] = d["Track"].astype(str)
    d = d.sort_values(["Track", "Approach", "Step"])
    d = d[d.groupby(["Track", "Approach"]).cumcount() % every == 0].reset_index(drop=True)
    cell = (d["Observation"].astype(str).str[-3:] + "_"
            + np.where(d["Approach"] == 1, "post", "pre"))
    d["Before"], d["After"] = 1.0 - d["Approach"], d["Approach"].astype(float)
    d["Cell"] = pd.Categorical(cell, categories=CELLS)
    for c in CELLS:
        here = (cell == c).to_numpy()
        d[f"in_{c}"] = here.astype(float)
        d[f"zebra_{c}"] = pd.Categorical(np.where(here, d["Track"], "none"))
    return d


def build_model(d, agreement="main", by_flight=False):
    """The Bambi model on the table ``d`` from :func:`cell_groups`."""
    import bambi as bmb

    family, kw = AGREEMENT_PRIORS[agreement]

    def uniform():
        return bmb.Prior("VonMises", mu=0.0, kappa=1e-6)

    def offsets(mu):
        return bmb.Prior("VonMises", mu=mu, kappa=bmb.Prior(family, **kw))

    normal = {"1|Track": 2.0, "Approach|Track": 1.0}
    kappa = {k: bmb.Prior("Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=s),
                          noncentered=True) for k, s in normal.items()}
    level = bmb.Prior("Normal", mu=np.log(2.0), sigma=1.0)
    if by_flight:
        rhs = "0 + " + " + ".join(f"(0 + in_{c} | zebra_{c})" for c in CELLS)
        direction = {f"in_{c}|zebra_{c}": offsets(uniform()) for c in CELLS}
        kappa_rhs = "0 + Cell + (1 + Approach | Track)"
        kappa["Cell"] = level
    else:
        rhs = "0 + Cell + (0 + Before | Track) + (0 + After | Track)"
        direction = {"Cell": uniform(), "Before|Track": offsets(0.0),
                     "After|Track": offsets(0.0)}
        kappa_rhs = "Approach + (1 + Approach | Track)"
        kappa["Intercept"] = level
        kappa["Approach"] = bmb.Prior("Normal", mu=0, sigma=2.0)
    return bmb.Model(
        bmb.Formula(f"Heading ~ {rhs}", f"kappa ~ {kappa_rhs}"),
        d, family="vonmises", priors={**direction, "kappa": kappa},
        link={"mu": "identity", "kappa": "log"},
        center_predictors=False, noncentered=False,
        categorical=[f"zebra_{c}" for c in CELLS] if by_flight else None)


def sampling_checks(idata):
    """Divergences and the worst R-hat and ESS, with circular diagnostics on
    the directions. The unused ``none`` levels of ``by_flight`` are left out."""
    from unwrap.circular import circular_summary

    names = list(idata.posterior.data_vars)
    angular = [v for v in names if not v.endswith("_kappa")
               and v.startswith(("in_", "Cell", "Before|", "After|"))]
    s = circular_summary(idata, circ_var_names=angular)
    s = s[~s.index.str.contains("none")]
    ess = s[["ess_bulk", "ess_tail"]].astype(float).min(axis=1)
    rhat = s["r_hat"].astype(float)
    out = {"parameters": len(s), "divergences": int(idata.sample_stats.diverging.sum()),
           "max_rhat": float(rhat.max()), "max_rhat_parameter": str(rhat.idxmax()),
           "min_ess": float(ess.min()), "min_ess_parameter": str(ess.idxmin())}
    out["passed"] = bool(out["divergences"] <= GATES["max_divergences"]
                         and out["max_rhat"] <= GATES["max_rhat"]
                         and out["min_ess"] >= GATES["min_ess"])
    return out


def _draws(post, name):
    return post[name].stack(sample=("chain", "draw")).transpose("sample", ...).to_numpy()


def _levels(post, name):
    dim = [k for k in post[name].dims if k not in ("chain", "draw")][0]
    return [str(v) for v in post[name][dim].to_numpy()]


def quantities(idata, d):
    """Posterior draws per flight and period: ``mu`` (radians), ``kappa_mu``
    and ``kappa`` (of a zebra with average concentration effects), each an
    array of draws by ``CELLS``, and ``direction`` and ``kappa_zebra``,
    ``cell -> (zebras, draws by zebra)`` for the zebras seen in that cell."""
    post = idata.posterior
    by_flight = "Cell" not in post
    out = {"direction": {}, "kappa_zebra": {}}
    if by_flight:
        out["mu"] = np.column_stack([_draws(post, f"in_{c}|zebra_{c}_mu") for c in CELLS])
        out["kappa_mu"] = np.column_stack(
            [_draws(post, f"in_{c}|zebra_{c}_kappa") for c in CELLS])
        order = [_levels(post, "kappa_Cell").index(c) for c in CELLS]
        eta = _draws(post, "kappa_Cell")[:, order]
    else:
        out["mu"] = _draws(post, "Cell")[:, [_levels(post, "Cell").index(c) for c in CELLS]]
        agree = [_draws(post, f"{p}|Track_kappa") for p in ("Before", "After")]
        out["kappa_mu"] = np.column_stack(agree * len(FLIGHTS))
        a = _draws(post, "kappa_Intercept")
        out_eta = [a, a + _draws(post, "kappa_Approach")]
        eta = np.column_stack(out_eta * len(FLIGHTS))
    out["kappa"] = np.exp(eta)
    u, v = _draws(post, "kappa_1|Track"), _draws(post, "kappa_Approach|Track")
    u_levels, v_levels = _levels(post, "kappa_1|Track"), _levels(post, "kappa_Approach|Track")
    for i, c in enumerate(CELLS):
        zebras = sorted(d.loc[d["Cell"] == c, "Track"].unique())
        term = f"in_{c}|zebra_{c}" if by_flight else ("After" if i % 2 else "Before") + "|Track"
        levels = _levels(post, term)
        x = _draws(post, term)[:, [levels.index(z) for z in zebras]]
        out["direction"][c] = (zebras, wrap_pi(x if by_flight else x + out["mu"][:, [i]]))
        k = eta[:, [i]] + u[:, [u_levels.index(z) for z in zebras]]
        if i % 2:
            k = k + v[:, [v_levels.index(z) for z in zebras]]
        out["kappa_zebra"][c] = (zebras, np.exp(k))
    return out


def _angle(x):
    m = float(wrap_pi(circ_mean(x)))
    lo, hi = linear_hdi(wrap_pi(x - m), HDI_PROB)
    return {"mean": np.degrees(m), "lo": np.degrees(m + lo), "hi": np.degrees(m + hi)}


def _linear(x):
    lo, hi = linear_hdi(x, HDI_PROB)
    return {"mean": float(np.mean(x)), "median": float(np.median(x)), "lo": float(lo), "hi": float(hi)}


def summarize(idata, d):
    """The mean direction, both concentrations (also as mean resultant
    lengths) and their change with the approach, per flight; mean and 90% HDI.
    ``P_increase`` is the posterior probability of an increase."""
    q = quantities(idata, d)
    out = {}
    for i, f in enumerate(FLIGHTS):
        a, b = 2 * i, 2 * i + 1
        row = {"mu": {p: _angle(q["mu"][:, k]) for p, k in zip(PERIODS, (a, b))},
               "shift": _angle(wrap_pi(q["mu"][:, b] - q["mu"][:, a]))}
        for name in ("kappa", "kappa_mu"):
            k = q[name]
            r = A_of_kappa(k)
            row[name] = {
                **{p: _linear(k[:, j]) for p, j in zip(PERIODS, (a, b))},
                "ratio": _linear(k[:, b] / k[:, a]),
                "R": {p: _linear(r[:, j]) for p, j in zip(PERIODS, (a, b))},
                "R_change": _linear(r[:, b] - r[:, a]),
                "P_increase": float(np.mean(k[:, b] > k[:, a]))}
        out[f] = row
    return out


def main(argv=None) -> int:
    from zebra_group_escape import data

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-root")
    parser.add_argument("--only", nargs="+", default=list(FITS), choices=list(FITS))
    parser.add_argument("--cores", type=int, default=4)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    df = data.build_zebra_step_table(data_root=args.data_root)
    for name in args.only:
        agreement, every, by_flight = FITS[name]
        d = cell_groups(df, every)
        model = build_model(d, agreement, by_flight)
        idata = model.fit(random_seed=SEED, cores=args.cores, progressbar=False, **SAMPLING)
        stem = f"zebra_before_after_{name}"
        idata.to_netcdf(args.out / f"{stem}.nc")
        result = {"formula": str(model.formula), "agreement_prior": AGREEMENT_PRIORS[agreement],
                  "every": every, "by_flight": by_flight, "steps": len(d), "seed": SEED, "sampling": SAMPLING,
                  "checks": sampling_checks(idata), "flights": summarize(idata, d)}
        (args.out / f"{stem}.json").write_text(json.dumps(result, indent=1) + "\n")
        print(name, len(d), "steps", json.dumps(result["checks"]), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
