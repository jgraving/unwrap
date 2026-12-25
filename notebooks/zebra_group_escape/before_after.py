"""Before and after the approach: a simple model of the zebras' step headings.

It describes the compass headings of the 5 m steps (``Heading`` of
:func:`data.build_zebra_step_table`) before and after the approach, without
the neighbors, for zebra i in flight f and period p::

    direction_ip ~ vonMises(mu_fp, kappa_mu_fp)
    Heading_ipt  ~ vonMises(direction_ip, kappa_ip)
    log(kappa_ip) = a_fp + u_i + v_i * Approach

* ``mu_fp``: the mean direction of the zebras of one flight in one period;
* ``kappa_mu_fp``: how closely the zebras' mean directions agree (between
  zebras);
* ``kappa_ip``: how closely a zebra's steps follow its own mean direction
  (within zebras).

The reported fit is this model, ``by_flight`` in :data:`FITS`, with the
zebras' directions integrated out (:func:`integrated_model`). The ``main``
fits are the simpler version in which all flights share ``kappa_mu_p`` and
``a_p``.

:func:`build_model` writes both versions in Bambi. Their sampling checks
failed: the shared version had 2 divergences, R-hat 1.021 and a smallest ESS
of 189 (seed 42, 4 x 2,000 draws, tune 2,000, target_accept 0.95), and the
version by flight did not finish. After the approach the zebras' directions
are so similar that the data set almost no upper limit on ``kappa_mu``, and
sampling it together with the directions mixes slowly.
:func:`integrated_model` has the same priors, integrates the directions out
exactly and samples well. :func:`draw_directions` draws them afterwards.

Run as a script, it fits the main model and its checks and saves the fits,
the sampling checks and the summaries::

    python notebooks/zebra_group_escape/before_after.py --out DIR [--data-root DIR] [--only NAME ...] [--integrate]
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

from unwrap.circular import circular_mean, wrap_pi
from unwrap.intervals import linear_hdi
from unwrap.posterior import stack_draws
from unwrap.vonmises import resultant_length_from_concentration, vonmises_pdf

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
    "by_flight_every_2nd_step": ("main", 2, True),
    "by_flight_every_5th_step": ("main", 5, True),
    "by_flight_locust_prior": ("locust", 1, True),
    "by_flight_original_prior": ("original", 1, True),
}


#: The reported fit (``by_flight``, integrated; seed 42, 4 x 2,000 draws, tune
#: 2,000, target_accept 0.95; 0 divergences, max R-hat 1.008, min ESS 506) in
#: unwrap-fits, and its SHA-256.
PIN_FILE = "fit_cache/zebra_before_after_by_flight_integrated.nc"
PIN_REVISION = "23a7b7732ee5659d6f9b34ce90e9a35dd41f4059"
PIN_SHA256 = "7ffc55bd7f5fb8e86c5c5cb004e55da12f544bcd1ae33a7ce9ae8b91fdfb706c"
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / PIN_REVISION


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


def direction_table(d):
    """One row per zebra and period: its flight and period ``cell`` (index in
    ``CELLS``), ``period`` (0 before, 1 after), ``zebra`` (index in the sorted
    names), its number of steps ``n`` and the sums ``C`` and ``S`` of the
    cosines and sines of their headings. Returns ``(table, zebras)``."""
    g = (d.assign(C=np.cos(d["Heading"]), S=np.sin(d["Heading"]))
         .groupby(["Track", "Approach"], observed=True)
         .agg(n=("C", "size"), C=("C", "sum"), S=("S", "sum"), Cell=("Cell", "first"))
         .reset_index())
    zebras = sorted(g["Track"].unique())
    g["zebra"] = [zebras.index(t) for t in g["Track"]]
    g["cell"] = [CELLS.index(c) for c in g["Cell"]]
    g["period"] = g["Approach"].astype(int)
    return g, zebras


def integrated_model(d, agreement="main", by_flight=False):
    """The model of :func:`build_model`, with its priors, in PyMC with every
    zebra's direction integrated out. The likelihood of the ``n`` headings of
    one zebra in one period is

        I0(|kappa (C, S) + kappa_mu (cos mu, sin mu)|)
        / ((2 pi I0(kappa))^n I0(kappa_mu)).
    """
    import pymc as pm
    import pytensor.tensor as pt

    from unwrap.distributions import log_i0

    g, zebras = direction_table(d)
    cell, period, zebra = (g[c].to_numpy() for c in ("cell", "period", "zebra"))
    n, C, S = (g[c].to_numpy(float) for c in ("n", "C", "S"))
    level = cell if by_flight else period
    dim = "cell" if by_flight else "period"
    family, kw = AGREEMENT_PRIORS[agreement]

    with pm.Model(coords={"cell": CELLS, "period": list(PERIODS), "zebra": zebras}) as model:
        mu = pm.VonMises("mu", 0.0, 1e-6, dims="cell")
        kappa_mu = getattr(pm, family)("kappa_mu", **kw, dims=dim)
        if by_flight:
            eta = pm.Normal("log_kappa", np.log(2.0), 1.0, dims="cell")
        else:
            a = pm.Normal("kappa_intercept", np.log(2.0), 1.0)
            b = pm.Normal("kappa_approach", 0.0, 2.0)
            eta = pm.Deterministic("log_kappa", pt.stack([a, a + b]), dims="period")
        sd_u, sd_v = pm.HalfNormal("sd_zebra", 2.0), pm.HalfNormal("sd_zebra_approach", 1.0)
        u = pm.Deterministic("u", sd_u * pm.Normal("z_u", dims="zebra"), dims="zebra")
        v = pm.Deterministic("v", sd_v * pm.Normal("z_v", dims="zebra"), dims="zebra")
        kappa = pt.exp(eta[level] + u[zebra] + v[zebra] * period)
        km, m = kappa_mu[level], mu[cell]
        length = pt.sqrt((kappa * C + km * pt.cos(m)) ** 2
                         + (kappa * S + km * pt.sin(m)) ** 2 + 1e-12)
        pm.Potential("headings", log_i0(length) - log_i0(km)
                     - n * (log_i0(kappa) + np.log(2 * np.pi)))
    return model


def draw_directions(q, d, seed=SEED):
    """Each zebra's direction in each period, drawn from its von Mises
    distribution given the other parameters: ``cell -> (zebras, draws)``."""
    g, _ = direction_table(d)
    rng = np.random.default_rng(seed)
    out = {}
    for i, c in enumerate(CELLS):
        rows = g[g["cell"] == i].sort_values("Track")
        k, km, m = q["kappa_zebra"][c][1], q["kappa_mu"][:, [i]], q["mu"][:, [i]]
        x = k * rows["C"].to_numpy() + km * np.cos(m)
        y = k * rows["S"].to_numpy() + km * np.sin(m)
        out[c] = (list(rows["Track"]), rng.vonmises(np.arctan2(y, x), np.hypot(x, y)))
    return out


def sampling_checks(idata):
    """Divergences and the worst R-hat and ESS, with circular diagnostics on
    the directions. The unused ``none`` levels of ``by_flight`` are left out."""
    from unwrap.diagnostics import check_convergence

    names = list(idata.posterior.data_vars)
    angular = [v for v in names if not v.endswith("_kappa")
               and v.startswith(("in_", "Cell", "Before|", "After|")) or v == "mu"]
    check = check_convergence(idata, angular, var_names=names, exclude="none", **GATES)
    return check.as_dict()


def level_names(post, name):
    dim = [k for k in post[name].dims if k not in ("chain", "draw")][0]
    return [str(v) for v in post[name][dim].to_numpy()]


def integrated_quantities(post, d):
    """:func:`quantities` of a fit of :func:`integrated_model`."""
    eta, km = stack_draws(post["log_kappa"]), stack_draws(post["kappa_mu"])
    if eta.shape[1] == len(PERIODS):
        eta, km = np.tile(eta, len(FLIGHTS)), np.tile(km, len(FLIGHTS))
    out = {"mu": stack_draws(post["mu"]), "kappa_mu": km, "kappa": np.exp(eta), "kappa_zebra": {}}
    u, v = stack_draws(post["u"]), stack_draws(post["v"])
    names = level_names(post, "u")
    for i, c in enumerate(CELLS):
        zebras = sorted(d.loc[d["Cell"] == c, "Track"].unique())
        z = [names.index(t) for t in zebras]
        out["kappa_zebra"][c] = (zebras, np.exp(eta[:, [i]] + u[:, z] + (i % 2) * v[:, z]))
    out["direction"] = draw_directions(out, d)
    return out


def quantities(idata, d):
    """Posterior draws per flight and period: ``mu`` (radians), ``kappa_mu``
    and ``kappa`` (of a zebra with average concentration effects), each an
    array of draws by ``CELLS``, and ``direction`` and ``kappa_zebra``,
    ``cell -> (zebras, draws by zebra)`` for the zebras seen in that cell."""
    post = idata.posterior
    if "log_kappa" in post:
        return integrated_quantities(post, d)
    by_flight = "Cell" not in post
    out = {"direction": {}, "kappa_zebra": {}}
    if by_flight:
        out["mu"] = np.column_stack([stack_draws(post[f"in_{c}|zebra_{c}_mu"]) for c in CELLS])
        out["kappa_mu"] = np.column_stack(
            [stack_draws(post[f"in_{c}|zebra_{c}_kappa"]) for c in CELLS])
        order = [level_names(post, "kappa_Cell").index(c) for c in CELLS]
        eta = stack_draws(post["kappa_Cell"])[:, order]
    else:
        out["mu"] = stack_draws(post["Cell"])[:, [level_names(post, "Cell").index(c) for c in CELLS]]
        agree = [stack_draws(post[f"{p}|Track_kappa"]) for p in ("Before", "After")]
        out["kappa_mu"] = np.column_stack(agree * len(FLIGHTS))
        a = stack_draws(post["kappa_Intercept"])
        out_eta = [a, a + stack_draws(post["kappa_Approach"])]
        eta = np.column_stack(out_eta * len(FLIGHTS))
    out["kappa"] = np.exp(eta)
    u, v = stack_draws(post["kappa_1|Track"]), stack_draws(post["kappa_Approach|Track"])
    u_levels, v_levels = level_names(post, "kappa_1|Track"), level_names(post, "kappa_Approach|Track")
    for i, c in enumerate(CELLS):
        zebras = sorted(d.loc[d["Cell"] == c, "Track"].unique())
        term = f"in_{c}|zebra_{c}" if by_flight else ("After" if i % 2 else "Before") + "|Track"
        levels = level_names(post, term)
        x = stack_draws(post[term])[:, [levels.index(z) for z in zebras]]
        out["direction"][c] = (zebras, wrap_pi(x if by_flight else x + out["mu"][:, [i]]))
        k = eta[:, [i]] + u[:, [u_levels.index(z) for z in zebras]]
        if i % 2:
            k = k + v[:, [v_levels.index(z) for z in zebras]]
        out["kappa_zebra"][c] = (zebras, np.exp(k))
    return out


def summarize_angle(x):
    m = float(circular_mean(x))
    lo, hi = linear_hdi(wrap_pi(x - m), HDI_PROB)
    return {"mean": np.degrees(m), "lo": np.degrees(m + lo), "hi": np.degrees(m + hi)}


def summarize_linear(x):
    lo, hi = linear_hdi(x, HDI_PROB)
    return {"mean": float(np.mean(x)), "median": float(np.median(x)), "lo": float(lo), "hi": float(hi)}


def fetch_fit(root=None) -> Path:
    """Path of the pinned fit (:data:`PIN_FILE`), checked against its SHA-256
    and downloaded once. ``root`` is a directory with a ``fit_cache/``
    (default: a local cache)."""
    from unwrap import pinned

    hashes = {PIN_FILE: PIN_SHA256}
    root = Path(root) if root is not None else pinned.find_root(
        hashes, PIN_REVISION, PIN_CACHE, repo=pinned.FITS_REPO)
    pinned.fetch(root, hashes, PIN_REVISION, download=True, repo=pinned.FITS_REPO)
    return root / PIN_FILE


def load_fit(df, model=None, root=None):
    """The pinned fit of the reported model (:data:`PIN_FILE`: every flight has
    its own ``kappa`` and ``kappa_mu``, the zebras' directions integrated out);
    never refits. The step table ``df`` is checked against the one the zebra
    fits were sampled on, and ``model``, if given, against the model of the fit
    (:func:`unwrap.pinned.check_same_model`). ``root``: see :func:`fetch_fit`."""
    import arviz as az

    from unwrap import pinned
    from zebra_group_escape import fit

    if model is not None:
        pinned.check_same_model(model, integrated_model(cell_groups(df), by_flight=True),
                                Path(PIN_FILE).stem)
    path = fetch_fit(root)
    pinned.check_table(path.parents[1], df, fit.ZEBRA_STEP_TABLE_SHA256, rows_hashes=fit.PIN_ROWS_SHA256,
                       revision=fit.ROWS_REVISION, download=True, label=Path(PIN_FILE).stem,
                       repo=pinned.FITS_REPO)
    print(f"Pinned fit: zebra before/after <- unwrap-fits {PIN_REVISION[:8]}")
    return az.from_netcdf(path)


def log_hdi(x):
    """90% HDI of ``log(x)``, on the scale of ``x``, for a concentration whose
    posterior has a long upper tail."""
    return tuple(np.exp(linear_hdi(np.log(x), HDI_PROB)))


def summary_table(idata, d):
    """The model's estimates with one row per flight and period: the
    concentrations between (``kappa_mu``) and within zebras (``kappa``), each
    with its mean resultant length, and the turn in mean direction with the
    approach (degrees, clockwise). Posterior mean and 90% HDI, and for the
    concentrations the median and the 90% HDI on the log scale."""
    def text(center, low, high, digits):
        return f"{center:.{digits}f} [{low:.{digits}f}, {high:.{digits}f}]"

    q = quantities(idata, d)
    rows = {}
    for k, cell in enumerate(CELLS):
        flight, period = cell.split("_")
        row = {}
        for name, label in (("kappa_mu", "between"), ("kappa", "within")):
            x = q[name][:, k]
            r = summarize_linear(resultant_length_from_concentration(x))
            row[f"{name} ({label})"] = text(np.median(x), *log_hdi(x), 1)
            row[f"resultant length ({label})"] = text(r["mean"], r["lo"], r["hi"], 2)
        turn = summarize_angle(wrap_pi(q["mu"][:, k] - q["mu"][:, k - 1])) if period == "post" else None
        row["turn (deg)"] = text(turn["mean"], turn["lo"], turn["hi"], 0) if turn else ""
        rows[flight, {"pre": "before", "post": "after"}[period]] = row
    return pd.DataFrame.from_dict(rows, orient="index").rename_axis(["flight", "approach"])


def peak_density(kappa):
    """Von Mises density (rad^-1) at its mean direction for each ``kappa``."""
    return vonmises_pdf(0.0, 0.0, kappa)


def summarize(idata, d):
    """The mean direction, both concentrations (also as mean resultant
    lengths and as the density at the mean direction, in rad^-1) and their
    change with the approach, per flight; mean, median and 90% HDI.
    ``P_increase`` is the posterior probability of an increase."""
    q = quantities(idata, d)
    out = {}
    for i, f in enumerate(FLIGHTS):
        a, b = 2 * i, 2 * i + 1
        row = {"mu": {p: summarize_angle(q["mu"][:, k]) for p, k in zip(PERIODS, (a, b))},
               "shift": summarize_angle(wrap_pi(q["mu"][:, b] - q["mu"][:, a]))}
        for name in ("kappa", "kappa_mu"):
            k = q[name]
            r, y = resultant_length_from_concentration(k), peak_density(k)
            row[name] = {
                **{p: summarize_linear(k[:, j]) for p, j in zip(PERIODS, (a, b))},
                "ratio": summarize_linear(k[:, b] / k[:, a]),
                "R": {p: summarize_linear(r[:, j]) for p, j in zip(PERIODS, (a, b))},
                "R_change": summarize_linear(r[:, b] - r[:, a]),
                "density": {p: summarize_linear(y[:, j]) for p, j in zip(PERIODS, (a, b))},
                "P_increase": float(np.mean(k[:, b] > k[:, a]))}
        out[f] = row
    return out


def raw_summaries(df, block_min=10.0, moment_s=30.0, data_root=None):
    """Summaries of the observed headings, without a model.

    ``blocks``: for each flight, the mean of the zebras' mean directions
    (compass degrees) and their agreement (mean resultant length) in
    ``block_min``-minute blocks counted from the approach, over zebras with at
    least 3 steps in the block and blocks with at least 3 such zebras; it shows
    how the groups change direction without an approach. ``same_moment``: the
    agreement between the zebras of a flight within ``moment_s`` seconds, before
    and after the approach (mean squared resultant length over the windows with
    at least 4 zebras, corrected for the number of zebras, as a length)."""
    from zebra_group_escape import data

    def mean_directions(d):
        return np.array([np.exp(1j * h).mean() for _, h in d.groupby("Track")["Heading"]])

    scare = data.load_scare_frames(data_root)
    frame = (df["FrameStart"] + df["FrameEnd"]) / 2
    minutes = (frame - df["Observation"].astype(str).map(scare)) / (60 * data.FPS)
    df = df.assign(Track=df["Track"].astype(str), Observation=df["Observation"].astype(str),
                   block=np.floor(minutes / block_min) * block_min,
                   moment=np.floor(minutes * 60 / moment_s))
    blocks = {}
    for flight, d in df.groupby("Observation"):
        rows = []
        for start, b in d.groupby("block"):
            b = b[b.groupby("Track")["Track"].transform("size") >= 3]
            if b["Track"].nunique() < 3:
                continue
            z = mean_directions(b)
            z = np.mean(z / np.abs(z))
            rows.append({"start_min": float(start), "zebras": int(b["Track"].nunique()),
                         "steps": len(b), "direction": float(np.degrees(np.angle(z)) % 360),
                         "agreement": float(np.abs(z))})
        blocks[flight[-3:]] = rows
    same = {}
    for approach, d in df.groupby("Approach"):
        r2 = []
        for _, m in d.groupby(["Observation", "moment"]):
            z = mean_directions(m)
            if len(z) >= 4:
                n, r = len(z), np.abs(np.mean(z / np.abs(z)))
                r2.append((n * r ** 2 - 1) / (n - 1))
        same[PERIODS[int(approach)]] = {"R": float(np.sqrt(max(np.mean(r2), 0.0))),
                                        "windows": len(r2)}
    return {"blocks": blocks, "same_moment": same}


def main(argv=None) -> int:
    from zebra_group_escape import data

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-root")
    parser.add_argument("--only", nargs="+", default=list(FITS), choices=list(FITS))
    parser.add_argument("--integrate", action="store_true",
                        help="fit integrated_model instead of the Bambi model")
    parser.add_argument("--cores", type=int, default=4)
    parser.add_argument("--draws", type=int, default=SAMPLING["draws"],
                        help="draws per chain; another number than the default is added to the file name")
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    sampling = {**SAMPLING, "draws": args.draws}
    df = data.build_zebra_step_table(data_root=args.data_root)
    (args.out / "zebra_before_after_raw.json").write_text(
        json.dumps(raw_summaries(df, data_root=args.data_root), indent=1) + "\n")
    for name in args.only:
        agreement, every, by_flight = FITS[name]
        d = cell_groups(df, every)
        options = dict(random_seed=SEED, cores=args.cores, progressbar=False, **sampling)
        stem = f"zebra_before_after_{name}"
        if args.integrate:
            import pymc as pm
            stem += "_integrated"
            with integrated_model(d, agreement, by_flight):
                idata = pm.sample(**options)
        else:
            idata = build_model(d, agreement, by_flight).fit(**options)
        if args.draws != SAMPLING["draws"]:
            stem += f"_{args.draws}_draws"
        idata.to_netcdf(args.out / f"{stem}.nc")
        result = {"integrated": args.integrate, "agreement_prior": AGREEMENT_PRIORS[agreement],
                  "every": every, "by_flight": by_flight, "steps": len(d), "seed": SEED, "sampling": sampling,
                  "checks": sampling_checks(idata), "flights": summarize(idata, d)}
        (args.out / f"{stem}.json").write_text(json.dumps(result, indent=1) + "\n")
        print(name, len(d), "steps", json.dumps(result["checks"]), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
