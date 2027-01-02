"""Before and after the approach: a simple model of the zebras' step headings.

It describes the compass headings of the 5 m steps (``Heading`` of
:func:`data.build_step_table`) before and after the approach, without
the neighbors, for individual i in flight f, before or after the approach (a)::

    direction_ia ~ vonMises(mu_fa, kappa_mu_fa)
    Heading_iat  ~ vonMises(direction_ia, kappa_ia)
    log(kappa_ia) = b_fa + u_i + v_i * Approach

* ``mu_fa``: the mean direction of the individuals of one flight, before or after the approach;
* ``kappa_mu_fa``: how closely the individuals' mean directions agree (between
  individuals);
* ``kappa_ia``: how closely the steps of an individual agree with its own mean direction
  (within individuals).

The model is written in Bambi with :func:`unwrap.families.MarginalVonMises`,
whose likelihood has the individuals' mean directions integrated out. One row of
the data is one individual before or after the approach (:func:`individual_table`).
:func:`unwrap.families.draw_group_directions` draws the directions afterwards.
Written with a direction per individual in Bambi's ``vonmises`` family, the model
did not sample: after the approach the individuals' directions are so similar that
the data set almost no upper limit on ``kappa_mu``.

The reported fit is ``by_flight`` in :data:`FITS`. Fitted to the steps of the later models
(:func:`data.with_previous_heading`), the same model is the baseline of their comparison
(``consensus.MODELS``, :func:`group_loo`). The ``main`` fits are the
simpler version in which all flights share ``kappa_mu_a`` and ``b_a``.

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

from unwrap.circular import circular_mean, resultant_length, resultant_vectors, wrap_pi
from unwrap.families import MarginalVonMises, draw_group_directions
from unwrap.intervals import linear_hdi
from unwrap.posterior import stack_draws
from unwrap.vonmises import resultant_length_from_concentration, vonmises_pdf

SEED = 42
HDI_PROB = 0.9
#: Prior SD of the mean directions, in radians. A normal distribution this wide
#: is uniform once wrapped onto the circle (to within 1e-8). With the flat prior
#: ``VonMises(0, 1e-6)`` a direction can drift along the line by thousands of
#: radians: 1,268 divergences, max R-hat 1.065, min bulk ESS 42. With this one:
#: 0, 1.0068 and 742 (both seed 42 and the settings below, PyMC's sampler).
DIRECTION_SD = 2 * np.pi
#: The sampler settings of all models of the study.
SAMPLING = {"tune": 2000, "draws": 2000, "chains": 4, "target_accept": 0.95}
GATES = {"max_rhat": 1.01, "min_ess": 400, "max_divergences": 0}

FLIGHTS = ("066", "074", "083", "088")
BEFORE_AFTER = ("before", "after")
#: Every flight before and after the approach, the order of the columns of :func:`quantities`.
FLIGHT_BEFORE_AFTER = [f"{f}_{p}" for f in FLIGHTS for p in BEFORE_AFTER]
#: The same as levels of ``Flight:C(Approach)`` in the Bambi model.
LEVELS = [f"observation{f}, {x}" for f in FLIGHTS for x in (0, 1)]

#: Priors on the between-individual concentration, ``kappa_mu``. ``main`` is centred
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
#: 2,000, target_accept 0.95; 0 divergences, max R-hat 1.0068, min bulk ESS 742,
#: min tail ESS 2,089) in unwrap-fits, and its SHA-256.
PIN_FILE = "fit_cache/zebra_before_after_by_flight_integrated.nc"
PIN_REVISION = "ebe93af553e574ded85f48b0c941d979f8405346"
PIN_SHA256 = "cf5ebe7644278be60b542c513598148a83242c705ffcdbbd39a5775acd7731d6"
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / PIN_REVISION


def individual_table(df, every=1):
    """One row per individual before and after the approach, from every ``every``-th step: the flight
    (``Flight``), the approach (``Approach``, 0 before and
    1 after), the individual (``Individual``), its number of headings ``n`` and the sums
    ``C`` and ``S`` of their cosines and sines."""
    d = df.sort_values(["Individual", "Approach", "Step"])
    d = d[d.groupby(["Individual", "Approach"], observed=True).cumcount() % every == 0]
    return resultant_vectors(d, "Heading", by=["Flight", "Approach", "Individual"])


def agreement_link(agreement):
    """Link of ``kappa_mu``: log with a LogNormal prior, otherwise identity."""
    return "log" if AGREEMENT_PRIORS[agreement][0] == "LogNormal" else "identity"


def build_model(individuals, agreement="main", by_flight=False):
    """The Bambi model on the table ``individuals`` from :func:`individual_table`."""
    import bambi as bmb

    if by_flight:
        kappa_rhs = kappa_mu_rhs = "0 + Flight:C(Approach)"
        kappa = {"Flight:C(Approach)": bmb.Prior("Normal", mu=np.log(2), sigma=1)}
    else:
        kappa_rhs, kappa_mu_rhs = "Approach", "0 + C(Approach)"
        kappa = {"Intercept": bmb.Prior("Normal", mu=np.log(2), sigma=1),
                 "Approach": bmb.Prior("Normal", mu=0, sigma=2)}
    # A LogNormal prior on kappa_mu is a Normal prior on its logarithm. The
    # other priors are set on kappa_mu itself.
    family, kw = AGREEMENT_PRIORS[agreement]
    link = agreement_link(agreement)
    return bmb.Model(
        bmb.Formula("c(n, C, S) ~ 0 + Flight:C(Approach)",
                    f"kappa ~ {kappa_rhs} + (1 + Approach | Individual)",
                    f"kappa_mu ~ {kappa_mu_rhs}"),
        individuals,
        family=MarginalVonMises({"kappa": "log", "kappa_mu": link}),
        priors={
            "Flight:C(Approach)": bmb.Prior("Normal", mu=0, sigma=DIRECTION_SD),
            "kappa": {
                **kappa,
                "1|Individual": bmb.Prior("Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=2),
                                     noncentered=True),
                "Approach|Individual": bmb.Prior("Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=1),
                                            noncentered=True),
            },
            "kappa_mu": {kappa_mu_rhs.removeprefix("0 + "): bmb.Prior(
                "Normal" if link == "log" else family, **kw)},
        },
        center_predictors=False,
    )


def sampling_checks(idata):
    """Divergences and the worst R-hat and ESS, with circular diagnostics on
    the mean directions."""
    from unwrap.diagnostics import check_convergence

    post = idata.posterior
    names = [v for v in post.data_vars if v not in ("mu", "kappa", "kappa_mu")]
    check = check_convergence(idata, ["Flight:C(Approach)"], var_names=names, **GATES)
    return check.as_dict()


def level_draws(post, name, levels):
    """Draws of ``name`` with one column per entry of ``levels``."""
    dim, = (k for k in post[name].dims if k not in ("chain", "draw"))
    names = [str(v) for v in post[name][dim].to_numpy()]
    return stack_draws(post[name])[:, [names.index(v) for v in levels]]


def quantities(idata, individuals, agreement="main", seed=SEED):
    """Posterior draws per flight, before and after the approach: ``mu`` (radians), ``kappa_mu``
    and ``kappa`` (of an individual with average concentration effects), each an
    array of draws by :data:`FLIGHT_BEFORE_AFTER`, and ``direction`` and
    ``kappa_individual``, ``flight and approach -> (individuals, draws by individual)`` for the
    individuals in the table ``individuals`` from :func:`individual_table`. ``agreement`` is
    the prior of the fit, as in :func:`build_model`."""
    post = idata.posterior
    out = {"mu": wrap_pi(level_draws(post, "Flight:C(Approach)", LEVELS)),
           "direction": {}, "kappa_individual": {}}
    if "kappa_Flight:C(Approach)" in post:
        log_kappa = level_draws(post, "kappa_Flight:C(Approach)", LEVELS)
        kappa_mu = level_draws(post, "kappa_mu_Flight:C(Approach)", LEVELS)
    else:
        a = stack_draws(post["kappa_Intercept"])
        log_kappa = np.column_stack([a, a + stack_draws(post["kappa_Approach"])] * len(FLIGHTS))
        kappa_mu = level_draws(post, "kappa_mu_C(Approach)", ["0", "1"] * len(FLIGHTS))
    out["kappa"] = np.exp(log_kappa)
    out["kappa_mu"] = np.exp(kappa_mu) if agreement_link(agreement) == "log" else kappa_mu
    for i, name in enumerate(FLIGHT_BEFORE_AFTER):
        flight, approach = name.split("_")
        rows = individuals[(individuals["Flight"].astype(str) == f"observation{flight}")
                      & (individuals["Approach"] == BEFORE_AFTER.index(approach))].sort_values("Individual")
        names = rows["Individual"].astype(str).tolist()
        effect = level_draws(post, "kappa_1|Individual", names)
        if approach == "after":
            effect = effect + level_draws(post, "kappa_Approach|Individual", names)
        kappa = np.exp(log_kappa[:, [i]] + effect)
        out["kappa_individual"][name] = (names, kappa)
        out["direction"][name] = (names, draw_group_directions(
            out["mu"][:, [i]], kappa, out["kappa_mu"][:, [i]], rows["C"], rows["S"], seed=seed + i))
    return out


def step_parameters(idata, df, draws, seed=None):
    """``(draws, steps)`` mean direction and concentration of the headings in every step of
    ``df`` for the by-flight model: those of the observed individuals, or with ``seed`` of individuals
    drawn from the population."""
    individuals = individual_table(df)
    rng = np.random.default_rng(SEED if seed is None else seed)
    q = quantities(idata, individuals)
    sd, slope_sd = (stack_draws(idata.posterior[f"kappa_{k}|Individual_sigma"])[draws] for k in ("1", "Approach"))
    names = sorted(df["Individual"].astype(str).unique())
    z = rng.standard_normal((2, len(draws), len(names)))
    individual, mu, kappa = df["Individual"].astype(str).to_numpy(), *np.empty((2, len(draws), len(df)))
    for i, name in enumerate(FLIGHT_BEFORE_AFTER):
        flight, approach = name.split("_")
        x = BEFORE_AFTER.index(approach)
        rows = (df["Flight"].astype(str) == f"observation{flight}") & (df["Approach"] == x)
        rows = np.flatnonzero(rows.to_numpy())
        labels = q["direction"][name][0]
        if seed is None:
            at = [labels.index(t) for t in individual[rows]]
            mu[:, rows] = q["direction"][name][1][draws][:, at]
            kappa[:, rows] = q["kappa_individual"][name][1][draws][:, at]
        else:
            at = [labels.index(t) for t in individual[rows]]
            direction = rng.vonmises(q["mu"][draws][:, [i]], q["kappa_mu"][draws][:, [i]],
                                     (len(draws), len(labels)))
            effect = (sd[:, None] * z[0] + x * slope_sd[:, None] * z[1])[:, [names.index(t) for t in individual[rows]]]
            mu[:, rows] = direction[:, at]
            kappa[:, rows] = q["kappa"][draws][:, [i]] * np.exp(effect)
    return mu, kappa


def held_out_log_lik(idata, df, draws, n_points=61, limit=5.0):
    """Log-likelihood of the headings of each individual as one that was left out, for the by-flight
    model: ``(draws, individuals)``, and the individuals.

    The individual's mean direction before and after the approach is integrated out exactly. Its two deviations
    in the log concentration are integrated on a grid of ``n_points`` standardized values
    each, from ``-limit`` to ``limit``."""
    from scipy.special import i0e, logsumexp

    def log_i0(x):
        return np.log(i0e(x)) + x

    post, individuals = idata.posterior, individual_table(df)
    mu, log_kappa, log_kappa_mu = (level_draws(post, name, LEVELS)[draws] for name in (
        "Flight:C(Approach)", "kappa_Flight:C(Approach)", "kappa_mu_Flight:C(Approach)"))
    kappa_mu = np.exp(log_kappa_mu)
    sd, slope_sd = (stack_draws(post[f"kappa_{k}|Individual_sigma"])[draws] for k in ("1", "Approach"))
    z = np.linspace(-limit, limit, n_points)
    log_weight = -0.5 * z**2 - logsumexp(-0.5 * z**2)
    grid = log_weight[:, None] + log_weight
    names = sorted(individuals["Individual"].astype(str).unique())
    out = np.empty((len(draws), len(names)))
    for j, individual in enumerate(names):
        total = np.zeros((len(draws), n_points, n_points))
        for row in individuals[individuals["Individual"].astype(str) == individual].itertuples():
            i = LEVELS.index(f"{row.Flight}, {row.Approach}")
            kappa = np.exp(log_kappa[:, i, None, None] + sd[:, None, None] * z[:, None]
                           + row.Approach * slope_sd[:, None, None] * z)
            x = kappa * row.C + (kappa_mu[:, i] * np.cos(mu[:, i]))[:, None, None]
            y = kappa * row.S + (kappa_mu[:, i] * np.sin(mu[:, i]))[:, None, None]
            total += (log_i0(np.hypot(x, y)) - row.n * (log_i0(kappa) + np.log(2 * np.pi))
                      - log_i0(kappa_mu[:, i])[:, None, None])
        out[:, j] = logsumexp(total + grid, axis=(1, 2))
    return out, names


def group_loo(idata, df, n_draws=1000):
    """Leave-one-individual-out ELPD and Pareto k of every individual, for the by-flight model."""
    from unwrap.loo import psis_group_loo

    chains, n = (idata.posterior.sizes[k] for k in ("chain", "draw"))
    kept = np.arange(0, n, max(1, n * chains // n_draws))
    draws = (np.arange(chains)[:, None] * n + kept).ravel()
    log_lik, names = held_out_log_lik(idata, df, draws)
    res = psis_group_loo(log_lik.reshape(chains, kept.size, -1), names)
    return pd.DataFrame({"elpd_i": np.asarray(res.elpd_i, float), "pareto_k": np.asarray(res.pareto_k, float)},
                        index=pd.Index(np.asarray(res.groups).astype(str), name="Individual"))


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


def with_code_names(idata):
    """A saved fit with the names of :func:`build_model` instead of those in its file."""
    def new_name(name):
        return (name.replace("Observation:Condition", "Flight:C(Approach)").replace("|Track", "|Individual")
                .replace("Observation", "Flight").replace("Condition", "C(Approach)").replace("Track", "Individual"))

    out = {}
    for group in idata.children:
        ds = idata[group].to_dataset()
        names = [str(v) for v in (*ds.variables, *ds.dims)]
        ds = ds.rename({v: new_name(v) for v in dict.fromkeys(names) if new_name(v) != v})
        for name, values in ds.coords.items():
            if "Approach" in str(name) and values.dtype.kind in "OUT":
                ds = ds.assign_coords({name: [str(v).replace("pre-approach", "0").replace("post-approach", "1")
                                              for v in values.to_numpy()]})
        out[group] = ds
    return type(idata).from_dict(out)


def load_fit(df, model=None, root=None):
    """The pinned fit of the reported model (:data:`PIN_FILE`: every flight has
    its own ``kappa`` and ``kappa_mu``); never refits. The step table ``df`` is checked against the one the zebra
    fits were sampled on, and ``model``, if given, against the model of the fit
    (:func:`unwrap.pinned.check_same_model`). ``root``: see :func:`fetch_fit`."""
    import arviz as az

    from unwrap import pinned
    from zebra_group_escape import data

    if model is not None:
        pinned.check_same_model(model, build_model(individual_table(df), by_flight=True),
                                Path(PIN_FILE).stem)
    path = fetch_fit(root)
    data.check_step_table(df, path.parents[1], Path(PIN_FILE).stem)
    print(f"Pinned fit: zebra before/after <- unwrap-fits {PIN_REVISION[:8]}")
    return with_code_names(az.from_netcdf(path))


def log_hdi(x):
    """90% HDI of ``log(x)``, on the scale of ``x``, for a concentration whose
    posterior has a long upper tail."""
    return tuple(np.exp(linear_hdi(np.log(x), HDI_PROB)))


def summary_table(idata, individuals):
    """The model's estimates with one row per flight before and after the approach: the
    concentrations between (``kappa_mu``) and within individuals (``kappa``), each
    with its mean resultant length, and the rotation of the mean direction with the
    approach (degrees, clockwise). Posterior mean and 90% HDI, and for the
    concentrations the median and the 90% HDI on the log scale."""
    def text(center, low, high, digits):
        return f"{center:.{digits}f} [{low:.{digits}f}, {high:.{digits}f}]"

    q = quantities(idata, individuals)
    rows = {}
    for k, name in enumerate(FLIGHT_BEFORE_AFTER):
        flight, approach = name.split("_")
        row = {}
        for parameter, label in (("kappa_mu", "between"), ("kappa", "within")):
            x = q[parameter][:, k]
            r = summarize_linear(resultant_length_from_concentration(x))
            row[f"{parameter} ({label})"] = text(np.median(x), *log_hdi(x), 1)
            row[f"resultant length ({label})"] = text(r["mean"], r["lo"], r["hi"], 2)
        turn = summarize_angle(wrap_pi(q["mu"][:, k] - q["mu"][:, k - 1])) if approach == "after" else None
        row["rotation (deg)"] = text(turn["mean"], turn["lo"], turn["hi"], 0) if turn else ""
        rows[flight, approach] = row
    return pd.DataFrame.from_dict(rows, orient="index").rename_axis(["flight", "approach"])


def observed_table(individuals):
    """What was observed, before any model: one row per flight before and after the approach with
    the number of individuals and steps, how consistent the headings of one individual
    are (mean resultant length of each individual, averaged with its number of
    steps as weight) and how closely the individuals agree (mean resultant length
    of their mean directions)."""
    rows = {}
    for name in FLIGHT_BEFORE_AFTER:
        flight, approach = name.split("_")
        d = individuals[(individuals["Flight"].astype(str) == f"observation{flight}")
                        & (individuals["Approach"] == BEFORE_AFTER.index(approach))]
        rows[flight, approach] = {
            "individuals": len(d), "steps": int(d["n"].sum()),
            "within individuals": np.hypot(d["C"], d["S"]).sum() / d["n"].sum(),
            "between individuals": float(resultant_length(np.arctan2(d["S"], d["C"])))}
    return pd.DataFrame.from_dict(rows, orient="index").astype(
        {"individuals": int, "steps": int}).rename_axis(["flight", "approach"])


def peak_density(kappa):
    """Von Mises density (rad^-1) at its mean direction for each ``kappa``."""
    return vonmises_pdf(0.0, 0.0, kappa)


def summarize(idata, individuals, agreement="main"):
    """The mean direction, both concentrations (also as mean resultant
    lengths and as the density at the mean direction, in rad^-1) and their
    change with the approach, per flight; mean, median and 90% HDI.
    ``P_increase`` is the posterior probability of an increase."""
    q = quantities(idata, individuals, agreement)
    out = {}
    for i, f in enumerate(FLIGHTS):
        a, b = 2 * i, 2 * i + 1
        row = {"mu": {p: summarize_angle(q["mu"][:, k]) for p, k in zip(BEFORE_AFTER, (a, b))},
               "shift": summarize_angle(wrap_pi(q["mu"][:, b] - q["mu"][:, a]))}
        for name in ("kappa", "kappa_mu"):
            k = q[name]
            r, y = resultant_length_from_concentration(k), peak_density(k)
            row[name] = {
                **{p: summarize_linear(k[:, j]) for p, j in zip(BEFORE_AFTER, (a, b))},
                "ratio": summarize_linear(k[:, b] / k[:, a]),
                "R": {p: summarize_linear(r[:, j]) for p, j in zip(BEFORE_AFTER, (a, b))},
                "R_change": summarize_linear(r[:, b] - r[:, a]),
                "density": {p: summarize_linear(y[:, j]) for p, j in zip(BEFORE_AFTER, (a, b))},
                "P_increase": float(np.mean(k[:, b] > k[:, a]))}
        out[f] = row
    return out


def raw_summaries(df, block_min=10.0, moment_s=30.0, data_root=None):
    """Summaries of the observed headings, without a model.

    ``blocks``: for each flight, the mean of the individuals' mean directions
    (compass degrees) and their agreement (mean resultant length) in
    ``block_min``-minute blocks counted from the approach, over individuals with at
    least 3 steps in the block and blocks with at least 3 such individuals; it shows
    how the groups change direction without an approach. ``same_moment``: the
    agreement between the individuals of a flight within ``moment_s`` seconds, before
    and after the approach (mean squared resultant length over the windows with
    at least 4 individuals, corrected for their number, as a length)."""
    from zebra_group_escape import data

    def mean_directions(d):
        return np.array([np.exp(1j * h).mean() for _, h in d.groupby("Individual")["Heading"]])

    scare = data.load_scare_frames(data_root)
    frame = (df["FrameStart"] + df["FrameEnd"]) / 2
    minutes = (frame - df["Flight"].astype(str).map(scare)) / (60 * data.FPS)
    df = df.assign(Individual=df["Individual"].astype(str), Flight=df["Flight"].astype(str),
                   block=np.floor(minutes / block_min) * block_min,
                   moment=np.floor(minutes * 60 / moment_s))
    blocks = {}
    for flight, d in df.groupby("Flight"):
        rows = []
        for start, b in d.groupby("block"):
            b = b[b.groupby("Individual")["Individual"].transform("size") >= 3]
            if b["Individual"].nunique() < 3:
                continue
            z = mean_directions(b)
            z = np.mean(z / np.abs(z))
            rows.append({"start_min": float(start), "individuals": int(b["Individual"].nunique()),
                         "steps": len(b), "direction": float(np.degrees(np.angle(z)) % 360),
                         "agreement": float(np.abs(z))})
        blocks[flight[-3:]] = rows
    same = {}
    for approach, d in df.groupby("Approach"):
        r2 = []
        for _, m in d.groupby(["Flight", "moment"]):
            z = mean_directions(m)
            if len(z) >= 4:
                n, r = len(z), np.abs(np.mean(z / np.abs(z)))
                r2.append((n * r ** 2 - 1) / (n - 1))
        same[BEFORE_AFTER[int(approach)]] = {"R": float(np.sqrt(max(np.mean(r2), 0.0))),
                                        "windows": len(r2)}
    return {"blocks": blocks, "same_moment": same}


def main(argv=None) -> int:
    from zebra_group_escape import data

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-root")
    parser.add_argument("--only", nargs="+", default=list(FITS), choices=list(FITS))
    parser.add_argument("--cores", type=int, default=4)
    parser.add_argument("--draws", type=int, default=SAMPLING["draws"],
                        help="draws per chain; another number than the default is added to the file name")
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    sampling = {**SAMPLING, "draws": args.draws}
    df = data.build_step_table(data_root=args.data_root)
    (args.out / "zebra_before_after_raw.json").write_text(
        json.dumps(raw_summaries(df, data_root=args.data_root), indent=1) + "\n")
    for name in args.only:
        agreement, every, by_flight = FITS[name]
        individuals = individual_table(df, every)
        options = dict(random_seed=SEED, cores=args.cores, progressbar=False, **sampling)
        stem = f"zebra_before_after_{name}_integrated"
        idata = build_model(individuals, agreement, by_flight).fit(**options)
        if args.draws != SAMPLING["draws"]:
            stem += f"_{args.draws}_draws"
        idata.to_netcdf(args.out / f"{stem}.nc")
        result = {"agreement_prior": AGREEMENT_PRIORS[agreement],
                  "every": every, "by_flight": by_flight, "steps": int(individuals["n"].sum()), "seed": SEED, "sampling": sampling,
                  "checks": sampling_checks(idata), "flights": summarize(idata, individuals, agreement)}
        (args.out / f"{stem}.json").write_text(json.dumps(result, indent=1) + "\n")
        print(name, result["steps"], "steps", json.dumps(result["checks"]), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
