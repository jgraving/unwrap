"""Fit, or load, the models of the locust alignment study.

The notebook, this script and ``figures.py`` share one definition of the
fits: the seed and sampler settings, the fit-cache names and metadata, and
the pinned snapshots in ``jgraving/unwrap-data`` (:data:`PIN_REVISION`,
:data:`PIN_SHA256`). Three kinds of fit:

* the screening fit (:func:`load_or_fit_screen`, ``locust_density_screen``);
* the five candidates (:func:`fit_candidates`,
  ``locust_density_hier_<terms>``), sampled with nutpie and checked against
  the hard gates of ``posthoc``;
* the final fit (:func:`load_or_fit_final`, ``locust_density_hier``).

By default every fit is the pinned snapshot (downloaded once, checked
against its SHA-256 and its fit metadata, never refit). With
``UNWRAP_PY_FIT_CACHE=1`` the fits go through
:func:`unwrap.fit_cache.load_or_fit` instead: a valid snapshot in
``UNWRAP_PY_FIT_CACHE_DIR`` is reused, anything else is refit and saved.

Run as a script, it refits every model and saves the snapshots::

    python notebooks/locust_alignment/fit.py [--dry-run] [--only screen candidates final]

``--dry-run`` builds the models and prints the cache keys and metadata
without sampling.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

if __package__ in (None, ""):
    # run as a file: make the study package importable
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from unwrap import fit_cache, pinned
from unwrap.datasets import load_locust_alignment

from locust_alignment import data, models, posthoc

SEED = 123

#: unwrap-data commit holding the snapshots the paper's numbers come from,
#: and the SHA-256 of each file.
PIN_REVISION = "93d80967f2f9f2ec030bc8e480fb0c7b075e154d"
PIN_SHA256 = {
    "fit_cache/locust_density_hier.meta.json":
        "7063ad60d6829d9860f32555b59dafc54a1b6a98cb5e6e6414ffbc543a71a201",
    "fit_cache/locust_density_hier.nc":
        "fcea4676fe2f1005b86835bad304e708bc157e9d679da43b26ee039e7ede3d5a",
    "fit_cache/locust_density_hier_intercept.meta.json":
        "9aa59cf77d3aa9f22784f65962c3254efca947ea61eb80fa0c8a586f726e6c32",
    "fit_cache/locust_density_hier_intercept.nc":
        "e4bed92b70b7a8cfd72151f80821935ad45ab17f4eb3942238bfcfeb58fe4f36",
    "fit_cache/locust_density_hier_t_density.meta.json":
        "f473160ae66a61d9c2697e6937a2f8cfa2ab9a20ead756f4a280a9d3a15ab763",
    "fit_cache/locust_density_hier_t_density.nc":
        "0fbd3a7a782fa76fca8038b5740e807e5f5b512e9f484b6d954775206277466a",
    "fit_cache/locust_density_hier_t_densitypt_order.meta.json":
        "93d3d4366d08190b555a876f66688e6cb0ae74f88f950aa0585aafbe3c1be28d",
    "fit_cache/locust_density_hier_t_densitypt_order.nc":
        "23bf764e55ba1e0a68179e6580f0b8d569fe9c7dcc1bf2cef043e6c533e5d29a",
    "fit_cache/locust_density_hier_t_densityxt_order.meta.json":
        "7d851a1262ff760fb1013f06fd92fa850b0f57a5531c1dd51bccd824d5737902",
    "fit_cache/locust_density_hier_t_densityxt_order.nc":
        "2bec58c6c8f5ba91272b51947199e671dfbf487ea9bd73eb1caaf795f98e5657",
    "fit_cache/locust_density_hier_t_order.meta.json":
        "bcfcf583fc5a85f9177342aaea59ffa3eaac48b20b3304033aa08429901cb2bb",
    "fit_cache/locust_density_hier_t_order.nc":
        "fc91d75ead8b71aab0149f4fee91c434f5dfaba2951246aef7a81f9405528a49",
    "fit_cache/locust_density_screen.meta.json":
        "8afa72617eb2d091ce3549cf2d549df0349c5c39af2057ee6e4564abe3e2817e",
    "fit_cache/locust_density_screen.nc":
        "492d192222cb212bcd6fdc2a97e859d7485070b49a75b95541bd2ec8e33e8023",
}
#: Summaries (:func:`unwrap.fit_cache.data_summary`) of the tables the pinned
#: fits were sampled on, built from the ``density_order/`` parts at
#: :data:`PIN_REVISION` with this study's preprocessing. The headings come
#: from ``arctan2`` on interpolated positions, so their last bits, and with
#: them an exact :func:`~unwrap.fit_cache.data_fingerprint`, vary between
#: CPUs and NumPy builds (the same table hashes to ``80445e42`` in one
#: environment and ``f7f26915`` on an older Xeon). The summaries hold the
#: non-float columns exactly and the float columns to ``rtol=1e-9``.
#: ``screen_df[["y", "t_density", "t_order"]]``, 444 rows:
SCREEN_DATA_SUMMARY = {'rows': 444,
 'columns': {'y': {'dtype': 'float64',
                   'nan': 0,
                   'sum': 3.7582400100036004,
                   'abs_sum': 380.54054949677305,
                   'sum_sq': 619.2906718237293,
                   'weighted_sum': 7.427527249471594,
                   'min': -3.117096000427366,
                   'max': 3.073059473854001},
             't_density': {'dtype': 'float64',
                           'nan': 0,
                           'sum': 66.33333333333333,
                           'abs_sum': 251.66666666666666,
                           'sum_sq': 204.77777777777777,
                           'weighted_sum': 51.682432432432435,
                           'min': -1.0,
                           'max': 1.0},
             't_order': {'dtype': 'float64',
                         'nan': 0,
                         'sum': 4.800000000000008,
                         'abs_sum': 274.4,
                         'sum_sq': 217.76,
                         'weighted_sum': 90.87117117117117,
                         'min': -1.0,
                         'max': 1.0}}}
#: ``df[["animal_id", "y", "t_density", "t_order"]]``, 23,740 rows (the final
#: fit and all five candidates):
HIER_DATA_SUMMARY = {'rows': 23740,
 'columns': {'animal_id': {'dtype': 'category',
                           'sha256': '0834cb4480fd5219f5996c74cb2fd8e92a71950237f2c9560270cfd0f0248c5c'},
             'y': {'dtype': 'float64',
                   'nan': 0,
                   'sum': 632.6253310498413,
                   'abs_sum': 21798.56469477245,
                   'sum_sq': 34588.25121813575,
                   'weighted_sum': 600.9337240180017,
                   'min': -3.140873360506776,
                   'max': 3.141235254475328},
             't_density': {'dtype': 'float64',
                           'nan': 0,
                           'sum': 3485.0,
                           'abs_sum': 12691.0,
                           'sum_sq': 10215.888888888889,
                           'weighted_sum': 2208.429261443415,
                           'min': -1.0,
                           'max': 1.0},
             't_order': {'dtype': 'float64',
                         'nan': 0,
                         'sum': 4712.0,
                         'abs_sum': 14576.0,
                         'sum_sq': 11543.84,
                         'weighted_sum': 2721.1776411120472,
                         'min': -1.0,
                         'max': 1.0}}}
#: Columns of each model's data that the fit depends on.
SCREEN_COLUMNS = ["y", "t_density", "t_order"]
FIT_COLUMNS = ["animal_id", "y", "t_density", "t_order"]
#: where the snapshots are downloaded when no checkout holds them
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / PIN_REVISION

#: Screening fit (``model.fit``; Bambi's default sampler).
SCREEN = "locust_density_screen"
SCREEN_SAMPLER = dict(draws=1000, chains=4, target_accept=0.9)

#: Final fit (``model.fit``; Bambi's default sampler, the published fit).
FINAL = "locust_density_hier"
FINAL_SAMPLER = dict(draws=1000, tune=2000, chains=4, cores=4, target_accept=0.9,
                     init="jitter+adapt_diag", omit_offsets=False)


def screen_meta(seed=SEED):
    return {"model": SCREEN, "seed": int(seed), "tune": 1000, "draws": 1000,
            "target_accept": 0.9, "chains": 4}


def final_meta(seed=SEED):
    return {"model": FINAL, "seed": int(seed), "tune": 2000, "draws": 1000,
            "target_accept": 0.9, "chains": 4, "init": "jitter+adapt_diag",
            "omit_offsets": False}


def candidate_name(rhs):
    """Fit-cache name of the candidate with right-hand side ``rhs``."""
    tag = rhs.replace(" ", "").replace("*", "x").replace("+", "p") or "intercept"
    return f"{FINAL}_{tag}"


#: The data summary each pinned fit is checked against (see
#: :data:`HIER_DATA_SUMMARY`).
PIN_DATA_SUMMARY = {
    SCREEN: SCREEN_DATA_SUMMARY,
    FINAL: HIER_DATA_SUMMARY,
    **{candidate_name(rhs): HIER_DATA_SUMMARY for _, rhs in models.MODELS},
}


def candidate_meta(rhs, seed=SEED):
    return {"model": f"{FINAL} ({rhs or '1'})", "seed": int(seed),
            "sampler": "nutpie", **SAMPLER}


#: Sampler settings of the candidate fits: nutpie with a low-rank mass
#: matrix and 2000 tuning steps. With 1000 tuning steps (seed 123) the
#: order-only model failed the gates on kappa_Intercept (R-hat 1.025, bulk
#: ESS 347, 0 divergences), and centred random intercepts were worse
#: (R-hat 1.032, bulk ESS 214). With 2000 tuning steps it passes (max R-hat
#: 1.006, min bulk ESS 1404, min tail ESS 579, 0 divergences).
SAMPLER = dict(draws=1000, tune=2000, chains=4, target_accept=0.9,
               adaptation="low_rank")

def fit_hierarchical(model, seed=123, cores=4):
    """Sample ``model`` with nutpie (low-rank mass matrix, ``SAMPLER``)."""
    import nutpie

    # Store the parameters only: the per-observation deterministics (mu,
    # kappa: 23,740 values per draw) are left out, and Bambi's predict
    # recomputes them. (In the intercept-only model they also have a
    # broadcast shape that nutpie rejects.)
    pm_model = model.backend.model
    keep = [v.name for v in pm_model.free_RVs]
    keep += [v.name for v in pm_model.deterministics
             if not any(str(d).startswith("__obs__") for d in pm_model.named_vars_to_dims.get(v.name, ()))]
    compiled = nutpie.compile_pymc_model(pm_model, var_names=keep)
    idata = nutpie.sample(compiled, seed=seed, cores=cores, progress_bar=False,
                          **SAMPLER)
    return idata


def _pinned_root() -> Path:
    """An unwrap-data checkout that already holds the pinned snapshots, or
    :data:`PIN_CACHE`, where they are downloaded."""
    data_root = os.environ.get("UNWRAP_DATA_ROOT")
    candidates = [Path(data_root) / "unwrap-data"] if data_root else []
    candidates.append(Path.home() / ".cache" / "unwrap-data" / "unwrap-data")
    for root in candidates:
        try:
            return pinned.fetch(root, PIN_SHA256, PIN_REVISION)
        except (FileNotFoundError, ValueError):
            continue
    return PIN_CACHE


def load_pinned(name, *, meta, data=None, label=None, root=None):
    """The pinned snapshot ``name``; never refits.

    Its files are checked against :data:`PIN_SHA256`, its fit metadata
    against ``meta`` and its input data against :data:`PIN_DATA_SUMMARY`
    (or, for a name without a summary, against the fingerprint the
    snapshot records). A mismatch raises ``ValueError``."""
    expected = PIN_DATA_SUMMARY.get(name)
    if expected is not None:
        if data is None:
            raise ValueError(f"{name}: pass the model's input data to check it "
                             "against the pinned fit")
        problems = fit_cache.compare_data_summary(fit_cache.data_summary(data), expected)
        if problems:
            raise ValueError(
                f"{name}: the model's input data differ from the data the pinned fit "
                f"was sampled on ({'; '.join(problems[:3])}). Restore unwrap-data "
                f"{PIN_REVISION[:8]}, or refit with UNWRAP_PY_FIT_CACHE=1.")
    root = Path(root) if root is not None else _pinned_root()
    files = {k: v for k, v in PIN_SHA256.items() if Path(k).name.startswith(name + ".")}
    pinned.fetch(root, files, PIN_REVISION, download=True)
    obj = fit_cache.load_snapshot(
        name, expect=meta, directory=root / "fit_cache",
        # a recorded fingerprint is exact to the bit and so machine-specific;
        # the summary above stands in for it
        data_sha256=None if data is None or expected is not None
        else fit_cache.data_fingerprint(data))
    print(f"Pinned fit: {label or name} <- unwrap-data {PIN_REVISION[:8]}")
    return obj


def load_or_fit(name, fit_fn, *, meta, data=None, label=None):
    """The pinned snapshot by default, or the development fit cache (which
    may call ``fit_fn`` and save the result) with ``UNWRAP_PY_FIT_CACHE=1``."""
    if not fit_cache.enabled():
        return load_pinned(name, meta=meta, data=data, label=label)
    return fit_cache.load_or_fit(name, fit_fn, meta=meta, data=data, label=label)


def load_or_fit_screen(model, seed=SEED):
    """The screening fit of ``model`` (:func:`models.screening_model`)."""
    idata = load_or_fit(
        SCREEN,
        lambda: model.fit(**SCREEN_SAMPLER, random_seed=seed, progressbar=False),
        meta=screen_meta(seed), data=model.data[SCREEN_COLUMNS],
        label=f"density screen fit ({SCREEN})")
    if model.backend is None:
        model.build()  # loaded: make the built PyMC graph available without sampling
    return idata


def load_or_fit_final(model, seed=SEED):
    """The final fit of ``model`` (``models.hierarchical_model(df,
    "t_density * t_order")``)."""
    return load_or_fit(
        FINAL,
        lambda: model.fit(**FINAL_SAMPLER, random_seed=seed, progressbar=False),
        meta=final_meta(seed), data=model.data[FIT_COLUMNS],
        label=f"density hierarchical fit ({FINAL})")


def uncentre_intercepts(model, idata):
    """Put the intercepts of a raw-graph fit on Bambi's uncentred scale.

    ``fit_hierarchical`` samples the PyMC graph with nutpie directly, so
    the stored ``Intercept`` and ``kappa_Intercept`` are those of the
    graph, which uses centred predictors. ``model.fit`` would subtract
    ``mean(X) @ coefs`` from each intercept after sampling, and Bambi's
    ``predict`` (and :func:`loio`) expect that. This does the same
    subtraction, mirroring ``bambi.backend.pymc`` ``_clean_results``, on
    the posterior in place, and marks it so it is applied only once.
    Returns ``idata``."""
    from bambi.utils import get_aliased_name

    post = idata.posterior
    if post.attrs.get("unwrap_intercepts") == "uncentred":
        return idata
    for component in model.backend.distributional_components.values():
        term = component.component
        if not (term.intercept_term and term.common_terms and model.center_predictors):
            continue
        X = np.asarray(component.design_matrix_without_intercept, float)
        names = [get_aliased_name(t) for t in term.common_terms.values()]
        shift = sum(post[n] * m for n, m in zip(names, X.mean(axis=0)))
        name = get_aliased_name(term.intercept_term)
        post[name] = post[name] - shift
    post.attrs["unwrap_intercepts"] = "uncentred"
    return idata


def fit_candidates(df, seed=SEED):
    """Fit the five candidates and check each against ``GATES``.

    Each fit comes from :func:`load_or_fit` (the pinned snapshot by
    default). Raises if a fit fails a gate, after printing its numbers. Returns ``(fits, gates)``:
    ``fits`` maps a name to ``(model, idata)``, ``gates`` is a DataFrame."""
    fits, rows = {}, []
    for name, rhs in models.MODELS:
        model = models.hierarchical_model(df, rhs)
        idata = load_or_fit(
            candidate_name(rhs), lambda model=model: fit_hierarchical(model, seed=seed),
            meta=candidate_meta(rhs, seed),
            data=df[FIT_COLUMNS],
            label=f"hierarchical fit {name}")
        # The fit and its cached snapshot both hold the graph's centred
        # intercepts; convert them once, after the cache.
        idata = uncentre_intercepts(model, idata)
        g = posthoc.sampling_gates(idata)
        rows.append({"model": name, **g})
        print(f"{name}: R-hat {g['max_rhat']:.4f}, bulk ESS {g['min_ess_bulk']:.0f}, "
              f"tail ESS {g['min_ess_tail']:.0f}, divergences {g['divergences']}")
        if not g["passed"] and name in posthoc.TAIL_ESS_FLOOR:
            g["passed"] = (g["max_rhat"] <= posthoc.GATES["max_rhat"]
                           and g["min_ess_bulk"] >= posthoc.GATES["min_ess"]
                           and g["min_ess_tail"] >= posthoc.TAIL_ESS_FLOOR[name]
                           and g["divergences"] <= posthoc.GATES["max_divergences"])
            if g["passed"]:
                print(f"  {name}: tail ESS below {posthoc.GATES['min_ess']} accepted "
                      f"(floor {posthoc.TAIL_ESS_FLOOR[name]}; see posthoc.TAIL_ESS_FLOOR)")
            rows[-1]["passed"] = g["passed"]
        if not g["passed"]:
            raise RuntimeError(f"{name} failed the sampling gates: {g}")
        fits[name] = (model, idata)
    return fits, pd.DataFrame(rows)


def load_steps(data_root=None, step_length=None):
    """The notebook's step-level modelling table ``df`` (raw tracks,
    rediscretized, then ``posthoc.fit_table``), at 6 body lengths unless
    ``step_length`` (in the trajectories' units) is given."""
    kw = {} if step_length is None else {"step_length": float(step_length)}
    return posthoc.fit_table(data.rediscretize_locust_alignment(
        load_locust_alignment(data_root=data_root), **kw))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Refit the locust alignment models and save the snapshots.")
    parser.add_argument("--dry-run", action="store_true",
                        help="build the models and print the cache keys; do not sample")
    parser.add_argument("--data-root", help="directory holding the unwrap-data checkout")
    parser.add_argument("--only", nargs="+", choices=("screen", "candidates", "final"),
                        default=["screen", "candidates", "final"])
    args = parser.parse_args(argv)

    if not args.dry_run:
        fit_cache.enable_for_refit()  # before any work
    # None lets the loader clone unwrap-data and use its root
    merged_df = data.rediscretize_locust_alignment(load_locust_alignment(
        data_root=args.data_root))
    df = posthoc.fit_table(merged_df)
    plan = []
    if "screen" in args.only:
        plan.append((SCREEN, models.screening_model(posthoc.screening_table(merged_df)),
                     screen_meta()))
    if "candidates" in args.only:
        plan += [(candidate_name(rhs), models.hierarchical_model(df, rhs), candidate_meta(rhs))
                 for _, rhs in models.MODELS]
    if "final" in args.only:
        plan.append((FINAL, models.hierarchical_model(df, "t_density * t_order"), final_meta()))
    for name, model, meta in plan:
        if model.backend is None:
            model.build()
        print(f"{name}: {len(model.backend.model.free_RVs)} free variables, "
              f"{len(model.data)} rows; meta {meta}")
        print(f"  cache: {fit_cache.cache_dir() / (name + '.nc')}")
    if args.dry_run:
        return 0
    if "screen" in args.only:
        load_or_fit_screen(plan[0][1])
    if "candidates" in args.only:
        fit_candidates(df)
    if "final" in args.only:
        load_or_fit_final(plan[-1][1])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
