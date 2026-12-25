"""Fit, or load, the two locust decision models.

The notebook, this script and ``figures.py`` share one definition of the
fits: the sampler settings (:data:`SEED`, :data:`SAMPLER`), the fit-cache
names and metadata (:data:`FITS`, :func:`meta`) and the pinned snapshots in
``jgraving/unwrap-fits`` (:data:`PIN_REVISION`, :data:`PIN_SHA256`).

* The notebook loads the same fits through ``bambi_fit.load_fit``, as fits of
  its Bambi models.
* :func:`load_or_fit` loads a fit of the PyMC models. By default it is the
  pinned snapshot (downloaded once, checked against its SHA-256, never
  refit). With ``UNWRAP_PY_FIT_CACHE=1`` it goes through
  :func:`unwrap.fit_cache.load_or_fit` instead: a valid snapshot in
  ``UNWRAP_PY_FIT_CACHE_DIR`` is reused, anything else is refit and saved.
* Run as a script, it refits both models and saves the snapshots::

      python notebooks/locust_decision/fit.py [--dry-run]
      cd notebooks && python -m locust_decision.fit [--dry-run]

  ``--dry-run`` builds both models and prints the cache keys, metadata and
  sampler settings without sampling.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

if __package__ in (None, ""):
    # run as a file: make the study package importable
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
import pymc as pm

from unwrap import fit_cache, pinned
from unwrap.datasets import ensure_clone, load_locust_decision

from locust_decision import models
from locust_decision.data import decision_steps

SEED = 42
#: ``pm.sample`` settings of both fits, the same budget as the R twin. With
#: ``models.DIRECTION_SD`` and steps of nine body lengths, both models converge
#: (seed 42: max R-hat 1.003 and 1.005, min bulk ESS 2,880 and 593, no
#: divergences).
SAMPLER = {"draws": 4000, "tune": 4000, "target_accept": 0.9}

#: fit-cache name of each model (the snapshot file stem).
FITS = {
    "bimodal": "locust_direction_bimodal",
    "unimodal": "locust_direction_unimodal",
}

#: unwrap-fits commit holding the snapshots the paper's numbers come from,
#: and the SHA-256 of each file (the same pins as tools/reproduce_paper.py).
PIN_REVISION = "51d090c3dc36b3f9d9aeb72234e7eeb1a7c18feb"
PIN_SHA256 = {
    "fit_cache/locust_direction_bimodal.nc":
        "d6b78012d36cb92c6b12dc595256720743b5a47089ab91de376ecfb437abcb66",
    "fit_cache/locust_direction_bimodal.meta.json":
        "9a9858dd721dea8288dea394c876dbd83a7adcfda7e5c81a375615d7703e5565",
    "fit_cache/locust_direction_unimodal.nc":
        "4cae3d3bf62562d44fc4ad3452ab0de2c17ca1283d828f1bc0f7599e57bda749",
    "fit_cache/locust_direction_unimodal.meta.json":
        "8e132e7b81e35c2fa954024d2e48fc36494e892120b1b510d57d606e38adc2fa",
}

#: Columns of the step table that the models read, and the fingerprint of the
#: table that the pinned fits were sampled on. Another table is refused, except
#: for differences in the last digit between machines, for which its stored rows
#: are compared.
FIT_COLUMNS = ["animal_id", "direction"]
STEPS_SHA256 = "3735da34fd39fd02e69f80c01becfc69a547b3b34e8947a73b971c48bc64716b"
STEPS_ROWS_SHA256 = {
    pinned.rows_relpath(STEPS_SHA256):
        "baa1f41ed6018aab85363e146341bcce343e14d33de85d2fb9d7c12e3ba7355c",
}

#: where downloaded pinned snapshots are kept when no unwrap-data checkout
#: holds them
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / PIN_REVISION


def meta(kind: str) -> dict:
    """Fit-cache metadata of ``kind`` (``"bimodal"`` or ``"unimodal"``),
    validated when a snapshot is loaded and stored when one is saved."""
    return {
        "model": FITS[kind],
        # Snapshots baked before the identity mean link carry no link key, so
        # they no longer match and are refitted instead of silently reused.
        "mean_link": "identity",
        "direction_prior": models.DIRECTION_PRIOR,
        "seed": int(SEED),
        "tune": SAMPLER["tune"],
        "draws": SAMPLER["draws"],
        "target_accept": SAMPLER["target_accept"],
    }


def label(kind: str) -> str:
    return f"direction {kind} fit ({FITS[kind]})"


def load_steps(data_root=None, step_length=None) -> pd.DataFrame:
    """The modelling table: the directional trajectories from unwrap-data,
    rediscretized into fixed steps (``data.STEP_LENGTH`` unless ``step_length``,
    in the trajectories' units, is given), animals numbered densely from 0."""
    if data_root is None:
        data_root = os.environ.get("UNWRAP_DATA_ROOT")
    checkout = ensure_clone(data_root=data_root).root
    kw = {} if step_length is None else {"step_length": float(step_length)}
    return decision_steps(load_locust_decision(data_root=checkout), **kw)


def sample(model, seed: int = SEED):
    """Draw the posterior of ``model`` with the study's sampler settings."""
    with model:
        return pm.sample(
            SAMPLER["draws"], tune=SAMPLER["tune"],
            target_accept=SAMPLER["target_accept"],
            random_seed=seed, progressbar=False,
        )


def pinned_root() -> Path:
    """An unwrap-data checkout that already holds the pinned snapshots, or
    :data:`PIN_CACHE`, where they are downloaded."""
    return pinned.find_root(PIN_SHA256, PIN_REVISION, PIN_CACHE, repo=pinned.FITS_REPO)


def load_pinned(kind: str, root=None, df=None):
    """The pinned snapshot of ``kind`` (:func:`unwrap.pinned.load_fit`),
    checked against :func:`meta` and, with the step table ``df``, against the
    data it was sampled on; never refits."""
    check = {} if df is None else {
        "data": df[FIT_COLUMNS], "data_sha256": STEPS_SHA256, "rows_hashes": STEPS_ROWS_SHA256,
        "rows_revision": PIN_REVISION}
    return models.name_sorted(pinned.load_fit(
        FITS[kind], root=root or pinned_root(), meta=meta(kind), hashes=PIN_SHA256,
        revision=PIN_REVISION, repo=pinned.FITS_REPO, label=label(kind), **check))


def load_or_fit(kind: str, model, *, fit_fn=None, df=None):
    """The pinned snapshot of ``kind`` by default (never refit), or the
    development fit cache (which may refit) with ``UNWRAP_PY_FIT_CACHE=1``.

    With ``df`` (the step table), ``model`` is first checked against the
    model of :mod:`models` it stands for (:func:`unwrap.pinned.check_same_model`),
    and the table against the one the fit was sampled on, so the fit belongs
    to both. ``fit_fn`` samples it (default:
    :func:`sample`)."""
    if df is not None:
        build = {"bimodal": models.build_bimodal, "unimodal": models.build_unimodal}[kind]
        pinned.check_same_model(model, build(df))
    if not fit_cache.enabled():
        return load_pinned(kind, df=df)
    if fit_fn is None:
        def fit_fn():
            return sample(model)
    return models.name_sorted(
        fit_cache.load_or_fit(FITS[kind], fit_fn, meta=meta(kind), label=label(kind),
                              data=None if df is None else df[FIT_COLUMNS]))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Refit the locust decision models and save the snapshots.")
    parser.add_argument("--dry-run", action="store_true",
                        help="build the models and print the cache keys; do not sample")
    parser.add_argument("--data-root", help="directory holding the unwrap-data checkout")
    parser.add_argument("--only", choices=sorted(FITS), nargs="+", default=sorted(FITS))
    args = parser.parse_args(argv)

    if not args.dry_run:
        fit_cache.enable_for_refit()  # before any work
    df = load_steps(args.data_root)
    missed = []
    built = models.build_models(df)
    built = dict(zip(("bimodal", "unimodal"), built))
    for kind in args.only:
        model = built[kind]
        print(f"{FITS[kind]}: {len(model.free_RVs)} free variables, "
              f"{len(df)} steps, {df['animal_id'].nunique()} animals")
        print(f"  cache: {fit_cache.cache_dir() / (FITS[kind] + '.nc')}")
        print(f"  meta:  {json.dumps(meta(kind), sort_keys=True)}")
        if args.dry_run:
            continue
        idata = fit_cache.load_or_fit(FITS[kind], lambda m=model: sample(m),
                                      meta=meta(kind), label=label(kind), data=df[FIT_COLUMNS])
        check = models.convergence(idata, kind)
        print(f"{FITS[kind]}: {check}", flush=True)
        if not check.passed:
            missed.append(FITS[kind])
    if missed:
        # The snapshot is kept, so the fit can be inspected without sampling again.
        print(f"Fits outside the convergence limits: {', '.join(missed)}", file=sys.stderr)
    return int(bool(missed))


if __name__ == "__main__":
    sys.exit(main())
