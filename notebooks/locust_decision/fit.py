"""Fit, or load, the two locust decision models.

The notebook, this script and ``figures.py`` share one definition of the
fits: the sampler settings (:data:`SEED`, :data:`SAMPLER`), the fit-cache
names and metadata (:data:`FITS`, :func:`meta`) and the pinned snapshots in
``jgraving/unwrap-data`` (:data:`PIN_REVISION`, :data:`PIN_SHA256`).

* :func:`load_or_fit` is what the notebook calls. By default it loads the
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
import xarray

from unwrap import fit_cache, pinned
from unwrap.datasets import ensure_clone, load_locust_decision
from unwrap.preprocess import rediscretize_parallel

from locust_decision import models

SEED = 42
#: ``pm.sample`` settings of both fits.
SAMPLER = {"draws": 1000, "tune": 2000, "target_accept": 0.9}

#: fit-cache name of each model (the snapshot file stem).
FITS = {
    "bimodal": "locust_direction_bimodal",
    "unimodal": "locust_direction_unimodal",
}

#: unwrap-data commit holding the snapshots the paper's numbers come from,
#: and the SHA-256 of each file (the same pins as tools/reproduce_paper.py).
PIN_REVISION = "e1fb83f9ea854da8a16e40d826c28ee4bd782f61"
PIN_SHA256 = {
    "fit_cache/locust_direction_bimodal.nc":
        "602c2d12dca71836177f21bfa4c61ff226a6db6531b0405b20af0de10ca0452c",
    "fit_cache/locust_direction_bimodal.meta.json":
        "1f6fd5d269169bbfba9d1318e190679866940f10a4b52cbb2547affbdc865719",
    "fit_cache/locust_direction_unimodal.nc":
        "62c681aa3ac250a5a282afd224004d31b1d2ca8930edc5deb4ade48f29d33b4d",
    "fit_cache/locust_direction_unimodal.meta.json":
        "1f2e8ea90f2206541424b1fa0734f121881772297f28255a0c1ba254a3a788b7",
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
        "seed": int(SEED),
        "tune": SAMPLER["tune"],
        "draws": SAMPLER["draws"],
        "target_accept": SAMPLER["target_accept"],
    }


def label(kind: str) -> str:
    return f"direction {kind} fit ({FITS[kind]})"


def load_steps(data_root=None, step_length=None) -> pd.DataFrame:
    """The modelling table: the directional trajectories from unwrap-data,
    rediscretized into fixed steps (6 body lengths unless ``step_length``,
    in the trajectories' units, is given), animals numbered densely from 0."""
    if data_root is None:
        data_root = os.environ.get("UNWRAP_DATA_ROOT")
    checkout = ensure_clone(data_root=data_root).root
    kw = {} if step_length is None else {"step_length": float(step_length)}
    df = rediscretize_parallel(load_locust_decision(data_root=checkout), **kw)
    df["animal_id"] = pd.factorize(df["animal_id"], sort=True)[0]
    return df


def sample(model, seed: int = SEED):
    """Draw the posterior of ``model`` with the study's sampler settings."""
    with model:
        return pm.sample(
            SAMPLER["draws"], tune=SAMPLER["tune"],
            target_accept=SAMPLER["target_accept"],
            random_seed=seed, progressbar=False,
        )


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


def load_pinned(kind: str, root=None):
    """The pinned snapshot of ``kind``; never refits.

    Every file is checked against :data:`PIN_SHA256` and the snapshot's
    metadata against :func:`meta`.
    """
    root = Path(root) if root is not None else _pinned_root()
    name = FITS[kind]
    files = {k: v for k, v in PIN_SHA256.items() if Path(k).name.startswith(name + ".")}
    pinned.fetch(root, files, PIN_REVISION, download=True)
    info = json.loads((root / "fit_cache" / f"{name}.meta.json").read_text())
    bad = {k: (info.get("extra", {}).get(k), v) for k, v in meta(kind).items()
           if info.get("extra", {}).get(k) != v}
    if bad:
        raise ValueError(f"pinned snapshot {name}: metadata mismatch {bad}")
    obj = xarray.open_datatree(root / "fit_cache" / f"{name}.nc")
    try:
        obj = obj.load()
    finally:
        obj.close()
    print(f"Pinned fit: {label(kind)} <- unwrap-data {PIN_REVISION[:8]}")
    return obj


def load_or_fit(kind: str, model, *, fit_fn=None, df=None):
    """The pinned snapshot of ``kind`` by default (never refit), or the
    development fit cache (which may refit) with ``UNWRAP_PY_FIT_CACHE=1``.

    With ``df`` (the step table), ``model`` is first checked against the
    model of :mod:`models` it stands for (:func:`models.check_same_model`),
    so the pinned fit belongs to it. ``fit_fn`` samples it (default:
    :func:`sample`)."""
    if df is not None:
        build = {"bimodal": models.build_bimodal, "unimodal": models.build_unimodal}[kind]
        models.check_same_model(model, build(df))
    if not fit_cache.enabled():
        return load_pinned(kind)
    if fit_fn is None:
        def fit_fn():
            return sample(model)
    return fit_cache.load_or_fit(FITS[kind], fit_fn, meta=meta(kind), label=label(kind))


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
        fit_cache.load_or_fit(FITS[kind], lambda m=model: sample(m),
                              meta=meta(kind), label=label(kind))
    return 0


if __name__ == "__main__":
    sys.exit(main())
