"""Fit, or load, the six models of the periwinkle rotation example.

Three models (:data:`models.MODELS`) in two angular frames
(:data:`data.FRAMES`): the original headings and the same headings rotated
by pi/2. The notebook, this script and ``figures.py`` share one definition
of the fits: the seed and sampler settings, the fit-cache names and
metadata, and the pinned snapshots in ``jgraving/unwrap-data``
(:data:`PIN_REVISION`, :data:`PIN_SHA256`).

By default every fit is the pinned snapshot (downloaded once, checked
against its SHA-256, its fit metadata and its input data, never refit).
With ``UNWRAP_PY_FIT_CACHE=1`` the fits go through
:func:`unwrap.fit_cache.load_or_fit` instead: a valid snapshot in
``UNWRAP_PY_FIT_CACHE_DIR`` is reused, anything else is refit and saved.

Each snapshot keeps the pointwise log-likelihood, which PSIS-LOO reads.
It does not keep Bambi's per-observation ``mu``: for the 2arctan link Bambi
reports the wrapped linear predictor there, not 2 arctan(eta), so the mean
direction is computed from the coefficients instead
(:func:`models.mean_direction`, checked against the stored log-likelihood
by :func:`posthoc.check_mean_direction`).

Run as a script, it refits all six models (replacing any snapshot of the
same name in ``UNWRAP_PY_FIT_CACHE_DIR``) and saves the snapshots::

    python notebooks/periwinkle_rotation/fit.py [--dry-run]
"""
from __future__ import annotations

import argparse
import os
import sys
import warnings
from pathlib import Path

if __package__ in (None, ""):
    # run as a file: make the study package importable
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from unwrap import fit_cache, pinned

from periwinkle_rotation import data, models

SEED = 42
#: Bambi's default draw budget and PyMC's default target acceptance, as in
#: the published figure. The rotated 2arctan fit is expected not to
#: converge at any seed (see posthoc.EXPECTED_NOT_CONVERGED), which is part
#: of the result, so the settings are not tuned to rescue it.
SAMPLER = dict(tune=1000, draws=1000, chains=4)
CORES = 4

#: unwrap-data commit holding the snapshots, and the SHA-256 of each file.
PIN_REVISION = "6bbc7aa7541d4f85b90032ff8e48fb1857bbdb46"
PIN_SHA256 = {
    "fit_cache/periwinkles_original_gaussian.meta.json":
        "25c64892a8f7e65d5be30251eca622401595dc746d66c58d99ed5ec3888db59d",
    "fit_cache/periwinkles_original_gaussian.nc":
        "f3f377f9cc13080f82787fb668cb2039601a0def928295e8c98dc156f1c470df",
    "fit_cache/periwinkles_original_vm_identity.meta.json":
        "af79e78ae7ed156be6935e3ee1b9b6b12f2537679a8ca98d0355423b29801c7d",
    "fit_cache/periwinkles_original_vm_identity.nc":
        "447b651fae4f77f9a80542625889f24519adec496a39aea0a505ce5fb5d34f57",
    "fit_cache/periwinkles_original_vm_tan2.meta.json":
        "872393e6849129e1180af0106970351f83d6c360a67d169235edbd77f99f1b5c",
    "fit_cache/periwinkles_original_vm_tan2.nc":
        "fa7bbc903f6f0e5297e9b8f07012c58592b27290edba2dc0f9fc74d19ee5d0f9",
    "fit_cache/periwinkles_rotated_gaussian.meta.json":
        "e4a8354fd1debed58c7ec2c724e43eaf6126c3b603dd8a28405b7335ac4d5081",
    "fit_cache/periwinkles_rotated_gaussian.nc":
        "372cee7fb47f490ecaa175fc6374da31401804640c510abc30159bde6dd79b52",
    "fit_cache/periwinkles_rotated_vm_identity.meta.json":
        "9d7a1356c7532df78488a4c24d1fa4119477d2e881017bff2317b58b96d5e843",
    "fit_cache/periwinkles_rotated_vm_identity.nc":
        "40fa45637e985963c834a7b8b6b0ee331ed53566d7c77155be6b6299b53961d5",
    "fit_cache/periwinkles_rotated_vm_tan2.meta.json":
        "21b594a5450c06bde1d00ca23700069321638580c04943db40a97a455fcb646f",
    "fit_cache/periwinkles_rotated_vm_tan2.nc":
        "763b0e8bbc0dd6bf3e8dc1ef5d15e2405e7da3d574f1b7462a01eb06e9634e42",
}
#: Input-data fingerprints (:func:`unwrap.fit_cache.data_fingerprint`) of
#: the pinned fits: the model's response and predictor columns of
#: :func:`data.load_periwinkle_table`.
PIN_DATA_SHA256 = {
    "periwinkles_original_vm_identity":
        "782e8ccff3a7196990c4929932d50006266c7e47b2d43be3237719774dd2cac4",
    "periwinkles_original_vm_tan2":
        "782e8ccff3a7196990c4929932d50006266c7e47b2d43be3237719774dd2cac4",
    "periwinkles_original_gaussian":
        "782e8ccff3a7196990c4929932d50006266c7e47b2d43be3237719774dd2cac4",
    "periwinkles_rotated_vm_identity":
        "447b91c5e6f92ec306469735b60eb3b5d6c492afbeb6be277882a706d651f6f2",
    "periwinkles_rotated_vm_tan2":
        "447b91c5e6f92ec306469735b60eb3b5d6c492afbeb6be277882a706d651f6f2",
    "periwinkles_rotated_gaussian":
        "447b91c5e6f92ec306469735b60eb3b5d6c492afbeb6be277882a706d651f6f2",
}
#: where the snapshots are downloaded when no checkout holds them
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / "periwinkles"


def fit_name(frame, model):
    """Snapshot name of ``model`` fitted in ``frame``."""
    return f"periwinkles_{frame}_{model}"


def fit_meta(frame, model, seed=SEED):
    return {"model": fit_name(frame, model), "seed": int(seed), **SAMPLER}


def fit_columns(frame):
    return [data.FRAMES[frame], models.PREDICTOR]


def _pinned_root() -> Path:
    """An unwrap-data checkout that already holds the pinned snapshots, or
    the download cache."""
    data_root = os.environ.get("UNWRAP_DATA_ROOT")
    candidates = []
    if data_root:
        candidates += [Path(data_root), Path(data_root) / "unwrap-data"]
    candidates.append(Path.home() / ".cache" / "unwrap-data" / "unwrap-data")
    for root in candidates:
        try:
            return pinned.fetch(root, PIN_SHA256, PIN_REVISION)
        except (FileNotFoundError, ValueError):
            continue
    return PIN_CACHE / PIN_REVISION


def load_pinned(name, *, meta, data, root=None):
    """The pinned snapshot ``name``; never refits.

    Its files are checked against :data:`PIN_SHA256`, its fit metadata
    against ``meta`` and the model's input ``data`` against
    :data:`PIN_DATA_SHA256`. A mismatch raises ``ValueError``."""
    expected = PIN_DATA_SHA256[name]
    found = fit_cache.data_fingerprint(data)
    if found != expected:
        raise ValueError(
            f"{name}: the model's input data (sha256 {found[:12]}) differ from "
            f"the data the pinned fit was sampled on ({expected[:12]}). Restore "
            f"unwrap-data {PIN_REVISION[:8]}, or refit with UNWRAP_PY_FIT_CACHE=1.")
    root = Path(root) if root is not None else _pinned_root()
    files = {k: v for k, v in PIN_SHA256.items() if Path(k).name.startswith(name + ".")}
    pinned.fetch(root, files, PIN_REVISION, download=True)
    return fit_cache.load_snapshot(name, expect=meta, directory=root / "fit_cache")


def _sample(model, seed):
    # The pointwise log-likelihood is stored for PSIS-LOO. Current PyMC
    # flags the idata_kwargs way of asking for it with a FutureWarning; the
    # arrays are identical, so only that warning is scoped out.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Passing `log_likelihood` via `idata_kwargs`")
        return model.fit(**SAMPLER, cores=CORES, random_seed=seed, progressbar=False,
                         idata_kwargs={"log_likelihood": True})


def load_or_fit(frame, name, df, seed=SEED, root=None, *, model=None, fit_fn=None):
    """``(model, idata)`` for ``name`` (:data:`models.MODELS`) in ``frame``.

    The pinned snapshot by default, or the development fit cache (which may
    sample and save) with ``UNWRAP_PY_FIT_CACHE=1``. The returned model is
    built, so it can predict from the loaded posterior. ``model`` may be
    built outside this module (the notebook writes one model out); it is
    checked against :func:`models.build` (formula, family, links and
    priors, as Bambi prints them), so the pinned fit belongs to it, and a
    difference raises ``ValueError``. ``fit_fn`` samples it (default: the
    study's sampler settings, :data:`SAMPLER`)."""
    reference = models.build(name, df, data.FRAMES[frame])
    if model is None:
        model = reference
    elif str(model) != str(reference):
        raise ValueError(
            f"The model differs from models.build({name!r}, ...) in the {frame} frame, "
            f"which the pinned fit {fit_name(frame, name)} was sampled from:\n"
            f"{model}\n-- expected --\n{reference}")
    if fit_fn is None:
        def fit_fn():
            return _sample(model, seed)
    key, meta = fit_name(frame, name), fit_meta(frame, name, seed)
    cols = df[fit_columns(frame)]
    if fit_cache.enabled():
        idata = fit_cache.load_or_fit(key, fit_fn, meta=meta, data=cols, label=key)
    else:
        idata = load_pinned(key, meta=meta, data=cols, root=root)
    if model.backend is None:
        model.build()
    return model, idata


def load_all(df, seed=SEED, root=None, verbose=True, fitted=None):
    """``{frame: {model: (model, idata)}}`` for all six fits.

    ``fitted`` (``{(frame, model): (model, idata)}``) holds fits already
    loaded, such as the notebook's written-out model, which are reused."""
    fitted = dict(fitted or {})
    out = {}
    for frame in data.FRAMES:
        out[frame] = {name: fitted.get((frame, name)) or load_or_fit(frame, name, df, seed, root)
                      for name in models.MODELS}
    if verbose and not fit_cache.enabled():
        print(f"Loaded the six pinned fits from unwrap-data {PIN_REVISION[:8]}")
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Refit the six periwinkle models and save the snapshots.")
    parser.add_argument("--dry-run", action="store_true",
                        help="build the models and print the cache keys; do not sample")
    parser.add_argument("--data-root", help="directory holding the unwrap-data checkout")
    args = parser.parse_args(argv)

    if not args.dry_run:
        fit_cache.enable_for_refit()  # before any work
    df = data.load_periwinkle_table(data_root=args.data_root)
    for frame in data.FRAMES:
        for name in models.MODELS:
            key = fit_name(frame, name)
            print(f"{key}: meta {fit_meta(frame, name)}; data "
                  f"{fit_cache.data_fingerprint(df[fit_columns(frame)])[:12]}")
            if not args.dry_run:
                # a refit samples even when a valid snapshot is cached
                for path in (fit_cache.cache_dir() / f"{key}.nc",
                             fit_cache.cache_dir() / f"{key}.meta.json"):
                    path.unlink(missing_ok=True)
                load_or_fit(frame, name, df)
                print(f"  saved {fit_cache.cache_dir() / (key + '.nc')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
