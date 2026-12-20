"""Fit, or load, the models of the zebra group-escape study.

The notebook, this script and ``figures.py`` share one definition of the
fits: the seed, the sampler settings (:data:`models.MODEL_SAMPLING`), the
fit-cache names (``zebra_masked5m_<code>``, :data:`models.CACHE_CODES`) and
metadata, and the pinned snapshots in ``jgraving/unwrap-data``
(:data:`PIN_REVISION`, :data:`PIN_SHA256`).

By default every fit is the pinned snapshot (downloaded once, checked
against its SHA-256, its fit metadata and the hash of the step table it was
fitted to; never refit). With ``UNWRAP_PY_FIT_CACHE=1`` the fits go through
:func:`unwrap.fit_cache.load_or_fit` instead: a valid snapshot in
``UNWRAP_PY_FIT_CACHE_DIR`` is reused, anything else is refit and saved.

Run as a script, it refits the five models and saves the snapshots::

    python notebooks/zebra_group_escape/fit.py [--dry-run] [--only NAME ...]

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

from unwrap import fit_cache, pinned

from zebra_group_escape import data, models

SEED = 42
#: ``zebra_masked5m_k3_log`` with the default 3-nearest-neighbor predictors
#: (:data:`data.NEIGHBOR_K`), ``zebra_masked5m_log`` with all neighbors.
#: ``_log``: speed, neighbor speed and neighbor distance enter on the log
#: scale, and neighbor speed is a shifted geometric mean
#: (:data:`data.NEIGHBOR_DISPLACEMENT_SHIFT_M`; the fits without ``_log``
#: used log1p and an arithmetic-mean neighbor speed). ``_lin``: own speed as a
#: straight line, without ``SpeedSq`` (the ``_log`` fits without ``_lin`` had
#: it; see :mod:`models`).
CACHE_PREFIX = ("zebra_masked5m" + data.neighbor_suffix() + "_log_lin"
                + data.shift_suffix())

#: unwrap-fits commit (:data:`PIN_REPO`, branch zebra-log-fits) holding the
#: snapshots the notebook's and the paper's numbers come from: the
#: 3-nearest-neighbor fits with log-scale speed and the shifted geometric-mean
#: neighbor speed, own speed as a straight line (``_log_lin``), sampled at
#: unwrap 5993b6a on 161 (seed 42, 4 x 2,000 draws, tune 2,000,
#: target_accept 0.95; 0 divergences, max R-hat 1.0058, min bulk ESS 1,327),
#: and the SHA-256 of each file.
PIN_REPO = pinned.FITS_REPO
PIN_REVISION = "f71a592f7137e9a8a0bae3d4b94c745d0230a403"
PIN_SHA256 = {
    "fit_cache/zebra_masked5m_k3_log_lin_M0.meta.json":
        "b80ea799e8b835bbf95a870a027cf654b79cd1964bd4b92f3a83fcbc5bd4b141",
    "fit_cache/zebra_masked5m_k3_log_lin_M0.nc":
        "483272c7afd981aaaeddb5b83f2d536c3dacc5766cc4be300318fc4b4928119c",
    "fit_cache/zebra_masked5m_k3_log_lin_M1.meta.json":
        "e5beb59fdcc0df2097b307cf9162190a0ff1951b2c0c402e03594f49b1ee4ec6",
    "fit_cache/zebra_masked5m_k3_log_lin_M1.nc":
        "d1e2a83bf80bdbaa44562423e4812b5191dc6cdb4a0f2a3b2804332c468a1bca",
    "fit_cache/zebra_masked5m_k3_log_lin_M2.meta.json":
        "08afc4c3cafa1eeafa716eb80650cc3a257f4e3d641aa8aaa3e6bc0445e16357",
    "fit_cache/zebra_masked5m_k3_log_lin_M2.nc":
        "6435077b90ee88a32d2f3e452e9f079b0e77c73fad7b476d85fb1d766359ca98",
    "fit_cache/zebra_masked5m_k3_log_lin_M3.meta.json":
        "35b877b0d2749d643487daacd0b22cf29b0d71e176efe0cc9fbebc0ba0fb2a1e",
    "fit_cache/zebra_masked5m_k3_log_lin_M3.nc":
        "7b09a6e9e397f9db9726f2d91353cc4865333517568548e52245f78b7c34c46c",
    "fit_cache/zebra_masked5m_k3_log_lin_M4.meta.json":
        "5364e1fe37c80b307f90cd8665f74e1a5bedf8788f87c5c40d9be72922946c7b",
    "fit_cache/zebra_masked5m_k3_log_lin_M4.nc":
        "1439b32bf95e56a8b28fa41053d1a33e20c0608399ffc285cb63512789436cdf",
}
#: The all-neighbor fits (``UNWRAP_ZEBRA_NEIGHBOR_K=all``, the sensitivity
#: analysis) with the same log-scale, linear-speed predictors
#: (``zebra_masked5m_log_lin_M0..M4``), sampled on 161 (seed 42, 4 x 2,000
#: draws, tune 2,000, target_accept 0.95; 0 divergences, max R-hat 1.0048,
#: min bulk ESS 1,619) and pinned in unwrap-fits, and the SHA-256 of each file.
#: The earlier all-neighbor fits (``zebra_masked5m_M0..M4``, log1p) are in
#: unwrap-data e1fb83f.
PIN_REVISION_ALL = "e213b853c11325b9bad5ec210550c613d48734eb"
PIN_SHA256_ALL = {
    "fit_cache/zebra_masked5m_log_lin_M0.meta.json":
        "a382cbc22821b07655f9d3699fb61eb4fe335b5f0cceede0cbc15920f68a25fd",
    "fit_cache/zebra_masked5m_log_lin_M0.nc":
        "220a99258d9a96f70ea19d245abf582ad228f9e99f5322aa9563364ca8003071",
    "fit_cache/zebra_masked5m_log_lin_M1.meta.json":
        "fcef04f714ef316c04969ceeac2310565e670293b121e8c9d29c2c5d2e9e47aa",
    "fit_cache/zebra_masked5m_log_lin_M1.nc":
        "2448dbe2ddb221ee1cf96368a619e6495cbf1bfed9ad382a6295d37a84995833",
    "fit_cache/zebra_masked5m_log_lin_M2.meta.json":
        "44c5f36bb45ee91412c66cdaa957ee6d6df1c34297f410619fb2c010a0a0f1e1",
    "fit_cache/zebra_masked5m_log_lin_M2.nc":
        "6e79deaa1f1481657bbc583efa8a36850502a1ed3616227727b93d7c0f274f94",
    "fit_cache/zebra_masked5m_log_lin_M3.meta.json":
        "8e37b4794897f6eaac6cdcde43c20058f6c00ba9185d1a4f7cdd2ed755e587c1",
    "fit_cache/zebra_masked5m_log_lin_M3.nc":
        "e7f051eb97af903f850339d82b3e532204957197c28c2ef5d42450105618249b",
    "fit_cache/zebra_masked5m_log_lin_M4.meta.json":
        "605330073cd6e856d92c563788598f9fe996fb3b74842391e987075df30c8377",
    "fit_cache/zebra_masked5m_log_lin_M4.nc":
        "1679e4bcff701af012675451b4375a2a38cf27b21a90f73475eb4794d71cff51",
}
#: Fingerprint (:func:`unwrap.fit_cache.data_fingerprint`) of the step table
#: built with all neighbors (:func:`data.build_zebra_step_table` with
#: ``neighbor_k="all"``, 5,862 steps) and the log-scale predictors, which the
#: k-neighbor sweep (``knn_sweep.py``) checks its "all" table against. The bearings and headings
#: come from ``arctan2``, whose last bits differ between CPUs and NumPy builds
#: (an older Xeon builds the same table as ``414f5657fe4e``), so a table with
#: another fingerprint is compared row by row with the stored rows of the
#: pinned one (:data:`PIN_ROWS_SHA256`, see :func:`unwrap.pinned.check_table`):
#: non-float values exactly, float values to 1e-9 in every row.
ZEBRA_STEP_TABLE_SHA256_ALL = "d5522be317d14ba39b50230f19e193223b935c641b7b8917ff4f16509bf4fb86"
#: The same for the default 3-nearest-neighbor table with the log-scale
#: predictors, which the pinned fits were sampled on.
ZEBRA_STEP_TABLE_SHA256 = "fc624e8aff6d83c4241e6ae5bb891d248b1e62659f4941807ff0914ef3f3ff98"
#: unwrap-fits commit holding the stored rows of both tables
#: (``fit_cache/data_rows/<data hash>.json.gz``), and the SHA-256 of each.
ROWS_REVISION = "c05bc758762175da3a641f863f02ef35c1d09dbd"
PIN_ROWS_SHA256 = {
    "fit_cache/data_rows/d5522be317d14ba39b50230f19e193223b935c641b7b8917ff4f16509bf4fb86.json.gz":
        "b1de35615cd3d48c2265e8a173d9e7c0e913864ff93292cccfdfddcbf0b4c61a",
    "fit_cache/data_rows/fc624e8aff6d83c4241e6ae5bb891d248b1e62659f4941807ff0914ef3f3ff98.json.gz":
        "311d37031b094af1f8dea400e8d8c079d1748eb17459554db4afc4f9244d5ffa",
}


if data.NEIGHBOR_K is None:
    # UNWRAP_ZEBRA_NEIGHBOR_K=all: the all-neighbor fits and table.
    PIN_REVISION, PIN_SHA256 = PIN_REVISION_ALL, PIN_SHA256_ALL
    ZEBRA_STEP_TABLE_SHA256 = ZEBRA_STEP_TABLE_SHA256_ALL

#: where the snapshots are downloaded when no checkout holds them
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / PIN_REVISION


def fit_name(name, cache_prefix=CACHE_PREFIX):
    """Fit-cache name of the model ``name`` (``zebra_masked5m_M2`` ...)."""
    return f"{cache_prefix}_{models.CACHE_CODES[name]}"


def fit_meta(name, df, seed=SEED, cache_prefix=CACHE_PREFIX):
    response, mu_rhs, kappa_rhs, _ = models.ALL_MODELS[name]
    return {"model": f"{cache_prefix} {name}",
            "formula": f"{response} ~ {mu_rhs} | kappa ~ {kappa_rhs}",
            "seed": int(seed), "n_obs": int(len(df)), **models.MODEL_SAMPLING}


def _pinned_root() -> Path:
    """An unwrap-data checkout that already holds the pinned snapshots, or
    :data:`PIN_CACHE`, where they are downloaded."""
    data_root = os.environ.get("UNWRAP_DATA_ROOT")
    candidates = [Path(data_root) / "unwrap-data"] if data_root else []
    candidates.append(Path.home() / ".cache" / "unwrap-data" / "unwrap-data")
    for root in candidates:
        try:
            return pinned.fetch(root, PIN_SHA256, PIN_REVISION, repo=PIN_REPO)
        except (FileNotFoundError, ValueError):
            continue
    return PIN_CACHE


def load_pinned(name, *, meta, data=None, label=None, root=None):
    """The pinned snapshot ``name``; never refits.

    Its files are checked against :data:`PIN_SHA256`, its fit metadata
    against ``meta`` and ``data``, when given, against
    :data:`ZEBRA_STEP_TABLE_SHA256`: exactly, or row by row against the
    stored rows of that table when only floating-point drift between
    machines changed the hash. A mismatch raises ``ValueError``."""
    root = Path(root) if root is not None else _pinned_root()
    files = {k: v for k, v in PIN_SHA256.items() if Path(k).name.startswith(name + ".")}
    if not files:
        raise FileNotFoundError(f"{name} is not a pinned fit (see fit.PIN_SHA256)")
    if data is not None:
        try:
            pinned.check_table(root, data, ZEBRA_STEP_TABLE_SHA256,
                               rows_hashes=PIN_ROWS_SHA256, revision=ROWS_REVISION,
                               download=True, label=name, repo=pinned.FITS_REPO)
        except fit_cache.CacheMismatch as exc:
            raise ValueError(
                f"{name}: the model's input data differ from the step table the "
                f"pinned fit was sampled on ({exc}). Restore the pinned data "
                f"(fits at {PIN_REPO} {PIN_REVISION[:8]}), or refit with UNWRAP_PY_FIT_CACHE=1.") from None
    pinned.fetch(root, files, PIN_REVISION, download=True, repo=PIN_REPO)
    obj = fit_cache.load_snapshot(
        name, expect=meta, directory=root / "fit_cache",
        # checked above, exactly or row by row
        data_sha256=None)
    print(f"Pinned fit: {label or name} <- {PIN_REPO.split('/')[-1]} {PIN_REVISION[:8]}")
    return obj


def load_or_fit(name, fit_fn, *, meta, data=None, label=None):
    """The pinned snapshot by default, or the development fit cache (which
    may call ``fit_fn`` and save the result) with ``UNWRAP_PY_FIT_CACHE=1``."""
    if not fit_cache.enabled():
        return load_pinned(name, meta=meta, data=data, label=label)
    return fit_cache.load_or_fit(name, fit_fn, meta=meta, data=data, label=label)


def load_model_fit(name, model, df, fit_fn, *, seed=SEED, cache_prefix=CACHE_PREFIX):
    """The fit of the model ``name``, for a model built outside this module.

    ``model`` is a Bambi model built from the formula and priors of
    :data:`models.MODELS` ``[name]`` (as the notebook writes it out), and
    ``fit_fn`` samples it. The model is checked against
    :func:`models.build_model` (formula, family, links and priors, as Bambi
    prints them), so the pinned fit belongs to it; a difference raises
    ``ValueError``. The fit is then loaded like every other
    (:func:`load_or_fit`: the pinned snapshot by default, never refit, or
    ``fit_fn`` through the development cache with ``UNWRAP_PY_FIT_CACHE=1``),
    the PyMC graph is built and the pointwise log-likelihood attached
    (:func:`unwrap.inference.graph_log_likelihood`). Prints the divergences.
    Returns ``idata``.
    """
    from unwrap.inference import graph_log_likelihood

    reference = models.build_model(name, df)
    if str(model) != str(reference):
        raise ValueError(
            f"The model differs from models.build_model({name!r}), which the "
            f"pinned fit {fit_name(name, cache_prefix)} was sampled from:\n"
            f"{model}\n-- expected --\n{reference}")
    idata = load_or_fit(fit_name(name, cache_prefix), fit_fn,
                        meta=fit_meta(name, df, seed, cache_prefix),
                        data=df, label=f"zebra {name}")
    if model.backend is None:
        model.build()  # loaded: make the built PyMC graph available without sampling
    idata = graph_log_likelihood(idata, model)
    print(f"{name}: {int(idata.sample_stats.diverging.sum())} divergences")
    return idata


def fit_models(df, names=None, *, seed=SEED, cache_prefix=CACHE_PREFIX, fitted=None):
    """Fit (or load) the models and attach their pointwise log-likelihoods.

    Returns ``{name: (model, idata)}``. Each fit is ``<cache_prefix>_<code>``
    (:func:`load_or_fit`), validated against its formulas, seed, data size,
    sampling settings and a hash of ``df``. Prints the divergence count of
    every fit. ``fitted`` (``{name: (model, idata)}``) holds fits already
    loaded, such as the notebook's final model from :func:`load_model_fit`,
    which are reused as they are.
    """
    names = list(models.MODELS) if names is None else list(names)
    fitted = dict(fitted or {})
    out = {}
    for name in names:
        if name in fitted:
            out[name] = fitted[name]
            continue
        model = models.build_model(name, df)

        def _fit(model=model):
            return model.fit(random_seed=seed, progressbar=False,
                             **models.MODEL_SAMPLING)

        out[name] = (model, load_model_fit(name, model, df, _fit, seed=seed,
                                           cache_prefix=cache_prefix))
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Refit the zebra group-escape models and save the snapshots.")
    parser.add_argument("--dry-run", action="store_true",
                        help="build the models and print the cache keys; do not sample")
    parser.add_argument("--data-root", help="directory holding the unwrap-data checkout")
    parser.add_argument("--only", nargs="+", choices=tuple(models.ALL_MODELS),
                        default=list(models.MODELS), metavar="NAME",
                        help="models to fit (default: the five of models.MODELS)")
    args = parser.parse_args(argv)

    if not args.dry_run:
        fit_cache.enable_for_refit()  # before any work
    df = data.build_zebra_step_table(
        data_root=None if args.data_root is None else Path(args.data_root))
    for name in args.only:
        model = models.build_model(name, df)
        model.build()
        print(f"{fit_name(name)} ({name}): {len(model.backend.model.free_RVs)} free "
              f"variables, {len(model.data)} rows; meta {fit_meta(name, df)}")
        print(f"  cache: {fit_cache.cache_dir() / (fit_name(name) + '.nc')}")
    if args.dry_run:
        return 0
    fit_models(df, args.only)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
