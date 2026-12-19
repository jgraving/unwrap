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
#: neighbor speed (``_log``), sampled at unwrap 1bbc358 on 161 (seed 42,
#: 4 x 2,000 draws, tune 2,000, target_accept 0.95; 0 divergences, max R-hat
#: 1.0037, min bulk ESS 1,285), and the SHA-256 of each file.
PIN_REPO = pinned.FITS_REPO
PIN_REVISION = "eab0d6ca7b101d376449371c2907a57c874eae8d"
PIN_SHA256 = {
    "fit_cache/zebra_masked5m_k3_log_M0.meta.json":
        "4f8f7090f0976198311cbdc04a89ef9cc3faa26938bf33f78f47d8fcc0bdc12a",
    "fit_cache/zebra_masked5m_k3_log_M0.nc":
        "02fd7d6c4784b4f9f73519700206cbee0ff3ca5bc2d351b3993a110b6a3b4733",
    "fit_cache/zebra_masked5m_k3_log_M1.meta.json":
        "5e291ef00fee681b6c98f7d4bc240febb6263612f74f171188ac4c5b04b91b52",
    "fit_cache/zebra_masked5m_k3_log_M1.nc":
        "f898d0ae5a004c70d085f7d6227b7aeaed2b57d36a3ed19500057818f1c7709b",
    "fit_cache/zebra_masked5m_k3_log_M2.meta.json":
        "65a1f84f3189d6a9a16011a9e647c7251aa6a67ed3094a168b8e53c22d81143a",
    "fit_cache/zebra_masked5m_k3_log_M2.nc":
        "d2ea613e6953abe13838da9dd6b847b6b0f2e17133a16139d6d5072331e806fe",
    "fit_cache/zebra_masked5m_k3_log_M3.meta.json":
        "05b2c573c399e4c12f0aad59e4f91c122b77cf75427e030aa56595ebc2264207",
    "fit_cache/zebra_masked5m_k3_log_M3.nc":
        "8e91f4513263448e5eb93d895cd2c034444cd141489f11ec74c8de2590e97905",
    "fit_cache/zebra_masked5m_k3_log_M4.meta.json":
        "f946e86305e16a1fdcbd5c4c5ad0c09bdeeab54499643df68c0cfbd4619710ee",
    "fit_cache/zebra_masked5m_k3_log_M4.nc":
        "fadeaafe719539ee369264d38a00317d96e897766c8183fdcded2e0bae12ab44",
}
#: The former all-neighbor fits (``UNWRAP_ZEBRA_NEIGHBOR_K=all``, the
#: sensitivity analysis) and their files.
PIN_REVISION_ALL = "e1fb83f9ea854da8a16e40d826c28ee4bd782f61"
PIN_SHA256_ALL = {
    "fit_cache/zebra_masked5m_M0.meta.json":
        "c0e26e0f071b2fdc2f5199ceea15342a1727a6a1fddae6ab756354595253af61",
    "fit_cache/zebra_masked5m_M0.nc":
        "f45ccbdeb5616c875b1c984817a32e8a4f51070757192c81de30109e796f38d9",
    "fit_cache/zebra_masked5m_M1.meta.json":
        "e8d59a851478cdcc32e12f280ca9fa33110da8d95211d0336548f8c73ae04fd5",
    "fit_cache/zebra_masked5m_M1.nc":
        "ceb377124547fb8d1ab169d72c15dce2d0625bf970dfb211e225f13ae98cc4b0",
    "fit_cache/zebra_masked5m_M2.meta.json":
        "94b79bf977d40f4033ae130373e07f7ed80ac0703ca4dbe2e46c7567eecff092",
    "fit_cache/zebra_masked5m_M2.nc":
        "610f002332abb623282de141e6e020baf1905201a7f190e3e5b9731b5f073b9a",
    "fit_cache/zebra_masked5m_M3.meta.json":
        "f5ff73664f4d6fdb0baed9b6c4e07636657cc8c255de0127d6f0f762763b794f",
    "fit_cache/zebra_masked5m_M3.nc":
        "14cb9cc225b585729b96dbfb692cdf6f6b1cd86bee11b6277b5dfb771a4503e0",
    "fit_cache/zebra_masked5m_M4.meta.json":
        "b1acc78a883baa346c57d6bb12a2b4ec3f0a769c02fde5dadfaa8afe8826b6e9",
    "fit_cache/zebra_masked5m_M4.nc":
        "73cb7a976a951f30a347059b63f3016a78602b227b71bbc450f408cce60c6c08",
}
#: Fingerprint (:func:`unwrap.fit_cache.data_fingerprint`) of the step table
#: (:func:`data.build_zebra_step_table` with all neighbors at
#: :data:`PIN_REVISION_ALL`, 5,862 steps) that all five all-neighbor fits
#: were sampled on, as their snapshots record it. The bearings and headings
#: come from ``arctan2``, whose last bits differ between CPUs and NumPy builds
#: (an older Xeon builds the same table as ``414f5657fe4e``), so a table with
#: another fingerprint is compared row by row with the stored rows of the
#: pinned one (:data:`PIN_ROWS_SHA256`, see :func:`unwrap.pinned.check_table`):
#: non-float values exactly, float values to 1e-9 in every row.
ZEBRA_STEP_TABLE_SHA256_ALL = "3a42a3998bca232422df69e58ea985d83cff665d83c18677ae31f74eaaf44e77"
#: The same for the default 3-nearest-neighbor table with the log-scale
#: predictors, which the pinned fits were sampled on.
ZEBRA_STEP_TABLE_SHA256 = "fc624e8aff6d83c4241e6ae5bb891d248b1e62659f4941807ff0914ef3f3ff98"
#: unwrap-fits commit holding the stored rows of both tables
#: (``fit_cache/data_rows/<data hash>.json.gz``), and the SHA-256 of each.
ROWS_REVISION = PIN_REVISION
PIN_ROWS_SHA256 = {
    "fit_cache/data_rows/3a42a3998bca232422df69e58ea985d83cff665d83c18677ae31f74eaaf44e77.json.gz":
        "de74dad21d53ee5e57dc023ab0c09c88cf68d0b4110a43980491b7b2481dba02",
    "fit_cache/data_rows/fc624e8aff6d83c4241e6ae5bb891d248b1e62659f4941807ff0914ef3f3ff98.json.gz":
        "311d37031b094af1f8dea400e8d8c079d1748eb17459554db4afc4f9244d5ffa",
}


if data.NEIGHBOR_K is None:
    # UNWRAP_ZEBRA_NEIGHBOR_K=all: the former all-neighbor fits and table.
    PIN_REVISION, PIN_SHA256 = PIN_REVISION_ALL, PIN_SHA256_ALL
    PIN_REPO = pinned.DATA_REPO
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


def fit_models(df, names=None, *, seed=SEED, cache_prefix=CACHE_PREFIX):
    """Fit (or load) the models and attach their pointwise log-likelihoods.

    Returns ``{name: (model, idata)}``. Each fit is ``<cache_prefix>_<code>``
    (:func:`load_or_fit`), validated against its formulas, seed, data size,
    sampling settings and a hash of ``df``. Prints the divergence count of
    every fit.
    """
    from unwrap.inference import graph_log_likelihood

    names = list(models.MODELS) if names is None else list(names)
    out = {}
    for name in names:
        model = models.build_model(name, df)

        def _fit(model=model):
            return model.fit(random_seed=seed, progressbar=False,
                             **models.MODEL_SAMPLING)

        idata = load_or_fit(fit_name(name, cache_prefix), _fit,
                            meta=fit_meta(name, df, seed, cache_prefix),
                            data=df, label=f"zebra {name}")
        if model.backend is None:
            model.build()  # loaded: make the built PyMC graph available without sampling
        idata = graph_log_likelihood(idata, model)
        n_div = int(idata.sample_stats.diverging.sum())
        print(f"{name}: {n_div} divergences")
        out[name] = (model, idata)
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
