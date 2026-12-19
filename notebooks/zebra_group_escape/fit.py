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
#: used log1p and an arithmetic-mean neighbor speed).
CACHE_PREFIX = "zebra_masked5m" + data.neighbor_suffix() + "_log" + data.shift_suffix()

#: unwrap-data commit holding the snapshots the notebook's and the paper's
#: numbers come from: the 3-nearest-neighbor fits (branch fit-cache/zebra-k3),
#: sampled at unwrap 946c5da on 171 (seed 42, 4 x 2,000 draws, tune
#: 2,000, target_accept 0.95; 0 divergences, max R-hat 1.0081, min bulk ESS
#: 781), and the SHA-256 of each file.
PIN_REVISION = "10b10ab253ef7bf1e2742d9063b967a3f4972f32"
PIN_SHA256 = {
    "fit_cache/zebra_masked5m_k3_M0.meta.json":
        "0b716744e0ddea319fe5253582f701a253ff8129dd03dc45653fa67ab7c2d133",
    "fit_cache/zebra_masked5m_k3_M0.nc":
        "ac8bb40c7aca8bfe1890a83e3c817aa71fb5f1e13b03010f95723b34e33e2e21",
    "fit_cache/zebra_masked5m_k3_M1.meta.json":
        "d542d763882daa305ee29fc51f3c60b48d142d03e9535788b9b518ece5bad961",
    "fit_cache/zebra_masked5m_k3_M1.nc":
        "af56125c1c76fe404cd4b28d53aa79fcc2ed8d7444a42c3c3d6c0251e4e0dde1",
    "fit_cache/zebra_masked5m_k3_M2.meta.json":
        "0097e14b9d73862dff7af5d4f94a149a5249bdd0172dd43a5cc5c2604898e5da",
    "fit_cache/zebra_masked5m_k3_M2.nc":
        "78e2aa0ab1d1cb9c22bff7f4b4684203574f0f71e5fcc0836c3ceb9b6a496130",
    "fit_cache/zebra_masked5m_k3_M3.meta.json":
        "cb10c244a0d1c8ae39455390f5012fddb7bdb165e83115d3ca57588733d2bbfa",
    "fit_cache/zebra_masked5m_k3_M3.nc":
        "8cf93468f55ccfef26f962374ed1c31b65dbf20bf490c0ec712d0e9c572ffad8",
    "fit_cache/zebra_masked5m_k3_M4.meta.json":
        "8e27e9acf4f6f5bcd06dbc2be8d0fc8d38133846f14422f32059b7b9cd0dafc0",
    "fit_cache/zebra_masked5m_k3_M4.nc":
        "57a8138dc6c7c0d8dfab73b6d085a2bd2f8fdf491d09c2ba6533292c6020a355",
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
#: The same for the default 3-nearest-neighbor table, which the pinned fits
#: were sampled on.
ZEBRA_STEP_TABLE_SHA256 = "6a9a5b86cea2aa27399741d5fd0493d813f647db5fa445199bc07591463e6d13"
#: unwrap-data commit holding the stored rows of both tables
#: (``fit_cache/data_rows/<data hash>.json.gz``), and the SHA-256 of each.
ROWS_REVISION = "5033ebfbf38fcc9e7ee7d55baf91f967a9a1cbf7"
PIN_ROWS_SHA256 = {
    "fit_cache/data_rows/3a42a3998bca232422df69e58ea985d83cff665d83c18677ae31f74eaaf44e77.json.gz":
        "de74dad21d53ee5e57dc023ab0c09c88cf68d0b4110a43980491b7b2481dba02",
    "fit_cache/data_rows/6a9a5b86cea2aa27399741d5fd0493d813f647db5fa445199bc07591463e6d13.json.gz":
        "ebbb0ec8b9c2f3170bc6f1483b8cab28551ccc5009f94376209ffd190147ae2c",
}


if data.NEIGHBOR_K is None:
    # UNWRAP_ZEBRA_NEIGHBOR_K=all: the former all-neighbor fits and table.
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
            return pinned.fetch(root, PIN_SHA256, PIN_REVISION)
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
                               download=True, label=name)
        except fit_cache.CacheMismatch as exc:
            raise ValueError(
                f"{name}: the model's input data differ from the step table the "
                f"pinned fit was sampled on ({exc}). Restore unwrap-data "
                f"{PIN_REVISION[:8]}, or refit with UNWRAP_PY_FIT_CACHE=1.") from None
    pinned.fetch(root, files, PIN_REVISION, download=True)
    obj = fit_cache.load_snapshot(
        name, expect=meta, directory=root / "fit_cache",
        # checked above, exactly or row by row
        data_sha256=None)
    print(f"Pinned fit: {label or name} <- unwrap-data {PIN_REVISION[:8]}")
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
