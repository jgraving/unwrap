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
#: it; see :mod:`models`). ``_align01``: neighbor alignment enters as the 0 to
#: 1 score (the fits without it used the log of the concentration it implies,
#: clipped at an alignment of 0.99).
CACHE_PREFIX = ("zebra_masked5m" + data.neighbor_suffix() + "_log_lin_align01"
                + data.shift_suffix())

#: unwrap-fits commit (:data:`PIN_REPO`) holding the
#: snapshots the notebook's and the paper's numbers come from: the
#: 3-nearest-neighbor fits with log-scale speed and the shifted geometric-mean
#: neighbor speed, own speed as a straight line and the 0 to 1 neighbor
#: alignment score (``_log_lin_align01``), sampled at unwrap 7088b2a on 161
#: (seed 42, 4 x 2,000 draws, tune 2,000, target_accept 0.95; 0 divergences,
#: max R-hat 1.0058, min bulk ESS 1,449),
#: and the SHA-256 of each file.
PIN_REPO = pinned.FITS_REPO
PIN_REVISION = "61e8eda939218ffea5aebfc3665dfe34bd6d601a"
PIN_SHA256 = {
    "fit_cache/zebra_masked5m_k3_log_lin_align01_M0.meta.json":
        "7e92fa6adb32a7bca0dda5cd7ad334c3cb1e9cc74e73f52d86bad0b024905623",
    "fit_cache/zebra_masked5m_k3_log_lin_align01_M0.nc":
        "148b9d7d7e40c530f12f6724ace7e31a4fe1985ade0aaf63ff18bc6508ab4676",
    "fit_cache/zebra_masked5m_k3_log_lin_align01_M1.meta.json":
        "d7c9bee0aa48ae22552f33394cbfc7dbd92e7ba64128d5a6aefbba355d856145",
    "fit_cache/zebra_masked5m_k3_log_lin_align01_M1.nc":
        "5341f6f2a5807412420f9c8fea05aa9345fc5f0f458061dd18c2244f87291412",
    "fit_cache/zebra_masked5m_k3_log_lin_align01_M2.meta.json":
        "21dbf81dabe66d08d3c2340c60af607d482b95a31abfd324fef76cbcdf339ae4",
    "fit_cache/zebra_masked5m_k3_log_lin_align01_M2.nc":
        "75a416c37311aeccbd749a42261da43bb53cce8688e84e7df64b707a2bd0abbc",
    "fit_cache/zebra_masked5m_k3_log_lin_align01_M3.meta.json":
        "9ac9fe78b35ac1e68e2e37a7d115958c5f67609027e54df386c516ba5de2f8b2",
    "fit_cache/zebra_masked5m_k3_log_lin_align01_M3.nc":
        "d201b3989a0c2cc10ab01f795d4cd6677f0471c373cfce3ced94c4d7a175a7a0",
    "fit_cache/zebra_masked5m_k3_log_lin_align01_M4.meta.json":
        "89bb5031e7a398543a2952fbabc9acc932ba7fe74b69dae8a51c4b385d9b8faf",
    "fit_cache/zebra_masked5m_k3_log_lin_align01_M4.nc":
        "78a8f2539427f41917bb8073bf470a9dd13efcd5eaa0ffaf24595e5f0d8aba66",
}
#: The all-neighbor fits (``UNWRAP_ZEBRA_NEIGHBOR_K=all``, the sensitivity
#: analysis) with the same log-scale, linear-speed predictors
#: (``zebra_masked5m_log_lin_align01_M0..M4``), sampled on 161 (seed 42, 4 x
#: 2,000 draws, tune 2,000, target_accept 0.95; 0 divergences, max R-hat
#: 1.0049, min bulk ESS 1,111) and pinned in unwrap-fits, and the SHA-256 of each file.
#: The earlier all-neighbor fits (``zebra_masked5m_M0..M4``, log1p) are in
#: unwrap-data e1fb83f.
PIN_REVISION_ALL = "61e8eda939218ffea5aebfc3665dfe34bd6d601a"
PIN_SHA256_ALL = {
    "fit_cache/zebra_masked5m_log_lin_align01_M0.meta.json":
        "69f0ad86d02c5337a8ddd7e5b802249391a23a3ddc052eee6c9cc6b6f49dc8b8",
    "fit_cache/zebra_masked5m_log_lin_align01_M0.nc":
        "65263067de35ca0a6d67d63e47212ed51f61975fe9c8f4ad0b5ea5bb3b8f04c6",
    "fit_cache/zebra_masked5m_log_lin_align01_M1.meta.json":
        "c02c5486c7d261bbcbe230574b14c65e6eab9cf535f8423d67c75ceb7fd88dc3",
    "fit_cache/zebra_masked5m_log_lin_align01_M1.nc":
        "ec5dd26db33bc8ad25da4f7773bc9608e7e809e140e258cf26d4089cdf7aebc8",
    "fit_cache/zebra_masked5m_log_lin_align01_M2.meta.json":
        "34bc97f3f6665d54e2d479a8bcf8a781e9ff09257aab866123dac794f9c49c50",
    "fit_cache/zebra_masked5m_log_lin_align01_M2.nc":
        "e7677182c7c57752d8947a801085750efcfbce57999fd79d857e83a33238f9c7",
    "fit_cache/zebra_masked5m_log_lin_align01_M3.meta.json":
        "9ddd2d240aa41b8fa0518ed097d9ae2a16fb95090fccdc0a5ba2c7e76777a170",
    "fit_cache/zebra_masked5m_log_lin_align01_M3.nc":
        "baf04753b8621e23c8fcfc6fa19ba54be33482cfb21e01cacd5fb5db17158dca",
    "fit_cache/zebra_masked5m_log_lin_align01_M4.meta.json":
        "065ccbe5c69156cc4537aa9272089e9ca8d56f7abbc3ddbff73eeeb921f8f6e8",
    "fit_cache/zebra_masked5m_log_lin_align01_M4.nc":
        "73fd7e60ef8301a4e4cabc404004fed51d56411762d3a1c2a0b179f1ab423d01",
}
#: Fingerprint (:func:`unwrap.fit_cache.data_fingerprint`) of the step table
#: built with all neighbors (:func:`data.build_zebra_step_table` with
#: ``neighbor_k="all"``, 5,862 steps) and the log-scale predictors, which the
#: k-neighbor sweep (``knn_sweep.py``) checks its "all" table against. The bearings and headings
#: come from ``arctan2``, whose last bits differ between CPUs and NumPy builds
#: so a table with
#: another fingerprint is compared row by row with the stored rows of the
#: pinned one (:data:`PIN_ROWS_SHA256`, see :func:`unwrap.pinned.check_table`):
#: non-float values exactly, float values to 1e-9 in every row.
ZEBRA_STEP_TABLE_SHA256_ALL = "531b413d2e5d6c3b0bc08ffd0dfa8f43a3ed924646843fac87b836a2f146627a"
#: The same for the default 3-nearest-neighbor table with the log-scale
#: predictors, which the pinned fits were sampled on.
ZEBRA_STEP_TABLE_SHA256 = "7681b2d21f4ccac9c55730fa23ce3de2d16a77908050bf24422c47220eeb8988"
#: unwrap-fits commit holding the stored rows of both tables
#: (``fit_cache/data_rows/<data hash>.json.gz``), and the SHA-256 of each.
ROWS_REVISION = "61e8eda939218ffea5aebfc3665dfe34bd6d601a"
PIN_ROWS_SHA256 = {
    "fit_cache/data_rows/531b413d2e5d6c3b0bc08ffd0dfa8f43a3ed924646843fac87b836a2f146627a.json.gz":
        "89db5c79075d8a3394288f3e1190c77553beb3cc57bf74d00fed5c0c381fc653",
    "fit_cache/data_rows/7681b2d21f4ccac9c55730fa23ce3de2d16a77908050bf24422c47220eeb8988.json.gz":
        "99525ce7989029683f29c88b13b41ace9e67366bc039185b83ca881fe2156413",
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
    return pinned.find_root(PIN_SHA256, PIN_REVISION, PIN_CACHE, repo=PIN_REPO)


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
