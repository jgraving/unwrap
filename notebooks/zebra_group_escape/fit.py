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
#: it; see :mod:`models`). ``_spread``: neighbor alignment enters as the
#: angular spread of the neighbors' headings (:func:`data.alignment_predictor`).
CACHE_PREFIX = ("zebra_masked5m" + data.neighbor_suffix() + "_log_lin_spread"
                + data.shift_suffix())

#: unwrap-fits commit (:data:`PIN_REPO`) holding the
#: snapshots the notebook's and the paper's numbers come from: the
#: 3-nearest-neighbor fits with log-scale speed and the shifted geometric-mean
#: neighbor speed, own speed as a straight line and the angular
#: spread of the neighbors' headings (``_log_lin_spread``), sampled at unwrap 4d7c22a on 161
#: (seed 42, 4 x 2,000 draws, tune 2,000, target_accept 0.95; 0 divergences,
#: max R-hat 1.0066, min bulk ESS 1,379),
#: and the SHA-256 of each file.
PIN_REPO = pinned.FITS_REPO
PIN_REVISION = "4985ac2550699f78043814232555b890acdeb960"
PIN_SHA256 = {
    "fit_cache/zebra_masked5m_k3_log_lin_spread_M0.meta.json":
        "cb856d562b98db3109e032f14ad59540688b6536df92a57cdd3380e989ae4a39",
    "fit_cache/zebra_masked5m_k3_log_lin_spread_M0.nc":
        "8b2cdae064550a2dc27df6258784633f489fc927a4f3a41a0b9936633dd98476",
    "fit_cache/zebra_masked5m_k3_log_lin_spread_M1.meta.json":
        "afa8ef01b0bc7ef3e71d1d7786591be2281ec349b97f984f88e26d6a54bc8381",
    "fit_cache/zebra_masked5m_k3_log_lin_spread_M1.nc":
        "7c31c60480dd56b70a0519d16d2caecb587505d13215a4b1415df6c2be2d5097",
    "fit_cache/zebra_masked5m_k3_log_lin_spread_M2.meta.json":
        "c597a0c6368228e475543eb0baee610431733f173c001c925ff0e130a96f01a7",
    "fit_cache/zebra_masked5m_k3_log_lin_spread_M2.nc":
        "1962e298e46a85f25941aaecf2d386efe38870b26744462c8da703ffd017c977",
    "fit_cache/zebra_masked5m_k3_log_lin_spread_M3.meta.json":
        "82dcdb6679208cd418c6e0148350d072826e619dbb01c52aea334cbad2558da5",
    "fit_cache/zebra_masked5m_k3_log_lin_spread_M3.nc":
        "06f230e87ce7f4e1504780d4f2931fc0b8d45a2da0728c4cffcf4a82d3c39dfe",
    "fit_cache/zebra_masked5m_k3_log_lin_spread_M4.meta.json":
        "448e6f672924d66e5d680826151a677b329e01ed0d91ee0e89f8c095c7496d65",
    "fit_cache/zebra_masked5m_k3_log_lin_spread_M4.nc":
        "6a3c0e3a23864972835f3a2ab7e7d811040d449a8e1f72649eaec052a5fa40c5",
}
#: The all-neighbor fits (``UNWRAP_ZEBRA_NEIGHBOR_K=all``, the sensitivity
#: analysis) with the same log-scale, linear-speed predictors
#: (``zebra_masked5m_log_lin_spread_M0..M4``), sampled on 161 (seed 42, 4 x
#: 2,000 draws, tune 2,000, target_accept 0.95; 0 divergences, max R-hat
#: <= 1.0066, min bulk ESS >= 1,163) and pinned in unwrap-fits, and the SHA-256 of each file.
#: The earlier all-neighbor fits (``zebra_masked5m_M0..M4``, log1p) are in
#: unwrap-data e1fb83f.
PIN_REVISION_ALL = "4985ac2550699f78043814232555b890acdeb960"
PIN_SHA256_ALL = {
    "fit_cache/zebra_masked5m_log_lin_spread_M0.meta.json":
        "8ad727f0f038464242a19395ef0b131379286d21087dfb36f0cce9c25f536335",
    "fit_cache/zebra_masked5m_log_lin_spread_M0.nc":
        "7517a2176048136ab5d0575287a6bba8e6b32cdbf30746bf42ffba3780507c16",
    "fit_cache/zebra_masked5m_log_lin_spread_M1.meta.json":
        "04cea83f973d5cf92bb51bec89842c5ffd7a860593f2678e4c9a265604ce7dcb",
    "fit_cache/zebra_masked5m_log_lin_spread_M1.nc":
        "3f9981ef995c5f1be345402a695f40debca045ab78b97a473f770b9f69400043",
    "fit_cache/zebra_masked5m_log_lin_spread_M2.meta.json":
        "47b86a2a8b6ac22d4f5e358d9bf7b0bdd9452097f1e3c31906089d4cd729295f",
    "fit_cache/zebra_masked5m_log_lin_spread_M2.nc":
        "dc6fc7651f47294e533e79d552d553a05b229fdf538f815ef544fbf765c96c94",
    "fit_cache/zebra_masked5m_log_lin_spread_M3.meta.json":
        "58f542b1a758206cf654ad9894a742da97c98c6f4a773def7797dba222248aa0",
    "fit_cache/zebra_masked5m_log_lin_spread_M3.nc":
        "f62da9637d674bcd05e89815ad29bda5e6e83e6486e6ea84f03c35bcf4b6025c",
    "fit_cache/zebra_masked5m_log_lin_spread_M4.meta.json":
        "835242ce9d80183457516e3f17bc48b377cc3e608580d6ede263e113ac6eb264",
    "fit_cache/zebra_masked5m_log_lin_spread_M4.nc":
        "e27d68b80cf187c8b90430a8f905e866f16476930bc5c3797f759dfe3e152e01",
}
#: Fingerprint (:func:`unwrap.fit_cache.data_fingerprint`) of the step table
#: built with all neighbors (:func:`data.build_zebra_step_table` with
#: ``neighbor_k="all"``, 5,862 steps) and the log-scale predictors, which the
#: k-neighbor sweep (``checks/neighbors.py``) checks its "all" table against. The bearings and headings
#: come from ``arctan2``, whose last bits differ between CPUs and NumPy builds
#: so a table with
#: another fingerprint is compared row by row with the stored rows of the
#: pinned one (:data:`PIN_ROWS_SHA256`, see :func:`unwrap.pinned.check_table`):
#: non-float values exactly, float values to 1e-9 in every row.
ZEBRA_STEP_TABLE_SHA256_ALL = "7213ffaf923b729147e44bc620b2b93b6f6c5043e5d0487d241733083caac6ee"
#: The same for the default 3-nearest-neighbor table with the log-scale
#: predictors, which the pinned fits were sampled on.
ZEBRA_STEP_TABLE_SHA256 = "b23c3b16101ac2398b426dbc862c561197ec9ed75b5fc99ac505eb59bb887eee"
#: unwrap-fits commit holding the stored rows of both tables
#: (``fit_cache/data_rows/<data hash>.json.gz``), and the SHA-256 of each.
ROWS_REVISION = "4985ac2550699f78043814232555b890acdeb960"
PIN_ROWS_SHA256 = {
    "fit_cache/data_rows/7213ffaf923b729147e44bc620b2b93b6f6c5043e5d0487d241733083caac6ee.json.gz":
        "e977d8eab8ac068a24c50e981b595fb875dacc3c18b40690e509cd2c7055c9ad",
    "fit_cache/data_rows/b23c3b16101ac2398b426dbc862c561197ec9ed75b5fc99ac505eb59bb887eee.json.gz":
        "1b989aa0c0134d885686dd09a43f9da8f29d98092d2221d93540f904487a7110",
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
