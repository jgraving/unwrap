"""Fit, or load, the models of the beetle light-pollution study.

The notebook, this script and ``figures.py`` share one definition of the
fits: the seed and sampler settings, the fit-cache names and metadata, and
the pinned snapshots in ``jgraving/unwrap-data`` (:data:`PIN_REVISION`,
:data:`PIN_SHA256`):

* the treatment fit (:func:`load_or_fit_treatment`,
  ``beetles_light_fit``): a free direction per beetle with the light off,
  pooled offsets around a population direction with the light on;
* the additive-offsets fit (:func:`load_or_fit_additive`, ``beetles_fit``):
  the earlier treatment model, kept for the comparison;
* the baseline fit without light terms (:func:`load_or_fit_baseline`,
  ``beetles_baseline_fit``).

By default every fit is the pinned snapshot (downloaded once, checked
against its SHA-256 and its fit metadata, never refit). With
``UNWRAP_PY_FIT_CACHE=1`` the fits go through
:func:`unwrap.fit_cache.load_or_fit` instead: a valid snapshot in
``UNWRAP_PY_FIT_CACHE_DIR`` is reused, anything else is refit and saved.

Run as a script, it refits the models and saves the snapshots::

    python notebooks/beetle_light_pollution/fit.py [--dry-run] [--only treatment baseline]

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

from beetle_light_pollution import data, models

SEED = 42

#: unwrap-data commit holding the snapshots the notebook's numbers come
#: from, and the SHA-256 of each file.
PIN_REVISION = "e1fb83f9ea854da8a16e40d826c28ee4bd782f61"
PIN_SHA256 = {
    "fit_cache/beetles_baseline_fit.meta.json":
        "c3f6412a9c094116938218402bd70efa5fd06d556c57f6692c5ae99e87794856",
    "fit_cache/beetles_baseline_fit.nc":
        "2c102e8721130b20365ad264f4fd164811689f2337b52d6c29455ff5267d383c",
    "fit_cache/beetles_fit.meta.json":
        "51dbcdd857bd26f3e2dadfe90dac85633c2d4698e868cd07330d722f20bbd278",
    "fit_cache/beetles_fit.nc":
        "f985f7e55f6a28ffb9d6ec544c624b03d8195b7447ec575a43a82351247bf5d1",
}
#: jgraving/unwrap-fits commit holding the treatment fit
#: (``beetles_light_fit``) and the pooled light-off fit
#: (``beetles_pooled_light_off_fit``), both sampled at seed 42 with
#: :data:`TREATMENT_SAMPLER`, and the SHA-256 of each file.
FITS_PIN_REVISION = "0022b6bbdedd3397f4c4ad8dcb5c0caf30cc2458"
FITS_PIN_SHA256 = {
    "fit_cache/beetles_light_fit.meta.json":
        "d24580d174c82383c3342d2cf7be2ebd468422dc146368f66614b2039d53f895",
    "fit_cache/beetles_light_fit.nc":
        "f3efe31f9af4bf16b76e3a85df815736ff89166a4bb59f4776d7f7638397bd1d",
    "fit_cache/beetles_pooled_light_off_fit.meta.json":
        "91e42828865b21f575284a902f83049c8f6b82ecf265fdca478f2c5bc193a24a",
    "fit_cache/beetles_pooled_light_off_fit.nc":
        "81666f63e597bfcd3a8396954a4e018ae7234b461edeb6b2f296c0d128773742",
}
#: Input-data fingerprints (:func:`unwrap.fit_cache.data_fingerprint`) of
#: the pinned fits, whose metadata record none: the modelling table
#: (:func:`data.load_beetle_model_table`, 196 rows) built from
#: ``beetle_security_light/SecurityLightBergsig.txt`` at :data:`PIN_REVISION`
#: (SHA-256 5a3acd57...), restricted to each model's columns.
PIN_DATA_SHA256 = {
    "beetles_light_fit":  # HeadingRadians, Light, Individual
        "5b0a0e10359f1b46d36e81105e0988402d9176ff9e996017433701bd2dccc54a",
    "beetles_pooled_light_off_fit":  # HeadingRadians, Light, Individual
        "5b0a0e10359f1b46d36e81105e0988402d9176ff9e996017433701bd2dccc54a",
    "beetles_fit":  # HeadingRadians, Light, Individual
        "5b0a0e10359f1b46d36e81105e0988402d9176ff9e996017433701bd2dccc54a",
    "beetles_baseline_fit":  # HeadingRadians, Individual
        "abc1e71bcab361be69462db714362b396a7b19ccc9c8ee9fd4e9a028810fb259",
}
#: Columns of the modelling table each model depends on.
TREATMENT_COLUMNS = ["HeadingRadians", "Light", "Individual"]
BASELINE_COLUMNS = ["HeadingRadians", "Individual"]
#: where the snapshots are downloaded when no checkout holds them
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / PIN_REVISION

#: Treatment fit (``model.fit``; Bambi's default sampler, 4 chains). Seed 42
#: passes every gate: 0 divergences, max circular R-hat 1.0022, min ESS
#: bulk 1730, tail 1886 (jgraving/unwrap#523).
TREATMENT = "beetles_light_fit"

#: The treatment model with the light-off directions pooled too
#: (:func:`models.pooled_offsets_model`, same sampler), for the comparison.
#: Seed 42: 0 divergences, max circular R-hat 1.0032, min ESS bulk 1006,
#: tail 1303 (jgraving/unwrap#523).
POOLED = "beetles_pooled_light_off_fit"

#: The earlier treatment model with additive direction offsets (same sampler).
ADDITIVE = "beetles_fit"
TREATMENT_SAMPLER = dict(tune=2000, draws=2000, target_accept=0.9)

#: Baseline fit (``model.fit``; Bambi's default sampler).
BASELINE = "beetles_baseline_fit"
BASELINE_SAMPLER = dict(tune=2000, draws=2000, chains=4, target_accept=0.9)


def treatment_meta(seed=SEED):
    return {"model": "beetles_light_unpooled_off", "seed": int(seed), **TREATMENT_SAMPLER}


def pooled_meta(seed=SEED):
    return {"model": "beetles_condition_offsets", "seed": int(seed), **TREATMENT_SAMPLER}


def additive_meta(seed=SEED):
    return {"model": "beetles_treatment", "seed": int(seed), **TREATMENT_SAMPLER}


def baseline_meta(seed=SEED):
    return {"model": "beetles_baseline", "seed": int(seed), **BASELINE_SAMPLER}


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


def load_pinned(name, *, meta, data, label=None, root=None):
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
    fits = {k: v for k, v in FITS_PIN_SHA256.items() if Path(k).name.startswith(name + ".")}
    if fits:
        root = Path(root) if root is not None else (
            Path.home() / ".cache" / "unwrap-fits" / FITS_PIN_REVISION)
        pinned.fetch(root, fits, FITS_PIN_REVISION, download=True, repo=pinned.FITS_REPO)
        obj = fit_cache.load_snapshot(name, expect=meta, directory=root / "fit_cache")
        print(f"Pinned fit: {label or name} <- unwrap-fits {FITS_PIN_REVISION[:8]}")
        return obj
    files = {k: v for k, v in PIN_SHA256.items() if Path(k).name.startswith(name + ".")}
    if not files:
        raise FileNotFoundError(
            f"{name} has no pinned snapshot yet; fit it with UNWRAP_PY_FIT_CACHE=1 "
            "(python notebooks/beetle_light_pollution/fit.py --only treatment).")
    root = Path(root) if root is not None else _pinned_root()
    pinned.fetch(root, files, PIN_REVISION, download=True)
    obj = fit_cache.load_snapshot(name, expect=meta, directory=root / "fit_cache")
    print(f"Pinned fit: {label or name} <- unwrap-data {PIN_REVISION[:8]}")
    return obj


def load_or_fit(name, fit_fn, *, meta, data, label=None):
    """The pinned snapshot by default, or the development fit cache (which
    may call ``fit_fn`` and save the result) with ``UNWRAP_PY_FIT_CACHE=1``."""
    if not fit_cache.enabled():
        return load_pinned(name, meta=meta, data=data, label=label)
    return fit_cache.load_or_fit(name, fit_fn, meta=meta, data=data, label=label)


def _load_or_fit_model(model, name, sampler, meta, label, seed, columns,
                       reference=None, fit_fn=None):
    if reference is not None and str(model) != str(reference()):
        raise ValueError(
            f"The model differs from the one the pinned fit {name} was sampled "
            f"from:\n{model}\n-- expected --\n{reference()}")
    if fit_fn is None:
        def fit_fn():
            return model.fit(**sampler, random_seed=seed, progressbar=False)
    idata = load_or_fit(name, fit_fn, meta=meta, data=model.data[columns], label=label)
    if model.backend is None:
        model.build()  # loaded: make the built PyMC graph available without sampling
    return idata


def _reference(model, build):
    """A builder of the reference model for ``model``, or None when ``model``
    is not a Bambi model (a test stand-in), which is then not checked."""
    import bambi as bmb

    if not isinstance(model, bmb.Model):
        return None
    return lambda: build(model.data)


def load_or_fit_treatment(model, seed=SEED, fit_fn=None):
    """The treatment fit of ``model``.

    ``model`` may be built outside this module (the notebook writes the
    treatment model out); it is checked against :func:`models.treatment_model`
    (formula, family, links and priors, as Bambi prints them), so the pinned
    fit belongs to it, and a difference raises ``ValueError``. ``fit_fn``
    samples it (default: ``model.fit`` with :data:`TREATMENT_SAMPLER`); it is
    only called with ``UNWRAP_PY_FIT_CACHE=1`` and no valid snapshot."""
    return _load_or_fit_model(model, TREATMENT, TREATMENT_SAMPLER, treatment_meta(seed),
                              f"treatment fit ({TREATMENT})", seed, TREATMENT_COLUMNS,
                              reference=_reference(model, models.treatment_model),
                              fit_fn=fit_fn)


def load_or_fit_pooled(model, seed=SEED):
    """The pooled light-off fit of ``model`` (:func:`models.pooled_offsets_model`)."""
    return _load_or_fit_model(model, POOLED, TREATMENT_SAMPLER, pooled_meta(seed),
                              f"pooled light-off fit ({POOLED})", seed, TREATMENT_COLUMNS,
                              reference=_reference(model, models.pooled_offsets_model))


def load_or_fit_additive(model, seed=SEED):
    """The additive-offsets fit of ``model`` (:func:`models.additive_offsets_model`)."""
    return _load_or_fit_model(model, ADDITIVE, TREATMENT_SAMPLER, additive_meta(seed),
                              f"additive-offsets fit ({ADDITIVE})", seed, TREATMENT_COLUMNS,
                              reference=_reference(model, models.additive_offsets_model))


def load_or_fit_baseline(model, seed=SEED):
    """The baseline fit of ``model`` (:func:`models.baseline_model`)."""
    return _load_or_fit_model(model, BASELINE, BASELINE_SAMPLER, baseline_meta(seed),
                              f"baseline fit ({BASELINE})", seed, BASELINE_COLUMNS)


def write_loio(out, *, data_root=None, backend=None) -> int:
    """``loio_light.csv``, ``loio_pooled.csv``, ``loio_additive.csv`` and
    ``loio_baseline.csv`` in ``out``: each beetle's LOIO ELPD and Pareto k
    (``method`` psis)."""
    from beetle_light_pollution import posthoc

    df = data.load_beetle_model_table(data_root=data_root)
    treatment = load_or_fit_treatment(models.treatment_model(df))
    columns = df[TREATMENT_COLUMNS]
    pooled = load_pinned(POOLED, meta=pooled_meta(), data=columns)
    additive = load_pinned(ADDITIVE, meta=additive_meta(), data=columns)
    baseline = load_pinned(BASELINE, meta=baseline_meta(), data=df[BASELINE_COLUMNS])
    table, results = posthoc.loio_comparison(baseline, treatment, df, idata_pooled=pooled,
                                             idata_additive=additive, backend=backend)
    print(table.to_string())
    out.mkdir(parents=True, exist_ok=True)
    for key, res in zip(("light", "pooled", "additive", "baseline"), results.values()):
        import pandas as pd

        pd.DataFrame({"beetle": res.groups, "elpd": res.elpd_i, "pareto_k": res.pareto_k,
                      "method": "psis"}).to_csv(out / f"loio_{key}.csv", index=False)
    print(f"wrote {out}")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Refit the beetle light-pollution models and save the snapshots.")
    parser.add_argument("--dry-run", action="store_true",
                        help="build the models and print the cache keys; do not sample")
    parser.add_argument("--data-root", help="directory holding the unwrap-data checkout")
    parser.add_argument("--only", nargs="+",
                        choices=("treatment", "pooled", "additive", "baseline"),
                        default=["treatment", "pooled", "additive", "baseline"])
    parser.add_argument("--loio", metavar="DIR",
                        help="instead of fitting, write the per-beetle LOIO tables of the "
                             "treatment fit (fit cache with UNWRAP_PY_FIT_CACHE=1, else pinned) "
                             "and the pinned pooled, additive and baseline fits to DIR")
    args = parser.parse_args(argv)
    if args.loio:
        return write_loio(Path(args.loio), data_root=args.data_root)

    if not args.dry_run:
        fit_cache.enable_for_refit()  # before any work
    df = data.load_beetle_model_table(data_root=args.data_root)
    plan = []
    if "treatment" in args.only:
        plan.append((TREATMENT, models.treatment_model(df), treatment_meta(),
                     load_or_fit_treatment))
    if "pooled" in args.only:
        plan.append((POOLED, models.pooled_offsets_model(df), pooled_meta(),
                     load_or_fit_pooled))
    if "additive" in args.only:
        plan.append((ADDITIVE, models.additive_offsets_model(df), additive_meta(),
                     load_or_fit_additive))
    if "baseline" in args.only:
        plan.append((BASELINE, models.baseline_model(df), baseline_meta(),
                     load_or_fit_baseline))
    for name, model, meta, _ in plan:
        model.build()
        print(f"{name}: {len(model.backend.model.free_RVs)} free variables, "
              f"{len(model.data)} rows; meta {meta}")
        print(f"  cache: {fit_cache.cache_dir() / (name + '.nc')}")
    if args.dry_run:
        return 0
    for name, model, meta, fit_fn in plan:
        fit_fn(model)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
