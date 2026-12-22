"""Fit, or load, the refits on thinned steps and the studies' pinned full fits.

The thinned refits (:data:`models.REFITS`) use each study's own sampler
settings and seed:

* density--order final fit: ``locust_marching.fit.FINAL_SAMPLER``, seed 123;
* density--order candidates: nutpie, ``locust_marching.fit.SAMPLER``, seed 123;
* direction-choice mixture: ``locust_decision.fit.SAMPLER`` with 3,000 draws per
  chain instead of 1,000 (see ``models.REFITS``), seed 42;
* bat vMU: ``pm.sample`` with tune 2,000, draws 2,000, target_accept 0.9,
  seed 123 (the notebook's cell 49);
* zebra: ``zebra_group_escape.models.MODEL_SAMPLING``, seed 42 (also for a
  refit on a table rediscretized at another step length, ``Refit.step_length``).

By default every refit is the pinned snapshot in ``jgraving/unwrap-data``
(:data:`PIN_REVISION`, :data:`PIN_SHA256`), checked against its SHA-256, its
fit metadata and the hash of the thinned table it was sampled on; nothing is
refitted. With ``UNWRAP_PY_FIT_CACHE=1`` the refits go through
:func:`unwrap.fit_cache.load_or_fit` instead.

The full fits are the studies' own pinned snapshots, loaded through their
packages (:func:`load_full`).

Run as a script, it refits and saves the snapshots::

    python notebooks/correlated_steps/fit.py [--dry-run] [--only NAME ...]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from unwrap import fit_cache, pinned

from correlated_steps import data, models

#: unwrap-data commit holding the thinned refits, and the SHA-256 of each file.
PIN_REVISION = "a8ff4dd962685653263706f16ed0f0c8373157fb"
PIN_SHA256 = {
    "fit_cache/hac_locust_density_hier_every2.meta.json":
        "570bfb3ebdcac78bfb285b8c7bc3bdd5779e93056f1d0107268d7ea50efbb763",
    "fit_cache/hac_locust_density_hier_every2.nc":
        "2813513a3343d3d87bd8b6040f115bc1520126ff485fe555a21254ee55fab9d0",
    "fit_cache/hac_locust_density_hier_every2_other.meta.json":
        "22a41fc29d70025f8fab30bc276a414006c343e72a7296b6f692a7202748fd62",
    "fit_cache/hac_locust_density_hier_every2_other.nc":
        "9ae51cedc370b1c8a936f5f19757428ca095eac522223f37aa247449b3a20614",
    "fit_cache/hac_locust_density_hier_intercept_every3.meta.json":
        "cda449c2eb6c13fe706b8f8b13dde781ca1e2953751d1856df3cdee4ce89213a",
    "fit_cache/hac_locust_density_hier_intercept_every3.nc":
        "3921c44906b76d8a885d4b32c439192d538b6fd15ecac4f6ef2a5ebfaaa98f65",
    "fit_cache/hac_locust_density_hier_t_density_every3.meta.json":
        "bc60beda888a1afbc7c0622e0a4f6168f8e169037dfc69e6d464bd4072500e71",
    "fit_cache/hac_locust_density_hier_t_density_every3.nc":
        "0aaef50d4d48e141764a0b9f248fbf0db6564aa5dbaa5293cad91adac198a473",
    "fit_cache/hac_locust_density_hier_t_order_every3.meta.json":
        "e7e45f6990a62ac9eeee4c3b6d58bdb346ac3892d5a4f3b55e929bc4cad5ca4b",
    "fit_cache/hac_locust_density_hier_t_order_every3.nc":
        "37b37bb041ffeedb76108d9de74b5713ac3120297e246d32af84657dc36e95c2",
    "fit_cache/hac_locust_density_hier_t_densitypt_order_every3.meta.json":
        "1706e129aa710493238df864f136cb809cddcd81480f79c797d410c95680901b",
    "fit_cache/hac_locust_density_hier_t_densitypt_order_every3.nc":
        "4dcc32654335b1f7cfd0c75e97823724d2781a700cef34d5bd5e809b366cda17",
    "fit_cache/hac_locust_density_hier_t_densityxt_order_every3.meta.json":
        "52a9df33fc6133563ef1ade8393c594e673a2f5932f9873428dbca8001d6da38",
    "fit_cache/hac_locust_density_hier_t_densityxt_order_every3.nc":
        "91305d414f7ce2009669f95e3d2707d5ef70b4971a46216c92f62089dae5b23f",
    "fit_cache/hac_locust_direction_bimodal_every2.meta.json":
        "3fbda62a873e3e029aae24e27da6f350f0c943bdd4d4866d289477b9d1019545",
    "fit_cache/hac_locust_direction_bimodal_every2.nc":
        "db7bc582838f3c9d0ab99ee4d29ce8779464ae9115bdaaecd937c2e308b806dc",
    "fit_cache/hac_bats_vmu_h2_every2.meta.json":
        "3ca930705900a2cf14ceecdfd6794a2b39ef90b9bc0a68d556983c0a52652087",
    "fit_cache/hac_bats_vmu_h2_every2.nc":
        "d10347e7f0a6c9e38395a670c8f27ed06dcdc21fb13f57e4ab1fb1fa46185492",
}
#: unwrap-data commit holding the stored rows of the thinned tables, and the
#: SHA-256 of each file (``fit_cache/data_rows/<data hash>.json.gz``). When a
#: thinned table's exact fingerprint differs from the one its pinned refit
#: records (last-bit drift of ``arctan2`` between machines), it is compared
#: with these rows one row at a time (:func:`unwrap.pinned.check_table`).
ROWS_REVISION = "5033ebfbf38fcc9e7ee7d55baf91f967a9a1cbf7"
PIN_ROWS_SHA256 = {
    "fit_cache/data_rows/7fe42c7e157ef32b529a6623335f5525ec5d3be1e0811706deda36d36e3f28d8.json.gz":
        "e6e79d056364dea3af9bf44421cb866c0739cbce049967797aa65ff0b6a8a5e6",
    "fit_cache/data_rows/1c065b8a3aceea1f9c3fa1457fb7059c14d90d031a11578db317e732ef9a7030.json.gz":
        "ba210a62654edc1ecda53504ee00c411bc4092ec15dc522ae1783283f02f285c",
    "fit_cache/data_rows/0556a3c092e7fc25d61e995ca7e1b2362153dc0543e3321f899256fcfa4c29f9.json.gz":
        "5d53934ab7f65182a3fb0c471d275b7e89a16f0ad69686a5c784c55e881f453c",
    "fit_cache/data_rows/e041a01c61c8b45c04ee839af7e63ae62beb82edcafe02f252b03c54ff51fe7d.json.gz":
        "1c588ce3783433ba02a03ebce9125b469693002880c2f8be99e0cae252ed43d2",
    "fit_cache/data_rows/2a0ca151a2effc4c2acfee2e01b659b707038d272e3c1fab74d2625eb41dd96e.json.gz":
        "0644045f8b6aa08654f6cadd722c578bd2a1ceb4175161829544506a9328fb41",
    "fit_cache/data_rows/bdef5191d8e78a5e0aec4451c2da48b1bdf22491c9f72dc1df34c05fd06f1473.json.gz":
        "ed2de1eda24cf9b90235ff16a8926173f6553e857c5a699bf4698330fb03d700",
    "fit_cache/data_rows/fcc8741ae6de449db4d816d08d305a9975242f9f141305ced2701a1c76d6fd44.json.gz":
        "26407a4f9f35172619d5c3096d6ad61d936a2f943a3b58d31ed4fc2f7d9cda7b",
}
#: unwrap-fits commit (:data:`FITS_PIN_REPO`) holding the
#: zebra refits of the log-scale, linear-speed "+ neighbor alignment" model
#: (``zebra_group_escape`` fit ``zebra_masked5m_k3_log_lin_spread_M2``), sampled
#: at unwrap 4d7c22a on 161 with the study's sampler settings and seed 42:
#: every second 5 m step (2,980 steps) and all steps of the 2 m table (15,548
#: steps); both have 0 divergences, max R-hat <= 1.0066 and min bulk ESS >= 1,163. They replace ``hac_zebra_masked5m_k3_M2_every2``
#: and ``hac_zebra_masked2m_k3_M2`` (log1p predictors, unwrap-data a8ff4dd).
FITS_PIN_REPO = pinned.FITS_REPO
FITS_PIN_REVISION = "4985ac2550699f78043814232555b890acdeb960"
FITS_PIN_SHA256 = {
    "fit_cache/hac_zebra_masked5m_k3_log_lin_spread_M2_every2.meta.json":
        "5b592286927d0686d60dd63fe20d701fa1f19c5c041fe49bf9873dd514a22b2f",
    "fit_cache/hac_zebra_masked5m_k3_log_lin_spread_M2_every2.nc":
        "42d4f0683dfbdaa88c62e189a7bb23f44039bbff5a790d2d96e8d6cb2b4010af",
    "fit_cache/hac_zebra_masked2m_k3_log_lin_spread_M2.meta.json":
        "e270d4aeab52e9dcebcd8362cc46cfe0d80a4573f61806bc17e8f822d25d0f3b",
    "fit_cache/hac_zebra_masked2m_k3_log_lin_spread_M2.nc":
        "bce9b76241a615411db3d22762c8982e19f2eab79c2f9b7d6c908f75273733ee",
}
#: The stored rows of their two tables, at the same commit.
FITS_PIN_ROWS_SHA256 = {
    "fit_cache/data_rows/d04c213588658c503c83fb393621531ef9ad20fdf8b81312a2690431d09cddad.json.gz":
        "07b07542b8e59eb317d3fec1c3ed9b3cf63d7e58949f0e126a432ca6a96f8769",
    "fit_cache/data_rows/0ea708e623ffa562f9410d369155392ee07f6a22b9ef2dc70131ff286262f9a5.json.gz":
        "f78369398ad5aa3109aeaff01618d6998ee0c381651785f9170ba6c6beffdffe",
}
PIN_CACHE_ROOT = Path.home() / ".cache" / "unwrap-fits"

#: The per-observation deterministics of the bat vMU (``mu``, ``kappa``,
#: ``p_goal``: one value per thinned step and draw each) are left out of its
#: snapshot, as in the full bat vMU snapshot, and rebuilt from the latent
#: draws when it is loaded.
VMU_STRIPPED = ("mu", "kappa", "p_goal")


def seed_of(study):
    return {"locust_marching": 123, "locust_decision": 42, "bat_homing": 123,
            "zebra_group_escape": 42}[study]


def sampler_of(refit):
    if refit.study == "locust_marching":
        from locust_marching import fit as la_fit

        if refit.model == "final":
            return {"sampler": "pymc", **{k: v for k, v in la_fit.FINAL_SAMPLER.items()
                                          if k != "cores"}}
        return {"sampler": "nutpie", **la_fit.SAMPLER}
    if refit.study == "locust_decision":
        from locust_decision import fit as ld_fit

        return {"sampler": "pymc", **ld_fit.SAMPLER,
                **({"draws": refit.draws} if refit.draws else {})}
    if refit.study == "bat_homing":
        return {"sampler": "pymc", "tune": 2000, "draws": 2000, "target_accept": 0.9}
    from zebra_group_escape import models as zebra_models

    return {"sampler": "pymc", **zebra_models.MODEL_SAMPLING}


#: Study names as the pinned snapshots record them: the locust density-order
#: refits were pinned before the study was renamed locust_marching.
PINNED_STUDY_NAMES = {"locust_marching": "locust_alignment"}


def meta(name):
    refit = models.REFITS[name]
    study = PINNED_STUDY_NAMES.get(refit.study, refit.study)
    return {"model": f"{study}: {refit.model or 'intercept-only'}",
            **({"step_length": refit.step_length} if refit.step_length else {}),
            **({"neighbor_k": _zebra_neighbor_k()} if refit.study == "zebra_group_escape"
               else {}),
            **_prior_meta(refit), "every": refit.every, "offset": refit.offset,
            "seed": seed_of(refit.study), **sampler_of(refit)}


def _prior_meta(refit):
    """The priors that the bat fit records."""
    if refit.study != "bat_homing":
        return {}
    from bat_homing import models as bat_models

    return dict(bat_models.MU_TAG_KAPPA_META)


def _zebra_neighbor_k():
    """The zebra group predictors' neighbor setting (``zebra_group_escape.data.NEIGHBOR_K``):
    the number of nearest neighbors, or "all"."""
    from zebra_group_escape import data as zebra_data

    return "all" if zebra_data.NEIGHBOR_K is None else int(zebra_data.NEIGHBOR_K)


def model_columns(refit, df):
    """The columns of the thinned table that the model reads (hashed into
    the snapshot, so a change in the thinning or the data is a mismatch)."""
    return df[{"locust_marching": ["animal_id", "y", "t_density", "t_order"],
               "locust_decision": ["animal_id", "direction"],
               "bat_homing": ["tag", "treatment", "HeadingRadians"],
               "zebra_group_escape": list(df.columns.drop(["animal", "run", "pos"]))}
              [refit.study]]


def thinned_table(name, full=None, data_root=None):
    refit = models.REFITS[name]
    if full is None:
        full = data.load_steps(refit.study, data_root=data_root,
                               step_length=refit.step_length)
    return data.thin(full, refit.every, refit.offset)


def _sample(refit, model):
    import pymc as pm

    seed = seed_of(refit.study)
    s = sampler_of(refit)
    if refit.study == "locust_marching":
        from locust_marching import fit as la_fit

        if refit.model == "final":
            return model.fit(**la_fit.FINAL_SAMPLER, random_seed=seed, progressbar=False)
        return la_fit.fit_hierarchical(model, seed=seed)
    if refit.study == "locust_decision":
        from locust_decision import fit as ld_fit

        with model:
            return pm.sample(s["draws"], tune=s["tune"], target_accept=s["target_accept"],
                             random_seed=seed, progressbar=False)
    if refit.study == "bat_homing":
        with model:
            return pm.sample(tune=s["tune"], draws=s["draws"],
                             target_accept=s["target_accept"], random_seed=seed,
                             progressbar=False)
    return model.fit(random_seed=seed, progressbar=False,
                     **{k: v for k, v in s.items() if k != "sampler"})


def _pick(refit):
    if refit.study == "bat_homing":
        return lambda idata: fit_cache.slim_snapshot(idata, drop_posterior=VMU_STRIPPED)
    return None


#: Whether missing pinned files may be downloaded from unwrap-data.
#: ``figures.py`` sets it from ``--download``, so an offline run fails fast.
DOWNLOAD = True


def _checkouts():
    """unwrap-data checkouts to look in: ``$UNWRAP_DATA_ROOT/unwrap-data``,
    then the default clone of :mod:`unwrap.datasets`."""
    data_root = os.environ.get("UNWRAP_DATA_ROOT")
    candidates = [Path(data_root) / "unwrap-data"] if data_root else []
    return candidates + [Path.home() / ".cache" / "unwrap-data" / "unwrap-data"]


def _pinned_root():
    for root in _checkouts():
        try:
            return pinned.fetch(root, PIN_SHA256, PIN_REVISION)
        except (FileNotFoundError, ValueError):
            continue
    # keyed by the fits commit, because a refit keeps its file names
    return PIN_CACHE_ROOT / f"correlated-steps-{pinned.FITS_REVISION[:8]}"


def _pin(name):
    """``(hashes, revision, repo, rows hashes, rows revision)`` of the pinned
    refit ``name``: :data:`FITS_PIN_SHA256` in unwrap-fits, or
    :data:`PIN_SHA256` in unwrap-data."""
    if f"fit_cache/{name}.nc" in FITS_PIN_SHA256:
        return (FITS_PIN_SHA256, FITS_PIN_REVISION, FITS_PIN_REPO, FITS_PIN_ROWS_SHA256,
                FITS_PIN_REVISION)
    return PIN_SHA256, PIN_REVISION, pinned.DATA_REPO, PIN_ROWS_SHA256, ROWS_REVISION


def _pinned_data_sha256(root, name):
    """The input-data fingerprint recorded by the pinned refit ``name``."""
    hashes, revision, repo, _, _ = _pin(name)
    relative = f"fit_cache/{name}.meta.json"
    pinned.fetch(root, {relative: hashes[relative]}, revision, download=DOWNLOAD, repo=repo)
    return json.loads((Path(root) / relative).read_text())["data_sha256"]


def load_pinned(name, *, columns, root=None):
    """The pinned snapshot ``name``; never refits.

    The files are checked against :data:`PIN_SHA256`, the snapshot's
    metadata against :func:`meta`, and the thinned table against the data
    fingerprint the snapshot records: exactly, or, when last-bit drift of
    the trajectory step tables between machines (``arctan2``) changes that
    hash, row by row against the stored rows (:data:`PIN_ROWS_SHA256`). The
    zebra refits come from unwrap-fits instead (:data:`FITS_PIN_SHA256`,
    :data:`FITS_PIN_ROWS_SHA256`)."""
    root = Path(root) if root is not None else _pinned_root()
    hashes, revision, repo, rows_hashes, rows_revision = _pin(name)
    try:
        pinned.check_table(root, columns, _pinned_data_sha256(root, name),
                           rows_hashes=rows_hashes, revision=rows_revision,
                           download=DOWNLOAD, label=name, repo=repo)
    except fit_cache.CacheMismatch as exc:
        raise ValueError(f"{name}: the thinned table differs from the one the pinned fit "
                         f"was sampled on: {exc}") from None
    files = {k: v for k, v in hashes.items() if Path(k).name.startswith(name + ".")}
    pinned.fetch(root, files, revision, download=DOWNLOAD, repo=repo)
    obj = fit_cache.load_snapshot(name, expect=meta(name), directory=root / "fit_cache")
    print(f"Pinned fit: {name} <- {repo.split('/')[-1]} {revision[:8]}")
    return obj


def load_or_fit(name, df):
    """The refit ``name`` on its thinned table ``df`` (:func:`thinned_table`),
    as ``(model, idata)``. The model is built (not sampled) so that the
    posterior can be evaluated on its graph."""
    refit = models.REFITS[name]
    model = models.build(refit, df)
    columns = model_columns(refit, df)
    if fit_cache.enabled():
        idata = fit_cache.load_or_fit(name, lambda: _sample(refit, model), meta=meta(name),
                                      data=columns, pick=_pick(refit), label=name)
    else:
        idata = load_pinned(name, columns=columns)
    if refit.study == "locust_decision":
        from locust_decision.models import name_sorted

        idata = name_sorted(idata)
    if refit.study == "locust_marching":
        from locust_marching import fit as la_fit

        if refit.model != "final":
            idata = la_fit.uncentre_intercepts(model, idata)
    if refit.study == "bat_homing" and "kappa" not in idata.posterior:
        from bat_homing import posthoc as bat_posthoc

        idata = bat_posthoc.restore_per_obs_deterministics(idata, *bat_indices(df))
    if refit.study in ("locust_marching", "zebra_group_escape") and model.backend is None:
        model.build()
    return model, idata


def bat_indices(df):
    import pandas as pd

    _, tag_idx = np.unique(df["tag"].to_numpy(), return_inverse=True)
    return tag_idx, pd.Categorical(df["treatment"]).codes


# ----------------------------------------------------------------------
# The studies' own full fits (pinned in their packages)
# ----------------------------------------------------------------------
def load_full(study, df):
    """The pinned full fit of ``study`` on its full table ``df``, as
    ``(model, idata)``: the final density--order fit, the direction-choice
    bimodal mixture, the bat vMU, the zebra "+ neighbor alignment" model and
    the beetle additive-offsets model."""
    if study == "locust_marching":
        from locust_marching import fit as la_fit
        from locust_marching import models as la_models

        model = la_models.hierarchical_model(df, "t_density * t_order")
        return model, la_fit.load_or_fit_final(model)
    if study == "locust_decision":
        from locust_decision import fit as ld_fit
        from locust_decision import models as ld_models

        model = ld_models.build_bimodal(df)
        return model, ld_fit.load_or_fit("bimodal", model)
    if study == "bat_homing":
        from bat_homing import figure_core
        from bat_homing import posthoc as bat_posthoc

        root = _bat_root()
        idata = figure_core._load_snapshot(root, figure_core.FIELD_FITS["harmonic"]["vmu"],
                                           figure_core.VMU_SNAPSHOT_META)
        idata = bat_posthoc.restore_per_obs_deterministics(idata, *bat_indices(df))
        return models.bat_vmu_model(df), idata
    if study == "zebra_group_escape":
        from zebra_group_escape import fit as zebra_fit
        from zebra_group_escape import models as zebra_models

        name = "+ neighbor alignment"
        table = df.drop(columns=["animal", "run", "pos"])
        model = zebra_models.build_model(name, df)
        idata = zebra_fit.load_pinned(zebra_fit.fit_name(name),
                                      meta=zebra_fit.fit_meta(name, table), data=table,
                                      label=f"zebra {name}")
        model.build()
        return model, idata
    if study == "beetle_light_pollution":
        from beetle_light_pollution import fit as beetle_fit
        from beetle_light_pollution import models as beetle_models

        # The additive-offsets model, which this notebook's saved outputs
        # were computed from; the beetle study's treatment model became the
        # unpooled light-off model in jgraving/unwrap#523.
        model = beetle_models.additive_offsets_model(df)
        return model, beetle_fit.load_or_fit_additive(model)
    raise KeyError(study)


def load_density_order_candidates(df):
    """The five pinned density--order candidates on all steps, as
    ``{name: (model, idata)}`` with Bambi's uncentred intercepts."""
    from locust_marching import fit as la_fit

    fits, _ = la_fit.fit_candidates(df)
    return fits


def thinned_candidates(df3):
    """The five candidates refitted on every third step, as ``{name: (model, idata)}``."""
    from locust_marching import models as la_models

    fits = {}
    for (label, rhs), name in zip(la_models.MODELS,
                                  [n for n, r in models.REFITS.items()
                                   if r.study == "locust_marching" and r.every == 3]):
        assert models.REFITS[name].model == rhs, (name, rhs)
        fits[label] = load_or_fit(name, df3)
    return fits


def _bat_root():
    """A root holding the bat inputs of ``bat_homing.figure_core`` (checked
    against its ``INPUT_HASHES``): a checkout that has them, or a cache
    where they are downloaded."""
    from bat_homing import figure_core

    for root in _checkouts():
        try:
            return Path(figure_core.prepare_inputs(root))
        except (FileNotFoundError, ValueError):
            continue
    root = PIN_CACHE_ROOT / f"bat-inputs-{pinned.FITS_REVISION[:8]}"
    return Path(figure_core.prepare_inputs(root, download=DOWNLOAD))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Refit the models on thinned steps and save the snapshots.")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--data-root")
    parser.add_argument("--only", nargs="+", choices=tuple(models.REFITS),
                        default=list(models.REFITS), metavar="NAME")
    args = parser.parse_args(argv)
    if not args.dry_run:
        fit_cache.enable_for_refit()
    full = {}
    for name in args.only:
        refit = models.REFITS[name]
        table = (refit.study, refit.step_length)
        if table not in full:
            full[table] = data.load_steps(refit.study, data_root=args.data_root,
                                          step_length=refit.step_length)
        df = data.thin(full[table], refit.every, refit.offset)
        print(f"{name}: {len(df)} of {len(full[table])} steps; meta {meta(name)}",
              flush=True)
        if args.dry_run:
            models.build(refit, df)
            continue
        _, idata = load_or_fit(name, df)
        n_div = int(idata.sample_stats.diverging.sum())
        print(f"{name}: {n_div} divergences", flush=True)
    return 0



# ----------------------------------------------------------------------
# Full fits with their per-step log-likelihood (step-level PSIS-LOO)
# ----------------------------------------------------------------------
def load_mixture_pair(df):
    """The direction-choice bimodal and unimodal fits, as ``(model, idata)``."""
    from locust_decision import fit as ld_fit
    from locust_decision import models as ld_models

    bi, uni = ld_models.build_models(df)
    return (bi, ld_fit.load_or_fit("bimodal", bi)), (uni, ld_fit.load_or_fit("unimodal", uni))


def load_bat_pair(df):
    """The bat vMU and von Mises fits with their per-step log-likelihood."""
    import pymc as pm

    from bat_homing import figure_core
    from bat_homing import plots as bat_plots
    from bat_homing import posthoc as bat_posthoc

    root = _bat_root()
    vm = figure_core._load_snapshot(root, figure_core.FIELD_FITS["harmonic"]["vm"],
                                    figure_core.VM_SNAPSHOT_META)
    vm = figure_core._restore_vm_log_likelihood(vm, df, plotmod=bat_plots, posthoc=bat_posthoc)
    vmu = figure_core._load_snapshot(root, figure_core.FIELD_FITS["harmonic"]["vmu"],
                                     figure_core.VMU_SNAPSHOT_META)
    vmu = bat_posthoc.restore_per_obs_deterministics(vmu, *bat_indices(df))
    vmu = pm.compute_log_likelihood(vmu, model=models.bat_vmu_model(df), progressbar=False)
    return vmu, vm


if __name__ == "__main__":
    raise SystemExit(main())


#: The refits on every second step, by study (``models.REFITS`` names).
EVERY2 = {"locust_marching": "hac_locust_density_hier_every2",
          "locust_decision": "hac_locust_direction_bimodal_every2",
          "bat_homing": "hac_bats_vmu_h2_every2",
          "zebra_group_escape": "hac_zebra_masked5m_k3_log_lin_spread_M2_every2"}


def load_every_second(tables):
    """The refits on every second step of each study's table, and the locust
    density--order final fit on the other half of the steps.

    ``tables`` maps each study to its full step table. Returns
    ``(thinned, other_half)``: ``{study: idata}`` and the other half's idata.
    """
    thinned = {key: load_or_fit(name, data.thin(tables[key], 2))[1]
               for key, name in EVERY2.items()}
    other_half = load_or_fit("hac_locust_density_hier_every2_other",
                             data.thin(tables["locust_marching"], 2, 1))[1]
    return thinned, other_half
