"""Fit, or load, the refits on thinned steps and the studies' pinned full fits.

The thinned refits (:data:`models.REFITS`) use each study's own sampler
settings and seed:

* density--order full model, directions integrated out: nutpie, ``locust_marching.fit.SAMPLER``,
  seed 123;
* direction-choice mixture: ``locust_decision.fit.SAMPLER``, seed 42;
* bat vMU: ``pm.sample`` with tune 2,000, draws 2,000, target_accept 0.9,
  seed 123 (the notebook's cell 49);
* zebra: ``zebra_group_escape.models.MODEL_SAMPLING``, seed 42 (also for a
  refit on a table rediscretized at another step length, ``Refit.step_length``).

By default every refit is the pinned snapshot in ``jgraving/unwrap-data``
(:data:`PIN_REVISION`, :data:`PIN_SHA256`) or, for the zebras and the
locusts, ``jgraving/unwrap-fits``, checked against its SHA-256, its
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
    "fit_cache/data_rows/d57e77d86351967820071650647720e7ea982c043635bde173c685c9070c6125.json.gz":
        "04e31716f14dc2264e38211e9ebfd599f5f2a021ebf8af306557734b805e58ab",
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
#: unwrap-fits commit holding the locust refits (the two-direction model and
#: the full density--order model, on steps of nine body lengths), and the
#: SHA-256 of each file. All eight have 0 divergences and pass the gates
#: (max R-hat 1.0082, min bulk ESS 950, min tail ESS 1,288).
LOCUST_PIN_REVISION = "51d090c3dc36b3f9d9aeb72234e7eeb1a7c18feb"
LOCUST_PIN_SHA256 = {
    "fit_cache/hac_locust_direction_bimodal_every2.meta.json":
        "7ade964b20619da7c68a950bc7811596dbea21b4b8bd56e53909c8311875e46f",
    "fit_cache/hac_locust_direction_bimodal_every2.nc":
        "fedc99c1cf76cde3f5bffb6cd0ba1f272b5ae98ccc2768b6932c5ae49e9f94af",
    "fit_cache/hac_locust_density_own_direction_intercept_integrated_every3.meta.json":
        "5c924ff0e527d6f896314141d94eb302253a28baeef3d11127fb023718b833bb",
    "fit_cache/hac_locust_density_own_direction_intercept_integrated_every3.nc":
        "ccf3ef6e0390420b1c7719d0c391079c9454d4833f9294f665135c65d581a75c",
    "fit_cache/hac_locust_density_own_direction_t_density_integrated_every3.meta.json":
        "b5717ab884443b17b88019660934751f9b6f52f6217c14ba20a0918d00dff269",
    "fit_cache/hac_locust_density_own_direction_t_density_integrated_every3.nc":
        "9b21b7eabcf4a7292b647b4d231d00dc579c788f3d55f2caf2745f246ca16f9e",
    "fit_cache/hac_locust_density_own_direction_t_densitypt_order_integrated_every3.meta.json":
        "1194e0ba42c8d18faa3a099cbb9c9224c261bdfb2e5ac52ab462d94af14c7455",
    "fit_cache/hac_locust_density_own_direction_t_densitypt_order_integrated_every3.nc":
        "a47e7816300ce5d9bf825306084b215771d32f274934900ec3a301390581390e",
    "fit_cache/hac_locust_density_own_direction_t_densityxt_order_integrated_every2.meta.json":
        "c64b4a20d6de0827c05a85591f212f453b503a6d34eae947373a6d8ed0b1df26",
    "fit_cache/hac_locust_density_own_direction_t_densityxt_order_integrated_every2.nc":
        "c3a43f7c85bc2555c4db64e4804eb16eee803a804efe4b925d089d39d6ea08bc",
    "fit_cache/hac_locust_density_own_direction_t_densityxt_order_integrated_every2_other.meta.json":
        "c7f7f7cca437893cd52c72e402162eaca7ef331afae0d73336f68b97870da3ee",
    "fit_cache/hac_locust_density_own_direction_t_densityxt_order_integrated_every2_other.nc":
        "17c4ba26d4fe3bcd931109d915a6ca665d9bba3f81f2c1efd302073079cca262",
    "fit_cache/hac_locust_density_own_direction_t_densityxt_order_integrated_every3.meta.json":
        "bd732bfd972b2628feeee78e3c5dd87b7847c551b45b7d2102cad4c90ceda0db",
    "fit_cache/hac_locust_density_own_direction_t_densityxt_order_integrated_every3.nc":
        "3c84a07a904461ab208b68a6b030690eb9e7b67c13557e9e55fd5e7e0bab5285",
    "fit_cache/hac_locust_density_own_direction_t_order_integrated_every3.meta.json":
        "e9c70bf116f09bd998fb5f7bde863a87ab12286c14d840b9ad4253be2d510696",
    "fit_cache/hac_locust_density_own_direction_t_order_integrated_every3.nc":
        "11d67f9bc53e0f901dab79f8b3379cd220c553cb08dc69ac1ad955ea94fbf0d2",
}
#: The stored rows of their tables, at the same commit.
LOCUST_PIN_ROWS_SHA256 = {
    "fit_cache/data_rows/bf5c320e32f696b376d7735790b9a2d4fa3883883c8a375e8708d853d25c5fce.json.gz":
        "d51741ca3066771465e2368b3b4b479cfa5a2c5e951a360ba2abd535df357203",
    "fit_cache/data_rows/11f595f06a0cf2e796a5be44d215b3f63f063588e2c4bf46fe2012789abee21d.json.gz":
        "0ef2b0de6524e908aa1f15ea8124a2d7a79e15f915e0275ccfa558be75aa4ecc",
    "fit_cache/data_rows/6a33d0506584402279ac1501a977ac3662a7fb9cbf179a4e6b99405656b51c73.json.gz":
        "a8419bb2ece0c1ad8e27af312633e3438ef40c55317de75b6c321032c5bfbf6a",
    "fit_cache/data_rows/9c45b6c938df478aec21e46309547e5ba1fc8c2b3a9293ad353071782d160519.json.gz":
        "068e7fc5c8dbd035068c43cd3282ea9f38d25a3018e3d619d938a6c09eec207d",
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

        return {"sampler": "nutpie", **la_fit.SAMPLER}
    if refit.study == "locust_decision":
        from locust_decision import fit as ld_fit

        return {"sampler": "pymc", **ld_fit.SAMPLER,
                **({"draws": refit.draws} if refit.draws else {})}
    if refit.study == "bat_homing":
        return {"sampler": "pymc", "tune": 2000, "draws": 2000, "target_accept": 0.9}
    from zebra_group_escape import models as zebra_models

    return {"sampler": "pymc", **zebra_models.MODEL_SAMPLING}


def meta(name):
    refit = models.REFITS[name]
    return {"model": f"{refit.study}: {refit.model or 'intercept-only'}",
            **({"step_length": refit.step_length} if refit.step_length else {}),
            **({"neighbor_k": zebra_neighbor_k()} if refit.study == "zebra_group_escape"
               else {}),
            **prior_meta(refit), "every": refit.every, "offset": refit.offset,
            "seed": seed_of(refit.study), **sampler_of(refit)}


def prior_meta(refit):
    """The priors that the locust and bat fits record."""
    if refit.study == "bat_homing":
        from bat_homing import models as bat_models

        return dict(bat_models.MU_TAG_KAPPA_META)
    if refit.study == "locust_decision":
        from locust_decision import models as ld_models

        return {"direction_prior": ld_models.DIRECTION_PRIOR}
    if refit.study != "locust_marching":
        return {}
    from locust_marching import models as la_models

    return {"kappa_priors": la_models.KAPPA_PRIORS,
            "agreement_priors": la_models.AGREEMENT_PRIORS, "directions": "integrated"}


def zebra_neighbor_k():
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


def sample_model(refit, model):
    """Sample ``model`` with the sampler settings of its study."""
    import pymc as pm

    seed = seed_of(refit.study)
    s = sampler_of(refit)
    if refit.study == "locust_marching":
        from locust_marching import fit as la_fit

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


def snapshot_filter(refit):
    """The function that drops recomputable variables from a fit before it is
    stored, or None to store all (only the bat fits are reduced)."""
    if refit.study == "bat_homing":
        return lambda idata: fit_cache.slim_snapshot(idata, drop_posterior=VMU_STRIPPED)
    return None


#: Whether missing pinned files may be downloaded from unwrap-data.
#: ``figures.py`` sets it from ``--download``, so an offline run fails fast.
DOWNLOAD = True


def data_checkouts():
    """unwrap-data checkouts to look in: ``$UNWRAP_DATA_ROOT/unwrap-data``,
    then the default clone of :mod:`unwrap.datasets`."""
    data_root = os.environ.get("UNWRAP_DATA_ROOT")
    candidates = [Path(data_root) / "unwrap-data"] if data_root else []
    return candidates + [Path.home() / ".cache" / "unwrap-data" / "unwrap-data"]


def pinned_root():
    # keyed by the fits commit, because a refit keeps its file names
    return pinned.find_root(PIN_SHA256, PIN_REVISION, PIN_CACHE_ROOT / (
        f"correlated-steps-{pinned.FITS_REVISION[:8]}-{LOCUST_PIN_REVISION[:8]}"))


def pin_of(name):
    """``(hashes, revision, repo, rows hashes, rows revision, rows repo)`` of
    the pinned refit ``name``: :data:`FITS_PIN_SHA256` or
    :data:`LOCUST_PIN_SHA256` in unwrap-fits, or :data:`PIN_SHA256` in
    unwrap-data."""
    data_rows = (PIN_ROWS_SHA256, ROWS_REVISION, pinned.DATA_REPO)
    if f"fit_cache/{name}.nc" in FITS_PIN_SHA256:
        return (FITS_PIN_SHA256, FITS_PIN_REVISION, FITS_PIN_REPO, FITS_PIN_ROWS_SHA256,
                FITS_PIN_REVISION, FITS_PIN_REPO)
    if f"fit_cache/{name}.nc" in LOCUST_PIN_SHA256:
        return (LOCUST_PIN_SHA256, LOCUST_PIN_REVISION, FITS_PIN_REPO, LOCUST_PIN_ROWS_SHA256,
                LOCUST_PIN_REVISION, FITS_PIN_REPO)
    return PIN_SHA256, PIN_REVISION, pinned.DATA_REPO, *data_rows


def pinned_data_sha256(root, name):
    """The input-data fingerprint recorded by the pinned refit ``name``."""
    hashes, revision, repo, *_ = pin_of(name)
    relative = f"fit_cache/{name}.meta.json"
    pinned.fetch(root, {relative: hashes[relative]}, revision, download=DOWNLOAD, repo=repo)
    return json.loads((Path(root) / relative).read_text())["data_sha256"]


def load_pinned(name, *, columns, root=None):
    """The pinned snapshot ``name`` (:func:`unwrap.pinned.load_fit`), checked
    against :func:`meta` and the fingerprint of the thinned table that the
    snapshot records; never refits. The zebra and locust refits come
    from unwrap-fits (:func:`pin_of`)."""
    root = root or pinned_root()
    hashes, revision, repo, rows_hashes, rows_revision, rows_repo = pin_of(name)
    return pinned.load_fit(
        name, root=root, meta=meta(name), hashes=hashes, revision=revision, repo=repo,
        data=columns, data_sha256=pinned_data_sha256(root, name), rows_hashes=rows_hashes,
        rows_revision=rows_revision, rows_repo=rows_repo, download=DOWNLOAD)


def load_or_fit(name, df):
    """The refit ``name`` on its thinned table ``df`` (:func:`thinned_table`),
    as ``(model, idata)``. The model is built (not sampled) so that the
    posterior can be evaluated on its graph."""
    refit = models.REFITS[name]
    model = models.build(refit, df)
    columns = model_columns(refit, df)
    if fit_cache.enabled():
        idata = fit_cache.load_or_fit(name, lambda: sample_model(refit, model), meta=meta(name),
                                      data=columns, pick=snapshot_filter(refit), label=name)
    else:
        idata = load_pinned(name, columns=columns)
    if refit.study == "locust_decision":
        from locust_decision.models import name_sorted

        idata = name_sorted(idata)
    if refit.study == "bat_homing" and "kappa" not in idata.posterior:
        from bat_homing import posthoc as bat_posthoc

        idata = bat_posthoc.restore_per_obs_deterministics(idata, *bat_indices(df))
    if refit.study == "zebra_group_escape" and model.backend is None:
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
    ``(model, idata)``: the full density--order model, the direction-choice
    bimodal mixture, the bat vMU, the zebra "+ neighbor alignment" model and
    the beetle treatment model."""
    if study == "locust_marching":
        from locust_marching import fit as la_fit
        from locust_marching import models as la_models

        model = la_models.direction_agreement_model(df)
        return model, la_fit.load_or_fit_direction_agreement(model, df)
    if study == "locust_decision":
        from locust_decision import fit as ld_fit
        from locust_decision import models as ld_models

        model = ld_models.build_bimodal(df)
        return model, ld_fit.load_or_fit("bimodal", model, df=df)
    if study == "bat_homing":
        from bat_homing import figure_core
        from bat_homing import posthoc as bat_posthoc

        root = bat_root()
        idata = figure_core.load_snapshot(root, figure_core.FIELD_FITS["harmonic"]["vmu"],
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

        model = beetle_models.treatment_model(df)
        return model, beetle_fit.load_or_fit_treatment(model)
    raise KeyError(study)


def load_density_order_candidates(df):
    """The five pinned fits of the full density--order model on all steps, as
    ``{name: idata}``."""
    from locust_marching import fit as la_fit

    return la_fit.fit_direction_agreement(df)[0]


def thinned_candidates(df3):
    """The five candidates refitted on every third step, as ``{name: idata}``."""
    from locust_marching import models as la_models

    fits = {}
    for (label, rhs), name in zip(la_models.MODELS,
                                  [n for n, r in models.REFITS.items()
                                   if r.study == "locust_marching" and r.every == 3]):
        assert models.REFITS[name].model == rhs, (name, rhs)
        fits[label] = load_or_fit(name, df3)[1]
    return fits


def bat_root():
    """A root holding the bat inputs of ``bat_homing.figure_core`` (checked
    against its ``INPUT_HASHES``): a checkout that has them, or a cache
    where they are downloaded."""
    from bat_homing import figure_core

    for root in data_checkouts():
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
        if refit.study == "locust_decision":
            from locust_decision import models as ld_models

            print(f"{name}: {ld_models.convergence(idata)}", flush=True)
        elif refit.study == "locust_marching":
            from locust_marching import posthoc as la_posthoc

            print(f"{name}: {la_posthoc.sampling_gates(idata)}", flush=True)
    return 0



# ----------------------------------------------------------------------
# Full fits with their per-step log-likelihood (step-level PSIS-LOO)
# ----------------------------------------------------------------------
def load_mixture_pair(df):
    """The direction-choice bimodal and unimodal fits, as ``(model, idata)``."""
    from locust_decision import fit as ld_fit
    from locust_decision import models as ld_models

    bi, uni = ld_models.build_models(df)
    return (bi, ld_fit.load_or_fit("bimodal", bi, df=df)), (uni, ld_fit.load_or_fit("unimodal", uni, df=df))


def load_bat_pair(df):
    """The bat vMU and von Mises fits with their per-step log-likelihood."""
    import pymc as pm

    from bat_homing import figure_core
    from bat_homing import plots as bat_plots
    from bat_homing import posthoc as bat_posthoc

    root = bat_root()
    vm = figure_core.load_snapshot(root, figure_core.FIELD_FITS["harmonic"]["vm"],
                                   figure_core.VM_SNAPSHOT_META)
    vm = figure_core.restore_vm_log_likelihood(vm, df, plotmod=bat_plots, posthoc=bat_posthoc)
    vmu = figure_core.load_snapshot(root, figure_core.FIELD_FITS["harmonic"]["vmu"],
                                    figure_core.VMU_SNAPSHOT_META)
    vmu = bat_posthoc.restore_per_obs_deterministics(vmu, *bat_indices(df))
    vmu = pm.compute_log_likelihood(vmu, model=models.bat_vmu_model(df), progressbar=False)
    return vmu, vm


if __name__ == "__main__":
    raise SystemExit(main())


#: The refits on every second step, by study (``models.REFITS`` names).
EVERY2 = {"locust_marching": models.locust_refit("t_density * t_order", "every2"),
          "locust_decision": "hac_locust_direction_bimodal_every2",
          "bat_homing": "hac_bats_vmu_h2_every2",
          "zebra_group_escape": "hac_zebra_masked5m_k3_log_lin_spread_M2_every2"}


def load_every_second(tables):
    """The refits on every second step of each study's table, and the locust
    density--order model on the other half of the steps.

    ``tables`` maps each study to its full step table. Returns
    ``(thinned, other_half)``: ``{study: idata}`` and the other half's idata.
    """
    thinned = {key: load_or_fit(name, data.thin(tables[key], 2))[1]
               for key, name in EVERY2.items()}
    other_half = load_or_fit(models.locust_refit("t_density * t_order", "every2_other"),
                             data.thin(tables["locust_marching"], 2, 1))[1]
    return thinned, other_half
