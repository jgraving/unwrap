"""Fit, or load, the two models of the bat homing study.

By default both fits are the pinned snapshots the paper figure reads
(``figure_core.INPUT_HASHES``): downloaded once from ``jgraving/unwrap-fits``,
checked against their SHA-256, fit metadata and input data, never refit.
With ``UNWRAP_PY_FIT_CACHE=1`` they go through
:func:`unwrap.fit_cache.load_or_fit` instead: a valid snapshot in
``UNWRAP_PY_FIT_CACHE_DIR`` is loaded, anything else is refit and saved.

The snapshots are slim: the per-observation log-likelihood (and, for the
mixture, the per-observation ``mu``, ``kappa`` and ``p_goal``) is dropped
when a snapshot is saved and recomputed from the stored draws when one is
loaded, with no sampling.

Before loading, each loader checks that the model the notebook writes out
is the model of :mod:`bat_homing.models` that the snapshot was sampled
from.
"""
from __future__ import annotations

from pathlib import Path

import pymc as pm

from unwrap import fit_cache, pinned

from bat_homing import models, posthoc

SEED = 123

#: the vM fit's sampler settings, as recorded in its snapshot metadata
VM_SAMPLER = {"tune": 2000, "draws": 2000, "target_accept": 0.9}
#: the vMU fit's sampler settings, as recorded in its snapshot metadata
VMU_SAMPLER = {"tune": 2000, "draws": 4000, "target_accept": 0.9}
#: per-observation deterministics the vMU snapshot does not store
VMU_STRIPPED_POSTERIOR = ("mu", "kappa", "p_goal")
#: where the pinned snapshots are downloaded when no checkout holds them
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / "bats"


def fit_data(df_track):
    """The columns both models see, for the cache's data fingerprint.

    A snapshot fitted to another step table (an older filter or lake
    field, say) is not reused. Bearings are rounded to 1e-10 rad for the
    fingerprint only, so ulp-level differences between machines do not
    force a refit.
    """
    return df_track[["tag", "treatment"]].astype(str).assign(
        HeadingRadians=df_track["HeadingRadians"].round(10).to_numpy())


def load_pinned(name, *, meta, data):
    """The pinned snapshot ``name``; never refits.

    A changed file raises ``ValueError``; other fit metadata or other input
    data raises ``fit_cache.CacheMismatch``. ``data`` may differ from the stored rows only by
    floating-point drift between machines.
    """
    from bat_homing.figure_core import DATA_REVISION, INPUT_HASHES

    files = {path: sha for path, sha in INPUT_HASHES.items()
             if Path(path).name.startswith(name + ".")}
    root = pinned.find_root(files, DATA_REVISION, PIN_CACHE / DATA_REVISION)
    pinned.fetch(root, files, DATA_REVISION, download=True)
    return fit_cache.load_snapshot(
        name, expect=meta, directory=root / "fit_cache",
        data_sha256=fit_cache.data_fingerprint(data), data=data)


def _load_or_fit(name, fit_fn, *, meta, data, pick, label):
    """The pinned snapshot, or the development fit cache when it is on."""
    if fit_cache.enabled():
        return fit_cache.load_or_fit(name, fit_fn, meta=meta, data=data,
                                     pick=pick, label=label)
    idata = load_pinned(name, meta=meta, data=data)
    print(f"Loaded the pinned {label}")
    return idata


def vm_log_likelihood(idata, model):
    """Attach the vM fit's per-observation log-likelihood, from the model
    graph evaluated at the stored draws (``posthoc.graph_free_rvs`` supplies
    the non-centred ``*_offset`` variables Bambi does not store)."""
    return pm.compute_log_likelihood(posthoc.graph_free_rvs(idata, model),
                                     model=model.backend.model, progressbar=False)


def load_vm_fit(model, df_track, fit_fn, *, seed=SEED):
    """The vM fit (``bats_vm_h2``) of ``model``, with its log-likelihood.

    ``fit_fn()`` samples ``model`` and returns its InferenceData; it runs
    only with ``UNWRAP_PY_FIT_CACHE=1``, on a cache miss.
    """
    reference = models.vm_model(df_track)
    if str(model) != str(reference):
        raise ValueError("the notebook's von Mises model is not models.vm_model:\n"
                         f"{model}\n---\n{reference}")
    idata = _load_or_fit(
        "bats_vm_h2",
        lambda: vm_log_likelihood(fit_fn(), model),
        meta={"model": "vm_baseline", "seed": int(seed), **VM_SAMPLER,
              "stripped": ["log_likelihood"]},
        data=fit_data(df_track),
        pick=lambda r: fit_cache.slim_snapshot(r, drop_groups=("log_likelihood",)),
        label="baseline von Mises fit (bats_vm_h2)",
    )
    # getattr: on a DataTree a missing group raises AttributeError
    if getattr(idata, "log_likelihood", None) is None:
        idata = vm_log_likelihood(idata, model)
    print("Divergences:", int(idata.sample_stats.diverging.sum()))
    return idata


def load_vmu_fit(model, df_track, fit_fn, *, seed=SEED):
    """The vMU fit (``bats_vmu_h2``) of ``model``, with its per-observation
    deterministics and log-likelihood.

    ``fit_fn()`` samples ``model`` (with the log-likelihood) and returns
    its InferenceData; it runs only with ``UNWRAP_PY_FIT_CACHE=1``, on a
    cache miss.
    """
    models.check_same_model(model, models.vmu_model(df_track))
    idata = _load_or_fit(
        "bats_vmu_h2",
        fit_fn,
        meta={"model": "vmu_mixture_full", "seed": int(seed), **VMU_SAMPLER,
              "log_likelihood": True,
              "stripped": ["log_likelihood"] + list(VMU_STRIPPED_POSTERIOR)},
        data=fit_data(df_track),
        pick=lambda r: fit_cache.slim_snapshot(
            r, drop_groups=("log_likelihood",), drop_posterior=VMU_STRIPPED_POSTERIOR),
        label="vMU mixture fit (bats_vmu_h2)",
    )
    if "kappa" not in idata.posterior:
        # a slim snapshot: rebuild the per-observation deterministics from
        # the latent draws, then the log-likelihood from the model graph
        tag_idx, treat_idx, _ = models.indices(df_track)
        idata = posthoc.restore_per_obs_deterministics(idata, tag_idx, treat_idx)
    if getattr(idata, "log_likelihood", None) is None:
        idata = pm.compute_log_likelihood(idata, model=model, progressbar=False)
    print("Divergences:", int(idata.sample_stats.diverging.sum()))
    return idata
