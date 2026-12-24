"""Fit, or load, the two models of the bat homing study.

By default the fits are pinned snapshots, downloaded once from
``jgraving/unwrap-fits``, checked against their SHA-256, fit metadata and input
data, never refit. The mixture has two: the notebook loads the one sampled in
Bambi (:func:`load_vmu_bambi_fit`), and the paper figure the one sampled in PyMC
(:func:`load_vmu_fit`, pinned with the figure's other inputs in
``figure_core.INPUT_HASHES``).
With ``UNWRAP_PY_FIT_CACHE=1`` they go through
:func:`unwrap.fit_cache.load_or_fit` instead: a valid snapshot in
``UNWRAP_PY_FIT_CACHE_DIR`` is loaded, anything else is refit and saved.

Run as a script to sample and save the fits of each lake field (harmonic, the
main analysis, and smoothed distance and average direction, the sensitivity
analysis) and check them. ``--model`` picks the mixture (the default), the
von Mises model or both::

    UNWRAP_PY_FIT_CACHE=1 UNWRAP_PY_FIT_CACHE_DIR=<dir> \
        python notebooks/bat_homing/fit.py --data-root <unwrap-data checkout>

The snapshots are slim: the per-observation log-likelihood (and, for the
mixture, the per-observation ``mu``, ``kappa`` and ``p_goal``) is dropped
when a snapshot is saved and recomputed from the stored draws when one is
loaded, with no sampling.

Before loading, each loader checks that the model the notebook writes out
is the model of :mod:`bat_homing.models` that the snapshot was sampled
from.
"""
from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

import pymc as pm

from unwrap import fit_cache, pinned
from unwrap.posterior import graph_free_rvs, graph_log_likelihood, graph_response_params

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bat_homing import models, posthoc  # noqa: E402

SEED = 123

#: the vM fit's sampler settings, as recorded in its snapshot metadata
VM_SAMPLER = {"tune": 2000, "draws": 2000, "target_accept": 0.9}
#: the vMU fit's sampler settings, as recorded in its snapshot metadata
VMU_SAMPLER = {"tune": 2000, "draws": 4000, "target_accept": 0.9}
#: per-observation deterministics the vMU snapshot does not store
VMU_STRIPPED_POSTERIOR = ("mu", "kappa", "p_goal")
#: SHA-256 of the mixture's Bambi fit, which only the notebook loads
BAMBI_FIT_HASHES = {
    "fit_cache/bats_vmu_bambi.meta.json": "30f1464196c9390018b310cef6892f72baed45d1a235ea7feb4750ee8e64f180",
    "fit_cache/bats_vmu_bambi.nc": "8ee1cba7c9a3f3ea21ed809e94bd5c0a716ee5d14ba6d6d2d4bdd3cdf1ce7bf5",
    "fit_cache/bats_vmu_bambi.rows.json.gz": "8a877bb2ccc36b3a6f92f7be6df6a62845caf6f8af1f26b070e50742c50efdcc",
}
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


def load_pinned(name, *, meta, data, label=None):
    """The pinned snapshot ``name``; never refits.

    A changed file raises ``ValueError``; other fit metadata or other input
    data raises ``fit_cache.CacheMismatch``. ``data`` may differ from the stored rows only by
    floating-point drift between machines.
    """
    from bat_homing.figure_core import DATA_REVISION, INPUT_HASHES

    files = {path: sha for path, sha in {**INPUT_HASHES, **BAMBI_FIT_HASHES}.items()
             if Path(path).name.startswith(name + ".")}
    # the paper's fits were first pinned in unwrap-data, the Bambi fit in unwrap-fits
    in_fits = not files.keys() <= INPUT_HASHES.keys()
    repo, revision = ((pinned.FITS_REPO, pinned.FITS_REVISION) if in_fits
                      else (pinned.DATA_REPO, DATA_REVISION))
    root = pinned.find_root(files, revision, PIN_CACHE / pinned.FITS_REVISION, repo=repo)
    return pinned.load_fit(name, root=root, meta=meta, hashes=files, repo=repo,
                           revision=revision, data=data, saved_rows=True, label=label)


def _load_or_fit(name, fit_fn, *, meta, data, pick, label):
    """The pinned snapshot, or the development fit cache when it is on."""
    if fit_cache.enabled():
        return fit_cache.load_or_fit(name, fit_fn, meta=meta, data=data,
                                     pick=pick, label=label)
    return load_pinned(name, meta=meta, data=data, label=label)


def vm_log_likelihood(idata, model):
    """Attach the vM fit's per-observation log-likelihood, from the model
    graph evaluated at the stored draws (:func:`graph_free_rvs` supplies the
    non-centred ``*_offset`` variables Bambi does not store)."""
    return pm.compute_log_likelihood(graph_free_rvs(idata, model),
                                     model=model.backend.model, progressbar=False)


def load_vm_fit(model, df_track, fit_fn, *, seed=SEED, name="bats_vm_h2"):
    """The vM fit (``name``) of ``model``, with its log-likelihood.

    ``fit_fn()`` samples ``model`` and returns its InferenceData; it runs
    only with ``UNWRAP_PY_FIT_CACHE=1``, on a cache miss.
    """
    pinned.check_same_model(model, models.vm_model(df_track), "bats_vm_h2")
    idata = _load_or_fit(
        name,
        lambda: vm_log_likelihood(fit_fn(), model),
        meta={"model": "vm_baseline", "seed": int(seed), **VM_SAMPLER,
              "stripped": ["log_likelihood"]},
        data=fit_data(df_track),
        pick=lambda r: fit_cache.slim_snapshot(r, drop_groups=("log_likelihood",)),
        label=f"baseline von Mises fit ({name})",
    )
    # getattr: on a DataTree a missing group raises AttributeError
    if getattr(idata, "log_likelihood", None) is None:
        idata = vm_log_likelihood(idata, model)
    print("Divergences:", int(idata.sample_stats.diverging.sum()))
    return idata


def load_vmu_bambi_fit(model, df_track, fit_fn, *, seed=SEED, name="bats_vmu_bambi"):
    """The notebook's mixture fit, with each step's ``mu``, ``kappa`` and ``w``
    and the log-likelihood.

    ``model`` must have the joint log density of :func:`models.vmu_model`, the
    PyMC version the paper's fit was sampled from. ``fit_fn()`` samples
    ``model``; it runs only with ``UNWRAP_PY_FIT_CACHE=1``, on a cache miss.
    """
    pinned.check_same_model(model, models.vmu_model(df_track), "bats_vmu_h2",
                            same_as=models.VMU_NAMES)
    idata = _load_or_fit(
        name,
        fit_fn,
        meta={"model": "vmu_bambi", "seed": int(seed), **VMU_SAMPLER,
              **models.MU_TAG_KAPPA_META, "stripped": ["log_likelihood"]},
        data=fit_data(df_track),
        pick=lambda r: fit_cache.slim_snapshot(r, drop_groups=("log_likelihood",)),
        label=f"vMU mixture fit ({name})",
    )
    with warnings.catch_warnings():
        # Bambi 0.22 warns about its own use of xarray in every call.
        warnings.filterwarnings("ignore", message="DataTree.ds is deprecated",
                                category=FutureWarning)
        if getattr(idata, "log_likelihood", None) is None:
            idata = graph_log_likelihood(idata, model)
        # In blocks of draws: all 16,000 at once need more than 30 GB.
        steps = graph_response_params(idata, model, ("mu", "kappa", "w"), chunk=250)
    idata["posterior"] = idata.posterior.to_dataset().assign(steps)
    print("Divergences:", int(idata.sample_stats.diverging.sum()))
    return idata


def load_vmu_fit(model, df_track, fit_fn, *, seed=SEED, name="bats_vmu_h2",
                 sampler=VMU_SAMPLER):
    """The PyMC fit (``name``) of ``model``, with its per-observation
    deterministics and log-likelihood.

    ``fit_fn()`` samples ``model`` (with the log-likelihood) and returns
    its InferenceData; it runs only with ``UNWRAP_PY_FIT_CACHE=1``, on a
    cache miss.
    """
    pinned.check_same_model(model, models.vmu_model(df_track), name)
    idata = _load_or_fit(
        name,
        fit_fn,
        meta={"model": "vmu_mixture_full", "seed": int(seed), **sampler,
              **models.MU_TAG_KAPPA_META, "log_likelihood": True,
              "stripped": ["log_likelihood"] + list(VMU_STRIPPED_POSTERIOR)},
        data=fit_data(df_track),
        pick=lambda r: fit_cache.slim_snapshot(
            r, drop_groups=("log_likelihood",), drop_posterior=VMU_STRIPPED_POSTERIOR),
        label=f"vMU mixture fit ({name})",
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


#: Limits of :func:`gates`.
MAX_RHAT, MIN_ESS = 1.01, 400


#: The vM fit's parameters, and the angles among them.
VM_CHECK_VARS = ("Intercept", "treatment", "1|tag", "1|tag_sigma", "kappa_Intercept",
                 "kappa_treatment", "kappa_1|tag", "kappa_1|tag_sigma")
VM_ANGULAR_VARS = ("Intercept", "treatment", "1|tag")


def gates(idata, model="vmu"):
    """The convergence check of the vMU (or ``model="vm"``) fit, as a dict."""
    from unwrap.diagnostics import check_convergence

    from bat_homing.summaries import vmu_check_vars

    names, angles = {"vmu": vmu_check_vars(idata.posterior),
                     "vm": (VM_CHECK_VARS, VM_ANGULAR_VARS)}[model]
    return check_convergence(idata, angles, var_names=names, max_rhat=MAX_RHAT,
                             min_ess=MIN_ESS).as_dict()


def main(argv=None):
    from bat_homing import figure_core

    parser = argparse.ArgumentParser(description="Fit the bat models on each lake field.")
    parser.add_argument("--data-root", type=Path, required=True,
                        help="unwrap-data checkout holding the bat tracks")
    parser.add_argument("--field", nargs="+", choices=tuple(figure_core.FIELD_FITS),
                        default=list(figure_core.FIELD_FITS))
    parser.add_argument("--model", nargs="+", choices=("vm", "vmu"), default=["vmu"])
    args = parser.parse_args(argv)
    failed = []
    for field in args.field:
        _, df_track, _ = figure_core.model_table(args.data_root, field)
        for kind in args.model:
            name = figure_core.FIELD_FITS[field][kind]
            if kind == "vm":
                vm = models.vm_model(df_track)
                idata = load_vm_fit(
                    vm, df_track, name=name,
                    fit_fn=lambda: vm.fit(**VM_SAMPLER, random_seed=SEED, progressbar=False))
            else:
                sampler = ({**VMU_SAMPLER, "draws": figure_core.SMOOTHED_VMU_DRAWS}
                           if field == "smoothed_distance" else VMU_SAMPLER)
                vmu = models.vmu_model(df_track)

                def sample():
                    with vmu:
                        return pm.sample(**sampler, random_seed=SEED, progressbar=False,
                                         idata_kwargs={"log_likelihood": True})

                idata = load_vmu_fit(vmu, df_track, sample, name=name, sampler=sampler)
            g = gates(idata, kind)
            print(name, g, flush=True)
            if not g["passed"]:
                failed.append(name)
    if failed:
        raise SystemExit(f"failed the sampling checks: {', '.join(failed)}")


if __name__ == "__main__":
    main()
