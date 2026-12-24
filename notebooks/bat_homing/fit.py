"""Fit, or load, the two models of the bat homing study.

By default both fits are the pinned snapshots the paper figure reads
(``figure_core.INPUT_HASHES``): downloaded once from ``jgraving/unwrap-fits``,
checked against their SHA-256, fit metadata and input data, never refit.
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
from pathlib import Path

import pymc as pm

from unwrap import fit_cache, pinned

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
    root = pinned.find_root(files, DATA_REVISION, PIN_CACHE / pinned.FITS_REVISION)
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


def load_vm_fit(model, df_track, fit_fn, *, seed=SEED, name="bats_vm_h2"):
    """The vM fit (``name``) of ``model``, with its log-likelihood.

    ``fit_fn()`` samples ``model`` and returns its InferenceData; it runs
    only with ``UNWRAP_PY_FIT_CACHE=1``, on a cache miss.
    """
    reference = models.vm_model(df_track)
    if str(model) != str(reference):
        raise ValueError("the notebook's von Mises model is not models.vm_model:\n"
                         f"{model}\n---\n{reference}")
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


def load_vmu_fit(model, df_track, fit_fn, *, seed=SEED, name="bats_vmu_h2",
                 sampler=VMU_SAMPLER):
    """The vMU fit (``name``) of ``model``, with its per-observation
    deterministics and log-likelihood.

    ``fit_fn()`` samples ``model`` (with the log-likelihood) and returns
    its InferenceData; it runs only with ``UNWRAP_PY_FIT_CACHE=1``, on a
    cache miss.
    """
    models.check_same_model(model, models.vmu_model(df_track))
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
    """Maximum R-hat, minimum bulk and tail ESS and divergences over the
    parameters of the vMU (or ``model="vm"``) fit, angles summarised on the
    circle."""
    from unwrap.circular import circular_summary

    from bat_homing.summaries import VMU_ANGULAR_VARS, VMU_CHECK_VARS

    check, angular = {"vmu": (VMU_CHECK_VARS, VMU_ANGULAR_VARS),
                      "vm": (VM_CHECK_VARS, VM_ANGULAR_VARS)}[model]
    summ = circular_summary(idata, var_names=list(check), circ_var_names=list(angular))
    out = {"max_rhat": float(summ["r_hat"].max()),
           "min_ess_bulk": float(summ["ess_bulk"].min()),
           "min_ess_tail": float(summ["ess_tail"].min()),
           "divergences": int(idata.sample_stats.diverging.sum())}
    out["passed"] = (out["max_rhat"] <= MAX_RHAT and out["divergences"] == 0
                     and min(out["min_ess_bulk"], out["min_ess_tail"]) >= MIN_ESS)
    return out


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
