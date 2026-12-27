"""Fit, or load, the two models of the bat homing study.

By default both fits are the pinned snapshots the paper figure reads
(``figure_core.INPUT_HASHES``): downloaded once from ``jgraving/unwrap-fits``,
checked against their SHA-256, fit metadata and input data, never refit. The
mixture was sampled in PyMC (:func:`load_vmu_fit`). The notebook writes it in
Bambi, and :func:`load_vmu_bambi_fit` gives it the same draws.
With ``UNWRAP_PY_FIT_CACHE=1`` they go through
:func:`unwrap.cache.load_or_fit` instead: a valid snapshot in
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
import json
import sys
import warnings
from pathlib import Path

import pymc as pm
import xarray as xr

from unwrap import cache, pinned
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
#: The fits of the mixture with fewer treatment effects, which
#: ``checks/treatment_loio/`` sampled: how :func:`models.vmu_model` builds each
#: model, and the SHA-256 of its draws and of the convergence check.
TREATMENT_FITS = {
    "bats_vmu_h2_pooled": ("pooled", {
        "fit_cache/bats_vmu_h2_pooled.nc":
            "2a4bb428d6e94eb13cde5b4429fdd0134ecc2cead8f276ae52190e1f5a95a564",
        "fit_cache/bats_vmu_h2_pooled.gate.json":
            "999c744e4401cf753f6ced98b7e6ebb3cdeb7e2082e98958a11f6fa0214fc215"}),
    "bats_vmu_h2_null": ("none", {
        "fit_cache/bats_vmu_h2_null.nc":
            "fcef434bee46fbed0fa409d72d587696c121bf8aeec973f32720f4fbbefa05f2",
        "fit_cache/bats_vmu_h2_null.gate.json":
            "1d9f65b1a26cc9968688aff5d5d6fdaf18861689104f71f36420577faa6c0b53"}),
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
    data raises ``cache.CacheMismatch``. ``data`` may differ from the stored rows only by
    floating-point drift between machines.
    """
    from bat_homing.figure_core import DATA_REVISION, INPUT_HASHES

    files = {path: sha for path, sha in INPUT_HASHES.items()
             if Path(path).name.startswith(name + ".")}
    root = pinned.find_root(files, DATA_REVISION, PIN_CACHE / pinned.FITS_REVISION)
    return pinned.load_fit(name, root=root, meta=meta, hashes=files,
                           revision=DATA_REVISION, data=data, saved_rows=True, label=label)


def load_or_fit(name, fit_fn, *, meta, data, pick, label):
    """The pinned snapshot, or the development fit cache when it is on."""
    if cache.enabled():
        return cache.load_or_fit(name, fit_fn, meta=meta, data=data,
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
    idata = load_or_fit(
        name,
        lambda: vm_log_likelihood(fit_fn(), model),
        meta={"model": "vm_baseline", "seed": int(seed), **VM_SAMPLER,
              "stripped": ["log_likelihood"]},
        data=fit_data(df_track),
        pick=lambda r: cache.slim_snapshot(r, drop_groups=("log_likelihood",)),
        label=f"baseline von Mises fit ({name})",
    )
    # getattr: on a DataTree a missing group raises AttributeError
    if getattr(idata, "log_likelihood", None) is None:
        idata = vm_log_likelihood(idata, model)
    print("Divergences:", int(idata.sample_stats.diverging.sum()))
    return idata


def vmu_meta(seed=SEED, sampler=VMU_SAMPLER):
    """The settings stored with the mixture's PyMC snapshots."""
    return {"model": "vmu_mixture_full", "seed": int(seed), **sampler,
            **models.MU_TAG_KAPPA_META, "log_likelihood": True,
            "stripped": ["log_likelihood"] + list(VMU_STRIPPED_POSTERIOR)}


def to_bambi(idata, model, same_as=models.VMU_NAMES):
    """The draws of a PyMC mixture fit as a fit of ``model``, the same mixture
    in Bambi, with nothing sampled.

    ``same_as`` pairs the variables (``{Bambi name: PyMC name}``), which get
    Bambi's dimensions and coordinates. PyMC stores each bat's offset on the
    concentration and the weight in units of the between-individual SD, and Bambi
    stores the offset itself, so those are multiplied by the SD.
    """
    model.build()
    graph, post = model.backend.model, idata.posterior
    draws, coords = {}, {"chain": post["chain"].values, "draw": post["draw"].values}
    for name, pymc_name in same_as.items():
        if name not in {rv.name for rv in graph.free_RVs}:
            continue
        values = post[pymc_name]
        if name.endswith("_offset"):
            name = name.removesuffix("_offset")
            values = values * post[same_as[f"{name}_sigma"]]
        dims = graph.named_vars_to_dims.get(name, ())
        coords.update({dim: list(graph.coords[dim]) for dim in dims})
        draws[name] = (("chain", "draw", *dims), values.transpose("chain", "draw", ...).values)
    out = {"posterior": xr.Dataset(draws, coords=coords, attrs=post.attrs)}
    if "sample_stats" in idata.children:
        out["sample_stats"] = idata.sample_stats.to_dataset()
    return xr.DataTree.from_dict(out)


def load_vmu_bambi_fit(model, df_track, fit_fn, *, seed=SEED):
    """The pinned PyMC draws (``bats_vmu_h2``) as a fit of the notebook's Bambi
    mixture ``model``, with each step's ``mu``, ``kappa`` and ``w`` and the
    log-likelihood.

    The two must have the same joint log density, so the same draws are a fit
    of both (:func:`to_bambi`). With ``UNWRAP_PY_FIT_CACHE=1``, ``fit_fn()``
    samples ``model`` instead, on a cache miss.
    """
    pinned.check_same_model(model, models.vmu_model(df_track), "bats_vmu_h2",
                            same_as=models.VMU_NAMES)
    data = fit_data(df_track)
    if cache.enabled():
        idata = cache.load_or_fit(
            "bats_vmu_bambi", fit_fn, data=data,
            meta={"model": "vmu_bambi", "seed": int(seed), **VMU_SAMPLER,
                  **models.MU_TAG_KAPPA_META, "stripped": ["log_likelihood"]},
            pick=lambda r: cache.slim_snapshot(r, drop_groups=("log_likelihood",)),
            label="vMU mixture fit (bats_vmu_bambi)")
    else:
        idata = to_bambi(load_pinned("bats_vmu_h2", meta=vmu_meta(seed), data=data,
                                     label="vMU mixture fit (bats_vmu_h2)"), model)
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


def load_treatment_fit(model, df_track, name):
    """The pinned fit ``name`` of :data:`TREATMENT_FITS` as a fit of the
    notebook's Bambi mixture ``model``, checked and converted like
    :func:`load_vmu_bambi_fit`. The file holds the draws of the parameters, and
    the number of divergences is in ``posterior.attrs``."""
    treatments, files = TREATMENT_FITS[name]
    pinned.check_same_model(model, models.vmu_model(df_track, treatments=treatments), name,
                            same_as=models.COVERED_NAMES)
    root = pinned.fetch(PIN_CACHE / pinned.FITS_REVISION, files, pinned.FITS_REVISION,
                        download=True)
    draws, check = (root / path for path in files)
    posterior = xr.load_dataset(draws)
    posterior.attrs["divergences"] = json.loads(check.read_text())["divergences"]
    return to_bambi(xr.DataTree.from_dict({"posterior": posterior}), model,
                    same_as=models.COVERED_NAMES)


def load_vmu_fit(model, df_track, fit_fn, *, seed=SEED, name="bats_vmu_h2",
                 sampler=VMU_SAMPLER):
    """The PyMC fit (``name``) of ``model``, with its per-observation
    deterministics and log-likelihood.

    ``fit_fn()`` samples ``model`` (with the log-likelihood) and returns
    its InferenceData; it runs only with ``UNWRAP_PY_FIT_CACHE=1``, on a
    cache miss.
    """
    pinned.check_same_model(model, models.vmu_model(df_track), name)
    idata = load_or_fit(
        name,
        fit_fn,
        meta=vmu_meta(seed, sampler),
        data=fit_data(df_track),
        pick=lambda r: cache.slim_snapshot(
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
