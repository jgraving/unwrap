"""Fit, or load, the two models of the bat homing study.

Both fits go through :func:`unwrap.fit_cache.load_or_fit`: with
``UNWRAP_PY_FIT_CACHE=1`` a validated snapshot is loaded from
``UNWRAP_PY_FIT_CACHE_DIR`` (the ``fit_cache/`` of ``jgraving/unwrap-fits``)
or saved after fitting; with the variable unset the fit runs in place.

Run as a script to sample and save the vMU fit of each lake field (harmonic, the
main analysis, and smoothed distance, the sensitivity analysis) and check them::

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

from unwrap import fit_cache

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


def fit_data(df_track):
    """The columns both models see, for the cache's data fingerprint.

    A snapshot fitted to another step table (an older filter or lake
    field, say) is not reused. Bearings are rounded to 1e-10 rad for the
    fingerprint only, so ulp-level differences between machines do not
    force a refit.
    """
    return df_track[["tag", "treatment"]].astype(str).assign(
        HeadingRadians=df_track["HeadingRadians"].round(10).to_numpy())


def vm_log_likelihood(idata, model):
    """Attach the vM fit's per-observation log-likelihood, from the model
    graph evaluated at the stored draws (``posthoc.graph_free_rvs`` supplies
    the non-centred ``*_offset`` variables Bambi does not store)."""
    return pm.compute_log_likelihood(posthoc.graph_free_rvs(idata, model),
                                     model=model.backend.model, progressbar=False)


def load_vm_fit(model, df_track, fit_fn, *, seed=SEED):
    """The vM fit (``bats_vm_h2``) of ``model``, with its log-likelihood.

    ``fit_fn()`` samples ``model`` and returns its InferenceData; it runs
    only on a cache miss.
    """
    reference = models.vm_model(df_track)
    if str(model) != str(reference):
        raise ValueError("the notebook's von Mises model is not models.vm_model:\n"
                         f"{model}\n---\n{reference}")
    idata = fit_cache.load_or_fit(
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


def load_vmu_fit(model, df_track, fit_fn, *, seed=SEED, name="bats_vmu_h2",
                 sampler=VMU_SAMPLER):
    """The vMU fit (``name``) of ``model``, with its per-observation
    deterministics and log-likelihood.

    ``fit_fn()`` samples ``model`` (with the log-likelihood) and returns
    its InferenceData; it runs only on a cache miss.
    """
    models.check_same_model(model, models.vmu_model(df_track))
    idata = fit_cache.load_or_fit(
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


def gates(idata):
    """Maximum R-hat, minimum bulk and tail ESS and divergences over the
    vMU fit's sampled parameters (angles summarised on the circle)."""
    from unwrap.circular import circular_summary

    from bat_homing.summaries import VMU_ANGULAR_VARS, VMU_CHECK_VARS

    summ = circular_summary(idata, var_names=list(VMU_CHECK_VARS),
                            circ_var_names=list(VMU_ANGULAR_VARS))
    out = {"max_rhat": float(summ["r_hat"].max()),
           "min_ess_bulk": float(summ["ess_bulk"].min()),
           "min_ess_tail": float(summ["ess_tail"].min()),
           "divergences": int(idata.sample_stats.diverging.sum())}
    out["passed"] = (out["max_rhat"] <= MAX_RHAT and out["divergences"] == 0
                     and min(out["min_ess_bulk"], out["min_ess_tail"]) >= MIN_ESS)
    return out


def main(argv=None):
    from bat_homing import figure_core

    parser = argparse.ArgumentParser(description="Fit the bat vMU mixture on each lake field.")
    parser.add_argument("--data-root", type=Path, required=True,
                        help="unwrap-data checkout holding the bat tracks")
    parser.add_argument("--field", nargs="+", choices=tuple(figure_core.FIELD_FITS),
                        default=list(figure_core.FIELD_FITS))
    args = parser.parse_args(argv)
    failed = []
    for field in args.field:
        name = figure_core.FIELD_FITS[field]["vmu"]
        sampler = (VMU_SAMPLER if field == "harmonic"
                   else {**VMU_SAMPLER, "draws": figure_core.SMOOTHED_VMU_DRAWS})
        _, df_track, _ = figure_core.model_table(args.data_root, field)
        model = models.vmu_model(df_track)

        def sample():
            with model:
                return pm.sample(**sampler, random_seed=SEED, progressbar=False,
                                 idata_kwargs={"log_likelihood": True})

        g = gates(load_vmu_fit(model, df_track, sample, name=name, sampler=sampler))
        print(name, g, flush=True)
        if not g["passed"]:
            failed.append(name)
    if failed:
        raise SystemExit(f"failed the sampling checks: {', '.join(failed)}")


if __name__ == "__main__":
    main()
