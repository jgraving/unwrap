"""Fit, or load, the models of the locust marching study.

The notebook, this script and ``figures.py`` share one definition of the
fits: the seed and sampler settings, the fit-cache names and metadata, and
the pinned snapshots in ``jgraving/unwrap-fits`` (:data:`PIN_REVISION`,
:data:`PIN_SHA256`). Three kinds of fit:

* the first look (``locust_density_mean_direction``), density x order on one
  mean direction per animal;
* the individual-direction models (``locust_density_individual_direction``
  and ``..._by_order``), density x order in Bambi with a mean direction for
  each animal;
* the own-direction models (``locust_density_own_direction_<terms>``), the
  five candidates in PyMC, in which the agreement between animals depends on
  the stimulus too. The study reports the fits with the animals' directions
  integrated out (``..._integrated``) and checks them against the same models
  with every direction sampled.

By default every fit is the pinned snapshot (downloaded once, checked
against its SHA-256 and its fit metadata, never refit). With
``UNWRAP_PY_FIT_CACHE=1`` the fits go through
:func:`unwrap.fit_cache.load_or_fit` instead: a valid snapshot in
``UNWRAP_PY_FIT_CACHE_DIR`` is reused, anything else is refit and saved.

Run as a script, it refits every model and saves the snapshots::

    python notebooks/locust_marching/fit.py [--dry-run] [--only mean-direction own-direction]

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

import numpy as np
import pandas as pd

from unwrap import fit_cache, pinned
from unwrap.datasets import load_locust_marching

from locust_marching import data, models, posthoc

SEED = 123

#: unwrap-fits commit (:data:`unwrap.pinned.FITS_REPO`) holding the snapshots
#: the paper's numbers come from, and the SHA-256 of each file.
PIN_REVISION = "e9a0f85582ca4fc66e87ae8fbd4aa91008e4e615"
PIN_SHA256 = {
    "fit_cache/locust_density_individual_direction.meta.json":
        "bc4536239bbb33460f0b376fc877e079147e1dea0b21b8f2c1305d8ece882b91",
    "fit_cache/locust_density_individual_direction.nc":
        "9c326225b43fa3c89803a4d1e6411a8b14533567b1696a3cfe13aee7ce4deb3d",
    "fit_cache/locust_density_individual_direction_by_order.meta.json":
        "f3522d8bf4dbf26453f4169f6ce20ca30ff3c95c4a2d316d62976f418c365b35",
    "fit_cache/locust_density_individual_direction_by_order.nc":
        "c7853b5d45051a4e90a0e853a854d253b229a00807e0142636bb58765d0554b0",
    "fit_cache/locust_density_own_direction_intercept_integrated.meta.json":
        "1de80a56b743cf1ea939159078012cae77b9cbe48a79aeae038a451d7d1bc152",
    "fit_cache/locust_density_own_direction_intercept_integrated.nc":
        "29eff9cc621e5fee671b8bfff9d2e5735c977c0bdfa8d2d69fa600782b56dfec",
    "fit_cache/locust_density_own_direction_t_density_integrated.meta.json":
        "37debe05b42585d293e46ffd7421aacd90d01e9d00208e89441d4b38ac56e307",
    "fit_cache/locust_density_own_direction_t_density_integrated.nc":
        "7f18676c8f0b077246da259085406fcbb2e7094bf9ca09dad2bd357718e95e6d",
    "fit_cache/locust_density_own_direction_t_order_integrated.meta.json":
        "45a4698d7db862c1ec683cb515cc712bdea2f726a2ef0e3c1a47fc3a1658ec8f",
    "fit_cache/locust_density_own_direction_t_order_integrated.nc":
        "acbe38a097bd709ff9d7602fc7bab49ca512d083f6a2570003b89e086a575c50",
    "fit_cache/locust_density_own_direction_t_densitypt_order_integrated.meta.json":
        "fc166ffc579444776becc8666b3b3f644950bdbcd98b3b18a93c051737c44711",
    "fit_cache/locust_density_own_direction_t_densitypt_order_integrated.nc":
        "098936fc581b956c8a620933dfed1141121235387ea2baf9f592ef99e97675d2",
    "fit_cache/locust_density_own_direction_t_densityxt_order_integrated.meta.json":
        "42396443cf5adf96f45b95b2cf7bfba62e6e6d6aed611dab60cdfa4c403536e2",
    "fit_cache/locust_density_own_direction_t_densityxt_order_integrated.nc":
        "fa0ae0c5e5d1455db91d96f77d5fa4294044edf16fd40addd9fa40b77a09339c",
    "fit_cache/locust_density_mean_direction.meta.json":
        "09e90012db016ff65b90ecf3f088acd96661d6b911fc5ca2e64df0f39b35becc",
    "fit_cache/locust_density_mean_direction.nc":
        "004cea3e0ec5189108563ac70e1d92cc067a65eac04dabf53a57f207f8bb646d",
    "fit_cache/locust_density_own_direction_intercept.meta.json":
        "75f23e83f1e4925d32e3e2a30c05624da67bcc6ea0abdc2788fb13ab5484a27c",
    "fit_cache/locust_density_own_direction_intercept.nc":
        "b493a637838200c25c0c434e7a56be3d89003ad023db7f5f7e97143f0228cf63",
    "fit_cache/locust_density_own_direction_t_density.meta.json":
        "e5b7135fbd33cfbf2d2ae641cab22b5c97d24ea65bdf2231351ff4052f2fcae0",
    "fit_cache/locust_density_own_direction_t_density.nc":
        "809d2815e9e617c7a88d27c71b3e389f99adad691ffe1f8f678ab5f7227419f3",
    "fit_cache/locust_density_own_direction_t_densitypt_order.meta.json":
        "a481cc1539c008df4bfff96e271c1f80f5628b41d5bd1bead449bc68a05473f7",
    "fit_cache/locust_density_own_direction_t_densitypt_order.nc":
        "5695b76b78f02eea692a7e61c949c1e3c162f0c992ef9e42cb443b1895e14d73",
    "fit_cache/locust_density_own_direction_t_densityxt_order.meta.json":
        "85895cb54e10c7633a1d77160a4defeecbbf36034b31928108d4c0f7aac5ab15",
    "fit_cache/locust_density_own_direction_t_densityxt_order.nc":
        "9543e7afc3212a6317695d178f5d8949ae3a4c8f649ebf3b979e57c2a15764a8",
    "fit_cache/locust_density_own_direction_t_order.meta.json":
        "75bdf57cdbac99b6894a3e3030c3e97e2797e72c3a5098619c980b1cb846650e",
    "fit_cache/locust_density_own_direction_t_order.nc":
        "65758a4df7e8d85a0d26793a89be9028077dd373903b21ae6557a994a60e7095",
}
#: The tables the pinned fits were sampled on are built from the
#: ``density_order/`` parts of ``jgraving/unwrap-data`` with this study's
#: preprocessing. The headings come from ``arctan2`` on interpolated
#: positions, so their last bits, and with them an exact
#: :func:`~unwrap.fit_cache.data_fingerprint`, vary between CPUs and NumPy
#: builds (the same table hashes to ``bf7f201f`` in one environment and
#: ``19d27e5a`` on an older Xeon). A table whose fingerprint differs from the
#: pinned one is compared row by row with the stored rows of the pinned
#: table (:data:`PIN_ROWS_SHA256`, see :func:`unwrap.pinned.check_table`).
#:
#: Fingerprint of the table of every fit,
#: ``df[["animal_id", "y", "t_density", "t_order"]]``.
STEPS_SHA256 = "bf7f201f49a64bc7367fad809708ef9ecd694230f202bcb1b2bbe8da70da99bb"
#: unwrap-fits commit holding the stored rows of those tables
#: (``fit_cache/data_rows/<data hash>.json.gz``), and the SHA-256 of each.
ROWS_REVISION = "e9a0f85582ca4fc66e87ae8fbd4aa91008e4e615"
PIN_ROWS_SHA256 = {
    "fit_cache/data_rows/bf7f201f49a64bc7367fad809708ef9ecd694230f202bcb1b2bbe8da70da99bb.json.gz":
        "f034dffc8f99b9cf77385ea6e51ba8ed81b18ed2b5cbbd71de810e5f5f459766",
}
#: Columns of each model's data that the fit depends on.
FIT_COLUMNS = ["animal_id", "y", "t_density", "t_order"]
#: where the snapshots are downloaded when no checkout holds them
#: (keyed by the fits commit, because a refit keeps its file names)
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / f"locust-marching-{PIN_REVISION[:8]}"

#: The first look at one mean direction per animal, and the model with a
#: direction of its own for each animal.
MEAN_DIRECTION = "locust_density_mean_direction"
OWN_DIRECTION = "locust_density_own_direction"


#: The Bambi models with a mean direction for each animal
#: (``models.individual_direction_model``): one agreement for all stimuli, or
#: one per order level.
INDIVIDUAL_DIRECTION = "locust_density_individual_direction"
INDIVIDUAL_DIRECTION_BY_ORDER = f"{INDIVIDUAL_DIRECTION}_by_order"


#: Divergent transitions that are allowed, per fit: two of the five sampled
#: own-direction fits and one individual-direction fit. The gate itself is
#: unchanged and still reports such a fit as not passed. Each of these fits has
#: one in 12,000 draws, away from the edges of the posterior, and passes every
#: R-hat and ESS check. With target_accept 0.95 the intercept-only model has
#: none and the density model five, with nearly the same estimates.
#: The study's author accepted these three (jgraving/unwrap#578).
ACCEPTED_DIVERGENCES = {f"{OWN_DIRECTION}_t_density": 1, f"{OWN_DIRECTION}_intercept": 1,
                        INDIVIDUAL_DIRECTION: 1}


def check_gate(name, gate):
    """Raise if ``gate`` (``posthoc.sampling_gates``) misses the limits, except
    for the divergences that :data:`ACCEPTED_DIVERGENCES` allows ``name``."""
    allowed = max(posthoc.GATES["max_divergences"], ACCEPTED_DIVERGENCES.get(name, 0))
    if gate["failed"] or gate["divergences"] > allowed:
        raise RuntimeError(f"{name} failed the sampling gates: {gate['failed'] or gate}")


def own_direction_name(rhs, integrate=True):
    """Fit-cache name of the own-direction model with right-hand side ``rhs``,
    with the animals' directions integrated out or sampled."""
    tag = rhs.replace(" ", "").replace("*", "x").replace("+", "p") or "intercept"
    name = f"{OWN_DIRECTION}_{tag}"
    return f"{name}_integrated" if integrate else name


def step_meta(name, seed=SEED):
    """Fit metadata of :data:`MEAN_DIRECTION`, the
    :data:`INDIVIDUAL_DIRECTION` fits and the own-direction fits."""
    intercepts = "centred" if name.startswith(OWN_DIRECTION) else "uncentred"
    priors = models.MEAN_DIRECTION_PRIORS if name == MEAN_DIRECTION else models.KAPPA_PRIORS
    meta = {"model": name, "seed": int(seed), "sampler": "nutpie", **sampler_settings(name),
            "kappa_priors": priors, "intercepts": intercepts}
    if name.startswith(OWN_DIRECTION):
        meta["agreement_priors"] = models.AGREEMENT_PRIORS
    elif name.startswith(INDIVIDUAL_DIRECTION):
        meta["agreement_priors"] = f"HalfNormal({models.AGREEMENT_SCALE:g})"
    return meta


#: Fingerprint of each pinned fit's input table (see :data:`STEPS_SHA256`).
PIN_DATA_SHA256 = {
    MEAN_DIRECTION: STEPS_SHA256,
    INDIVIDUAL_DIRECTION: STEPS_SHA256,
    INDIVIDUAL_DIRECTION_BY_ORDER: STEPS_SHA256,
    **{own_direction_name(rhs, integrate): STEPS_SHA256
       for _, rhs in models.MODELS for integrate in (False, True)},
}


#: Sampler settings: nutpie with a low-rank mass matrix.
SAMPLER = dict(draws=1000, tune=2000, chains=4, target_accept=0.9,
               adaptation="low_rank")

#: Draws per chain of the fits that sample every animal's mean direction, the
#: own-direction ones and the two Bambi ones.
#: With 1000 the kappa intercept and slopes mixed too slowly: density + order
#: failed the gates (R-hat 1.020, bulk ESS 316, 0 divergences), as did order
#: (R-hat 1.019, bulk ESS 370) and intercept-only (bulk ESS 345). With 3000
#: density + order passes (max R-hat 1.007, min bulk ESS 898, min tail ESS
#: 1709, 0 divergences). The integrated version keeps ``SAMPLER``.
OWN_DIRECTION_DRAWS = 3000


def sampler_settings(name):
    """The sampler settings of the fit ``name``."""
    if (name.startswith((OWN_DIRECTION, INDIVIDUAL_DIRECTION))
            and not name.endswith("_integrated")):
        return {**SAMPLER, "draws": OWN_DIRECTION_DRAWS}
    return SAMPLER


def fit_hierarchical(model, seed=123, cores=4, sampler=None):
    """Sample ``model``, a Bambi or PyMC model, with nutpie (low-rank mass
    matrix, ``sampler`` or else ``SAMPLER``)."""
    import nutpie

    # Store the parameters only: the per-observation deterministics (mu,
    # kappa: one value per step and draw) are left out, and Bambi's predict
    # recomputes them. (In the intercept-only model they also have a
    # broadcast shape that nutpie rejects.)
    pm_model = model.backend.model if hasattr(model, "backend") else model
    keep = [v.name for v in pm_model.free_RVs]
    keep += [v.name for v in pm_model.deterministics
             if not any(str(d).startswith("__obs__") for d in pm_model.named_vars_to_dims.get(v.name, ()))]
    compiled = nutpie.compile_pymc_model(pm_model, var_names=keep)
    idata = nutpie.sample(compiled, seed=seed, cores=cores, progress_bar=False, save_warmup=False,
                          **(sampler or SAMPLER))
    return idata


def pinned_root() -> Path:
    """A checkout that already holds the pinned snapshots, or
    :data:`PIN_CACHE`, where they are downloaded."""
    return pinned.find_root(PIN_SHA256, PIN_REVISION, PIN_CACHE, repo=pinned.FITS_REPO)


def load_pinned(name, *, meta, data=None, label=None, root=None):
    """The pinned snapshot ``name`` (:func:`unwrap.pinned.load_fit`), checked
    against ``meta`` and :data:`PIN_DATA_SHA256`; never refits."""
    return pinned.load_fit(
        name, root=root or pinned_root(), meta=meta, hashes=PIN_SHA256, revision=PIN_REVISION,
        repo=pinned.FITS_REPO, data=data, data_sha256=PIN_DATA_SHA256.get(name),
        rows_hashes=PIN_ROWS_SHA256, rows_revision=ROWS_REVISION, rows_repo=pinned.FITS_REPO,
        label=label)


def load_or_fit(name, fit_fn, *, meta, data=None, label=None):
    """The pinned snapshot by default, or the development fit cache (which
    may call ``fit_fn`` and save the result) with ``UNWRAP_PY_FIT_CACHE=1``."""
    if not fit_cache.enabled():
        return load_pinned(name, meta=meta, data=data, label=label)
    return fit_cache.load_or_fit(name, fit_fn, meta=meta, data=data, label=label)


def load_or_fit_mean_direction(model, df, seed=SEED):
    """The fit of ``models.mean_direction_model(posthoc.mean_direction_table(df))``;
    ``df`` is the step table that the directions come from."""
    return load_or_fit(MEAN_DIRECTION, lambda: uncentre_intercepts(
                           model, fit_hierarchical(model, seed=seed)),
                       meta=step_meta(MEAN_DIRECTION, seed), data=df[FIT_COLUMNS],
                       label="density x order on one direction per locust")


def load_or_fit_individual_direction(model, df, by_order=False, seed=SEED):
    """The fit of ``models.individual_direction_model(df, by_order)``. Sampling
    takes about one hour, or two with ``by_order``, on 4 cores."""
    name = INDIVIDUAL_DIRECTION_BY_ORDER if by_order else INDIVIDUAL_DIRECTION
    reference = models.individual_direction_model(df, by_order)
    if model.backend is None:
        model.build()
    pinned.check_same_model(model, reference, name)  # the notebook writes this model out
    return load_or_fit(
        name, lambda: uncentre_intercepts(
            model, fit_hierarchical(model, seed=seed, sampler=sampler_settings(name))),
        meta=step_meta(name, seed), data=df[FIT_COLUMNS],
        label="a mean direction for each locust, one agreement "
              + ("per order level" if by_order else "for all stimuli"))


def load_or_fit_own_direction(model, df, rhs="t_density * t_order", seed=SEED,
                              integrate=True):
    """The fit of ``models.own_direction_model(df, rhs, integrate)``. The
    study reports the integrated version; the one that samples every animal's
    direction is the same model and checks it."""
    name = own_direction_name(rhs, integrate)
    return load_or_fit(name, lambda: fit_hierarchical(model, seed=seed, sampler=sampler_settings(name)),
                       meta=step_meta(name, seed), data=df[FIT_COLUMNS],
                       label=f"a direction for each locust, {rhs or 'intercept only'}")


def fit_own_direction(df, seed=SEED, integrate=True, names=None):
    """Fit the five own-direction candidates and check each against ``GATES``
    (``posthoc.sampling_gates``). Raises if a fit misses the gate, except
    for the divergences that :data:`ACCEPTED_DIVERGENCES` allows the sampled
    version (``integrate=False``). ``names`` limits it to these fits
    (:func:`own_direction_name`).
    Returns ``(fits, gates)``; ``fits`` maps a name to its posterior."""
    fits, rows = {}, []
    for name, rhs in models.MODELS:
        if names is not None and own_direction_name(rhs, integrate) not in names:
            continue
        model = models.own_direction_model(df, rhs, integrate)
        idata = load_or_fit_own_direction(model, df, rhs, seed, integrate)
        g = posthoc.sampling_gates(idata)
        check_gate(own_direction_name(rhs, integrate), g)
        rows.append({"model": name, **{k: v for k, v in g.items() if k != "failed"}})
        fits[name] = idata
    return fits, pd.DataFrame(rows)


def uncentre_intercepts(model, idata):
    """Put the intercepts of a raw-graph fit on Bambi's uncentred scale.

    ``fit_hierarchical`` samples the PyMC graph with nutpie directly, so
    the stored ``Intercept`` and ``kappa_Intercept`` are those of the
    graph, which uses centred predictors. ``model.fit`` would subtract
    ``mean(X) @ coefs`` from each intercept after sampling, and Bambi's
    ``predict`` expects that. This does the same
    subtraction, mirroring ``bambi.backend.pymc`` ``_clean_results``, on
    the posterior in place, and marks it so it is applied only once.
    Returns ``idata``."""
    from bambi.utils import get_aliased_name

    post = idata.posterior
    if post.attrs.get("unwrap_intercepts") == "uncentred":
        return idata
    for component in model.backend.distributional_components.values():
        term = component.component
        if not (term.intercept_term and term.common_terms and model.center_predictors):
            continue
        X = np.asarray(component.design_matrix_without_intercept, float)
        names = [get_aliased_name(t) for t in term.common_terms.values()]
        shift = sum(post[n] * m for n, m in zip(names, X.mean(axis=0)))
        name = get_aliased_name(term.intercept_term)
        post[name] = post[name] - shift
    post.attrs["unwrap_intercepts"] = "uncentred"
    return idata


def load_steps(data_root=None, step_length=None):
    """The notebook's step-level modelling table ``df`` (raw tracks,
    rediscretized, then ``posthoc.fit_table``), at ``data.STEP_LENGTH`` unless
    ``step_length`` (in the trajectories' units) is given."""
    kw = {} if step_length is None else {"step_length": float(step_length)}
    return posthoc.fit_table(data.rediscretize_locust_marching(
        load_locust_marching(data_root=data_root), **kw))


#: What ``--only`` selects: these groups of fits, or single fits by name.
KINDS = {
    "mean-direction": [MEAN_DIRECTION],
    "individual-direction": [INDIVIDUAL_DIRECTION, INDIVIDUAL_DIRECTION_BY_ORDER],
    "own-direction": [own_direction_name(rhs) for _, rhs in models.MODELS],
    "own-direction-sampled": [own_direction_name(rhs, False) for _, rhs in models.MODELS],
}


def report(name, idata):
    """Print the convergence check of a new fit, and raise if it fails."""
    gate = posthoc.sampling_gates(idata)
    print(f"{name}: { {k: v for k, v in gate.items() if k != 'failed'} }", flush=True)
    check_gate(name, gate)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Refit the locust marching models and save the snapshots.")
    parser.add_argument("--dry-run", action="store_true",
                        help="build the models and print the cache keys; do not sample")
    parser.add_argument("--data-root", help="directory holding the unwrap-data checkout")
    parser.add_argument("--only", nargs="+", default=list(KINDS), metavar="FIT",
                        choices=[*KINDS, *(name for names in KINDS.values() for name in names)],
                        help=f"{', '.join(KINDS)}, or the names of single fits")
    args = parser.parse_args(argv)
    wanted = {name for only in args.only for name in KINDS.get(only, [only])}

    if not args.dry_run:
        fit_cache.enable_for_refit()  # before any work
    # None lets the loader clone unwrap-data and use its root
    merged_df = data.rediscretize_locust_marching(load_locust_marching(
        data_root=args.data_root))
    df = posthoc.fit_table(merged_df)
    plan = []
    if MEAN_DIRECTION in wanted:
        plan.append((MEAN_DIRECTION, models.mean_direction_model(posthoc.mean_direction_table(df)),
                     step_meta(MEAN_DIRECTION)))
    for name, by_order in ((INDIVIDUAL_DIRECTION, False), (INDIVIDUAL_DIRECTION_BY_ORDER, True)):
        if name in wanted:
            plan.append((name, models.individual_direction_model(df, by_order), step_meta(name)))
    for integrate in (True, False):
        for _, rhs in models.MODELS:
            name = own_direction_name(rhs, integrate)
            if name in wanted:
                plan.append((name, models.own_direction_model(df, rhs, integrate), step_meta(name)))
    for name, model, meta in plan:
        pm_model = model.backend.model if hasattr(model, "backend") else model
        print(f"{name}: {len(pm_model.free_RVs)} free variables; meta {meta}")
        print(f"  cache: {fit_cache.cache_dir() / (name + '.nc')}")
    if args.dry_run:
        return 0
    built = {name: model for name, model, _ in plan}
    if MEAN_DIRECTION in wanted:
        report(MEAN_DIRECTION, load_or_fit_mean_direction(built[MEAN_DIRECTION], df))
    for name, by_order in ((INDIVIDUAL_DIRECTION, False), (INDIVIDUAL_DIRECTION_BY_ORDER, True)):
        if name in wanted:
            report(name, load_or_fit_individual_direction(built[name], df, by_order=by_order))
    for integrate in (True, False):
        gates = fit_own_direction(df, integrate=integrate, names=wanted)[1]
        if len(gates):
            print(gates.to_string(), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
