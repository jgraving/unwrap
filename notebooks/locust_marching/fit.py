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
  the stimulus too.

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
PIN_REVISION = "957bfdbeb6b6c48ed3b6ca0eb9b0f654a849055e"
PIN_SHA256 = {
    "fit_cache/locust_density_individual_direction.meta.json":
        "643f837faaaf215a1bbc86f63350a5291f31e9d2b6f13d1d83009c874d7b62a6",
    "fit_cache/locust_density_individual_direction.nc":
        "eb579d4dac82a0f8664d6ab66aa0daea3c5732cebff8843ba81edd4662137a6d",
    "fit_cache/locust_density_individual_direction_by_order.meta.json":
        "36e6300bd1b13dc95447504ff48033271c334c43567a7bbe1181ae45756227a1",
    "fit_cache/locust_density_individual_direction_by_order.nc":
        "f34a76dc44c3ca35a698f75cf822d1634a1aa7fb050867f6376840630dfd7733",
    "fit_cache/locust_density_own_direction_t_densityxt_order_integrated.meta.json":
        "57dd2f7e8f254ebc4bb14afec5d45b1a7fe7d08b694b475b1a564d7142bd2e26",
    "fit_cache/locust_density_own_direction_t_densityxt_order_integrated.nc":
        "1ee05c861488e752a44f33ba52cb562ff16fa756ab79d3a96f16cf22dacf2ddd",
    "fit_cache/locust_density_mean_direction.meta.json":
        "d004e4ee3a3c04ee86d1d6e2c0722f18e3fc70e62575d6a0766025ec8ebf2c6a",
    "fit_cache/locust_density_mean_direction.nc":
        "fe98498e9e57dc041fdac55be9e5a401f37e0b84fbcd1b3ef797a11e22f2d41f",
    "fit_cache/locust_density_own_direction_intercept.meta.json":
        "1aebe61ab6234504461f398efb4273aa7696f58bc184e3472c0a8139067d04d4",
    "fit_cache/locust_density_own_direction_intercept.nc":
        "e62408488bb9435d2f4ddf8575760fd321a1719c37291b3a09a4da2d2ae65c3a",
    "fit_cache/locust_density_own_direction_t_density.meta.json":
        "60ba8ba97a830aa198b2136ae0706592455f3bf5afa44565d3c80539687730ba",
    "fit_cache/locust_density_own_direction_t_density.nc":
        "1a129e623a14e7a7952e5c599e078d1e56df902f82dd3602fd2e4cc71151841d",
    "fit_cache/locust_density_own_direction_t_densitypt_order.meta.json":
        "c8a751363a027b53b7a914db3da250cf3cce20c9c4d2d3e89d3bed131de89701",
    "fit_cache/locust_density_own_direction_t_densitypt_order.nc":
        "7af181a1dc01b3399c501193330d6ce12c5ec4ff0a05ba2d79a4675a26192033",
    "fit_cache/locust_density_own_direction_t_densityxt_order.meta.json":
        "92772236193281aa362d36ed23bc15c1169b6299b6820a10660a428667be800a",
    "fit_cache/locust_density_own_direction_t_densityxt_order.nc":
        "81d45f0258c530fba19e6206e221eda4c862ac11ad633e70a4a4bfb596139268",
    "fit_cache/locust_density_own_direction_t_order.meta.json":
        "f7db50a35670430aba671982925b95956ccb22c84c210069bf2d70f08f21354b",
    "fit_cache/locust_density_own_direction_t_order.nc":
        "2ed5849d497d1c1567edc1faeb70f33351d1549c8b608b71e5b863598337821e",
}
#: The tables the pinned fits were sampled on are built from the
#: ``density_order/`` parts of ``jgraving/unwrap-data`` with this study's
#: preprocessing. The headings come from ``arctan2`` on interpolated
#: positions, so their last bits, and with them an exact
#: :func:`~unwrap.fit_cache.data_fingerprint`, vary between CPUs and NumPy
#: builds (the same table hashes to ``80445e42`` in one environment and
#: ``f7f26915`` on an older Xeon). A table whose fingerprint differs from the
#: pinned one is compared row by row with the stored rows of the pinned
#: table (:data:`PIN_ROWS_SHA256`, see :func:`unwrap.pinned.check_table`).
#:
#: Fingerprint of the table of every fit,
#: ``df[["animal_id", "y", "t_density", "t_order"]]`` (23,740 rows).
STEPS_SHA256 = "80445e426be0b151fe06bf798b7cd77bdf2f2a1e82a4c92ff59cb2d0b17c3aa1"
#: unwrap-data commit holding the stored rows of those tables
#: (``fit_cache/data_rows/<data hash>.json.gz``), and the SHA-256 of each.
ROWS_REVISION = "5033ebfbf38fcc9e7ee7d55baf91f967a9a1cbf7"
PIN_ROWS_SHA256 = {
    "fit_cache/data_rows/80445e426be0b151fe06bf798b7cd77bdf2f2a1e82a4c92ff59cb2d0b17c3aa1.json.gz":
        "78f8c5d4599b45929310d45b26e6c54cb4be0810522b266885599c6060f8fffa",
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


#: Divergent transitions of the own-direction fits that the study's author
#: accepted, per candidate. The gate itself is unchanged and still reports the
#: fit as not passed. The order fit has one in
#: 12,000 draws. It lies in the middle of the posterior, the four chains agree
#: (max R-hat 1.005, lowest ESS 945), and the integrated version gives the same
#: estimates.
ACCEPTED_DIVERGENCES = {"Order": 1}


def own_direction_name(rhs, integrate=False):
    """Fit-cache name of the own-direction model with right-hand side ``rhs``."""
    tag = rhs.replace(" ", "").replace("*", "x").replace("+", "p") or "intercept"
    name = f"{OWN_DIRECTION}_{tag}"
    return f"{name}_integrated" if integrate else name


def step_meta(name, seed=SEED):
    """Fit metadata of :data:`MEAN_DIRECTION`, the
    :data:`INDIVIDUAL_DIRECTION` fits and the own-direction fits."""
    intercepts = "centred" if name.startswith(OWN_DIRECTION) else "uncentred"
    priors = models.KAPPA_PRIORS
    if name == MEAN_DIRECTION:  # no between-animal SD
        priors = priors.split(", between-animal")[0]
    meta = {"model": name, "seed": int(seed), "sampler": "nutpie", **_sampler(name),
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


def _sampler(name):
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
    # kappa: 23,740 values per draw) are left out, and Bambi's predict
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


def _pinned_root() -> Path:
    """A checkout that already holds the pinned snapshots, or
    :data:`PIN_CACHE`, where they are downloaded."""
    return pinned.find_root(PIN_SHA256, PIN_REVISION, PIN_CACHE, repo=pinned.FITS_REPO)


def load_pinned(name, *, meta, data=None, label=None, root=None):
    """The pinned snapshot ``name``; never refits.

    Its files are checked against :data:`PIN_SHA256`, its fit metadata
    against ``meta`` and its input data against :data:`PIN_DATA_SHA256`:
    exactly, or row by row against the stored rows of the pinned table
    when only floating-point drift between machines changed the hash
    (:func:`unwrap.pinned.check_table`). A mismatch raises ``ValueError``."""
    expected = PIN_DATA_SHA256.get(name)
    if expected is not None and data is None:
        raise ValueError(f"{name}: pass the model's input data to check it "
                         "against the pinned fit")
    root = Path(root) if root is not None else _pinned_root()
    if expected is not None:
        try:
            pinned.check_table(root, data, expected, rows_hashes=PIN_ROWS_SHA256,
                               revision=ROWS_REVISION, download=True, label=name)
        except fit_cache.CacheMismatch as exc:
            raise ValueError(
                f"{name}: the model's input data differ from the data the pinned fit "
                f"was sampled on ({exc}). Restore the unwrap-data "
                f"tracks, or refit with UNWRAP_PY_FIT_CACHE=1.") from None
    files = {k: v for k, v in PIN_SHA256.items() if Path(k).name.startswith(name + ".")}
    pinned.fetch(root, files, PIN_REVISION, repo=pinned.FITS_REPO, download=True)
    obj = fit_cache.load_snapshot(name, expect=meta, directory=root / "fit_cache")
    print(f"Pinned fit: {label or name} <- unwrap-fits {PIN_REVISION[:8]}")
    return obj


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
    if str(model) != str(reference):  # the notebook writes this model out
        raise ValueError(f"The model differs from the one that {name} was sampled from:\n"
                         f"{model}\n-- expected --\n{reference}")
    return load_or_fit(
        name, lambda: uncentre_intercepts(
            model, fit_hierarchical(model, seed=seed, sampler=_sampler(name))),
        meta=step_meta(name, seed), data=df[FIT_COLUMNS],
        label="a mean direction for each locust, one agreement "
              + ("per order level" if by_order else "for all stimuli"))


def load_or_fit_own_direction(model, df, rhs="t_density * t_order", seed=SEED,
                              integrate=False):
    """The fit of ``models.own_direction_model(df, rhs, integrate)``. The
    study reports the sampled version; the integrated one is the faster
    alternative, checked against it in the notebook."""
    name = own_direction_name(rhs, integrate)
    return load_or_fit(name, lambda: fit_hierarchical(model, seed=seed, sampler=_sampler(name)),
                       meta=step_meta(name, seed), data=df[FIT_COLUMNS],
                       label=f"a direction for each locust, {rhs or 'intercept only'}")


def fit_own_direction(df, seed=SEED):
    """Fit the five own-direction candidates and check each against ``GATES``
    (``posthoc.own_direction_gate``). Raises if a fit misses the gate, except
    for the divergences that :data:`ACCEPTED_DIVERGENCES` allows.
    Returns ``(fits, gates)``; ``fits`` maps a name to its posterior."""
    fits, rows = {}, []
    for name, rhs in models.MODELS:
        idata = load_or_fit_own_direction(models.own_direction_model(df, rhs), df, rhs, seed)
        g = posthoc.own_direction_gate(idata)
        failed = g.pop("failed")
        allowed = max(posthoc.GATES["max_divergences"], ACCEPTED_DIVERGENCES.get(name, 0))
        if failed or g["divergences"] > allowed:
            raise RuntimeError(f"{name} failed the sampling gates: {failed or g}")
        rows.append({"model": name, **g})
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
    rediscretized, then ``posthoc.fit_table``), at 6 body lengths unless
    ``step_length`` (in the trajectories' units) is given."""
    kw = {} if step_length is None else {"step_length": float(step_length)}
    return posthoc.fit_table(data.rediscretize_locust_marching(
        load_locust_marching(data_root=data_root), **kw))


#: What ``--only`` selects.
KINDS = ("mean-direction", "individual-direction",
         "own-direction", "own-direction-integrated")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description="Refit the locust marching models and save the snapshots.")
    parser.add_argument("--dry-run", action="store_true",
                        help="build the models and print the cache keys; do not sample")
    parser.add_argument("--data-root", help="directory holding the unwrap-data checkout")
    parser.add_argument("--only", nargs="+", default=list(KINDS), choices=KINDS)
    args = parser.parse_args(argv)

    if not args.dry_run:
        fit_cache.enable_for_refit()  # before any work
    # None lets the loader clone unwrap-data and use its root
    merged_df = data.rediscretize_locust_marching(load_locust_marching(
        data_root=args.data_root))
    df = posthoc.fit_table(merged_df)
    plan = []
    if "mean-direction" in args.only:
        plan.append((MEAN_DIRECTION, models.mean_direction_model(posthoc.mean_direction_table(df)),
                     step_meta(MEAN_DIRECTION)))
    if "individual-direction" in args.only:
        plan += [(name, models.individual_direction_model(df, by_order), step_meta(name))
                 for name, by_order in ((INDIVIDUAL_DIRECTION, False),
                                        (INDIVIDUAL_DIRECTION_BY_ORDER, True))]
    if "own-direction" in args.only:
        plan += [(own_direction_name(rhs), models.own_direction_model(df, rhs),
                  step_meta(own_direction_name(rhs))) for _, rhs in models.MODELS]
    if "own-direction-integrated" in args.only:
        rhs = "t_density * t_order"
        name = own_direction_name(rhs, integrate=True)
        plan.append((name, models.own_direction_model(df, rhs, integrate=True), step_meta(name)))
    for name, model, meta in plan:
        pm_model = model.backend.model if hasattr(model, "backend") else model
        print(f"{name}: {len(pm_model.free_RVs)} free variables; meta {meta}")
        print(f"  cache: {fit_cache.cache_dir() / (name + '.nc')}")
    if args.dry_run:
        return 0
    built = {name: model for name, model, _ in plan}
    if "mean-direction" in args.only:
        load_or_fit_mean_direction(built[MEAN_DIRECTION], df)
    if "individual-direction" in args.only:
        load_or_fit_individual_direction(built[INDIVIDUAL_DIRECTION], df)
        load_or_fit_individual_direction(built[INDIVIDUAL_DIRECTION_BY_ORDER], df, by_order=True)
    if "own-direction" in args.only:
        fit_own_direction(df)
    if "own-direction-integrated" in args.only:
        load_or_fit_own_direction(plan[-1][1], df, integrate=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
