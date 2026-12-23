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
PIN_REVISION = "b463752bc7ed74c1a4e241e8ba5140a3cdd8075d"
PIN_SHA256 = {
    "fit_cache/locust_density_individual_direction.meta.json":
        "6bb74cb1f523dc73e37494c165b4a1e51279b8ba965b1707cbc7758843219355",
    "fit_cache/locust_density_individual_direction.nc":
        "04da3a40895c1ac30a2aacc83e8d34852abba127507c9f4f399883d8b9265941",
    "fit_cache/locust_density_individual_direction_by_order.meta.json":
        "f3522d8bf4dbf26453f4169f6ce20ca30ff3c95c4a2d316d62976f418c365b35",
    "fit_cache/locust_density_individual_direction_by_order.nc":
        "c7853b5d45051a4e90a0e853a854d253b229a00807e0142636bb58765d0554b0",
    "fit_cache/locust_density_own_direction_intercept_integrated.meta.json":
        "3bd1c4b62bce93e49916284d35ad4899879088f6c5af1f2a1a5891477ba7b319",
    "fit_cache/locust_density_own_direction_intercept_integrated.nc":
        "787ea45ae6d0bd78468873a22cd8fe5297f6e01603ad1378973813575401c879",
    "fit_cache/locust_density_own_direction_t_density_integrated.meta.json":
        "bd49203933f6b7ce7be286b358599fe1915853ebc083f176e1d90b86705e46fd",
    "fit_cache/locust_density_own_direction_t_density_integrated.nc":
        "1ffbf3e58282de3c83e2d5699e9f7d56f42f64db2f4d772613221a295aaf9c83",
    "fit_cache/locust_density_own_direction_t_order_integrated.meta.json":
        "9e00f83f2591c821253c904719371b491b622fdba0b4a88a433b4eaaa90557ce",
    "fit_cache/locust_density_own_direction_t_order_integrated.nc":
        "0d5915fd85189b20bf44d41d94274f1f6bc1de2a984a314a94d5351678a45924",
    "fit_cache/locust_density_own_direction_t_densitypt_order_integrated.meta.json":
        "2fb4f6326be2dda7069c91876f10569f165f8bac285ba33fa2c4aaca25502708",
    "fit_cache/locust_density_own_direction_t_densitypt_order_integrated.nc":
        "7f7af0c617bc08852bce38a7ba16de5b6cc1dfbc1c110d26d0da714eaf83b57c",
    "fit_cache/locust_density_own_direction_t_densityxt_order_integrated.meta.json":
        "b9661c1258da8c205e53a617d754f90057c2ad4b8d75ae6bed31cbf1a52fc0b9",
    "fit_cache/locust_density_own_direction_t_densityxt_order_integrated.nc":
        "5673fa5175c615aef4e1c2a60e1792f28676994271b5e6505cef47b0fb02abb9",
    "fit_cache/locust_density_mean_direction.meta.json":
        "d004e4ee3a3c04ee86d1d6e2c0722f18e3fc70e62575d6a0766025ec8ebf2c6a",
    "fit_cache/locust_density_mean_direction.nc":
        "fe98498e9e57dc041fdac55be9e5a401f37e0b84fbcd1b3ef797a11e22f2d41f",
    "fit_cache/locust_density_own_direction_intercept.meta.json":
        "e219562d93b96b6f042d0e2a461413113e16166fbb25f5205b964dbbf7b85779",
    "fit_cache/locust_density_own_direction_intercept.nc":
        "f3e3cb60b084743b28dbfb0facfef517ffb9a97e0b5e35d8a279a444de07b5ae",
    "fit_cache/locust_density_own_direction_t_density.meta.json":
        "82aa5daa0ce495a6c6a839d02cf792d610161523d3e224201f0125cb6b03db1a",
    "fit_cache/locust_density_own_direction_t_density.nc":
        "0822b64e35b9dcfe6168fb06b4864978f6ed7ef8163b6d2d316fce7686b4b64a",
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
    """Raise if ``gate`` (``posthoc.own_direction_gate``) misses the limits, except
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
                              integrate=True):
    """The fit of ``models.own_direction_model(df, rhs, integrate)``. The
    study reports the integrated version; the one that samples every animal's
    direction is the same model and checks it."""
    name = own_direction_name(rhs, integrate)
    return load_or_fit(name, lambda: fit_hierarchical(model, seed=seed, sampler=_sampler(name)),
                       meta=step_meta(name, seed), data=df[FIT_COLUMNS],
                       label=f"a direction for each locust, {rhs or 'intercept only'}")


def fit_own_direction(df, seed=SEED, integrate=True):
    """Fit the five own-direction candidates and check each against ``GATES``
    (``posthoc.own_direction_gate``). Raises if a fit misses the gate, except
    for the divergences that :data:`ACCEPTED_DIVERGENCES` allows the sampled
    version (``integrate=False``).
    Returns ``(fits, gates)``; ``fits`` maps a name to its posterior."""
    fits, rows = {}, []
    for name, rhs in models.MODELS:
        model = models.own_direction_model(df, rhs, integrate)
        idata = load_or_fit_own_direction(model, df, rhs, seed, integrate)
        g = posthoc.own_direction_gate(idata)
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
    rediscretized, then ``posthoc.fit_table``), at 6 body lengths unless
    ``step_length`` (in the trajectories' units) is given."""
    kw = {} if step_length is None else {"step_length": float(step_length)}
    return posthoc.fit_table(data.rediscretize_locust_marching(
        load_locust_marching(data_root=data_root), **kw))


#: What ``--only`` selects.
KINDS = ("mean-direction", "individual-direction",
         "own-direction", "own-direction-sampled")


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
    own_direction = [integrate for kind, integrate in (("own-direction", True),
                                                       ("own-direction-sampled", False))
                     if kind in args.only]
    for integrate in own_direction:
        for _, rhs in models.MODELS:
            name = own_direction_name(rhs, integrate)
            plan.append((name, models.own_direction_model(df, rhs, integrate), step_meta(name)))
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
    for integrate in own_direction:
        fit_own_direction(df, integrate=integrate)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
